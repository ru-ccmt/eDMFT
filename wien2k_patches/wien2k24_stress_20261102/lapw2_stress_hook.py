"""Install the scalar fixed-input stress hook in both native x_lapw copies."""
from pathlib import Path


PRE_CAPTURE = r"""# Freeze the actual scalar inputs before the programs run. Publish them
# only after a successful exit, with timestamps identifying this iteration.
set stress_capture = ()
if ( ( "$command" == "lapw0" || "$command" == "lapw1" ) && "$updn" == "" && "$so" == "" && "$sc" == "" && ! $?band && -s "$file.in0" ) then
    set stress_in0 = `awk 'NR==1 {print toupper($1);exit}' "$file.in0"`
    set stress_in2 = "$file.in2$cmplx"
    if ( "$command" == "lapw0" && -s "$file.in1c" ) set stress_in2 = "$file.in2c"
    set stress_mode = ""
    if ( -s "$stress_in2" ) set stress_mode = `awk 'NR==1 {print toupper($1);exit}' "$stress_in2"`
    if ( "$stress_in0" == "STR" || "$stress_mode" == "FORT" || "$stress_mode" == "STRT" || "$stress_mode" == "STRFT" ) then
        if ( "$command" == "lapw0" ) then
            set stress_capture = ( clmsum struct )
        else
            set stress_capture = ( in1$cmplx )
        endif
        foreach stress_input ( $stress_capture )
            cp "$file.$stress_input" "$file.${command}_input_${stress_input}.$$"
            if ( $status != 0 ) exit 9
        end
    endif
endif

"""

PREVIOUS_CAPTURE = r"""# Preserve the input density and radial policy used to produce ordinary stress.
# These two files are overwritten on the next scalar STR iteration.
if ( $errorstatus == 0 && ( "$command" == "lapw0" || "$command" == "lapw1" ) && "$updn" == "" && "$so" == "" && -s "$file.in0" ) then
    set stress_in0 = `awk 'NR==1 {print toupper($1);exit}' "$file.in0"`
    if ( "$stress_in0" == "STR" ) then
        if ( "$command" == "lapw0" && -s "$file.clmsum" ) then
            cp "$file.clmsum" "$file.lapw0_input_clmsum.$$" && mv -f "$file.lapw0_input_clmsum.$$" "$file.lapw0_input_clmsum"
            if ( $status != 0 ) exit 9
        else if ( "$command" == "lapw1" && -s "$file.in1$cmplx" && ! $?band ) then
            cp "$file.in1$cmplx" "$file.lapw1_input_in1$cmplx.$$" && mv -f "$file.lapw1_input_in1$cmplx.$$" "$file.lapw1_input_in1$cmplx"
            if ( $status != 0 ) exit 9
        endif
    endif
endif
"""

HOOK = r"""foreach stress_input ( $stress_capture )
    set stress_saved = "$file.${command}_input_${stress_input}"
    if ( $errorstatus == 0 ) then
        touch "$stress_saved.$$" && mv -f "$stress_saved.$$" "$stress_saved"
        if ( $status != 0 ) exit 9
    else
        rm -f "$stress_saved.$$"
    endif
end
# The conventional x lapw2 entry assembles native k shards before this point.
# Do it before the WFFIL reference is updated, and skip auxiliary band tasks.
if ( $errorstatus == 0 && "$command" == "lapw2" && ! $?qtl && ! $?alm && ! $?almd && ! $?qdmft && ! $?band && ! $?fermi && ! $?efg && ! $?emin1 && ! $?emax1 && -s "$file.in2$cmplx" ) then
    set stress_mode = `awk 'NR==1 {print toupper($1);exit}' "$file.in2$cmplx"`
    if ( "$stress_mode" == "STR" || "$stress_mode" == "STRF" ) then
        set stress_root = "$HOME/dbin"
        if ( $?WIEN_DMFT_ROOT ) then
            set stress_root = "$WIEN_DMFT_ROOT"
        endif
        set stress_approx = "FIXED"
        if ( $?WIEN_LAPW2_STRESS ) then
            set stress_approx = "$WIEN_LAPW2_STRESS"
        endif
        set stress_reason = ""
        set stress_occ = `awk 'NR==3 {print toupper($1);exit}' "$file.in2$cmplx"`
        if ( "$stress_approx" == "FROZEN" ) then
            set stress_reason = "WIEN_LAPW2_STRESS=FROZEN"
        else if ( "$stress_approx" != "FIXED" ) then
            echo "WIEN_LAPW2_STRESS must be FIXED or FROZEN"
            exit 9
        else if ( "$updn" != "" || "$so" != "" || "$sc" != "" || $?orb || "$hf" != "" || "$eece" != "" ) then
            set stress_reason = "spin-dependent or nonlocal Hamiltonian"
        else if ( "$stress_occ" != "TEMPS" ) then
            set stress_reason = "occupation mode $stress_occ"
        else if ( ! -x "$stress_root/dft_stress_step.py" || ! -f "$stress_root/dftRho/dft_native_stress.py" ) then
            set stress_reason = "fixed-input eDMFT worker unavailable"
        else
            set stress_args = ()
            if ( "$para" != "" ) set stress_args = ( --split-vectors )
            "$stress_root/dft_stress_step.py" --case "$file" --root "$stress_root" --wien-root "$WIENROOT" --native-lapw2 $stress_args
            if ( $status != 0 ) exit 9
        endif
        if ( "$stress_reason" != "" ) then
            echo "LAPW2 STR uses native frozen augmentation ($stress_reason)" | tee "$file.output2_response"
        endif
    endif
endif

"""


def apply_x_hook(data):
    anchor = b'set lapw2test=`echo $exe | cut -c 1-5`'
    # tcsh resets $status inside the if block. Save the exit code immediately,
    # before deciding whether the SCF2 produced by this execution is usable.
    old = b'if($status != 0) then\n  set errorstatus=$status\n  echo "error: command   $bin/$exe $def   failed"'
    new = b'set errorstatus=$status\nif($errorstatus != 0) then\n  echo "error: command   $bin/$exe $def   failed"'
    if old in data:
        data = data.replace(old, new, 1)
    elif new not in data:
        raise ValueError('unrecognized native x_lapw child status handling')
    # Preserve WIEN's option-file cleanup. Stop before the old IN1/EF update
    # if LAPW2 failed and SCF2 survived from a previous iteration.
    exit_guard = b'if ( "$command" == "lapw2" && $errorstatus != 0 ) exit 9\n'
    launch = b'set errorstatus=0\necho $exe >>$running\n'
    if PRE_CAPTURE.encode() not in data:
        if data.count(launch) != 1:
            raise ValueError('unrecognized native x_lapw launch')
        data = data.replace(launch, PRE_CAPTURE.encode() + launch, 1)
    previous = PREVIOUS_CAPTURE.encode()
    if previous in data:
        data = data.replace(previous, HOOK[:HOOK.index('# The conventional x lapw2')].encode(), 1)
    if HOOK.encode() in data:
        if exit_guard + HOOK.encode() not in data:
            data = data.replace(HOOK.encode(), exit_guard + HOOK.encode(), 1)
        return data
    if data.count(anchor) != 1 or b'--native-lapw2' in data:
        raise ValueError('unrecognized WIEN2k x_lapw stress dispatch')
    return data.replace(anchor, exit_guard + HOOK.encode() + anchor, 1)


def add_x_hook(root, plan):
    pending = {entry['path']: entry for entry in plan}
    for rel in ('x_lapw', 'SRC/x_lapw'):
        path = root / rel
        if path.is_symlink() and path.resolve() == (root / 'SRC' / Path(rel).name).resolve() and rel == 'x_lapw':
            continue
        if path.is_symlink():
            raise ValueError(f'unexpected native x launcher symlink: {path}')
        if not path.is_file():
            continue
        item = pending.get(rel)
        before = item['after'] if item else path.read_bytes()
        after = apply_x_hook(before)
        if after != before:
            if item:
                item['after'] = after
                item['from'].append('ordinary LAPW2 stress')
            else:
                plan.append(dict(path=rel, before=before, after=after, **{'from': ['ordinary LAPW2 stress']}))
