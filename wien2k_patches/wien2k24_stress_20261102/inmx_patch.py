"""Upgrade WIEN2k 24 atomic input names while retaining site-local driver edits."""
from pathlib import Path
import re

# Files with a case stem or a reference to the minimizer input. The installed
# scripts and their SRC copies can differ (for example, a patched run_lapw).
SCRIPTS = (
    'x_lapw', 'min_lapw', 'optimize_abc_lapw', 'run_lapw',
    'runafm_lapw', 'runfsm_lapw', 'runsp_c_lapw', 'runsp_lapw',
)
EXTRA = (
    'SRC_structeditor/bin/xncm', 'SRC_w2web/htdocs/exec/min.pl',
    'SRC_mixer/initatoms.f', 'SRC_IRelast/getcalljob.f',
    'SRC_mini/haupt.f', 'SRC_mini/haupt_cad.f', 'SRC_mini/haupt.f2',
    'SRC_mini/drmngwien.f', 'SRC_pairhess/main.f',
    'SRC_pairhess/constrain.f', 'SRC_pairhess/README',
)

IMPORT = '''if ( ! -e "$file.inMx" && -e "$file.inM" ) then
    "$WIENROOT/inmx_migrate_lapw" "$file"
    if ( $status != 0 ) exit 1
endif
'''


def before_once(body, anchor, insertion):
    if body.count(anchor) != 1:
        raise ValueError('unrecognized WIEN2k atomic-input code at ' + repr(anchor))
    return body.replace(anchor, insertion + anchor, 1)


def updated(name, data):
    # Preserve the encoding and line endings of site-specific WIEN scripts.
    body = data.decode('latin-1')
    if '.inMx' in body:
        return data
    body = re.sub(r'\.inM\b', '.inMx', body)
    script = Path(name).name
    if script in ('x_lapw', 'xncm'):
        # Most x invocations have no use for the atomic input.
        switch = 'switch ($command)'
        start = body.index(switch)
        body = body[:start] + 'if ( "$command" == "mini" || "$command" == "pairhess" || "$command" == "eigenhess" ) then\n' + IMPORT + 'endif\n' + body[start:]
    elif script in SCRIPTS:
        if script == 'optimize_abc_lapw':
            anchor = 'if (! -e $file.inMx'
        elif script == 'min_lapw':
            anchor = '#check existence of case.inMx'
        elif script == 'runfsm_lapw':
            anchor = '#---> starting out'
        else:
            anchor = 'set testmsr=`head -1 $file.inm'
        body = before_once(body, anchor, IMPORT+'\n')
        body = body.replace('! -e $file.inMx &&  ! -z $file.inMx', '! -e $file.inMx || -z $file.inMx')
        body = re.sub(r'^(\s*)x pairhess$', r'\1x -f "$file" pairhess\n\1if ( $status != 0 ) exit 1', body, flags=re.M)
        body = body.replace('$bin/SRC_templates/template.inMx', '$WIENROOT/SRC_templates/case.inMx')
    elif script == 'min.pl':
        anchor = '$file="$DIR/$CASE.inMx";'
        body = before_once(body, anchor,
            'system("$WIENROOT/inmx_migrate_lapw", "$DIR/$CASE") == 0 or die "Atomic input import failed";\n')
        body = body.replace('$WIENROOT/x pairhess', '$WIENROOT/x -f $CASE pairhess')
    elif script == 'initatoms.f':
        # The old name was synthesized from the open mixer input's last byte.
        # Keep its case stem when the working directory has a different name.
        needle = "                fname(il:il)='M'\n                inquire(file=fname(1:il),exist=there)"
        if body.count(needle) != 1:
            raise ValueError('unrecognized WIEN2k mixer atomic filename construction')
        body = body.replace('        character(180) fname', '        character(1024) fname, stem\n        integer :: cmdstat, exitcode')
        body = body.replace(needle, """                if (il < 5 .or. il+1 > len(fname)) goto 31
                stem=fname(:il-4)
                fname=trim(stem)//'.inMx'
                inquire(file=fname,exist=there)
                if (.not.there) then
!                  A Linux restart may still have genuine old atomic controls.
!                  Import these before pairhess can generate new constraints.
                   call execute_command_line('inmx_migrate_lapw '//shell_word(trim(stem)), &
                        cmdstat=cmdstat,exitstat=exitcode)
                   if (cmdstat /= 0) goto 31
                   if (exitcode /= 0) goto 31
                   inquire(file=fname,exist=there)
                endif""")
        # Only the original initialization call may change. Quote the actual
        # stem for the POSIX shell (including literal apostrophes).
        needle = "                        call system('x pairhess')\n                        there=.true."
        if body.count(needle) != 1:
            raise ValueError('unrecognized WIEN2k mixer pairhess invocation')
        body = body.replace(needle, """                        call execute_command_line('x -f '//shell_word(trim(stem))//' pairhess', &
                             cmdstat=cmdstat,exitstat=exitcode)
                        if (cmdstat /= 0) goto 31
                        if (exitcode /= 0) goto 31
                        inquire(file=fname,exist=there)
                        if (.not.there) goto 31""")
        body=before_once(body, '        end\n', """        contains
        function shell_word(word) result(quoted)
        character(*), intent(in) :: word
        character(:), allocatable :: quoted
        integer :: n
        quoted="'"
        do n=1,len(word)
           if (word(n:n)=="'") then
              quoted=quoted//"'"//achar(92)//"''"
           else
              quoted=quoted//word(n:n)
           endif
        enddo
        quoted=quoted//"'"
        end function shell_word
""")
    return body.encode('latin-1')


def add_to_plan(root, plan, bundle):
    # Older reduced source archives can omit optional WIEN components. Patch
    # both active programs and distributed templates wherever present.
    if not (root/'SRC_mixer/initatoms.f').is_file():
        return
    pending = {item['path']: item for item in plan}

    def add(rel, new, mode=None):
        path = root/rel
        if path.is_symlink():
            raise ValueError('unexpected WIEN path symlink: ' + str(path))
        item = pending.get(rel)
        old = item['before'] if item else (path.read_bytes() if path.exists() else None)
        if item:
            item['after'] = new
        elif old != new:
            item = dict(path=rel, before=old, after=new, **{'from':['case.inMx atomic input']})
            pending[rel] = item
            plan.append(item)
        if item and mode is not None:
            item['install_mode']=mode

    helper = (bundle/'supplements/inmx/migrate_lapw').read_bytes()
    for rel in ('inmx_migrate_lapw', 'SRC/inmx_migrate_lapw'):
        add(rel, helper, 0o755)
    add('SRC_templates/case.inMx', (bundle/'supplements/inmx/case.inMx').read_bytes())
    files = [*SCRIPTS, *('SRC/'+s for s in SCRIPTS), *EXTRA]
    for rel in files:
        path = root/rel
        if path.is_symlink():
            if rel in SCRIPTS and path.resolve() == (root/'SRC'/rel).resolve():
                continue
            raise ValueError('unexpected WIEN atomic-input symlink: ' + str(path))
        if path.is_file():
            data = pending[rel]['after'] if rel in pending else path.read_bytes()
            add(rel, updated(rel, data))
