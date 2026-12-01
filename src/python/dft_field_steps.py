"""The lapw0/lapw2 command interface shared by x_dmft.py and the DFT driver.

Plain commands select the eDMFT scalar field workers where available. Options
owned by WIEN2k pass to its x script. A complete --edmft SCF run requires the
internal workers throughout so the screened calculation can replay its inputs.
"""
import os
from pathlib import Path
import shlex
import sys
import tempfile


from dft_runlog import log_launch, run_command


def _case_name(explicit):
    if explicit:
        return explicit
    name = Path.cwd().name
    if Path(name+'.struct').is_file():
        return name
    cases = sorted(Path('.').glob('*.struct'))
    if len(cases) == 1:
        return cases[0].stem
    raise ValueError('specify -f CASE when the structure cannot be identified uniquely')


def _nonempty(path):
    path = Path(path)
    return path.is_file() and path.stat().st_size > 0


def _band_inputs(case, complex_case, requested):
    """Identify both standard LAPW1 DEF layouts and reject another case's DEF."""
    from dmft2_step import entries
    definition = Path('lapw1.def')
    if not definition.exists():
        return requested, 'missing lapw1.def' if not requested else None
    try:
        units = entries(definition.read_text())
    except ValueError:
        return None, 'unrecognized LAPW1 DEF format'
    if not {4, 5, 10, 20}.issubset(units):
        return None, 'incomplete LAPW1 DEF'
    if Path(units[20]).resolve() != Path(case+'.struct').resolve():
        return None, 'lapw1.def belongs to a different case'
    if Path(units[5]).resolve() != Path(case+'.in1'+('c' if complex_case else '')).resolve():
        return None, 'lapw1.def selects a different LAPW1 input'
    if Path(units[4]).name.endswith('.klist_band'):
        raise ValueError('lapw2 requires SCF k points; rerun lapw1 on case.klist')
    if requested:
        return requested, None
    if 15 in units and 17 in units:
        return 'wien2k24', None
    if set(units) == {4, 5, 6, 10, 11, 18, 19, 20, 21, 55, 71}:
        return 'dftKS', None
    return None, 'unrecognized LAPW1 radial convention (use --band-solver for a custom DEF)'


def has_spin_orbit(case):
    """An empty .inso can be created by a scalar Fortran OPEN(status='unknown')."""
    return _nonempty(case+'.inso')


def _in2_mode(case, complex_case):
    in2 = Path(case+'.in2'+('c' if complex_case else ''))
    lines = in2.read_text().splitlines() if in2.is_file() else []
    mode = lines[0].split()[0].upper() if lines and lines[0].split() else ''
    return in2, lines, mode


def _force_options(mode):
    return ['--forces'] if mode in ('FOR', 'FORT', 'STRF', 'STRFT') else []


def _potential_options(case, complex_case, options, strict):
    from dftPot.dftpot_geometry import unsupported_in0
    records = Path(case+'.in0').read_text().splitlines()
    reason = unsupported_in0(records)
    if not strict and records and records[0].upper().split()[:1] == ['STR']:
        reason = 'standalone WIEN2k potential-stress records'
    _, _, mode = _in2_mode(case, complex_case)
    flags = ['--wien-output', '.', '--scf', case+'.scf0', *_force_options(mode)]
    if options.field_fft:
        flags.extend(['--fft', *map(str, options.field_fft)])
    return flags, reason


def _density_options(case, complex_case, options, strict):
    from dftRho.lapw_dft_fermi import native_temperature
    in2, lines, mode = _in2_mode(case, complex_case)
    suffix = 'c' if complex_case else ''
    if mode not in ('TOT', 'FOR', 'STR', 'STRT', 'STRF', 'STRFT', 'FORT'):
        return [], 'LAPW2 input mode '+(mode or '(missing)')
    if not strict and mode.startswith('STR'):
        # x lapw2 supplies native valence stress before LCORE and MIXER.
        # run_dft --edmft instead assembles the full derivative after MIXER.
        return [], 'standalone WIEN2k valence-stress records'
    if mode.startswith('STR') and Path(case+'.in0').read_text().split()[0].upper() != 'STR':
        raise ValueError('strain modes require STR in case.in0')
    if not _nonempty(case+'.clmsum'):
        return [], 'missing CLMSUM harmonic layout'
    if len(lines) > 2 and lines[2].split() and lines[2].split()[0].upper() != 'TEMPS':
        return [], 'occupation scheme '+lines[2].split()[0]
    try:
        native_temperature(in2)
    except ValueError as error:
        return [], str(error)
    in1 = Path(case+'.in1'+suffix)
    if in1.is_file():
        # dftRho integrates the full saved band window. Let native LAPW2
        # handle an explicitly narrower valence/semicore integration window.
        for row in reversed(in1.read_text().splitlines()):
            if row.lstrip().upper().startswith('K-VECTORS FROM UNIT:'):
                fields = row.split(':', 1)[1].split()
                if len(fields) >= 2 and float(lines[1].split()[0]) > float(fields[1]):
                    return [], 'LAPW2 EMIN selects a narrower energy window than LAPW1'
                break
    if any(line.upper().split()[:1] == ['FILE'] for line in lines[3:]):
        return [], 'WIEN2k reciprocal-list file requested'
    solver, reason = _band_inputs(case, complex_case, options.band_solver)
    return ['--output', case+'.clmval', '--scf', case+'.scf2', '--weight-file', case+'.weight', '--vectors',
            'complex' if complex_case else 'real', '--band-solver', solver, *_force_options(mode)], reason


def _parse_options(argv):
    """Consume only exact option names. For example, -fermi is distinct from -f."""
    import argparse
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    parser.add_argument('--case')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--edmft', action='store_true')
    group.add_argument('--wien2k', action='store_true')
    parser.add_argument('--field-fft', nargs=3, type=int)
    parser.add_argument('--band-solver', choices=('dftKS', 'wien2k24'))
    # No short options are registered with argparse. Let WIEN2k interpret its
    # own flags, including long single-dash options and their arguments.
    args, native = parser.parse_known_args([{'-f':'--case','--up':'-up','--dn':'-dn',
                                            '--so':'-so'}.get(w,w) for w in argv])
    if args.field_fft and min(args.field_fft) < 1:
        parser.error('--field-fft requires three positive grid dimensions')
    return args, native


def run_lapw0(argv):
    """Build the Coulomb and XC potentials with dftPot for supported scalar inputs."""
    return _run_field('lapw0', 'dft_potential.py', _potential_options, argv)


def run_lapw2(argv):
    """Build the valence density and requested forces with dftRho for scalar bands."""
    return _run_field('lapw2', 'dft_density.py', _density_options, argv)


def _run_field(step, script, prepare_inputs, argv):
    args, native = _parse_options(argv)
    strict = args.edmft or args.field_fft is not None or args.band_solver is not None
    if (step == 'lapw0' and args.band_solver) or (step == 'lapw2' and args.field_fft):
        raise ValueError('--field-fft is for lapw0 and --band-solver is for lapw2')
    if args.wien2k and strict:
        raise ValueError('eDMFT worker options cannot be used with --wien2k')
    if '--help' in native:
        print(f'x_dmft.py {step} [-f CASE] [-c] [-p] [--edmft | --wien2k]\n'
              'Standard scalar SCF fields use eDMFT; WIEN2k handles native options.\n'
              'Use -h for native option help. --edmft requires the independent worker.\n'
              'lapw0 accepts --field-fft NX NY NZ; lapw2 accepts --band-solver dftKS|wien2k24.\n'
              'lapw2 uses spin-orbit bands when CASE.inso is nonempty or -so is given.')
        return
    native_help = '-h' in native or '-H' in native
    case = args.case if native_help else _case_name(args.case)
    if step == 'lapw2' and not native_help and '-so' not in native and has_spin_orbit(case):
        print(f'Found {case}.inso, using spin-orbit bands.', flush=True)
        native.append('-so')
    extras = [word for word in native if word not in ('-c', '-p', '-P')]
    reason = None
    mpi_file = Path('mpi_prefix.dat')
    parallel = '-p' in native or '-P' in native
    if extras or args.wien2k:
        reason = 'WIEN2k options '+shlex.join(extras) if extras else 'explicit --wien2k'
    elif parallel and (not _nonempty(mpi_file) or _nonempty('.machines')):
        reason = 'WIEN2k parallel configuration'
    elif any(_nonempty(case+ext) for ext in ('.clmup', '.clmdn', '.incup', '.incdn')):
        reason = 'spin-polarized potential'
    else:
        complex_case = '-c' in native or _nonempty(case+'.in1c')
        worker_args, reason = prepare_inputs(case, complex_case, args, strict)
    if reason:
        if strict:
            raise ValueError(f'{step}: {reason} requires the native WIEN2k step')
        if not os.environ.get('WIENROOT'):
            raise ValueError('set WIENROOT to the WIEN2k installation for this native step')
        command = [str(Path(os.environ['WIENROOT'])/'x'), step, *native]
        if case:
            command.extend(['-f', case])
            if (not args.wien2k and not native_help and step == 'lapw2' and '-c' not in native
                    and not _nonempty(case+'.in2') and _nonempty(case+'.in2c')):
                command.append('-c')
        print(f'{step}: WIEN2k ({reason})', flush=True)
        run_command(command)
        return

    if not os.environ.get('WIEN_DMFT_ROOT'):
        raise ValueError('set WIEN_DMFT_ROOT to the installed eDMFT bin directory')
    root = Path(os.environ['WIEN_DMFT_ROOT'])
    prefix = mpi_file.read_text().splitlines() if mpi_file.is_file() else []
    mpi = []
    if prefix and prefix[0].strip():
        from response_mpi import resolve_launches
        mpi, _ = resolve_launches(prefix[0], {}, analytic=True)
    command = [*mpi, sys.executable, str(root/script), '--case', case, *worker_args]
    if mpi:
        command.append('--mpi')
    # Native x writes its own :log entry. Here the launcher records the
    # internal step once, before starting the serial worker or MPI ranks.
    invocation = [step, *argv]
    if not args.case:
        invocation.extend(['-f', case])
    log_launch('x_dmft.py', invocation)
    print(f'{step}: {shlex.join(command)}', flush=True)
    run_command(command)
    if step == 'lapw2':
        from dftRho.dft_soc_lapw2 import stage_soc_in1
        in1 = Path(case+'.in1'+('c' if complex_case else ''))
        with tempfile.TemporaryDirectory(dir='.') as tmp:
            stage_soc_in1(in1, Path(case+'.scf2'), Path(tmp)).replace(in1)
