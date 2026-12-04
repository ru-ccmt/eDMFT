#!/usr/bin/env python
# @Copyright 2007 Kristjan Haule
import sys
import shlex
from contextlib import contextmanager, ExitStack
from tempfile import TemporaryDirectory
from dft_runlog import failure_case, log_launch, log_timestamp, report_failure, run_command
from pathlib import Path
import re, os, glob, shutil, socket, time
from os.path import getsize
import numpy
import copy
import glob

def dayfile_cycle(fday, cycle, cell_step=None):
    context = f"    cell step {cell_step}" if cell_step is not None else ""
    print(f"\n    cycle {cycle}     ({log_timestamp()}){context}\n", file=fday, flush=True)


def Step(cmd, fday, *, record_launch=True, temporary_input=None):
    args = shlex.split(cmd)
    launcher = Path(args[0]).name
    # Native x records its own invocation. Direct executables (including
    # MIXER with a private definition during relaxation) need a driver entry.
    if record_launch and launcher not in ('x', 'x_lapw'):
        log_launch(launcher, args[1:])
    # In the dayfile show the calculation step and its flags in columns.
    # The full date is in the cycle heading. The time here marks the launch.
    if launcher in ('x', 'x_lapw', 'x_dmft.py') or args[0] == sys.executable:
        name, flags = Path(args[1]).name, args[2:]
    else:
        name, flags = launcher, args[1:]
    # Only abbreviate an input created by this driver. Keep the actual argv
    # for execution and the launch log, including any user-supplied paths.
    display_flags = ' '.join(
        '<temp>/' + shlex.quote(Path(arg).name) if arg == temporary_input else shlex.quote(arg)
        for arg in flags
    )
    print(f">   {name:<8}  {display_flags:<24}  ({time.strftime('%H:%M:%S')})",
          file=fday, flush=True)
    if launcher == 'x_dmft.py':
        args.insert(0, sys.executable)
    run_command(args, parent_reports=launcher == 'x_dmft.py')


def Diff(case, fday, cycle=None):
    with open(case+'.scf', 'r') as fs:
        dat = fs.readlines()

    DEne=[]
    DChr=[]
    for line in dat:
        if re.match(r':ENE', line):
            DEne.append(float(line.split()[-1]))
            #print line.split()[-1]
        if re.match(r':DIS', line):
            DChr.append(float(line.split()[-1]))
            #print line.split()[-1]
    if len(DChr)>1:
        drho = DChr[-1]
    else:
        drho = 1.0
    if len(DEne)>1:
        dene = abs(DEne[-1]-DEne[-2])
    else:
        dene = 1.0
    # Equal printed SCF energies are a valid zero change at output precision.
    # Keep it zero: the caller also requires the charge residual to converge.
    # Insufficient energy history is handled by the fallback above.
    for stream in (sys.stdout, fday):
        if cycle is not None:
            print(f'in cycle {cycle}', file=stream)
        print(':ENERGY convergence: '+str(dene), file=stream)
        print(':CHARGE convergence: '+str(drho), file=stream, flush=True)
    return (drho, dene)

def scf(case, wopt, outfile='.scf'):
    def SearchScf(ist,KEY,dat):
        for i in range(ist,len(dat)):
            line=dat[i].strip()
            if line[:len(KEY)]==KEY:
                break
        return (line,i)
    
    def GetSum(KEY, dat_up, dat_dn):
        line_up, iu_ = SearchScf(0,KEY,dat_up)
        line_dn, id_ = SearchScf(0,KEY,dat_dn)
        if iu_<len(dat_up) and id_<len(dat_dn):
            del dat_up[iu_]
            del dat_dn[id_]
            aSUM = 0.5*(float(line_up[30:50])+float(line_dn[30:50]))
            return line_up[:30]+("%20.9f"%aSUM)+line_up[50:]
        else:
            return ' '
    
    # First merger case.scf0, case.scf1 and case.scfso
    dat=[]
    scfs = ['0','1','so']
    if wopt['updn']: scfs = ['0','1up','1dn','so']
    for i in scfs:
        if os.path.exists(case+'.scf'+i):
            dat += '\n------- '+case+'.scf'+i+' --------\n'
            with open(case+'.scf'+i) as contribution:
                if i == '0' and wopt.get('field_backend') == 'edmft':
                    # dftRho's independent DFT driver publishes the complete
                    # tensor separately. A lone DENS term would trigger MIXER.
                    dat.extend(line for line in contribution if not line.startswith(':STR_DENS'))
                else:
                    dat.extend(contribution)
    
    # case.scf2 is complicated when both up & dn are present
    # We need to average over case.scf2 and case.scf2dn
    if wopt['m_extn'] and os.path.exists(case+'.scf2'+wopt['m_extn']):
        lineo, io = SearchScf(0,':NATO',dat)
        nat = int(lineo.split(':')[2].split()[0])
        
        up__ = 'up' if wopt['updn'] else ''
        dat_up = open(case+'.scf2'+up__,'r').readlines()
        dat_dn = open(case+'.scf2'+wopt['m_extn'],'r').readlines()
        fu=case+'.scf2'+up__
        fd=case+'.scf2'+wopt['m_extn']
    
        line_s1 = GetSum(':SUM ', dat_up, dat_dn)
        line_s2 = GetSum(':XSUM ', dat_up, dat_dn)
        line_s3 = GetSum(':YSUM ', dat_up, dat_dn)
        line_s4 = GetSum(':ZSUM ', dat_up, dat_dn)
        line_s5 = GetSum(':WSUM ', dat_up, dat_dn)
        line_s6 = GetSum(':QSUM ', dat_up, dat_dn)
        line_s7 = GetSum(':VSUM ', dat_up, dat_dn)
        
        dat += '\n------- '+fu+' and '+fd+' --------\n'
    
        lineu, iu_ = SearchScf(0,':NOE ',dat_up)
        lined, id_ = SearchScf(0,':NOE ',dat_dn)
        dat += '\n------- '+fu+'  -------\n'
        dat += dat_up[:iu_]
        dat += lineu
        dat += '\n------- '+fd+'  -------\n'
        dat += dat_dn[:id_]
        dat += lined
    
        lineu, _iu = SearchScf(iu_,':FER ',dat_up)
        lined, _id = SearchScf(id_,':FER ',dat_dn)
        dat += '\n------- '+fu+'  -------\n'
        dat += dat_up[iu_+1:_iu]
        dat += lineu
        dat += '\n------- '+fd+'  -------\n'
        dat += dat_dn[id_+1:_id]
        dat += lined
        iu_,id_ = _iu,_id
        
        lineu, _iu = SearchScf(iu_,':CHA ',dat_up)
        lined, _id = SearchScf(id_,':CHA ',dat_dn)
        dat += '\n------- '+fu+'  -------\n'
        dat += dat_up[iu_+1:_iu]
        dat += '\n------- '+fd+'  -------\n'
        dat += dat_dn[id_+1:_id]
        iu_,id_ = _iu,_id
        chup = float(lineu.split()[-1])
        chdn = float(lined.split()[-1])
        chtot = 0.5*(chup+chdn)
        dat += lineu[:40]+("%14.6f"%chtot)
    
    
        lineu, _iu = SearchScf(iu_,':DRHO',dat_up)
        lined, _id = SearchScf(id_,':DRHO',dat_dn)
            
        dat += '\n------- '+fu+'  -------\n'
        dat += dat_up[iu_+1:_iu]
        dat += '\n------- '+fd+'  -------\n'
        dat += dat_dn[id_+1:_id]
        iu_,id_ = _iu,_id
        
        drho_up = float(lineu.split()[1])
        drho_dn = float(lined.split()[1])
        #drho_up = float(lineu[23:39])        
        #drat_up = float(lineu[56:])
        #drho_dn = float(lined[23:39])        
        #drat_dn = float(lined[56:])
        drho = 0.5*(drho_up+drho_dn)
        #drat = 0.5*(drat_up+drat_dn)
        dat += lineu[:5]+("%20.12f "%drho)+'\n\n'
        if (abs(drho) > 0.5):
            print("WARNING : Electron charge density is very different than expected. You should change recomputeEF and set it to 1 (switch in on)")
            
        dat += line_s1+'\n'+line_s2+'\n'+line_s3+'\n'+line_s4+'\n'+line_s5+'\n'+line_s6+'\n'+line_s7+'\n\n'
        
    
        # merging forces
        lineu, iu_ = SearchScf(0,'VALENCE-FORCE',dat_up)
        lined, id_ = SearchScf(0,'VALENCE-FORCE',dat_dn)
        if iu_<len(dat_up)-1 and id_<len(dat_dn)-1:  # Forces are present
            for KEY in [':FVA',':FSU']:
                for iat in range(nat):
                    lineu, _iu = SearchScf(iu_,KEY,dat_up)
                    lined, _id = SearchScf(id_,KEY,dat_dn)
                    for i in range(iu_,_iu): # Printing what is between two forces :FVA/:FSU
                        dat += dat_up[i]
                    iu_ = _iu+1
                    id_ = _id+1
                    dlu = lineu.split()
                    dln = lined.split()
                    # average valence force between up and dn
                    Fa = [0.5*(float(dlu[i])+float(dln[i])) for i in range(3,6)]
                    # print out average valence force
                    dat += dlu[0]+('%9s'%dlu[1])+('%17.9f'*4) % tuple([numpy.linalg.norm(Fa)]+Fa),'\n'
    else:
        # for non-magnetic calculation it is very simple
        if os.path.exists(case+'.scf2'):
            dat += '\n------- '+case+'.scf2'+' --------\n'
            dat += open(case+'.scf2','r').readlines()
            
    # Pure DFT must not inherit a stale DMFT impurity energy from a copied case.
        
    scfs = ['1s','2s','c']
    if wopt['updn']: scfs = ['cup','cdn']
    for i in scfs:
        if os.path.exists(case+'.scf'+i):
            dat += '\n------- '+case+'.scf'+i+' --------\n'
            with open(case+'.scf'+i) as contribution:
                if wopt.get('field_backend') == 'edmft' and i in ('c', 'cup', 'cdn'):
                    # Stock NREL LCORE can emit its core kinetic stress even in
                    # TOT/FOR mode. The independent response assembles the full
                    # tensor separately, including this core term. Supplying the
                    # core alone makes stock MIXER publish a spurious pressure.
                    dat.extend(line for line in contribution if not line.startswith(':STR_CORE'))
                else:
                    dat.extend(contribution)

    with open(case+outfile, 'a') as fs:
        if wopt.get('force_only'):
            # A lone component (e.g. from LCORE) makes native MIXER
            # report a partial stress in a calculation requesting forces.
            dat = [line for line in dat if not line.startswith(':STR_')]
        fs.writelines(dat)

def scfm(case):
    dat=[]
    for i in ['m']:
        dat += '\n------- '+case+'.scf'+i+' --------\n'
        if os.path.exists(case+'.scf'+i):
            dat += open(case+'.scf'+i,'r').readlines()
            
    with open(case+'.scf', 'a') as fs:
        fs.writelines(dat)
    
def scf1(case):
    for i in ['clmsum','vsp','vns','vrespsum','vspdn','vnsdn','vspup','vnsup','clmup','clmdn']:
        name = case+'.'+i
        if os.path.exists(name) and os.path.getsize(name)>0:
            shutil.copy2(name, name+'_old')		#save last cycle

def electronic_step(case, wopt, rw, rt, fday):
    own = wopt.get('field_backend') == 'edmft'
    native = str(Path(rw)/'x')
    launcher = str(Path(rt)/'x_dmft.py') if own else native
    complex_flag = ['-c'] if wopt['cmplx'] else []
    spin_orbit = bool(wopt['so'])
    if own and (spin_orbit or wopt['updn']):
        raise ValueError('the eDMFT DFT backend requires nonmagnetic scalar bands; use --w2k for native WIEN2k')
    backend_flag = ['--edmft'] if own else []
    fft = wopt.get('field_fft')
    fft_args = ['--field-fft', *map(str, fft)] if own and fft else []

    def run(args, *, record_launch=True):
        Step(shlex.join(args), fday, record_launch=record_launch)

    def step(command, name, *args):
        # Both x and x_dmft.py record the DFT steps they launch.
        run([command, name, '-f', case, *args], record_launch=False)

    step(launcher, 'lapw0', *backend_flag, *fft_args)
    step(launcher, 'lapw1', *backend_flag, *complex_flag)
    if spin_orbit:
        step(launcher, 'lapwso', *backend_flag, *complex_flag)
    if spin_orbit and complex_flag:
        from dftRho.dft_soc_lapw2 import complex_soc_lapw2
        complex_soc_lapw2(case, rw, rt, run)
    else:
        so_flags = ['-so'] if spin_orbit else []
        step(launcher, 'lapw2', *backend_flag, *complex_flag, *so_flags)
    step(native, 'lcore')

    scf(case, dict(wopt, force_only=active_mode(case, wopt) == 'FORT'))
    scf1(case)


def active_mode(case, wopt):
    in2 = Path(case + '.in2' + wopt['cmplx'])
    return in2.read_text().split()[0].upper() if in2.is_file() else ''


def moving_mixer(case):
    inm = Path(case+'.inm')
    return inm.is_file() and inm.read_text().lstrip()[:5].strip().upper() in ('MSR1A', 'MSR2A', 'MSECA')


def mixer_step(case, rw, fday, field_backend='wien2k'):
    atomic_mixing = moving_mixer(case)
    if field_backend == 'edmft' and atomic_mixing:
        from dft_mixer import stock_atomic_mixer
        stock_atomic_mixer(case, Path(rw), lambda args: Step(shlex.join(map(str, args)), fday))
    else:
        Step(shlex.join([rw+'/x', 'mixer', '-f', case]), fday)
    scfm(case)


def mixer_observables(case):
    """Read this cycle's charge distance and energy without scanning old geometries."""
    values = {}
    for line in Path(case + '.scfm').read_text().splitlines():
        if line.startswith((':DIS ', ':ENE ')):
            values[line[:4]] = float(line.split()[-1])
    if set(values) != {':DIS', ':ENE'} or not all(numpy.isfinite(x) for x in values.values()):
        raise ValueError("missing or nonfinite :DIS/:ENE in the current MIXER output")
    if values[':DIS'] < 0:
        raise ValueError("negative MIXER charge distance")
    return values[':DIS'], values[':ENE']


def relax_dft(case, wopt, rt, rw, controls, fday):
    """Measure pure DFT at each internally relaxed cell for the shared optimizer."""
    import structure_relaxation as relax
    from dft_stress_step import execute

    spin_inputs = (Path(case + ext) for ext in ('.clmup', '.clmdn', '.incup', '.incdn'))
    if wopt['so'] or any(p.is_file() and p.stat().st_size for p in spin_inputs):
        raise ValueError("screened DFT cell relaxation currently requires a scalar, spin-unpolarized calculation")
    in2 = Path(case + '.in2' + wopt['cmplx'])
    from dftRho.lapw_dft_fermi import native_temperature
    native_temperature(in2)  # Fail before moving atoms or changing the density.
    params = dict(relax.DEFAULTS, relax=True, cc=controls.cc,
                  relax_pressure=controls.pressure or 0.0)
    if controls.cell_steps is not None:
        params['relax_max_steps'] = controls.cell_steps
    for name in ('relax_force_tol', 'relax_stress_tol', 'relax_max_strain'):
        value = getattr(controls, name)
        if value is not None:
            params[name] = value
    relax.options(params)
    scf_file = Path(case + '.scf')
    struct = Path(case + '.struct')

    def measure(step, opts):
        predictor = relax.read_json(step.parent/'predictor.json')
        force_tol = opts['relax_force_tol']
        mode = None
        previous_energy = None
        final = False
        release = False
        charge_ready = False
        small_forces = 0
        for it in range(1, controls.Nitt + 1):
            dayfile_cycle(fday, it, cell_step=step.name)
            # STRFT needs a fresh LAPW2 valence stress and the matching pre-MIXER
            # density. A converged FOR cycle alone cannot supply this snapshot.
            relax.set_mode(case + '.in0', 'STR' if final else 'TOT')
            relax.set_mode(in2, 'STRFT' if final else 'FOR')
            before = relax.digest(struct)
            in1 = Path(case + '.in1' + wopt['cmplx'])
            original = in1.read_bytes() if final and wopt.get('field_backend') == 'edmft' else None
            s = relax.structure(struct)
            offset = scf_file.stat().st_size if scf_file.exists() else 0
            electronic_step(case, wopt, rw, rt, fday)
            with scf_file.open('rb') as stream:
                stream.seek(offset)
                force = relax.native_forces(stream.read().decode(), s)
            ordinary = force.copy()
            delta, refresh = relax.previous_force_correction(predictor, s, opts)
            if delta is not None:
                force += delta
                with scf_file.open('a') as stream:
                    stream.write(relax.correction_rows(delta, s))
            peak = float(max(numpy.linalg.norm(force, axis=1)))
            # Charge changes can move the force across the threshold. Keep the
            # atoms held until the new charge converges before deciding to move
            # them again; toggling on every crossing discards useful Broyden history.
            small_forces = small_forces + 1 if peak <= force_tol else 0
            hold = (mode == 'MSR1' and not release) or (charge_ready and small_forces >= 2) or peak == 0
            hold = hold or refresh
            desired = 'MSR1' if hold else 'MSR1a'
            if desired != mode:
                relax.reset_mixer_history(case, step.parent, f'{step.name} starting {desired}')
                relax.set_mode(case + '.inm', desired)
                mode = desired
            mixer_step(case, rw, fday, wopt.get('field_backend', 'wien2k'))
            drho, energy = mixer_observables(case)
            energy_ready = previous_energy is not None and abs(energy - previous_energy) <= controls.ec
            previous_energy = energy
            met = drho <= controls.cc
            held = mode == 'MSR1'
            if held and before != relax.digest(struct):
                raise RuntimeError("MIXER changed the geometry during a fixed-position measurement")
            force_label = 'FOR+scrn' if delta is not None else 'FOR'
            relax.log(step.parent, f"{step.name}.{it:03d} {mode:<5} "
                      f"{'(posi.-held)' if held else '(int.-relax)'} "
                      f"{force_label:<8} {peak:9.5f} mRy/Bohr, "
                      f"rho {drho:9.2e} (<={relax.compact_number(controls.cc)},{'yes' if met else 'no'})")
            charge_ready = met
            electronic_ready = met and energy_ready
            release = held and electronic_ready and peak > force_tol
            ready = held and electronic_ready and (peak <= force_tol or refresh)
            if final and ready:
                break
            final = ready
        else:
            raise RuntimeError(f"{step.name} reached -N before internal positions and charge converged")

        relax.log(step.parent, f"{step.name} solving screened DFT forces and stress at fixed positions")
        with measured_band_input(in1, original) as saved_input:
            result = execute(case, root=Path(rt).resolve(), wien_root=Path(rw).resolve(),
                             field_backend=wopt.get('field_backend', 'wien2k'), band_input=saved_input,
                             report_copy=step/'stress_report.json')
        if before != relax.digest(struct):
            raise RuntimeError("geometry changed during the DFT stress measurement")
        # Each geometry owns its compact report. The next measurement can
        # safely reuse the case-wide DFT workspace.
        saved = step / 'measured.struct'
        shutil.copyfile(struct, saved)
        report = Path(result['report'])
        measured = numpy.asarray(result['screened_force_mRy_Bohr'])
        if measured.shape != ordinary.shape or not numpy.isfinite(measured).all():
            raise ValueError("invalid screened DFT force measurement")
        relax.atomic_json(step / 'measurement.json', dict(
            structure=str(saved), stress_GPa=result['screened_GPa'], force_mRy_Bohr=measured.tolist(),
            correction=(measured-ordinary).tolist(), ordinary_force=ordinary.tolist(),
            force_source='screened DFT', charge_distance=drho, charge_converged=met,
            report=str(report), report_sha256=relax.digest(report), reference_id=result['reference_id']))

    relax.run(case, params, dft_measure=measure, dft_backend=wopt.get('field_backend', 'wien2k'))


@contextmanager
def temporary_measurement_mode(path, mode):
    """Override the first WIEN input field; keep the other fields and any shared input private."""
    from structure_relaxation import atomic_write

    path = Path(path)
    original = path.read_bytes()
    first_field = re.compile(rb"([ \t]*)([^ \t\r\n]+)([ \t]*)")
    header = first_field.match(original)
    if not header:
        raise ValueError(f"missing mode on the first line of {path}")
    token = mode.encode()
    if header[2] == token:
        yield
        return

    # Preserve the starting column of the next field whenever the new token fits.
    start, end = header.start(2), header.end()
    width = max(end - start, len(token) + bool(header[3]))
    field = token.ljust(width)
    active = original[:start] + field + original[end:]
    with TemporaryDirectory(dir=path.parent, prefix='.dft-input-') as folder:
        saved = Path(folder) / 'original'
        shutil.copy2(path, saved, follow_symlinks=False)
        atomic_write(path, active)  # Replace the local entry, even for a shared-input symlink.
        try:
            yield
        finally:
            if path.is_file() and not path.is_symlink():
                current = path.read_bytes()
                if current == active:
                    saved.replace(path)
                else:
                    # A user may edit XC or another line while SCF is running.
                    # Undo only our field. Keep a newly chosen mode as supplied.
                    now = first_field.match(current)
                    if now and now[2] == token:
                        restored = original[start:end] if now[2] + now[3] == field else header[2] + now[3]
                        atomic_write(path, current[:now.start(2)] + restored + current[now.end():])


def parse_options():
    usage = """%prog [ options ]
    Converge a DFT calculation with the eDMFT scalar LAPW implementation (default) or native WIEN2k (--w2k).
    With --relax, optimize the internal coordinates and cell at the requested pressure.
    """
    import optparse
    parser = optparse.OptionParser(usage)
    parser.add_option('-N', '--Nitt',   dest='Nitt', type='int', default=1000, help="maximum number of dft iterations")
    parser.add_option('-c', '--cc',     dest='cc', type='float', default=None, help="charge tolerance (SCF 1e-3, relaxation 1e-6)")
    parser.add_option('-e', '--ec',     dest='ec', type='float', default=1e-4, help="energy convergence criteria")
    parser.add_option('--relax', action='store_true', default=False,
                      help="relax the internal coordinates and cell")
    parser.add_option('--relmax', dest='relax_max_strain', type='float', metavar='STRAIN',
                      help="maximum absolute principal log strain per cell step with --relax (default 0.01)")
    parser.add_option('--ftol', dest='relax_force_tol', type='float', metavar='FORCE',
                      help="maximum screened force norm per atom for --relax (mRy/Bohr, default 0.5)")
    parser.add_option('--stol', dest='relax_stress_tol', type='float', metavar='GPa',
                      help="maximum absolute principal stress residual for --relax (GPa, default 0.02)")
    parser.add_option('--pressure', type='float', default=None, metavar='GPa',
                      help="external pressure for --relax (positive compression, default 0 GPa)")
    parser.add_option('--cell-steps', type='int', default=None, metavar='N',
                      help='maximum cell measurements in one relaxation invocation (default 20)')
    parser.set_defaults(field_backend='edmft')
    parser.add_option('--edmft', action='store_const', dest='field_backend', const='edmft',
                      help="use eDMFT potential, bands, density, forces and response with stock WIEN2k")
    parser.add_option('--w2k', action='store_const', dest='field_backend', const='wien2k',
                      help='use native WIEN2k for DFT')
    parser.add_option('--field-backend', type='choice', choices=('wien2k','edmft'),
                      help='select the DFT backend (default: edmft)')
    parser.add_option('--field-fft', type='int', nargs=3, metavar='NX NY NZ',
                      help='dftPot global FFT shape; default from case.in0 and charge stars')
    modes = {'FOR': 'ordinary forces', 'FORT': 'screened forces',
             'STR': 'fixed-input stress', 'STRT': 'screened stress',
             'STRF': 'fixed-input stress and ordinary forces', 'STRFT': 'screened stress and forces'}
    for mode, description in modes.items():
        parser.add_option('--' + mode.lower(), dest='measurement_modes', action='append_const', const=mode,
                          help=description + ' for this run')
    options, args = parser.parse_args()

    requested = set(options.measurement_modes or [])
    if len(requested) > 1:
        parser.error('choose one measurement flag; use --strf or --strft for forces and stress together')
    options.measurement = next(iter(requested), None)
    if options.measurement and options.relax:
        parser.error('--relax selects its own force and stress modes; use measurement flags for a separate run')
    if args and options.relax:
        parser.error("--relax takes no value. Use --relax --relmax STRAIN to set the cell-step limit.")
    if args:
        parser.error("unexpected positional arguments; run in the WIEN case directory")
    if not options.relax and any(value is not None for value in (
            options.pressure, options.cell_steps, options.relax_force_tol, options.relax_stress_tol, options.relax_max_strain)):
        parser.error("--pressure, --cell-steps, --ftol, --stol and --relmax require --relax")
    for flag, value in (('--relmax', options.relax_max_strain), ('--ftol', options.relax_force_tol),
                        ('--stol', options.relax_stress_tol)):
        if value is not None and not (numpy.isfinite(value) and value > 0):
            parser.error(f"{flag} requires a finite, positive value")
    if options.field_fft and (options.field_backend != 'edmft' or min(options.field_fft) < 1):
        parser.error('--field-fft requires positive dimensions and --field-backend edmft')
    if options.cc is None:
        options.cc = 1e-6 if options.relax else 1e-3
    if options.Nitt < 1 or not all(numpy.isfinite(x) and x > 0 for x in (options.cc, options.ec)):
        parser.error("iteration count and tolerances must be positive")

    return options


def select_case(relax):
    cases = [os.path.splitext(name)[0] for name in glob.glob('*.struct')]
    cases = [case for case in cases if Path(case + '.clmsum').is_file()]
    if not cases:
        raise ValueError('no .struct with a matching .clmsum for the DFT run')
    if relax and len(cases) > 1:
        raise ValueError('multiple cases with a matching clmsum; use a separate case directory')
    return cases[-1]


def run_case(case, options, fday):
    wopt={'cmplx':'', 'so':'', 'm_extn':'', 'updn':''}  
    # cmplx : no-inversion, 
    # so    : spin-orbit coupling present
    # m_extn: dmft is spin polarized
    # updn  : core-is-spin-polarized
    
    wopt.update(field_backend=options.field_backend, field_fft=options.field_fft)
    rt = os.environ['WIEN_DMFT_ROOT']
    rw = os.environ['WIENROOT']
    # Sites can keep stock and patched installations side by side. Every child
    # (including the stock x script) must see the same selected WIENROOT.
    if options.field_backend == 'edmft':
        local_stock = Path(rt)/'wien2k_stock'
        rw = os.environ.get('WIENROOT_STOCK') or (str(local_stock.resolve()) if local_stock.is_dir() else rw)
        os.environ['WIENROOT'] = rw
    # Info file
    print('Calculating '+case+' in '+os.getcwd()+'\n'+'on '+socket.gethostname()+' with PID '+str(os.getpid()), file=fday)
    print(f'DFT backend: {options.field_backend}   WIENROOT: {rw}', file=fday)
    
    cc, so = '', False
    # Checking noncentrosymmetric
    if os.path.isfile(case+".in1c") and os.path.getsize(case+".in1c")>0 :
        print('Found '+case+'.in1c file, hence assuming non-centrosymmetric structure. Switching -c switch!', file=fday)
        cc = ' -c'
        wopt['cmplx']='c'
    # Check spin-orbit coupling
    if os.path.isfile(case+".inso") and os.path.getsize(case+".inso")>0 :
        print('Found '+case+'.inso file, hence assuming so-coupling exists. Switching -so switch!', file=fday)
        so = True
        wopt['so']='so'

    if options.relax:
        relax_dft(case, wopt, rt, rw, options, fday)
        return

    with ExitStack() as inputs:
        if options.measurement:
            mode = options.measurement
            potential = 'STR' if mode.startswith('STR') else 'TOT'
            in2 = case + '.in2' + wopt['cmplx']
            inputs.enter_context(temporary_measurement_mode(case + '.in0', potential))
            inputs.enter_context(temporary_measurement_mode(in2, mode))
            print(f'Measurement: {case}.in0={potential}, {in2}={mode} (this run)', file=fday, flush=True)
        active = active_mode(case, wopt)
        if active in ('FORT', 'STRT', 'STRFT') and moving_mixer(case):
            if options.field_backend == 'wien2k':
                # The native SCF loop owns the pre-MIXER force and the atomic
                # stopping criterion. Its -NI preserves the requested mixer.
                command = [rw+'/run_lapw', '-f', case, '-NI', '-cc', f'{options.cc:.12f}',
                           '-ec', f'{options.ec:.12f}', '-i', str(options.Nitt)]
                Step(shlex.join(command), fday)
                return
            raise ValueError('use run_dft.py --edmft --relax for screened forces with a moving mixer')
        fixed_geometry_scf(case, options, fday, wopt, rw, rt)


@contextmanager
def measured_band_input(in1, original):
    """Keep the exact IN1 from the band step if the live reference EF changed."""
    if original is None or in1.read_bytes() == original:
        yield None
        return
    with TemporaryDirectory() as tmp:
        saved = Path(tmp)/in1.name
        saved.write_bytes(original)
        yield saved


def fixed_geometry_scf(case, options, fday, wopt, rw, rt):
    for cycle in range(1, options.Nitt + 1):
        dayfile_cycle(fday, cycle)
        mode = active_mode(case, wopt)
        own = options.field_backend == 'edmft'
        final_modes = ('STR', 'STRF', 'FORT', 'STRT', 'STRFT') if own else ('FORT', 'STRT', 'STRFT')
        in1 = Path(case + '.in1' + wopt['cmplx'])
        original = in1.read_bytes() if own and mode in final_modes and in1.is_file() else None
        electronic_step(case, wopt, rw, rt, fday)
        mixer_step(case, rw, fday, options.field_backend)
        drho,dene = Diff(case, fday, cycle)
        succi = (drho<options.cc and dene<options.ec)
        if succi:
            # MIXER has just saved the density used by this last LAPW cycle as
            # case.clmsum_old.  The DFT response helper uses that density in
            # an isolated snapshot, so its stress is paired with this cycle's
            # LAPW1 vectors and LAPW2 valence stress.  Never pay for the
            # screened response during unconverged charge iterations.
            if mode in final_modes:
                command = [sys.executable, rt+'/dft_stress_step.py', '--case', case,
                           '--field-backend', options.field_backend, '--summary']
                with measured_band_input(in1, original) as saved:
                    if saved is not None:
                        command.extend(['--band-input', str(saved)])
                        Step(shlex.join(command), fday, temporary_input=str(saved))
                    else:
                        Step(shlex.join(command), fday)
            break
    else:
        raise RuntimeError(f'{case} reached -N {options.Nitt} before charge and energy converged')


if __name__ == '__main__':
    case = None
    try:
        options = parse_options()
        case = select_case(options.relax)
        with open(case + '.dayfile', 'w') as fday:
            run_case(case, options, fday)
    except (Exception, SystemExit, KeyboardInterrupt) as error:
        sys.exit(report_failure('run_dft.py', case or failure_case(), error))
