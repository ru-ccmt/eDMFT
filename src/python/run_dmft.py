#!/usr/bin/env python
# @Copyright 2007 Kristjan Haule
import sys, os, re, glob, shutil, socket, time
from os.path import getsize
from contextlib import contextmanager
from pathlib import Path
import tempfile
from copy import deepcopy
import subprocess
import shlex
import argparse
from functools import reduce
from numpy import *
from itertools import chain
import fileinput
###
from wstruct import Struct
from extractInfo import FindLatticeNd
from scf_merge import scf, scfm
import force_stop_conditon as fstc
import utils
import indmffile
import convert_processes
import ctqmc#, oca
import bctqmc
from imp2lattc import ImpurityLatticeConnection, SimplifySiginds, iSigindDropNegative, ConvertFromLatticeToImp, Connect_ImpurityProjector
import builtins
import dmft2_step
from impurity_gdiff import record_green_difference

utime = '/usr/bin/time'  # This time function is compatible with w2k timing

class Params:
    """Class to store various control paramers which control the main flow of the program
       The class is constructed such that it can handle two types of parameters:
         - starting parameters which are read only at the instantiation
         - on the fly parameters which can be refreshed (reread from the file) at any time
           by a member function refresh

       Input:
          f_sparams    -- filename of the parameters read only at the beginning
          sparams      -- a dictionary of pairs {name of the variable: default value} which are looked for in the f_sparams file
          f_params     -- filename of the parameters which can be refreshed several times by refresh member function
          params       -- a dictionary of {variable: default value} pairs which can be updated at runtime
       Output:
          None
       Variables which become members of the class are those listed in params and sparams dictionaries
    """
    def __init__(self, f_params, params, f_sparams=None, fh_info=sys.stdout):
        self.log = fh_info
        self.p ={}
        self.p.update(params) # default values from the __main__
        for var,val in self.p.items():
            print(var,val, file=self.log)
        # remember params and its data file
        self.f_params = f_params
        # values from the 'params.dat' file
        # executes the parameters at startup
        if f_sparams is not None:
            exec(compile(open(f_sparams, "rb").read(), f_sparams, 'exec'))
            sp = locals().copy()      # takes all variables currently defined here
            del sp['self']            # deletes some locals
            del sp['params']          # 
            self.p.update(sp)         # updates variables
        for var,val in self.p.items():
            print(var,val, file=self.log)
        
    def refresh(self):
        # executes the parameters file
        exec(compile(open(self.f_params, "rb").read(), self.f_params, 'exec'))
        sp = locals().copy()   # stores locals
        del sp['self']  # deletes automatics
        #del sp['self.log']
        # prints what was changed
        for c in sp:
            if (c not in self.p) or (sp[c] != self.p[c]):
                print('********------ parameter change ------***********', file=self.log)
                if c in self.p:
                    if isinstance(sp[c], dict):
                        for var,val in sp[c].items():
                            print('  ',c+'['+var+']->', val, file=self.log)
                    else:
                        print(c+"->", sp[c], '(',self.p[c],')', file=self.log)
                else:
                    if isinstance(sp[c], dict):
                        for var,val in sp[c].items():
                            print('  ',c+'['+var+']->', val, file=self.log)
                    else:
                        print(c+"->", sp[c], '(None)', file=self.log)
        # updates the dictonary
        self.p.update(sp)
        dmft2_step.final_force_mode(self.p.get('force_last', False))
    
    def __getitem__(self, x):
        return self.p[x]
    
    def __setitem__(self, i, value):
        self.p[i]=value
    
    #def keys(self):
    #    return list(self.p.keys())

def dmft1(fday, case, fh_info, extn, dmfe, m_extn=''):
    inp_name = 'indmf1'+m_extn
    name = 'dmft1'+m_extn
    if not os.path.isfile(case+'.'+inp_name):
        print('  stop error: the required input file '+case+'.'+inp_name+' for the next step could not be found!')
        print('  stop error: the required input file '+case+'.'+inp_name+' for the next step could not be found!', file=fday)
    if not os.path.isfile(name+'.def'):
        print('  stop error: the required input file '+name+'.def for the next step could not be found!')
        print('  stop error: the required input file '+name+'.def for the next step could not be found!', file=fday)
        
    print('>%-10s' % name,  '( '+time.strftime("%H:%M:%S")+' )', file=fday)
    fday.flush()
    
    with open(':log', 'a') as fl:
        #print(time.strftime("%a %b %d %H:%M:%S %Z %Y")+'>     '+name, file=fl)
        print(time.strftime("%a %b %d %I:%M:%S %p %Z %Y")+'>     '+name, file=fl)
        
    print('Running ---- dmft1 -----', file=fh_info)
    #cmd = utime+' '+dmfe.MPI2+' '+dmfe.ROOT+'/dmft '+name+'.def >> '+name+'_info.out '
    cmd = dmfe.MPI2+' '+dmfe.ROOT+'/dmft '+name+'.def >> '+name+'_info.out '
    print('#<'+name+'>: ', cmd, file=fh_info)
    fh_info.flush()
    subprocess.call(cmd,shell=True,stdout=fh_info,stderr=sys.stderr)
    
    for fe in glob.glob('dmft1.error*'):
        if getsize(fe) !=0:
            print('ERROR in dmft1 from file:', fe, open(fe,'r').read())
            #sys.exit(1)

    #if m_extn=='':
    #    shutil.copy2(case+'.cdos', case+'.cdos.'+extn)
    #    shutil.copy2(case+'.gc1', case+'.gc1.'+extn)
    #    shutil.copy2(case+'.dlt1', case+'.dlt1.'+extn)
    
################################################
## The charge self-consistency part
################################################

# Typical Wien2k step
def AStep(fday, case, name, inp_name, WIEN, para, fh_info, opts=''):
    if not os.path.isfile(case+'.'+inp_name) and not os.path.isfile(case+'.'+inp_name+'c'):
        print('  stop error: the required input file '+case+'.'+inp_name+' for the next step could not be found!')
        print('  stop error: the required input file '+case+'.'+inp_name+' for the next step could not be found!', file=fday)
    
    tim = time.strftime("%H:%M:%S")
    print('>%-10s ( %s )' % (name+' '+opts, tim), file=fday)
    #fday.flush()
    
    cmd = WIEN+'/x'+para+' -f '+case+' '+opts+' '+name
    print(('#<'+name+'>: '), cmd, file=fh_info)
    fh_info.flush()
    
    info=subprocess.call(cmd,shell=True,stdout=fday)
    if info and os.environ.get("EDMFT_RELAX_BLOCK"):
        raise RuntimeError(f"relaxation command failed ({info}): {cmd}")
    
    for fe in glob.glob(name+'.error*'):
        if getsize(fe) !=0:
            print('ERROR in '+fe+' from file:', open(fe,'r').readlines())
            if os.environ.get('EDMFT_RELAX_BLOCK'):
                raise RuntimeError(f'{name} reported an error in {fe}')

LAPW_STEPS = frozenset(('lapw0', 'lapw1', 'lapwso'))


def native_lapw_steps(settings, *, all_native, machines):
    """Resolve the band layout before preparing any DMFT definition files."""
    selected = settings['w2k_steps']
    if not isinstance(selected, (list, tuple)) or not builtins.all(
            isinstance(name, str) and name in LAPW_STEPS for name in selected):
        raise ValueError("w2k_steps must be a list of steps chosen from 'lapw0', 'lapw1', 'lapwso'")
    if all_native or not settings['dftKS']:
        return LAPW_STEPS
    result = frozenset(selected)
    if machines:
        # WIEN2k owns the distributed scalar and SOC vector layout in this mode.
        result = result.union(('lapw1', 'lapwso'))
    return result


def band_parallel_flag(native_steps, *, soc, mpi, machines):
    if machines:
        return ' -p'
    # Without .machines a native band step uses a single vector file. Its
    # scalar/SOC partner and DMFT must read/write the same layout. Internal
    # LAPW1 still distributes its k points with a single output vector.
    if mpi and 'lapw1' not in native_steps and (not soc or 'lapwso' not in native_steps):
        return ' -p'
    return ''


def launch_lapw_step(name, case, flags, dmfe, fday, fh_info):
    """Run x_dmft.py and let it record its own :log entry."""
    args = ['-f', case, *flags]
    command = [sys.executable, str(Path(dmfe.ROOT) / 'x_dmft.py'), name, *args]
    print(f">   {name:<8}  {shlex.join(args):<24}  ({time.strftime('%H:%M:%S')})",
          file=fday, flush=True)
    print(f'#<{name}>: ', shlex.join(command), file=fh_info, flush=True)
    subprocess.run(command, check=True, stdout=fh_info)


def lapw0(fday, case, native, dmfe, fh_info):
    grr = Path(case + '.in0_grr').is_file()
    if grr:
        launch_lapw_step('lapw0', case, ['--w2k', '-grr'], dmfe, fday, fh_info)
    # The default launcher selects dftPot for a supported scalar KS charge;
    # it recognizes WIEN-only inputs such as a spin-polarized KS potential.
    flags = ['--w2k'] if native or grr else []
    launch_lapw_step('lapw0', case, flags, dmfe, fday, fh_info)


def lapw1(fday, case, WIEN, para, dftKS, dmfe, wopt, fh_info):
    pcmplx = '-c' if wopt['cmplx'] else ''
    if dftKS:
        spins = [['--up'], ['--dn']] if wopt['updn'] else [[]]
        for spin in spins:
            flags = para.split() + pcmplx.split() + spin
            launch_lapw_step('lapw1', case, ['--edmft', *flags], dmfe, fday, fh_info)
    else:
        if not wopt['updn']: # just one type of core file, so V_{KS} is not polarized
            AStep(fday, case, 'lapw1', 'in1', WIEN, para, fh_info, pcmplx)
        else:                # V_{KS} is polarized, need to lapw1 steps
            AStep(fday, case, 'lapw1', 'in1', WIEN, para, fh_info, pcmplx+' -up')
            AStep(fday, case, 'lapw1', 'in1', WIEN, para, fh_info, pcmplx+' -dn')
        
def lapwso(fday, case, WIEN, para, dftKS, dmfe, fh_info):
    if dftKS:
        launch_lapw_step('lapwso', case, ['--edmft', *para.split()], dmfe, fday, fh_info)
    else:
        AStep(fday, case, 'lapwso', 'inso', WIEN, para, fh_info)

def lcore(fday, case, WIEN, wopt, fh_info):
    if not wopt['updn']:
        AStep(fday, case, 'lcore', 'inc', WIEN, '', fh_info)
    else:
        if os.path.exists(case+'.inc') : os.remove(case+'.inc')
        os.symlink(case+'.incup', case+'.inc')
        AStep(fday, case, 'lcore', 'inc', WIEN, '', fh_info, ' -up')
        os.remove(case+'.inc')
        os.symlink(case+'.incdn', case+'.inc')
        AStep(fday, case, 'lcore', 'inc', WIEN, '', fh_info, ' -dn')
        
def mixer(fday, case, WIEN, fh_info):
    AStep(fday, case, 'mixer', 'inm', WIEN, '', fh_info)

def dmft2(fday, case, fh_info, dmfe, m_extn='', response_phase='defer', final_force=False, w2k_steps=()):
    inp_name = 'indmf2'+m_extn
    name = 'dmft2'+m_extn
    if not os.path.isfile(case+'.'+inp_name):
        print('  stop error: the required input file '+case+'.'+inp_name+' for the next step could not be found!')
        print('  stop error: the required input file '+case+'.'+inp_name+' for the next step could not be found!', file=fday)
    if not os.path.isfile(name+'.def'):
        print('  stop error: the required input file '+name+'.def for the next step could not be found!')
        print('  stop error: the required input file '+name+'.def for the next step could not be found!', file=fday)
        
    print('>%-10s' % name, '( '+time.strftime("%I:%M:%S %p")+' )', file=fday)
    fday.flush()
    
    with open(':log', 'a') as fl:
        print(time.strftime("%a %b %d %I:%M:%S %p %Z %Y")+'>     '+name, file=fl)
    
    # Input preparation and sigma splitting have already happened. Keep
    # user edits intact. Intermediate calls ALWAYS defer response, including
    # EF-only calls; the one final measurement below opts into phase='final'.
    with open('dmft2_info.out', 'a') as output:
        dmft2_step.execute(case, dmfe.ROOT, dmfe.MPI2, name+'.def',
                           phase=response_phase, output=output, final_force=final_force, w2k_steps=w2k_steps)

    dat = open(case+'.scf2').readlines()
    dEF=0
    for line in dat:
        if line[:5]==':DEF ':
            dEF = float(line.split()[1])
            break
    
    return dEF
    
def joint_spin_search(case, p, wopt):
    """Select the combined spectrum when a displacement can lift AFM equivalence."""
    if not wopt['m_extn'] or not p['recomputeEF']:
        return False
    if p['Ferro']:
        return True
    if p['recomputeEF'] != 1:
        return False
    if os.environ.get('EDMFT_RELAX_BLOCK'):
        return True
    # The primary definition is prepared before the electronic loop. Its
    # unit 5 selects the actual IN2 file even when IN2 and IN2C both exist.
    req = dmft2_step.request(case)
    mode = req['mode']
    if mode == 'TOT':
        mode = dmft2_step.final_force_mode(p['force_last'])
    return mode in dmft2_step.SCREENED_FORCES and req['config'].get('enabled', True)


def lattice_charge_step(fday, w2k, fh_info, dmfe, p, para, wopt, matsubara, final_force=False):
    """Prepare both spin channels exactly as in the normal charge loop."""
    recomputeEF = p['recomputeEF']

    block = os.environ.get('EDMFT_RELAX_BLOCK')
    if block:
        # The common-mu search must use the same projectors as both charge calls.
        from structure_relaxation import refresh_projector
        refresh_projector(block)
    if joint_spin_search(w2k.case, p, wopt):
        # Even a compensated AFM can lose spin equivalence on an internal move.
        # Both branches must see the chemical potential of their combined charge.
        FermiF(dmfe, w2k, p, para, wopt, fh_info, fday, matsubara)
        recomputeEF = 0

    Prepare_dmft2(dmfe, p, para, wopt, fh_info, recomputeEF, 'c')
    SSplit(dmfe.ROOT, matsubara, p, fh_info)
    if block and not getattr(p, '_relax_checked', False):
        # Check full STRFT support before the first MSR1a position update.
        req = dict(dmft2_step.request(w2k.case), mode='STRFT', enabled=True, w2k_steps=wopt.get('w2k_steps', ()))
        dmft2_step.preflight(w2k.case, req, dmfe.ROOT, dmfe.MPI2)
        p._relax_checked = True
    phase = 'final' if final_force else 'defer'
    dEF = dmft2(fday, w2k.case, fh_info, dmfe, response_phase=phase, final_force=final_force, w2k_steps=wopt.get('w2k_steps', ()))
    fday.flush()
    if wopt['m_extn']:
        SSplit(dmfe.ROOT, matsubara, p, fh_info, wopt['m_extn'])
        dmft2(fday, w2k.case, fh_info, dmfe, wopt['m_extn'],
              response_phase=phase, final_force=final_force, w2k_steps=wopt.get('w2k_steps', ()))
        fday.flush()
        combineud(w2k.case, dmfe.ROOT, wopt, fh_info)
    return dEF, p['recomputeEF']


def mixer_moves_atoms(case):
    # WIEN2k reads five characters. Alongside MSR1a and MSECa it accepts
    # 'b' variants and position updates with DIIS, MSGB, and DHBR.
    _, mode = fstc.AreWeRelaxingStructure2(case)
    return mode[4:5] in ('a', 'b')


def update_lapw(fday, w2k, dmfe, para, wopt, fh_info):
    """Generate the potential and its matching scalar and optional SOC bands."""
    native = wopt['w2k_steps']
    lapw0(fday, w2k.case, 'lapw0' in native, dmfe, fh_info)
    fday.flush()
    lapw1(fday, w2k.case, w2k.WIENROOT, para, 'lapw1' not in native, dmfe, wopt, fh_info)
    fday.flush()
    if wopt['so']:
        lapwso(fday, w2k.case, w2k.WIENROOT, para, 'lapwso' not in native, dmfe, fh_info)
        fday.flush()


@contextmanager
def final_lapw0_input(case, force_last, info):
    """Supply the LAPW0 stress on the same final charge as a scheduled IN2 stress.

    DMFT2 can use a private IN2 through its definition file. LAPW0, the response
    snapshot and the mixer take the case files from the working directory.
    Keep the stress input visible for the entire measurement.
    """
    mode = dmft2_step.final_force_mode(force_last)
    native_mode = dmft2_step.ALIASES.get(mode, mode)
    if native_mode not in ('STR', 'STRF') or mixer_moves_atoms(case):
        yield
        return
    req = dmft2_step.request(case)
    if req['mode'] != 'TOT' or dmft2_step.charge_mode(req['files'][2]) != 'c':
        yield
        return

    path = Path(case + '.in0')
    original = path.read_bytes()
    field = re.match(rb'[ \t]*(\S+)', original)
    token = field[1] if field else b''
    if token.upper() == b'STR':
        yield
        return
    if token.upper() != b'TOT':
        raise ValueError(f"{path}: final {mode} needs LAPW0 mode TOT or STR, found {token!r}")

    from structure_relaxation import atomic_write
    start, end = field.span(1)
    active = original[:start] + b'STR' + original[end:]
    with tempfile.TemporaryDirectory(dir=path.parent, prefix='.final-lapw0-') as directory:
        # Keep an existing symlink intact in the backup. The temporary STR
        # header is private even if several calculations share its target.
        saved = Path(directory) / 'original'
        shutil.copy2(path, saved, follow_symlinks=False)
        print(f'force_last={mode}: {path} TOT -> STR for final LAPW0', file=info, flush=True)
        atomic_write(path, active)
        try:
            yield
        finally:
            if path.is_file() and not path.is_symlink():
                current = path.read_bytes()
                if current == active:
                    os.replace(saved, path)
                else:
                    # Keep any live edits to the XC choice, grid or other lines.
                    current_field = re.match(rb'[ \t]*(\S+)', current)
                    if current_field and current_field[1] == b'STR':
                        a, b = current_field.span(1)
                        atomic_write(path, current[:a] + token + current[b:])


def final_response_pass(fday, w2k, fh_info, dmfe, p, para, wopt, matsubara):
    """Measure the requested native force or screened response once at the final charge.

    Convergence is decided after mixer, so it cannot be predicted reliably
    before the last ordinary dmft2 call. The loop leaves final lapw0/lapw1
    outputs ready; use those in one final pass with no impurity solve and no
    regenerated inputs. A failed response raises before lcore or mixer.
    The executor detects both DMFT channels, establishes their common mu,
    averages charge once and computes the requested shared stress/force response.
    """
    case, WIEN = w2k.case, w2k.WIENROOT
    req = dmft2_step.request(case)
    # An explicit mode in IN2 takes precedence. In a fixed-geometry TOT
    # run, select the private final input before deciding who runs the spins
    # and whether a shared screened response is needed.
    final_mode = False
    if req["mode"] == "TOT" and p["force_last"] and not mixer_moves_atoms(case):
        final_mode = dmft2_step.final_force_mode(p["force_last"])
        req = dmft2_step.request(case, final_force=final_mode)
    if not (req["enabled"] or final_mode):
        return False
    if final_mode:
        print(f'force_last: final {final_mode} measurement (live input stays TOT)', file=fh_info, flush=True)
        if final_mode in dmft2_step.ALIASES and not req["enabled"]:
            print(f'Screened response disabled in {req["config_path"]}. '
                  f'Computing {dmft2_step.ALIASES[final_mode]} only.', file=fh_info, flush=True)
    if req["enabled"]:
        print('Final dmft2 -> response -> lcore -> SCF -> mixer pass', file=fh_info, flush=True)
    if not req["enabled"] and wopt["m_extn"]:
        # The ordinary magnetic path can require fresh spectra for a common
        # mu, then both spin charges and their average before the mixer.
        lattice_charge_step(fday, w2k, fh_info, dmfe, p, para, wopt, matsubara, final_force=final_mode)
    else:
        dmft2(fday, case, fh_info, dmfe, response_phase='final', final_force=final_mode, w2k_steps=wopt.get('w2k_steps', ()))
    lcore(fday, case, WIEN, wopt, fh_info)
    scf(case, wopt)
    scf1(fday, case, WIEN)
    mixer(fday, case, WIEN, fh_info)
    scfm(fday, case, WIEN)
    # The response and final mixer must succeed before regenerable exports
    # are removed. Reports and prepared inputs remain available for analysis.
    try:
        from response_cleanup import cleanup_response, cleanup_parent_vectors
        response_cleanup = cleanup_response(case)
        vector_cleanup = cleanup_parent_vectors(case)
        cleanup = {key: response_cleanup.get(key, 0) + vector_cleanup.get(key, 0)
                   for key in ('removed_files', 'removed_bytes')}
        if cleanup.get('removed_files'):
            print('Response cleanup: removed %d temporary files (%d bytes)' %
                  (cleanup['removed_files'], cleanup['removed_bytes']),
                  file=fh_info, flush=True)
    except Exception as error:
        # A storage/cleanup error must not invalidate successfully published
        # forces. Retain the remaining files and make the failure visible.
        print('WARNING: response temporary-file cleanup failed: '+str(error),
              file=fh_info, flush=True)
    fday.flush()
    return True

def scf1(fday, case, WIEN):
    for i in ['clmsum','vsp','vns','vrespsum','vspdn','vnsdn','vspup','vnsup','clmup','clmdn']:
        name = case+'.'+i
        if os.path.exists(name) and os.path.getsize(name)>0:
            shutil.copy2(name, name+'_old')		#save last cycle
            
        
def saved_impurity_occupation(iat, solver_name, iparams, log):
    """Recover the last solver measurement for a charge-only restart."""
    if solver_name in ('OCA', 'NCA'):
        files = [('AlocOut', 'Aloc.imp')]
    else:
        # Current QMC writes the estimator in Gf.out. Older versions also
        # stored it in Sig.out. The processed sig.out can lack this header.
        files = [('Gf', 'Gf.out'), ('Sig', 'Sig.out')]
    for key, default in files:
        if solver_name == 'BCTQMC' and 'f'+key in iparams:
            key = 'f'+key
        filename = os.path.join('imp.'+str(iat), iparams.get(key, [default])[0])
        try:
            with open(filename) as stream:
                header = stream.readline().strip()
        except FileNotFoundError:
            continue
        if not header.startswith('#'):
            continue
        # The bold solver reports both nd (atomic density, returned by
        # HighFrequency) and nf (Matsubara sum). Ordinary CTQMC reports nf.
        if solver_name in ('OCA', 'NCA'):
            field = 'ntot'
        elif solver_name == 'BCTQMC' or re.search(r'\bnd\s*=', header):
            field = 'nd'
        else:
            field = 'nf'
        match = re.search(r'\b' + field + r'\s*=\s*([^\s,;]+)', header)
        if match:
            try:
                occupation = float(match[1].replace('D', 'E').replace('d', 'e'))
            except ValueError:
                continue
            if isfinite(occupation):
                print(f'Frozen impurity {iat}: {field}={occupation} from {filename}', file=log)
                return occupation
    print(f'Frozen impurity {iat}: occupation unavailable in saved solver output', file=log)
    return nan


def restart_occupations(impurities, p, log):
    # dmft_copy.py already carries Eorb_imp.dat along with the frozen
    # self-energy. Old archives lack these comments, but may retain Gf.out.
    saved = {}
    if os.path.isfile('Eorb_imp.dat'):
        with open('Eorb_imp.dat') as stream:
            for line in stream:
                m = re.fullmatch(r'# n_imp\[(\d+)\] = (\S+)\s*', line)
                if m:
                    try:
                        value = float(m[2])
                    except ValueError:
                        continue
                    if isfinite(value):
                        saved[int(m[1])] = value
    occupations = zeros(len(impurities))
    for iat in impurities:
        if iat in saved:
            occupations[iat] = saved[iat]
            print(f'Frozen impurity {iat}: n_imp={saved[iat]} from Eorb_imp.dat', file=log)
        else:
            occupations[iat] = saved_impurity_occupation(
                iat, p['solver'], p['iparams'+str(iat)], log)
    return occupations


def occupation_residual(n_imp, nc, previous):
    """Signed mismatch and its change since the preceding completed outer cycle."""
    diff = sum(n_imp - nc)
    if previous is None:
        return diff, nan
    old_imp, old_nc = previous
    # A frozen impurity can be supplied without its solver output. Its
    # unknown constant cancels from the change, but its absolute value
    # (and hence the signed mismatch) remains unavailable.
    delta_imp = where(isnan(n_imp) & isnan(old_imp), 0., n_imp - old_imp)
    return diff, abs(sum(delta_imp - (asarray(nc) - old_nc)))


def Diff(fday, case, dEF, diff_nimp, ddiff_nimp):
    #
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
    print(':ENERGY convergence: '+str(dene), file=fday)
    print(':CHARGE convergence: '+str(drho), file=fday)
    print(':EF     convergence: '+str(dEF),  file=fday)
    
    print(':ENERGY convergence: '+str(dene))
    print(':CHARGE convergence: '+str(drho))
    print(':EF     convergence: '+str(dEF))
    for label, value in (('convergence:', ddiff_nimp), ('difference :', diff_nimp)):
        message = ':NIMP   ' + label + ' ' + (f'{value:.10g}' if isfinite(value) else 'n/a')
        print(message)
        print(message, file=fday)
    return (drho, dene)


SolveImpurity_num_calls=0 # number of all impurity calls
Mlist=[]  # Mlist can appear in iparams0, and have M for different MC steps
def SolveImpurity(EF, asolver, iat, extn, p, UpdateAtom, nl_imp, fh_info, fh_pinfo, fday):
    #print('Running ----- impurity solver -----')
    print('UpdateAtom=', UpdateAtom, file=fh_info)
    print('Running ----- impurity solver -----', file=fh_info)
    fh_info.flush()
    
    tim = time.strftime("%I:%M:%S %p")
    print('>%-10s ( %s )' % ('impurity', tim), file=fday)
    fday.flush()
    with open(':log', 'a') as fl:
        print(time.strftime("%a %b %d %I:%M:%S %p %Z %Y")+'>     '+'impurity', file=fl)
    
    iprms = 'iparams'+str(iat)
    ipars = deepcopy(p[iprms])
    
    global SolveImpurity_num_calls
    global Mlist
    if 'Mlist' in ipars:
        Mlist=ipars['Mlist'][0] # setting Mlist to its value from ipars
        ipars.pop('Mlist')      # remove from parameters, since it is set as global variable
    if Mlist: # at any other time, we check if M was a list
        # Mlist would typically contain Mlist=[1e8,1e7,5e6,5e6]
        # which means, the first time ctqmc should make 1e8 steps, next 1e7 and
        # from than on only 5e6 every other time.
        if len(Mlist)>SolveImpurity_num_calls:
            Mcurrent=Mlist[SolveImpurity_num_calls] 
        else:
            Mcurrent=Mlist[-1]
        ipars['M'][0]=Mcurrent
    SolveImpurity_num_calls+=1
    
    
    if p['solver'] in ['OCA','NCA','CTQMC','BCTQMC']:
        asolver._exe(ipars, p['DCs'], extn, UpdateAtom, p['wbroad'], p['kbroad'])
    else:
        print('ERROR: Impurity solver not defined!')
    fh_info.flush()
    
    print('Taking care of high frequency', file=fh_info)
    ntot = asolver.HighFrequency(ipars, p['DCs'], nl_imp, extn, p['wbroad'], p['kbroad'])
    
    with open('imp.'+str(iat)+'/sig.out','r') as fhi:
        print('ctqmc.HighFrequency(s_oo) :\n', next(fhi), next(fhi), file=fh_info)
    with open('imp.'+str(iat)+'/Eorb.dat', 'r') as fhi:
        print('ctqmc.HighFrequency(Eorb) :\n', fhi.read(), file=fh_info)
    
    # Reading impurity levels for printing
    (Eimp,Olap,Edc) = loadtxt('imp.'+str(iat)+'/Eimp.inp',ndmin=2)   
    #fEimp = open('imp.'+str(iat)+'/Eimp.inp', 'r')
    #(Eimp,Olap,Edc) = [array([float(x) for x in line.split('#')[0].split()]) for line in fEimp.readlines()]  # throw out comments
    print('Eimp=', Eimp-Edc, file=fh_info)
    print('Edc=', Edc, file=fh_info)
    print('ncorr=', ntot, file=fh_info)
    #icycle, itt = extn.split('.')
    #print >> fh_pinfo, '%3s.%3s %12.6f %12.6f %12.6f %12.6f %12.6f' % (icycle, itt, EF, Eimp[0], Eimp[-1], Edc[0], ntot)
    #fh_pinfo.flush()
    return ntot

def combineud(case, ROOT, wopt, fh_info):
    # This averaging is necessary to not double-count the exchange splitting.
    # The exchange splitting is already taken into account in DMFT, and we do
    # not want it also here on DFT level (in the valence charge)
    cmd = ROOT+'/combineud '+case
    if wopt['updn']:
        if wopt['updn']: cmd += ' 0.5'  # We need to take only 1/2 of the average charge as up and 1/2 as down charge
        if os.path.isfile(case+'.clmval'): os.remove(case+'.clmval')
        os.symlink(case+'.clmvalup', case+'.clmval')
    
    print('#<combineud>: ', cmd, file=fh_info)
    fh_info.flush()
    info=subprocess.call(cmd,shell=True,stdout=fh_info,stderr=fh_info)
    
    if not wopt['updn']:
        shutil.move(case+'.clmval',   case+'.clmval_up')
        shutil.move(case+'.clmvaldn', case+'.clmval_dn')
        shutil.move(case+'.clmval_aver', case+'.clmval')
    else:
        shutil.move(case+'.clmvalup', case+'.clmval_up')
        shutil.move(case+'.clmvaldn', case+'.clmval_dn')
        shutil.copy(case+'.clmval_aver', case+'.clmvaldn')
        shutil.move(case+'.clmval_aver', case+'.clmvalup')

def SSplit(ROOT, matsubara, p, fh_info, m_extn=''):
    cmd = [sys.executable, os.path.join(ROOT, 'ssplit.py')]
    if matsubara:
        tail = p['ntail']
        if tail == 'auto':
            noms = []
            for key, settings in p.p.items():
                match = re.fullmatch(r'iparams(\d+)', key)
                if not match:
                    continue
                if 'nom' in settings:
                    count = int(settings['nom'][0])
                    if count == 0 and 'beta' in settings:
                        count = int(2 * settings['beta'][0])
                    noms.append(count)
                elif (p['solver'] in ('CTQMC','BCTQMC') and
                      not os.path.isfile(os.path.join('imp.' + match[1], 'PARAMS'))):
                    # Before the first solver run, mirror IMP_CTQMC's default.
                    noms.append(int(3 * settings['beta'][0]) if 'beta' in settings else 100)
            # ssplit also checks the cutoffs saved with the frozen impurities.
            if noms:
                cmd += ['-n',str(max(noms))]
            cmd += ['--tail-tol',str(p['tail_tol'])]
        else:
            cmd += ['-n',str(p['iparams0']['nom'][0])]
        cmd += ['-t',str(tail)]
    if m_extn:
        cmd += ['-l',m_extn]
    print('#<ssplit>:', ' '.join(cmd), file=fh_info, flush=True)
    subprocess.check_call(cmd,stdout=fh_info,stderr=fh_info)

def SGather(ROOT, fh_info, p, m_extn=''):
    cmd = [sys.executable, os.path.join(ROOT, 'sgather.py')]
    if p['mix_sigma'] < 1.0:
        cmd += ['-m', str(p['mix_sigma'])]
    if m_extn:
        cmd += ['-l', m_extn]
    print('#<sgather>: ', shlex.join(cmd), file=fh_info, flush=True)
    subprocess.check_call(cmd, stdout=fh_info, stderr=fh_info)

def SJoin(ROOT, fh_info, p, m_extn=''):
    cmd = [sys.executable, os.path.join(ROOT, 'sjoin.py'), '-m', str(p['mix_delta'])]
    if m_extn:
        cmd += ['-l', m_extn, '-a', str(p['EimpAverage'])]
    if p['rCF'] is not None:
        cmd += ['-c', p['rCF']]
    print('#<sjoin>:', ' '.join(cmd), file=fh_info, flush=True)
    # A failed join leaves no current impurity bath; do not launch the solver.
    subprocess.check_call(cmd, stdout=fh_info, stderr=fh_info)

def Prepare_dmft1(dmfe, p, para, wopt, fh_info):
    __updn = '--up'  if wopt['updn'] else ''
    print('--------- Preparing dmft1 calculation ---------', file=fh_info)
    launcher = shlex.join([sys.executable, os.path.join(dmfe.ROOT, 'x_dmft.py')])
    cmd = launcher+' -d' + para + ' dmft1 '+__updn+' >> dmft1_info.out 2>&1'
    print('#<prep-dmft1>: ', cmd, file=fh_info)
    info=subprocess.call(cmd,shell=True,stdout=fh_info,stderr=fh_info)
    if wopt['m_extn']:
        __updn = '--dn'  if wopt['updn'] else ''
        print('--------- Preparing dmft1 calculation '+wopt['m_extn']+' ---------', file=fh_info)
        cmd = launcher+' -d' + para + ' dmft1 -l dn '+__updn+' >> dmft1_info.out 2>&1'
        print('#<prep-dmft1dn>: ', cmd, file=fh_info)
        info=subprocess.call(cmd,shell=True,stdout=fh_info,stderr=fh_info)

def Prepare_dmft2(dmfe, p, para, wopt, fh_info, recomputeEF, mode='c'):
    print('--------- Preparing dmft2 calculation ---------', file=fh_info)
    __updn = ' --up'  if wopt['updn'] else ''
    launcher = shlex.join([sys.executable, os.path.join(dmfe.ROOT, 'x_dmft.py')])
    cmd = launcher+' -d '+'--mode '+mode+' -m '+str(recomputeEF)+' -x '+str(p['mixEF'])+' -w '+str(p['WL'])+__updn+para+' dmft2 >> dmft2_info.out 2>&1'
    print('#<prep-dmft2>: ', cmd, file=fh_info)
    info=subprocess.call(cmd,shell=True,stdout=fh_info,stderr=fh_info)
    if wopt['m_extn']:
        print('--------- Preparing dmft2 calculation '+wopt['m_extn']+'---------', file=fh_info)
        __updn = ' --dn'  if wopt['updn'] else ''
        cmd = launcher+' -d '+'--mode '+mode+' -m 0'+__updn+para+' dmft2 -l dn >> dmft2_info.out 2>&1'
        print('#<prep-dmft2>: ', cmd, file=fh_info)
        info=subprocess.call(cmd,shell=True,stdout=fh_info,stderr=fh_info)

def CreateEorb(case, wopt, siginds, imp2latt):
    """ Reads case.scf2 file (prepared by dmft2) and extracts 
    density matrix, (density on each atom) which starts with :NCOR.
    Also gives the first component of double-counting
    """ 
    with open('sig.inp','r') as fsg:
        exec(next(fsg)[1:].lstrip(), globals())  # s_oo from sig.inp                                                                                                                   $
        exec(next(fsg)[1:].lstrip(), globals())  # Edc  from sig.inp                                                                                                                   $
    up__ = 'up' if wopt['updn'] else ''
    with open(case+'.scf2'+up__,'r') as fsc:
        dat = fsc.readlines()
    nd=[]
    dim=[]
    for l in range(len(dat)):
        if dat[l][:5]==':NCOR':
            dd = dat[l].split()
            nd.append( float(dd[1]) )
            dim.append( int(dd[3]) )
    if wopt['m_extn']:
        fsc = open(case+'.scf2dn','r')
        dat = fsc.readlines()
        nd_=[]
        dim_=[]
        for l in range(len(dat)):
            if dat[l][:5]==':NCOR':
                dd = dat[l].split()
                nd_.append( float(dd[1]) )
                dim_.append( int(dd[3]) )
        nd = 0.5*(array(nd)+array(nd_))
    return (nd,Edc[0])

def FindEtot(case,wopt):
    def FindLine(dat, strng, item):
        Val = 0.0
        for line in dat:
            if re.match(strng, line) is not None:
                Val = float(line.split()[item])
                break
        return Val

    with open(case+'.scfm','r') as fs:
        dat = fs.readlines()[::-1]  # it sorts from the end back
    ETOT = FindLine(dat, ':ENE', 8) # last :ENE

    if os.path.isfile('Eorb_imp.dat'):
        with open('Eorb_imp.dat','r') as fs:
            dat = fs.readlines()[::-1]
        XEORB = FindLine(dat, ':XEORB',1)
        EORB  = FindLine(dat, ':EORB',1)
        ZEORB = FindLine(dat, ':ZEORB',1)
    else:
        XEORB = EORB = ZEORB = 0.
    
    up__ = 'up' if wopt['updn'] else ''
    with open(case+'.scf2'+up__,'r') as fs:
        dat = fs.readlines()[::-1]
    SUM  = FindLine(dat, ':SUM ', 6)
    XSUM = FindLine(dat, ':XSUM', 6)
    YSUM = FindLine(dat, ':YSUM', 6)
    ZSUM = FindLine(dat, ':ZSUM', 6)
    if wopt['m_extn']:
        with open(case+'.scf2'+wopt['m_extn'],'r') as fsn:
            datn = fsn.readlines()[::-1]
        SUM_ = FindLine(datn, ':SUM ', 6)
        XSUM_ = FindLine(datn, ':XSUM', 6)
        YSUM_ = FindLine(datn, ':YSUM', 6)
        ZSUM_ = FindLine(datn, ':ZSUM', 6)
        SUM = 0.5*(SUM+SUM_)
        XSUM = 0.5*(XSUM+XSUM_)
        YSUM = 0.5*(YSUM+YSUM_)
        ZSUM = 0.5*(ZSUM+ZSUM_)
    return (ETOT,SUM,XSUM,YSUM,ZSUM,EORB,XEORB,ZEORB)

def FermiF(dmfe, w2k, p, para, wopt, fh_info, fday, matsubara):
    """Search one chemical potential using both DMFT spin spectra."""
    case = w2k.case
    scratch = w2k.SCRATCH
    Prepare_dmft2(dmfe, p, para, wopt, fh_info, 1, 'e')
    SSplit(dmfe.ROOT, matsubara, p, fh_info)
    dmft2(fday,case,fh_info,dmfe) #.MPI2)
    SSplit(dmfe.ROOT, matsubara, p, fh_info, wopt['m_extn'])
    dmft2(fday,case,fh_info,dmfe,wopt['m_extn'])
    cmd = dmfe.ROOT+'/fermif '+scratch+'/'+w2k.case+'.bnds '+scratch+'/'+w2k.case+'.bnds'+wopt['m_extn']
    print(('#<fermif>: '), cmd, file=fh_info)
    fh_info.flush()
    tim = time.strftime("%I:%M:%S %p")
    print('>%-10s ( %s )' % ('fermif', tim), file=fday)
    fday.flush()
    with open(':log', 'a') as fl:
        print(time.strftime("%a %b %d %I:%M:%S %p %Z %Y")+'>     '+'fermif', file=fl)
    info=subprocess.call(cmd,shell=True,stdout=fh_info,stderr=fh_info)
    if info!=0:
        print('Problems evaluating fermif!', file=fh_info)
        raise RuntimeError(f'common spin chemical-potential search failed (fermif exit {info})')
        
if __name__ == '__main__':
    # -------------- Parameters which are set through input files sparams.dat and params.dat -----------
    # Default values of some parameters
    params = {'runIMP'        : True,      # Run impurity solver
              'runGF'         : True,      # Run dmft1 for G and Delta
              'UpdateAtom'    : 1,         # recompute cix-file for the impurity solver
              'DCs'           : 'nominal',    # the double counting scheme, which fixes Edc through n0
              'max_dmft_iterations': 1,    # number of iteration of the dmft-loop only
              'max_lda_iterations' : 1,    # number of iteration of the LDA-loop only
              'max_lda_iterations_optimize' : 1000,    # number of iteration of the LDA-loop when structure should be optimized
              'finish'        : 50,        # live outer-cycle limit; 0 at startup selects one-shot mode
              'da'            : 0.0,       # experimental
              'wbroad'        : 0.0,       # broadening of sigma on the imaginary axis
              'kbroad'        : 0.0,       # broadening of sigma on the imaginary axis
              'solver'        : 'CTQMC',   # CTQMC solver
              'tail_tol'      : 1.e-6,    # relative proxy tolerance for ntail='auto'
              'ntail'         : 'auto',    # adaptive tail, or an explicit logarithmic point count
              'mix_delta'     : 1.0,       # whether to mix delta, or not
              'mix_sigma'     : 1.0,       # whether to mix sigma, or not
              'riter'         : 100,        # How often to restart broyden for charge mixing
              'sleeptime'     : 2,         # If broyden file are present at the submit time, user has some time to kill the job
              'cc'            : 1e-5,      # the charge density precision to stop the LDA+DMFT run
              'ec'            : 1e-5,      # the energy precision to stop the LDA+DMFT run
              'nc'            : 1e-10,     # the impurity difference to stop LDA+DMFT run
              'rCF'           : None,      # Reduction of the crystal field splitting, if necessary
              'recomputeEF'   : 1,         # Recompute EF in dmft2 step. If recomputeEF=2, it tries to find an insulating gap.
              'mixEF'         : 1.0,       # Chemical potential can be mixed with mixEF<1.0
              'saver'         : 0.0,       # Average over the last few DMFT self-energies is used for charge. Should be between [0,1]
              'WL'            : 1.0,       # If recomputeEF=2, we look for the pole in the interval [-WL,WL]
              'EimpAverage'   : 1,         # Weather to average impurity levels over up/dn
              'dftKS'         : True,      # False selects WIEN2k for all three LAPW steps
              'w2k_steps'     : [],        # Individual LAPW steps to run with WIEN2k
              'remove_broyd'  : 1000,      # How many dft steps before broyden files are removed
              'Ferro'         : False,     # For ferromagnetic (or ferrimagnetic) metals it should be set to True, so that the chemical potential is properly computed
              'relax'         : False,     # opt-in internal-coordinate and cell optimization
              'force_last': False, # optional final measurement after fixed-geometry TOT iterations
              'force_Ene_diff': 0.001,     # When checking if force is converged, we require Energy to be converged as well up to this difference
              'force_Rho_diff': 0.01,      # When checking if force is converged, we require Charge to be converged as well up to this difference
              }

    Ry2eV = utils.Ry_in_eV

    parser = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter,
                                     allow_abbrev=False, epilog="""
        The script runs LDA+DMFT. It is a wrapper, which calls other scripts and executables.
        It executes Wien2K in parallel using dftKS program (mpi parallelization over k-points)
        or it can use Wien2k parallelization. 
        The DMFT part will run in parallel even if DFT part is sequential.
        Default execution goes through the following steps in a loop:
        
          x_dmft.py lapw0        -- computes LDA potential on current LDA+DMFT charge
          x_dmft.py lapw1        -- solves LDA eigenvalue problem
          [x_dmft.py lapwso]     -- adds spin-orbit
          x_dmft.py  dmft1       -- computes local green's function and hybridization
          run impurity   -- runs impurity problem
          x_dmft.py dmft2        -- computes LDA+DMFT valence charge, and the chemical potential
          x_lapw lcore        -- computes LDA core charge
          x_lape mixer        -- mixes total charge with the previous charge

        The most common parameters, which should be given through 'params.dat' file, include:

        name       possible values   default     help
        --------------------------------------------------------------------------------------
        dftKS          [True|False]  True     # False uses WIEN2k for lapw0, lapw1 and lapwso
        w2k_steps      [list]        []       # e.g. ['lapw0'] selects native potential only
                                              # allowed: lapw0, lapw1, lapwso; selected at startup
        solver         [CTQMC| OCA ] CTQMC    # impurity solver
        max_iterations [int]         1        # number of iteration of the dmft-loop only
        finish         [int]         50       # total outer-cycle limit; reread after each charge-SC cycle
                                              # 0 at startup selects a one-shot run
        cc             [float]       1e-5,    # the charge density precision to stop the LDA+DMFT run
        ec             [float]       1e-5,    # the energy precision to stop the LDA+DMFT run
        broyd          [True| False] True     # Are we using broyden for charge mixing
        riter          [int]         99       # How often to restart broyden for charge mixing
        sleeptime      [int]         2        # If broyden file are present at the submit time, user
                                                # has some time to kill the job
        DCs            [exacty | exactd | exact | nominal | fixn | FLL | AMF | exact_l ]
                       exacty : dielectric+yukawa screening, such that we get predescribed U & J. Real space form is e^{-lambda*r}/(eps*r)
                       exactd : dielectric screening only, i.e., U_{1234}=<psi_1|psi_2|U|psi_3|psi_4>/eps. U is always make equal to input U, but J is not, and is typically smaller.
                       exact  : dielectric+yukawa screening, first computing lambda,epsilon from U&J, and then renormalizing
                                lambda by fractional occupancy of the shell (very little yukawa screening for late TMO and mostly yukawa for early TMOs).
                                dielectric screening is later increased to compensate for descreased lambda, to give input U. But J is probably smalller 
                                than required by input.
        relax          [bool] False           # MSR1a/FOR internal moves and screened STRFT cell updates
                                             # Collinear AFM uses both spin spectra if recomputeEF=1
        relax_pressure [GPa] 0.0              # positive external pressure is compression
        relax_force_tol [mRy/Bohr] 0.5        # maximum screened force per atom
        relax_stress_tol [GPa] 0.02           # maximum principal stress residual
        relax_max_strain 0.01                 # maximum principal log strain per step
        relax_bulk_modulus [GPa] 120          # initial bulk stiffness for the cell step
        relax_shear_modulus [GPa] 60          # initial shear stiffness for the cell step
        relax_refresh_bohr [Bohr] 0.08        # remeasure after this internal displacement
        relax_max_steps 20                    # maximum screened evaluations in this invocation
        force_last     [bool/str] False       # final measurement for fixed geometry with TOT. False=off, True='FOR'
                                              # ordinary: 'FOR' forces, 'STR' stress, 'STRF' both
                                              # screened: 'FORT' forces, 'STRT' stress, 'STRFT' both
                                              # final stress modes temporarily set TOT to STR in case.in0
        runIMP         [True| False] True     # Run impurity solver or skip this step
        runGF          [True| False] True     # Run dmft1 for G and Delta, or skip this step
        ntail          ['auto'|int]  'auto'   # adaptive Matsubara tail, or a fixed logarithmic tail count
        tail_tol       [float]       1.e-6    # relative integrated interpolation error of the automatic probes
        mix_delta      [float]       1.0      # linear mixing parameter for Delta.
        UpdateAtom     [int]         0        # How often to recompute cix-file inside the
                                              # impurity solver
        wbroad         [float]       0.0      # constant broadening of sigma on the imaginary axis
        kbroad         [float]       0.0,     # linear broadening of sigma on the imaginary axis
        recomputeEF    [0|1|2]       1        # If we want to recompute the chemical potential in dmft2 step. 2->for Mott insulator
        com            [0| 1]        0        # when computing chemical potential in [dmft0|mu] step
                                                # on imaginary axis, we can subtract Sigma_oo (com=0)
                                                # or Sigma(0) (com=1)
        mixEF          0.0-1.0                # mixing of the chemical potential
        da             [float]       0.0      # experimental - connected with DC scheme
       
        """)
    parser.add_argument('--w2k', action='store_true',
                        help='use WIEN2k for lapw0, lapw1 and lapwso throughout this run')
    args = parser.parse_args()
    
    # Decide whether to enter the outer relaxation loop before truncating
    # an active electronic worker's logs. Execute params.dat only once here.
    from io import StringIO
    startup_log = StringIO()
    p = Params('params.dat', params, f_sparams=None, fh_info=startup_log)

    # list of options for wien2k
    wopt={'cmplx':'', 'so':'', 'm_extn':'', 'updn':''}  
    # cmplx : no-inversion symmetry present
    # so    : spin-orbit coupling present
    # m_extn: dmft is spin polarized
    # updn  : core-is-spin-polarized

    dmfe = utils.DmftEnvironment()  # DMFT paths
    w2k = utils.W2kEnvironment()    # W2k filenames and paths
    
    p.refresh()
    machines = Path('.machines').is_file() and Path('.machines').stat().st_size > 0
    wopt['w2k_steps'] = native_lapw_steps(p, all_native=args.w2k, machines=machines)
    block = None
    if p['relax'] or 'EDMFT_RELAX_BLOCK' in os.environ:
        from pathlib import Path
        import structure_relaxation as relaxation
        control = {**relaxation.DEFAULTS, **p.p}
        if 'EDMFT_RELAX_BLOCK' not in os.environ:
            relaxation.run(w2k.case, control, __file__, script_args=('--w2k',) if args.w2k else ())
            sys.exit(0)
        block = relaxation.ElectronicBlock(w2k.case, Path(os.environ['EDMFT_RELAX_BLOCK']),
                                           relaxation.options(control))
        if not p['relax'] or p['finish'] < 1:
            raise ValueError("relaxation worker requires relax=True and finish >= 1")

    fh_info = open('dmft_info.out','w')
    fh_info.write(startup_log.getvalue())
    p.log = fh_info
    fh_pinfo = open('info.iterate', 'a')

    # we want to clean certain files that might interfere with this run
    to_clean = ['*.scf','Edc.dat','dmft[1|2].error*','*.[dlt|gc1|cdos].*','*.outputdmf[1|2].*','dmft[1|2]_info.out', '*.broyd*']
    toclean = []
    if block is not None:
        to_clean.remove('*.broyd*')
        relaxation.reset_mixer_history(w2k.case, block.directory.parent,
                                      f'{block.directory.name} new geometry or screened force correction')
    for pat in to_clean:
        toclean.extend( glob.glob(pat) )
    for f in toclean: os.remove(f)
    
    # Info files
    fday = open(w2k.case+'.dayfile', 'w')
    print('Calculating '+w2k.case+' in '+os.getcwd()+'\n'+'on '+socket.gethostname()+' with PID '+str(os.getpid()), file=fday)
    print('\n\n', file=fday)
    
    
    # Reading 'case.indmfl' file
    inl = indmffile.Indmfl(w2k.case) # case.indmfl file
    inl.read()                       # case.indmfl read

    # An imaginary-axis run needs a Matsubara self-energy.  The first column
    # of the first non-comment row in sig.inp is its frequency mesh; a negative
    # starting frequency indicates a real-axis self-energy.  Check this before
    # launching LAPW or dmft1, which otherwise leaves case.scfdmft1 empty and
    # fails later with an unhelpful NoneType error during impurity setup.
    if inl.matsubara and os.path.isfile('sig.inp'):
        with open('sig.inp', 'r') as fsig:
            for line in fsig:
                data = line.split('#', 1)[0].strip()
                if not data:
                    continue
                first_omega = float(data.split()[0])
                if first_omega < 0:
                    message = ('ERROR: '+w2k.case+'.indmfl selects Matsubara mode, '
                               'but sig.inp starts at frequency '+str(first_omega)+'. '
                               'Replace sig.inp with an imaginary-axis self-energy.')
                    print(message, file=fh_info)
                    print(message, file=sys.stderr)
                    sys.exit(1)
                break

    print('inl.emin={:s}, inl.emax={:s} inl.hybr_emin={:f} inl.hybr_emax={:f}'.format(str(inl.emin),str(inl.emax),inl.hybr_emin,inl.hybr_emax), file=fh_info)
    # If FM or AFM withouth SO, we read also case.indmfldn file
    inldn = None
    if os.path.exists(w2k.case+'.indmfl'+'dn'): wopt['m_extn'] = 'dn'
    if wopt['m_extn']:
        print('INFO: case.indmfldn present => magnetic calculation with two dmft2 steps', file=fh_info)
        inldn = indmffile.Indmfl(w2k.case, 'indmfl'+wopt['m_extn'])
        inldn.read()
    
    ## produce projectorw.dat if it does not yet exist.
    if inl.projector>=4 and not os.path.exists('projectorw.dat'):
        print('WARNING: projectorw.dat does not exist, hence trying to computed it. Make sure case.vsp is available', file=fh_info)
        fh_info.flush()
        if not os.path.isfile(w2k.case+'.vsp'):
            print('ERROR: projectorw.dat does not exist nor case.vsp, hence I can not compute projector. Run "init_proj.py" first.', file=fh_info)
            print('ERROR: projectorw.dat does not exist nor case.vsp, hence I can not compute projector. Run "init_proj.py" first.')
            sys.exit(1)
        inl.CmpProjector(log=fh_info)
    ## if the band range is not yet specified, do it now
    if inl.emin==inl.emax==0: # we did not yet determine band ranges
        inl.CmpBandRange(log=fh_info)
        inl.write(w2k.case+'.indmfl')
        if wopt['m_extn']: 
            inldn.emin,inldn.emax = inl.emin, inl.emax
            inldn.write(w2k.case+'.indmfl'+wopt['m_extn'])
    

    
    # Reads structure file
    struct = Struct(inAngs=False)
    struct.ReadStruct(w2k.case+'.struct', fh_info)
    
    # Check spin-orbit coupling
    if os.path.isfile(w2k.case+".inso") and os.path.getsize(w2k.case+".inso")>0 :
        print('Found '+w2k.case+'.inso file, hence assuming so-coupling exists. Switching -so switch!', file=fh_info)
        wopt['so']='so'
    if os.path.isfile(w2k.case+".in1c") and os.path.getsize(w2k.case+".in1c")>0 :
        print('Found '+w2k.case+'.in1c file, hence assuming non-centrosymmetric structure. Switching -c switch!', file=fh_info)
        wopt['cmplx']='c'
        
    para = band_parallel_flag(wopt['w2k_steps'], soc=wopt['so'], mpi=dmfe.MPI2, machines=machines)

    # corelated indexes
    cixs = list(inl.siginds.keys())        # all columns for cix
    
    # Nuclear charges of all correlated blocks
    Znuc={} 
    for icix in cixs:
        atm = inl.cix[icix][0][0]                # correlated atoms
        Znuc[icix] = int(round(struct.aZnuc[atm-1]))  # nuclear charge of each correlated block
        
    print('Znucs=', Znuc, file=fh_info)

    # Independent impurity problems
    iSigind = indmffile.ParsIndmfi(w2k.case)
    print('iSiginds=', iSigind, file=fh_info)
    cols = SimplifySiginds(inl.siginds)
    icols = SimplifySiginds(iSigind)
    imp2latt = ImpurityLatticeConnection( cols, icols, fh_info)
    print('Impurity-lattice connection: imp2latt=', imp2latt, file=fh_info)
    
    fh_pinfo.write('%6s %6s %6s %12s %12s ' % ('# row0', 'cycle', 'charge', 'mu', 'Vdc'))
    fh_pinfo.write( '%15s %15s %15s ' % ('Etot', 'Ftot+T*Simp', 'Ftot+T*Simp') )
    for index, iat in enumerate(iSigind):
        fh_pinfo.write('%12s %12s ' % ('n_latt', 'n_imp'))
        if index == 0:
            fh_pinfo.write('%12s ' % 'Gdiff0_avg')
        fh_pinfo.write('%12s %12s ' % ('Eimp[0]', 'Eimp[-1]'))
    fh_pinfo.write('\n')
    fh_pinfo.flush()


    if p['DCs'][:5]=='exact':
        Nmax=[]
        for imp in list(iSigind.keys()):
            icx = imp2latt[imp][0]
            iatom, l, qsplit = inl.cix[icx][0]  # Doesn't take into account cluster problems correctly
            Nmax.append(2*(2*l+1))

        # Finds connection between impurity and projector
        impurity_projector = Connect_ImpurityProjector(imp2latt,inl,struct,fh_info)
        print('connection -- impurity_projector=', impurity_projector, file=fh_info)
        # Finds the screening length and corresponding J's given imput value of Coulomb U for al impurity problems
        UJ_icase={}
        for imp,icase in enumerate(impurity_projector):
            iprms = 'iparams'+str(imp)
            U=p[iprms]['U'][0]            # we always need U to determine screening length
            JH=0
            if 'J' in p[iprms]:    # if Hunds J is awailable, we take it into account
                JH = p[iprms]['J'][0]
            lmbda=1e-6
            if 'DC_lmbda' in p[iprms]: # if user wants to use finite lambda with exactd DC, it should set iparamsx['DC_lmbda']
                lmbda = p[iprms]['DC_lmbda'][0]
            nfraction=1.0
            if 'nf0' in p[iprms]:
                n0 = p[iprms]['nf0'][0]
                nfraction = (Nmax[imp]-n0)/(Nmax[imp]+0.0) # fractional occupancy
            UJ_icase[icase]=[U,JH,lmbda,nfraction]  # Saves U into U_icase, which is needed below to compute lambda
        
        print('UJ_icase=', UJ_icase, file=fh_info)
        import RCoulombU
        if len(p['DCs'])>5 and p['DCs'][:6]=='exactd':      # dielectric screening only
            print('Have exactd!', file=fh_info)
            UlamJ = RCoulombU.GetDielectricFunctions(UJ_icase, log=fh_info)  # Computes dielectric function epsilon and sets yukawa lambda=1e-6
        elif len(p['DCs'])>5 and p['DCs'][:6]=='exacty':    # yukawa + dielectric screening, should be best
            print('Have exacty!', file=fh_info)
            for icase in list(UJ_icase.keys()):
                UJ_icase[icase][3]=1.0 # all nfractions equal to 1.0, hence yukawa
            #print('UJ_icase=', UJ_icase)
            UlamJ = RCoulombU.GetLambdas(UJ_icase, log=fh_info) # Computes yukawa lambda and dielectric function so that they match user defined U & J.
        else :  # mixture between yukawa and dielectric. First we compute lambda&epsilon from input U&J. In the second step we reduce
                # lambda (Yukawa screening) by partial occupancy so that d^9 or d^10 system has very little or no yukawa screening, while d^0 d^1 has
                # yukawa & epsilon corresponding to input U&J. Then we increase dielectric screening to compensate for smaller Yukawa lambda.
                # This is done because in cuprates, for example, exactd seems to be the best, while in early TMO's yukawa is fine.
            print('Have exact!', file=fh_info)
            #print('UJ_icase=', UJ_icase)
            UlamJ = RCoulombU.GetLambdas(UJ_icase, log=fh_info)
            
        for imp,icase in enumerate(impurity_projector): # Saves into impurity
            iprms = 'iparams'+str(imp)
            p[iprms]['icase'] = [icase, '#'] # Connection between impurity and projector in projector.dat'
            p[iprms]['UlamJ'] = [UlamJ[icase], '#']
        
        print('UlamJ = {iatom : (U,lambda,epsilon,[J2,J4,...]), ....}', file=fh_info)
        print('UlamJ=', UlamJ, file=fh_info)
    
    # Solvers initialized
    if p['solver'] in ['OCA', 'NCA','CTQMC','BCTQMC']:
        if inl.matsubara and p['solver'] in ['OCA', 'NCA']:
            print('ERROR: Can not run OCA/NCA on imaginary axis! Change case.indmfl:matsubara or params.dat:solver')
        if not inl.matsubara and p['solver'] in ['CTQMC', 'BCTQMC']:
            print('ERROR: Can not run CTQMC/BCTQMC on real axis! Change case.indmfl:matsubara or params.dat:solver')
        solver=[]
        for ic,isigind in iSigind.items():
            if len(imp2latt[ic])==0: continue  # This atom is treated as open-core
            icx = imp2latt[ic][0]
            iatom, l, qsplit = inl.cix[icx][0]  # Doesn't take into account cluster problems correctly
            cftrans = inl.cftrans[icx]
            if shape(isigind)[0]==2*shape(cftrans)[0] and shape(isigind)[1]==2*shape(cftrans)[1]:
                zr = zeros(shape(cftrans))
                cftrans = vstack((hstack((cftrans,zr)),hstack((zr,cftrans))))
            isigind_ = iSigindDropNegative(isigind,icols[ic],fh_info)
            Zn, imp_dir, imp_params = Znuc[icx], 'imp.'+str(ic), p['iparams'+str(ic)]
            if p['solver'] in ['OCA', 'NCA']:
                solver.append( oca.IMP_OCA(Zn, imp_dir, imp_params, isigind_, cftrans) )
            if p['solver'] in ['CTQMC']:
                solver.append( ctqmc.IMP_CTQMC(Zn, imp_dir, imp_params, isigind_, cftrans) )        
            if p['solver'] in ['BCTQMC']:
                solver.append( bctqmc.IMP_BCTQMC(Zn, imp_dir, imp_params, isigind_, cftrans) )
    else:
        print('ERROR: No correct solver specified! Bolling out.')
        sys.exit(1)

    # We decided not to copy executables anymore. Too much temp files
    #shutil.copy2(dmfe.ROOT+'/dmft', '.')  # For parallel execution, executable has to be on the current directory
    #shutil.copy2(dmfe.ROOT+'/dmft2', '.') # For parallel execution, executable has to be on the current directory

    if os.path.isfile(w2k.case+".incup") and os.path.isfile(w2k.case+".incdn") and os.path.getsize(w2k.case+".incup")>0 and os.path.getsize(w2k.case+".incdn")>0:
        wopt['updn']=True # Computing J_Hunds by constrained-DMFT, hence need different core density for up and dn spin.
        print('Found '+w2k.case+'.incup file, hence assuming core is spin polarized, and switching updn=up/dn on', file=fh_info)
        if not os.path.isfile(w2k.case+'.clmup') or os.path.getsize(w2k.case+'.clmup')==0:
            print('ERROR: Missing '+w2k.case+'.clmup /clmdn files, which are needed when '+w2k.case+'.incup /incdn files are present', file=fh_info)
            sys.exit(1)

    if p['recomputeEF']==0:
        # W2k now changed mixer, so that it does not normalize charge. If we have recomputeEF=0, it will result in error. Hence we need to change case.inm
        fname = w2k.case+'.inm'
        if os.path.exists(fname):
            with open(fname, "r") as fi:
                content = fi.read()
            m = re.match(r"^(\w+\s+\d+(\.\d+)?\s+)YES", content, flags=re.MULTILINE)
            if m is not None:
                content = re.sub(r"^(\w+\s+\d+(\.\d+)?\s+)YES", r"\1NO", content, flags=re.MULTILINE)
                print('since recomputeEF=0 we need to allow unrenormalized charge in mixer. Changing case.inm to', file=fh_info)
                print(content, file=fh_info)
                with open(fname, "w") as fi:
                    fi.write(content)
        if os.path.exists(w2k.case+'.scf2') and not os.path.exists('EF.dat'):
            ef = None
            with open(w2k.case+'.scf2', 'r') as fi:
                lines = fi.readlines()
                for line in lines[::-1]:
                    if line[:4]==':FER':
                        ef = float(line.split()[-1])
                        break
            if ef is not None:
                with open('EF.dat', 'w') as fo:
                    print(ef*Ry2eV, file=fo)

    Prepare_dmft1(dmfe, p, para, wopt, fh_info)
    Prepare_dmft2(dmfe, p, para, wopt, fh_info, p['recomputeEF'])
    
    shutil.copy2('sig.inp', 'sig.inp.0')
    
    # Only charge-self-consistent runs can extend their cycle limit.
    charge_self_consistent = p['finish'] >= 1
    charge_cycles = builtins.max(1, p['finish'])

    if charge_self_consistent:
        
        if os.path.isfile(w2k.case+'.clmsum_old') and (block is None or not os.path.isfile(w2k.case+'.clmsum')):
            shutil.copy2(w2k.case+'.clmsum_old', w2k.case+'.clmsum')
        if not os.path.isfile(w2k.case+'.clmsum'):
            print('no '+w2k.case+'.clmsum(_old) file found, which is necessary for lapw0 !')
            print('no '+w2k.case+'.clmsum(_old) file found, which is necessary for lapw0 !', file=fday)
            sys.exit(1)
        
        if block is None and os.path.isfile(w2k.case+'.broyd1'):
            print(w2k.case+'.broyd* files present! I will remove previous broyd files.') 
            # print 'You have '+str(p['sleeptime'])+' seconds to kill this job ( ^C   or   kill '+str(os.getpid())+' )'
            # print 'or the script will rm *.broyd* and continue (use -NI to avoid automatic rm)'
            # time.sleep(p['sleeptime'])
            cmd = 'rm -f *.broyd*'
            subprocess.call(cmd,shell=True,stdout=fh_info,stderr=fh_info)
            print(w2k.case+'.broyd* files removed!', file=fday)
        
        print('\n   start'+(' '*8)+ time.asctime()+' with lapw0 ('+str(1)+'/'+str(p['riter'])+' to go)', file=fday)
        
        # Starting with LAPW
        update_lapw(fday, w2k, dmfe, para, wopt, fh_info)

    if machines:
        convert_processes.convert(wopt['so'], fh_info)
    
    #####################
    # Major charge loop #
    #####################
    icycle = nimp = 0
    istep0=0
    nl_imp = None
    previous_occupation = None
    (RelaxingStructure, mix_method) = fstc.AreWeRelaxingStructure2(w2k.case)
    print('Relaxing Structure=', RelaxingStructure, file=fh_info)
    
    while icycle < charge_cycles:
        # The first suffix in sig.inp.<cycle>.<solve> labels this entire cycle.
        # Its impurity solves and its later charge updates have separate substeps.
        cycle_number = icycle + 1
        print(f'\n   starting cycle {cycle_number} of {charge_cycles}  {time.asctime()}\n', file=fday, flush=True)

        if (icycle>0): # Does not exists yet. Will find it after dmft1
            (nl_imp,nd_imp) = FindLatticeNd(w2k.case, wopt['m_extn'], inl.siginds, imp2latt, fh_info, scf_name='scf2')
        
        #####################
        # DMFT loop         #
        #####################
        sigmas=[]
        gdiff0 = nan  # frozen cycles have no new impurity measurement
        itt = 0
        n_imp = zeros(len(list(iSigind.keys())))
        
        if 'GoodGuess' in p.p and p['GoodGuess']==True:
            if icycle == 0 : 
                p['max_dmft_iterations'] = 0 # do not run impurity at the beginning, but rather converge DMFT charge on existing self-energy
                itt = 1
            if icycle == 1 : 
                p['max_dmft_iterations'] = 2 # at the next iteration, rerun impurity twice to have good histogram from the second run
                itt = 0
            if icycle > 1  : p['max_dmft_iterations'] = 1 # finally, continue as normally
            print('We have GoodGuess and max_dmft_iterations=', p['max_dmft_iterations'], 'itt=', itt, file=fh_info)
        
        while itt < p['max_dmft_iterations']:
            
            extn = f'{cycle_number}.{itt + 1}'
            p.refresh()                          # updating parameters in case user changes them
            
            # Recomputing the chemical potential, but only if more than one DMFT step. Otherwise EF was recomputed in charge-SC step.
            if itt>1 and p['recomputeEF']:
                if joint_spin_search(w2k.case, p, wopt):
                    FermiF(dmfe, w2k, p, para, wopt, fh_info, fday, inl.matsubara)
                else:
                    Prepare_dmft2(dmfe, p, para, wopt, fh_info, 1, 'm')
                    SSplit(dmfe.ROOT, inl.matsubara, p, fh_info)
                    dEF =  dmft2(fday, w2k.case, fh_info, dmfe); fday.flush()

            # Computing Green's function
            if p['runGF']:
                SSplit(dmfe.ROOT, inl.matsubara, p, fh_info)
                dmft1(fday, w2k.case, fh_info, extn, dmfe)
                if wopt['m_extn']:
                    SSplit(dmfe.ROOT, inl.matsubara, p, fh_info, wopt['m_extn'])
                    dmft1(fday, w2k.case, fh_info, extn, dmfe, wopt['m_extn'])
                (nl_imp,nd_imp) = FindLatticeNd(w2k.case, wopt['m_extn'], inl.siginds, imp2latt, fh_info, scf_name='scfdmft1',cmplx=True)
            
            SJoin(dmfe.ROOT, fh_info, p, wopt['m_extn'])

            if os.path.isfile('EF.dat'):
                EF = float(open('EF.dat').read())
            else:
                open(w2k.case+'.indmf1')
                EF =float(open(w2k.case+'.indmf1').readlines()[1].split()[1])
            
            # ------------ Impurity solver -------------------
            if p['runIMP']:
                nimp += 1
                UpdateAtom = (p['UpdateAtom']!=0 and mod(nimp,p['UpdateAtom'])==0)
                
                measured_occupations = {}
                for iat in list(iSigind.keys()):   # Over all inequivalent impurity problems
                    ni=SolveImpurity(EF, solver[iat], iat, extn, p, UpdateAtom, nl_imp[iat], fh_info, fh_pinfo, fday)
                    n_imp[iat] += ni
                    measured_occupations[iat] = ni
                    print('STOP  IMPURITY_'+str(iat), file=sys.stderr)
                # sjoin has just produced the lattice G for this solve. A
                # disabled dmft1 step can leave a previous geometry's G here.
                gdiff0 = nan
                if inl.matsubara and p['runGF'] and p['solver'] in ('CTQMC', 'BCTQMC'):
                    gdiff0 = record_green_difference(extn, icols, solver, fh_info, first_solve=nimp == 1)
                SGather(dmfe.ROOT, fh_info, p, wopt['m_extn'])
                
                IEorb = 0.0
                XEorb = 0.0
                ZEorb = 0.0
                dat=[]
                for iat in list(iSigind.keys()):   # Over all inequivalent impurity problems
                    dat.append(f'# n_imp[{iat}] = {measured_occupations[iat]:.17g}\n')
                    if os.path.exists(solver[iat].dir+'/Eorb.dat'):
                        dat += ['--- impurity '+str(iat)+' with degeneracy '+str(len(imp2latt[iat]))+' ---\n']
                        datw = open(solver[iat].dir+'/Eorb.dat','r').readlines()
                        for line in datw:
                            if line[:6]==':IEORB':
                                IEorb += float(line[6:]) * len(imp2latt[iat]) # Takes into account the degeneracy of the impurity
                            elif line[:6]==':XEORB':
                                XEorb += float(line[6:]) * len(imp2latt[iat]) # Takes into account the degeneracy of the impurity  
                            elif line[:6]==':ZEORB':
                                ZEorb += float(line[6:]) * len(imp2latt[iat]) # Takes into account the degeneracy of the impurity  
                            else:
                                dat += [line]
                        
                dat += [':EORB   '+ str(IEorb)+'\n']
                dat += [':XEORB  '+ str(XEorb)+'\n']
                dat += [':ZEORB  '+ str(ZEorb)+'\n']
                fiorb=open('Eorb_imp.dat','w')
                fiorb.writelines(dat)  # Saves on the current directory the combination of all impurity problems
                fiorb.close()
                
                shutil.copy2('sig.inp','sig.inp.'+extn)
                sigmas.append('sig.inp.'+extn) # save the filename
                
            print(f'------- DMFT step {extn} done ---------\n', file=fh_info)
            fh_info.flush()

            itt += 1   # END DMFT INNER LOOP
            
        if sigmas:
            # One entry per actual solver pass, even if runIMP was toggled
            # during the inner loop. itt also counts steps with no solve.
            n_imp /= len(sigmas)
        else:
            n_imp = restart_occupations(iSigind, p, fh_info)
        
        if int(len(sigmas)*p['saver'])>1 :
            sigmas.reverse()
            sigmas = sigmas[0:builtins.max(1,int(len(sigmas)*p['saver']))]
            print('Averaging over the following self-energies', sigmas, file=fh_info)
            cmd = [sys.executable, os.path.join(dmfe.ROOT, 'saverage.py'), '-o', 'sig.inp', *sigmas]
            print('#<saverage>: ', shlex.join(cmd), file=fh_info)
            subprocess.call(cmd, stdout=fh_info, stderr=fh_info)

        (RelaxingStructure, mix_method) = fstc.AreWeRelaxingStructure2(w2k.case)
        if RelaxingStructure:
            fstc.TOTtoFOR(w2k.case)
            p['max_lda_iterations']=p['max_lda_iterations_optimize']
            print('Mixing method corresponds to structural optimization.', file=fh_info)
            print(' changing TOT to FOR in case.in2 files', file=fh_info)
            print(' increasing max_lda_iterations to ', p['max_lda_iterations'], file=fh_info)
        
        lda_steps = range(p['max_lda_iterations'])
        for ita in lda_steps:
            charge_step = ita + 1
            if ita%2 == 1 : p.refresh()

            dEF, recomputeEF = lattice_charge_step(
                fday, w2k, fh_info, dmfe, p, para, wopt, inl.matsubara)

            if recomputeEF == 0:  # Only check an externally fixed EF, not temporary m=0 charge controls.
                with open(w2k.case+'.outputdmf2') as f2:
                    lines = f2.readlines()
                drho=0
                for line in lines[::-1]:
                    if 'rho-rho_expected=' in line:
                        drho = float(line.split()[-1])
                        break
                print('rho-rho_expected=', drho, file=fh_info)
                if abs(drho)>0.1:
                    print('WARNING/ERROR: Since recomputeEF is set to 0, we expect EF in the gap.', file=fh_info)
                    print(' But density is wrong. Have rho-rho_expected=',drho, file=fh_info )
                    print(' You should adjust EF in EF.dat and see if EF falls into the gap', file=fh_info)
                    
            nd,Vdc = CreateEorb(w2k.case, wopt, inl.siginds, imp2latt)

            nc = ConvertFromLatticeToImp(nd, imp2latt)
            diff_nimp, ddiff_nimp = occupation_residual(n_imp, nc, previous_occupation)

            lcore(fday,w2k.case,w2k.WIENROOT,wopt,fh_info);       fday.flush()
            if block is not None:
                offset = os.path.getsize(w2k.case+'.scf') if os.path.exists(w2k.case+'.scf') else 0
            scf  (w2k.case, wopt)
            scf1 (fday,w2k.case,w2k.WIENROOT);
            if block is None:
                mixer(fday,w2k.case,w2k.WIENROOT,fh_info)
            else:
                block.mix(offset, lambda: mixer(fday,w2k.case,w2k.WIENROOT,fh_info))
            fday.flush()
            scfm (fday,w2k.case,w2k.WIENROOT);               fday.flush()
            drho, dene = Diff(fday, w2k.case, dEF, diff_nimp, ddiff_nimp);fday.flush()
            
            if block is not None:
                block.check_ordinary(drho, dene, p)

            # One row per charge update; the file suffix after the dot counts impurity solves.
            if os.path.isfile('EF.dat'): EF = float(open('EF.dat').read())
            (ETOT,SUM,XSUM,YSUM,ZSUM,EORB,XEORB,ZEORB) = FindEtot(w2k.case,wopt)
            
            fh_pinfo.write('%6d %5d. %6d %12.6f %12.6f %15.6f %15.6f %15.6f ' %
                           (istep0, cycle_number, charge_step, EF, Vdc, ETOT,
                            ETOT-SUM+ZSUM-EORB+ZEORB, ETOT-SUM+YSUM-EORB+XEORB))
            for index, iat in enumerate(iSigind):
                if os.path.exists('imp.'+str(iat)+'/Eimp.inp'):
                    fEimp = open('imp.'+str(iat)+'/Eimp.inp', 'r')
                    (Eimp,Olap,Edc) = [array([float(x) for x in line.split('#')[0].split()]) for line in fEimp.readlines()]  # throw out comments
                else: # If runGF=False, this is not available
                    Eimp=array([0,0])
                fh_pinfo.write('%12.6f %12.6f ' % (nc[iat], n_imp[iat]))
                if index == 0:
                    fh_pinfo.write('%12.5e ' % gdiff0)
                fh_pinfo.write('%12.6f %12.6f ' % (Eimp[0], Eimp[-1]))
            fh_pinfo.write('\n')
            fh_pinfo.flush()
            istep0 += 1
            print(f'------- charge step {charge_step} of cycle {cycle_number} done ---------', file=fh_info)

            if fstc.AreWeRelaxingStructure(w2k.case):
                succi = False # Do not stop DFT iterations when relaxing structure
                if fstc.AreForcesConverged(w2k.case, how_many_times=3, min_Ene_diff=p['force_Ene_diff'], min_Rho_diff=p['force_Rho_diff'], info=fh_info):
                    fstc.StopStructureOptimization(w2k.case,info=fh_info)
            else:
                succi = (drho<p['cc'] and dene<p['ec'] and (block is None or block.frozen))
                
            print(f'\n:ITT{charge_step:<2d}   cycle {cycle_number}   charge step completed  {time.asctime()}\n',
                  file=fday, flush=True)
            
            # At a cycle boundary, wait for the outer stopping decision. The
            # last potential must be generated with the final LAPW0 mode.
            if not succi and ita < lda_steps[-1]:
                update_lapw(fday, w2k, dmfe, para, wopt, fh_info)

            if succi : break
            if ita>0 and ita%p['remove_broyd']==0 :
                if block is not None:
                    relaxation.reset_mixer_history(w2k.case, block.directory.parent, 'remove_broyd interval')
                else:
                    for f in glob.glob('*.broyd*'):
                        os.remove(f)

        # The original first-cycle stopping test compares the imbalance
        # to zero. Preserve it without reporting it as a measured change.
        occupation_stop = abs(diff_nimp) if previous_occupation is None else ddiff_nimp
        previous_occupation = (n_imp, nc)
        
        icycle += 1   # END CHARGE LOOP
        if charge_self_consistent:
            p.refresh()
            next_limit = builtins.max(1, p['finish'])
            if next_limit != charge_cycles:
                print(f'   cycle {icycle} completed; finish = {p["finish"]} '
                      f'(previous limit {charge_cycles})', file=fday, flush=True)
                charge_cycles = next_limit

        if RelaxingStructure: # When dmft/impurity loop restarts, we should relax again
            fstc.RelaxAgain(w2k.case, mix_method)
            shutil.copy2(w2k.case+'.struct',w2k.case+'.struct.'+str(icycle-1))
        
        if block is not None and p['runIMP'] and icycle < charge_cycles:
            relaxation.reset_mixer_history(w2k.case, block.directory.parent, 'next impurity cycle')
        elif block is None and p['max_lda_iterations']>=10:
            toclean = glob.glob('*.broyd*')
            for f in toclean: os.remove(f)
        
        if (block is None or (block.frozen and drho<=p['cc'] and dene<=p['ec'])) and not RelaxingStructure and occupation_stop<p['nc'] and drho<2*p['cc'] and dene<2*p['ec']:
            # impurity occupation is not changing much anymore, and charge and energy is converged, hence we can safely stop if structure is not relaxing.
            break
        
        if icycle < charge_cycles:
            update_lapw(fday, w2k, dmfe, para, wopt, fh_info)

    if istep0 > 0:
        p.refresh()
        with final_lapw0_input(w2k.case, p['force_last'], fh_info):
            update_lapw(fday, w2k, dmfe, para, wopt, fh_info)
            if block is not None:
                def ordinary_measurement(filename):
                    # Same density, self-energy, structure, LAPW states and full
                    # FOR publication as STRFT below. No mixer between measurements.
                    lattice_charge_step(fday, w2k, fh_info, dmfe, p, para, wopt, inl.matsubara)
                    lcore(fday, w2k.case, w2k.WIENROOT, wopt, fh_info)
                    suffix = os.path.relpath(filename)[len(w2k.case):]
                    scf(w2k.case, wopt, outfile=suffix)
                block.before_screen(drho, dene, occupation_stop, p, ordinary_measurement)
            elif not p['Ferro'] and joint_spin_search(w2k.case, p, wopt):
                # A joint search leaves both charge controls at m=0. Restore
                # the AFM number search on the newly generated final bands.
                # In relaxation the preceding FOR has just found mu on these
                # same bands, so STRFT can reuse it without repeating the search.
                Prepare_dmft2(dmfe, p, para, wopt, fh_info, 1, 'c')
            final_response_pass(fday, w2k, fh_info, dmfe, p, para, wopt, inl.matsubara)
            if block is not None:
                block.after_screen(p)

    if block is not None:
        relaxation.reset_mixer_history(w2k.case, block.directory.parent, 'screened measurement complete')
    # Final cleanup must obey response retention and preserve linked vector targets.
    cleanup_allowed = True
    try:
        keep_temporary = dmft2_step.request(w2k.case)['config'].get('keep_temporary_files', False)
        cleanup_allowed = not keep_temporary
        if cleanup_allowed and istep0 > 0:
            # Ordinary FOR may not need an extra final_response_pass, but its
            # successfully published response still needs the same cleanup.
            from response_cleanup import cleanup_response, cleanup_parent_vectors
            cleanup_response(w2k.case)
            cleanup_parent_vectors(w2k.case)
    except Exception as error:
        cleanup_allowed = False
        print('WARNING: final cleanup deferred: '+str(error), file=fh_info, flush=True)
    if cleanup_allowed:
        # Vector removal belongs to the guarded callbacks above. This legacy
        # list must not override keep_temporary_files or delete alias targets.
        toclean = glob.glob('dmft[1|2].error*')+(glob.glob('*.broyd*') if block is None else [])+glob.glob('dmft')+glob.glob('dmft2')+glob.glob('lapw1')+glob.glob('*.output1_*')+glob.glob('*.scf1_*')+glob.glob('lapw1_*.[def|error]')
        for f in toclean: os.remove(f)
        for filename in glob.glob('*'):
            # Preserve the split-vector maps, including an empty WIEN2k
            # per-rank map marking an idle worker. The producer replaces
            # this metadata with its next layout; vectors may live off-site.
            if filename.startswith('_processes_') or os.path.islink(filename) or '.vector' in filename:
                continue
            if os.path.isfile(filename) and os.stat(filename).st_size == 0:
                os.remove(filename)
