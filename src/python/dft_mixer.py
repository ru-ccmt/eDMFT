"""Pass separate charge and ionic controls to the unmodified WIEN2k 24 mixer."""
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory


def _native_step(run, executable, definition):
    """Fortran STOP on an input error can exit with status zero.

    Both workers place their error flag next to the definition. Publish it with
    the usual basename, so a failed run remains diagnosable after cleanup.
    """
    flag = definition.with_suffix('.error')
    public = Path(flag.name)
    try:
        run([executable, definition])
    finally:
        if flag.is_file():
            shutil.copyfile(flag, public)
    if not flag.is_file():
        raise RuntimeError(f'{executable.name} did not write its completion flag')
    if flag.stat().st_size:
        raise RuntimeError(f'{executable.name} reported an error; see {public}')


def stock_atomic_mixer(case, wien, run):
    """Use WIEN's own definitions and keep its normal case files and history.

    In MSR1a, stock MIXER finds its ionic controls by uppercasing the last
    character of the unit-5 filename. With case.inm that collides on macOS.
    Give unit 5 a scratch name ending in 'a'. Both the stock and the patched
    mixer can then address the ionic controls without opening the charge input.
    """
    charge = Path(case + '.inm')
    ionic = Path(case + '.inMx')
    legacy = Path(case + '.inM')
    if not ionic.is_file() and legacy.is_file() and not legacy.samefile(charge):
        ionic = legacy
    with TemporaryDirectory(prefix='.edmft-mixer-', dir='.') as name:
        tmp = Path(name)
        if not ionic.is_file() or not ionic.stat().st_size:
            # PAIRHESS computes the actual symmetry constraints from STRUCT.
            # Redirect its output to case.inMx, even when stock x uses case.inM.
            # Generating the definition in isolation also avoids an x script
            # interpreting case.inm as case.inM on a case-insensitive volume.
            pair = tmp/'pairhess.def'
            generated = tmp / 'generated.inMx'
            units = [(5, generated, 'unknown'), (6, case+'.outputpair', 'unknown'),
                     (10, case+'.inpair', 'unknown'), (20, case+'.struct', 'old'),
                     (21, case+'.inM_st', 'unknown'), (22, case+'.hess', 'unknown')]
            pair.write_text(''.join(f"{u},'{path}','{mode}','formatted',0\n" for u,path,mode in units))
            _native_step(run, wien/'pairhess', pair)
            if not generated.is_file() or not generated.stat().st_size:
                raise ValueError('PAIRHESS completed without writing ionic controls')
            generated.replace(ionic)
        if not ionic.is_file() or ionic.stat().st_size == 0:
            raise ValueError(f'Missing ionic mixing controls: {ionic}')
        # Stock x also saves case.struct_old when the active mode moves atoms.
        run([wien/'x', 'mixer', '-d', '-f', case])
        original = Path('mixer.def').read_text()
        local_charge = tmp/'case.ina'
        shutil.copy2(charge, local_charge)
        shutil.copy2(ionic, tmp/'case.inM')
        shutil.copy2(ionic, tmp/'case.inMx')
        definition, count = re.subn(r"(?m)^(\s*5\s*,\s*)'[^']+'",
                                     lambda m: m[1] + f"'{local_charge}'", original)
        if count != 1:
            raise ValueError('expected one charge-control record in mixer.def')
        private_def = tmp/'mixer.def'
        private_def.write_text(definition)
        _native_step(run, wien/'mixer', private_def)
