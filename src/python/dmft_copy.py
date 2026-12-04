#!/usr/bin/env python3
"""Copy an initialized WIEN2k/eDMFT case into the current directory."""
import argparse
import os
from pathlib import Path
import re
import shutil
import sys
import tarfile
import tempfile


DFT_SUFFIXES = ('.struct', '.in0', '.clmsum', '.clmsum_old', '.inm', '.inMx',
                '.clmup', '.clmdn', '.in1', '.in1c', '.klist', '.inso', '.in2c',
                '.in2', '.kgen', '.inc', '.scf2', '.incup', '.incdn')
DMFT_FILES = ('params.dat', 'EF.dat', 'sig.inp', 'Sigma.000', 'projectorw.dat',
              'Eorb_imp.dat', 'SOlapm.dat')
DMFT_SUFFIXES = ('.indmfl', '.indmfldn', '.indmfi')
RELAX_SUFFIXES = ('.stress_response.json', '.inpair', '.in0_grr', '.rotlm',
                  '.indmf', '.scf2dn')
IMPURITY_FILES = {
    'PARAMS', 'PARAMS.oca', 'Trans.dat', 'Eimp.inp', 'Delta.imp', 'Delta.inp',
    'Glatt.imp', 'Gf.out', 'Sig.out', 'sig.out', 'Eorb.dat', 'Probability.dat',
    'PPSigma.0', 'Sindex.dat', 'sampled_data', 'Sigma.000', 'Ac.inp', 'sig.inp',
    'Aloc.imp', 'gloc.out',
}


def impurity_files(directory):
    """Current solver data, including custom file names recorded by the solver."""
    names = set(IMPURITY_FILES)
    for param_file in ('PARAMS', 'PARAMS.oca'):
        path = directory / param_file
        if path.is_file():
            for line in path.read_text().splitlines():
                # CTQMC writes whitespace records, Bold writes commented JSON.
                match = re.match(r"""\s*["']?(\w+)["']?[:=\s]+["']?([^\s,#"']+)""", line)
                if match:
                    key, value = match.groups()
                    if key == 'PPSig':
                        names.add(value + '0')
                    elif key in ('cix', 'Delta', 'Gf', 'Sig', 'fGf', 'fSig',
                                 'Ac', 'AlocOut', 'SigOut', 'sig', 'gloc'):
                        names.add(value)
    files = sorted(p for p in directory.iterdir() if p.is_file())
    live = [p for p in files if re.fullmatch(r'status\.[0-9]+', p.name) and p.stat().st_size]
    if not live:
        names.update(('status_1.tgz', 'status_2.tgz'))
    selected = {p for p in files if p.name in names or p.suffix == '.cix'}
    for name in names:
        path = Path(name)
        if path.parent != Path('.') and not path.is_absolute() and '..' not in path.parts:
            if (directory / path).is_file():
                selected.add(directory / path)
    return sorted(selected.union(live))


def copy(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    print('Copying ...', source, 'to', target)
    shutil.copy2(source, target)


def archived_impurities(seed, directory):
    """Recover a submission seed without following archive links or external paths."""
    with tarfile.open(seed, 'r:gz') as archive:
        for member in archive:
            name = Path(member.name)
            if name == Path('.') and member.isdir():
                continue
            if not name.parts or not re.fullmatch(r'imp\.[0-9]+', name.parts[0]) or '..' in name.parts:
                raise ValueError(f'unexpected path {member.name!r} in {seed}')
            if member.isdir():
                continue
            if not member.isfile() or len(name.parts) < 2:
                raise ValueError(f'expected a regular impurity file in {seed}: {member.name}')
            path = directory / name
            path.parent.mkdir(parents=True, exist_ok=True)
            with archive.extractfile(member) as src, path.open('xb') as out:
                shutil.copyfileobj(src, out)


def copy_relax_impurities(source, directories):
    # Build the node archive from exactly the files selected for this copy.
    # RUPC stages regular files; its job script extracts this archive in scratch.
    seed = Path('seed_impurity.tgz')
    files = [f for directory in directories for f in impurity_files(directory)]
    if not files and (source / seed).is_file():
        with tempfile.TemporaryDirectory() as tmp:
            unpacked = Path(tmp)
            archived_impurities(source / seed, unpacked)
            copy_relax_impurities(unpacked, sorted(unpacked.iterdir()))
        return
    selected = {f.relative_to(source) for f in files}
    # Never let older live checkpoints silently override a copied archive on
    # a retry or let an old impurity problem enter the new run.
    for directory in Path.cwd().glob('imp.*'):
        if not re.fullmatch(r'imp\.[0-9]+', directory.name) or not directory.is_dir():
            continue
        for existing in impurity_files(directory):
            if existing.relative_to(Path.cwd()) not in selected:
                raise ValueError(f'unrelated restart file {existing}; copy into a fresh directory')
    if not files:
        if seed.exists():
            raise ValueError(f'{seed} is from an earlier copy; use a fresh destination')
        return
    with tempfile.NamedTemporaryFile(dir='.', prefix='.impurity-seed-', delete=False) as stream:
        temporary = Path(stream.name)
    try:
        with tarfile.open(temporary, 'w:gz', compresslevel=1, dereference=True) as archive:
            for f in files:
                target = f.relative_to(source)
                if target.is_symlink() or any(parent.is_symlink() for parent in target.parents):
                    raise ValueError(f'cannot update linked restart destination {target}')
                if target.exists() and target.name not in os.listdir(target.parent):
                    raise ValueError(f'the destination filesystem cannot distinguish the spelling of {target}')
                copy(f, target)
                archive.add(target, arcname=target.as_posix(), recursive=False)
        os.replace(temporary, seed)
    finally:
        if temporary.exists():
            temporary.unlink()
    print(f'Prepared {seed} with {len(files)} impurity restart files.')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
        epilog='Example: from a new calculation directory, dmft_copy.py --relax ../converged')
    parser.add_argument('source', type=Path, help='directory containing the calculation to copy')
    group = parser.add_mutually_exclusive_group()
    for opt, help_text in [('-l', 'DFT files only'), ('-d', 'eDMFT files only'),
                           ('-a', 'ordinary DFT and eDMFT files (default)'),
                           ('--relax', 'start a new relaxation from converged electronic and impurity data')]:
        group.add_argument(opt, dest='mode', action='store_const', const=opt, help=help_text)
    if argv is None:
        argv = sys.argv[1:]
    if not argv:
        parser.print_help()
        return
    args = parser.parse_args(argv)
    source = args.source.expanduser().resolve()
    if not source.is_dir() or source == Path.cwd():
        parser.error('specify a source directory different from the current directory')
    structures = list(source.glob('*.struct'))
    if not structures:
        parser.error(f'no .struct file in {source}')
    if args.mode == '--relax' and len(structures) > 1:
        canonical = source / (source.name + '.struct')
        if canonical not in structures:
            parser.error(f'multiple .struct files in {source}; the active case is ambiguous')
        structures = [canonical]
    case = structures[0].stem
    print('case=', case)
    directories = sorted(p for p in source.glob('imp.*') if p.is_dir())
    if args.mode == '--relax':
        required = [case + ext for ext in ('.in0', '.inm', '.klist', '.indmfl', '.indmfi')]
        required += ['params.dat', 'sig.inp']
        missing = [name for name in required if not (source / name).is_file() or not (source / name).stat().st_size]
        for alternatives in (('.clmsum', '.clmsum_old'), ('.in1', '.in1c'), ('.in2', '.in2c')):
            if not any((source / (case + ext)).is_file() and (source / (case + ext)).stat().st_size
                       for ext in alternatives):
                missing.append(' or '.join(case + ext for ext in alternatives))
        if missing:
            parser.error('missing converged restart inputs: ' + ', '.join(missing))
        copy_relax_impurities(source, [p for p in directories if re.fullmatch(r'imp\.[0-9]+', p.name)])

    if args.mode != '-d':
        for ext in DFT_SUFFIXES:
            target = Path(case + ext)
            f = source / target
            if args.mode == '--relax' and ext == '.clmsum' and not (f.is_file() and f.stat().st_size):
                f = source / (case + '.clmsum_old')
            if ext == '.inMx' and not f.exists():
                # On a case-insensitive filesystem .inM may just be .inm.
                legacy, charge = source / (case + '.inM'), source / (case + '.inm')
                if legacy.is_file() and not (charge.exists() and legacy.samefile(charge)):
                    f = legacy
            if f.is_file():
                copy(f, target)
    if args.mode == '-l':
        return
    files = [source / name for name in DMFT_FILES]
    files += [source / (case + ext) for ext in DMFT_SUFFIXES]
    files += sorted(source.glob('sfx.*'))
    if args.mode == '--relax':
        files += [source / (case + ext) for ext in RELAX_SUFFIXES]
        # SJoin can use these current lattice files if runGF is disabled.
        lattice_file = re.compile(re.escape(case) + r'\.(?:gc|dlt|Eimp)[0-9]+(?:dn)?$')
        files += [p for p in sorted(source.glob(case + '.*')) if lattice_file.fullmatch(p.name)]
        if not (source / 'projectorw.dat').is_file():
            files.append(source / (case + '.vsp'))
        files.append(source / 'Edc.dat')
        files.extend(source / name for name in ('PPSigma.0', 'sampled_data', 'Sindex.dat'))
        files.extend(p for p in sorted(source.glob('status.*')) if re.fullmatch(r'status\.[0-9]+', p.name))
    for f in files:
        if f.is_file():
            copy(f, Path(f.name))
    if args.mode == '--relax':
        print('Set relax=True and the desired relax_pressure (GPa) in the copied params.dat.')
    else:
        for directory in directories:
            f = directory / 'PPSigma.0'
            if f.is_file():
                copy(f, Path(directory.name) / f.name)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, tarfile.TarError) as error:
        sys.exit(str(error))
