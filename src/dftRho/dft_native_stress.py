"""Publish native scalar LAPW2 ordinary stress in the fixed-input DFT convention.

WIEN's mixer combines the signed contributions DENS - CORE - VAL. The
fixed-input functional differentiates the whole discrete energy and partitions
its derivative differently. Keep the raw native valence rows for diagnostics
and replace VAL with the rows that give the exact total on assembly.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile

import numpy as np

from dmft2_step import entries, local_definition, replace_filenames
from dftRho.lapw_dft_vector import vector_parts
from dft_stress_step import INPUT_SUFFIXES, THREADS, print_screen_summary, run_step


def ledger_rows(text, part):
    rows = []
    for axis in range(1, 4):
        matches = re.findall(rf'^:STR_{part}{axis:03d}:\s*([^\n]+)', text, re.M)
        if not matches:
            raise ValueError(f'missing :STR_{part}{axis:03d} in native SCF')
        rows.append([float(x) for x in matches[-1].split()[:3]])
    data = np.array(rows)
    if data.shape != (3, 3) or not np.isfinite(data).all():
        raise ValueError(f'invalid native {part} stress')
    return data


def update_valence(text, target, density, core):
    """Replace exactly one active block. Reapplying must not double a correction."""
    target = np.asarray(target, float)
    if target.shape != (3, 3) or not np.isfinite(target).all():
        raise ValueError('invalid fixed-input stress')
    previous = ledger_rows(text, 'VAL')
    frozen = previous if ':STR_FROZEN_VAL001:' not in text else ledger_rows(text, 'FROZEN_VAL')
    # Native k-point SUMPARA can preserve more than one partial block.
    # MIXER reads this file linearly; publish precisely one active set.
    text = re.sub(r'^:(?:STR_(?:FROZEN_)?VAL\d{3}|DFT_FIXED_INPUT_LAPW2):.*\n?', '', text, flags=re.M)
    text = text.rstrip('\n') + '\n\n:DFT_FIXED_INPUT_LAPW2: fixed transported density and fixed IN1 reference EF\n'
    for label, matrix in [('FROZEN_VAL', frozen), ('VAL', density - core - target)]:
        for i, row in enumerate(matrix, 1):
            text += f':STR_{label}{i:03d}:  ' + ''.join(f'{x:20.12f}' for x in row) + '\n'
    return text


def native_parts(directory, units, split):
    """Find the vector sets actually used; parallel WIEN .processes records shard IDs."""
    from lapw_response_kpool import klist_records

    base = directory / units[10]
    klist = directory / units[4]
    if not split or base.name.endswith('_x'):
        return vector_parts(base, directory, klist)
    process_map = directory / '.processes'
    if not process_map.is_file():
        # WIEN lapw1para takes the sequential branch for a single vector.
        return vector_parts(base, directory, klist)
    ranks = [int(m[1]) for m in re.finditer(r'^\s*(\d+)\s*:', process_map.read_text(), re.M)]
    if not ranks:
        return vector_parts(base, directory, klist)
    full, width, _ = klist_records(klist)
    result, combined = [], []
    for rank in sorted(ranks):
        part_def = directory / f'lapw1_{rank}.def'
        unit = entries(part_def.read_text())
        rows, shard_width, _ = klist_records(directory / unit[4])
        if width != shard_width:
            raise ValueError('native split k lists use different layouts')
        combined += rows
        result.append((directory / unit[10], len(rows)))
    # WIEN writes a variable E-window suffix on the first line of each k list.
    # Compare the name, coordinates, denominator and integration weight.
    if [x[:width] for x in combined] != [x[:width] for x in full]:
        raise ValueError('native split k lists differ from the SCF k list')
    return result


def atomic_text(target, text):
    with tempfile.NamedTemporaryFile('w', dir=target.parent, delete=False) as out:
        staged = Path(out.name)
        try:
            out.write(text)
            out.flush()
            if target.exists():
                shutil.copymode(target, staged)
            staged.replace(target)
        finally:
            staged.unlink(missing_ok=True)


def publish(case, directory, root, wien_root, *, split=False):
    """Run between LAPW2 and MIXER, using the potentials that produced the vectors."""
    from dftPot.dftpot_geometry import unsupported_in0
    from response_mpi import resolve_launches

    d = Path(directory).resolve()
    def prefix(suffix):
        return d / (case + '.' + suffix)
    # Some Fortran STOP statements return zero after writing the WIEN error
    # file. In that case the previous SCF2 must never be promoted.
    error = d / 'lapw2.error'
    if error.is_file() and error.stat().st_size:
        raise RuntimeError(f'native LAPW2 reported a failure in {error}')
    definition = d / 'lapw1.def'
    original = definition.read_text()
    units = entries(original)
    complex_case = units[5].endswith('.in1c')
    band_file = prefix('in1c' if complex_case else 'in1')
    if (d / units[20]).resolve() != prefix('struct').resolve() or (d / units[5]).resolve() != band_file.resolve():
        raise ValueError('LAPW1 definition refers to a different case')
    input2 = prefix('in2c' if complex_case else 'in2').read_text().splitlines()
    if input2[0].split()[0].upper() not in ('STR', 'STRF'):
        return
    reason = unsupported_in0(prefix('in0').read_text().splitlines())
    if input2[2].split()[0].upper() != 'TEMPS':
        reason = 'occupation mode ' + input2[2].split()[0]
    elif not (15 in units and 17 in units or set(units) == {4, 5, 6, 10, 11, 18, 19, 20, 21, 55, 71}):
        reason = 'unrecognized LAPW1 radial convention'
    if reason:
        info = f'LAPW2 STR uses native frozen augmentation for {reason}'
        print(info)
        prefix('output2_response').write_text(info + '\n')
        return
    solver = 'wien2k24' if 15 in units else 'dftKS'
    scf0 = prefix('scf0').read_text()
    density = ledger_rows(scf0, 'DENS')
    fft = re.search(r'^:IFFT\s*:\s*FFT-parameters:\s*(\d+)\s+(\d+)\s+(\d+)', scf0, re.M)
    if fft is None:
        raise ValueError('LAPW0 FFT dimensions missing from case.scf0')
    scf2 = prefix('scf2')
    initial = scf2.read_text()
    ledger_rows(initial, 'VAL')
    env = os.environ | THREADS | {'WIENROOT': str(wien_root)}
    parts = native_parts(d, units, split)
    with tempfile.TemporaryDirectory(prefix=f'.{case}.lapw2-stress-', dir=d) as work:
        snapshot = Path(work)
        for suffix in INPUT_SUFFIXES + ('scf1', 'scf2', 'clmval'):
            source = prefix(suffix)
            if suffix == 'clmsum':
                saved = prefix('lapw0_input_clmsum')
                if saved.is_file() and saved.stat().st_mtime_ns >= prefix('scf0').stat().st_mtime_ns:
                    source = saved
                elif source.stat().st_mtime_ns > prefix('scf0').stat().st_mtime_ns and prefix('clmsum_old').is_file():
                    # Older native runs leave their last pre-MIXER density here.
                    source = prefix('clmsum_old')
            elif source == band_file:
                saved = prefix('lapw1_input_' + suffix)
                if saved.is_file() and saved.stat().st_mtime_ns >= prefix('scf1').stat().st_mtime_ns:
                    source = saved
            if source.is_file():
                (snapshot / (case + '.' + suffix)).symlink_to(source.resolve())
        if not (snapshot / (case + '.inc')).is_file():
            raise ValueError('native fixed-input stress requires case.inc for the current core')
        klist = snapshot / (case + '.klist')
        klist.unlink(missing_ok=True)
        klist.symlink_to((d / units[4]).resolve())
        vector = case + '.vector'
        if len(parts) == 1:
            (snapshot / vector).symlink_to(parts[0][0].resolve())
        else:
            first, assignments = 0, []
            for index, (part, count) in enumerate(parts):
                name = f'{vector}_{index}'
                (snapshot / name).symlink_to(part.resolve())
                assignments.append(f'{index} {count} {first} {name}\n')
                first += count
            (snapshot / '_processes_').write_text(''.join(assignments))
            vector += '_x'
        rebased = replace_filenames(local_definition(original), {4: klist.name, 10: vector})
        (snapshot / 'lapw1.def').write_text(rebased)
        (snapshot / 'preparation.json').write_text(json.dumps(dict(
            electronic_model='dft', matrix_quadrature=solver, ordinary_dft_fft=list(map(int, fft.groups())))))
        # LCORE normally follows LAPW2. Evaluate it privately at this very VSP so
        # the ledger closes even on the first charge iteration or after a restart.
        # All large inputs are read in place while the synchronous x step owns
        # the case. Catch external replacement or edits before publishing.
        inputs = {p.resolve(): p.stat() for p in snapshot.iterdir() if p.is_symlink()}
        log = prefix('output2_response')
        run_step([str(wien_root/'x'), '-f', case, 'lcore'], snapshot, log, env=env)
        core = ledger_rows((snapshot/(case+'.scfc')).read_text(), 'CORE')
        command = [sys.executable, str(root/'lapw_total_stress_driver.py'), '--snapshot', str(snapshot),
                   '--case', case, '--fixed-input-stress', '--library', str(root/'liblapw_response.so'),
                   '--output', str(snapshot/'result')]
        mpi_file = d / 'mpi_prefix.dat'
        if mpi_file.is_file():
            mpi, _ = resolve_launches(mpi_file.read_text().splitlines()[0].strip(), {}, analytic=True)
            if mpi:
                command = mpi + command + ['--mpi']
        run_step(command, snapshot, log, env=env)
        report = json.loads((snapshot / 'result/report.json').read_text())
        if not (report.get('stress_ready') is True and report.get('full_tensor_within_symmetry') is True):
            raise RuntimeError('ordinary DFT solver did not return a complete tensor')
        for path, before in inputs.items():
            after = path.stat()
            if (before.st_ino, before.st_size, before.st_mtime_ns) != (after.st_ino, after.st_size, after.st_mtime_ns):
                raise RuntimeError(f'native LAPW input changed during stress calculation: {path}')
        if scf2.read_text() != initial:
            raise RuntimeError('native SCF2 changed while fixed-input stress was computed')
        atomic_text(scf2, update_valence(initial, report['stress_Ry_Bohr3'], density, core))
        with log.open('a') as out:
            from contextlib import redirect_stdout
            with redirect_stdout(out):
                print_screen_summary(dict(fixed_input_GPa=report['stress_GPa'],
                                          compression_pressure_GPa=report['compression_pressure_GPa']))
