#!/usr/bin/env python3
"""Compute final ordinary or screened DFT measurements from a converged WIEN iteration.

Native x records the density, geometry and band input used by LAPW0/LAPW1.
The independent field path saves the input density as clmsum_old. Screened
measurements replay that iteration and differentiate its Mermin charge map.
For native MSR1a, the corrected forces enter the SCF ledger before MIXER
moves the atoms. Fixed-position measurements are published after convergence.
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import uuid

import numpy as np

from dmft2_step import entries, local_definition
from dftRho.lapw_dft_fermi import native_temperature
from response_mpi import resolve_launches

INPUT_SUFFIXES = (
    'struct', 'in0', 'in1', 'in1c', 'in2', 'in2c', 'inc', 'inm',
    'klist', 'kgen', 'rotlm', 'clmsum', 'vsp', 'vns',
)
THREADS = dict(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               VECLIB_MAXIMUM_THREADS='1', MKL_NUM_THREADS='1')


def digest(path):
    # Split vectors can be gigabytes. Keep fingerprint memory independent of their size.
    result = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024**2), b''):
            result.update(block)
    return result.hexdigest()


def in2_mode(path):
    return path.read_text().splitlines()[0].split()[0].upper()


def native_stress(text):
    rows = []
    for i in range(1, 4):
        found = re.findall(r'^:STRESS_GPa%03d:\s*(.*)$' % i, text, re.M)
        if not found:
            raise ValueError('native mixer stress row is missing')
        rows.append([float(x) for x in found[-1].split()[:3]])
    return np.array(rows)


def publication(report, reference_id, native):
    ry = np.asarray(report['stress_Ry_Bohr3'], float)
    gpa = np.asarray(report['stress_GPa'], float)
    if ry.shape != (3, 3) or gpa.shape != (3, 3) or not np.all(np.isfinite(gpa)):
        raise ValueError('response did not supply a finite 3x3 stress tensor')
    if not np.allclose(gpa, gpa.T, rtol=0, atol=1e-8):
        raise ValueError('response stress tensor is not symmetric')
    pressure = float(np.trace(gpa) / 3)
    fixed = report.get('stress_approximation') == 'fixed-input'
    tag = 'DFT_FIXED_INPUT_STRESS' if fixed else 'DFT_STRESS_RESPONSE'
    label = 'fixed-input' if fixed else 'screened'
    lines = [f'\n:{tag}: {reference_id} final {label} DFT stress\n']
    lines.extend(':STRESS_RY%03d:' % i + ''.join('%20.10f' % x for x in row) + '\n'
                 for i, row in enumerate(ry, 1))
    lines.extend(':STRESS_GPa%03d:' % i + ''.join('%16.5f' % x for x in row)
                 + '   total\n' for i, row in enumerate(gpa, 1))
    lines.append(':PRESSURE: %18.5f GPa     total\n' % pressure)
    lines.append(f':{tag}_END: final-only publication\n')
    values = dict(native_GPa=None if native is None else native.tolist(),
                  correction_GPa=None if native is None else (gpa-native).tolist(),
                  pressure_GPa=pressure, compression_pressure_GPa=-pressure)
    values['fixed_input_GPa' if fixed else 'screened_GPa'] = gpa.tolist()
    return ''.join(lines), values


def run_step(command, cwd, log, *, env):
    with log.open('w') as stream:
        result = subprocess.run(command, cwd=cwd, env=env, stdout=stream,
                                stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f'{shlex.join(command)} failed; see {log}')


def native_cycle_inputs(directory, case, complex_case):
    """Snapshots staged before LAPW0/1 and committed by x only after success."""
    suffix = 'in1c' if complex_case else 'in1'
    result = {}
    for name, captured, output in (
        ('clmsum', 'lapw0_input_clmsum', 'scf0'),
        ('struct', 'lapw0_input_struct', 'scf0'),
        (suffix, 'lapw1_input_' + suffix, 'scf1'),
    ):
        path = directory / (case + '.' + captured)
        ledger = directory / (case + '.' + output)
        if not path.is_file() or path.stat().st_mtime_ns < ledger.stat().st_mtime_ns:
            raise ValueError(f'missing or stale {path.name}; rerun the screened cycle with the patched native x')
        result[name] = path
    if result['struct'].read_bytes() != (directory / (case+'.struct')).read_bytes():
        raise RuntimeError("the geometry has moved since LAPW0 evaluated the screened measurement")
    return result


def capture_inputs(directory, snapshot, case, complex_case, fixed, band_input, native_inputs=None):
    """Freeze the pre-mixer inputs. Ordinary stress also needs the last scalar eigensolution."""
    old_charge = directory/(case+'.clmsum_old')
    definition = directory/'lapw1.def'
    snapshot.mkdir()
    fingerprints = {}
    identities = {}

    def capture(source, name):
        # Hash the bytes actually captured. Verify all live sources once more
        # before publishing, including vector shards stored outside the case.
        shutil.copy2(source, snapshot/name)
        identities[name] = digest(snapshot/name)
        fingerprints[source] = identities[name]

    for suffix in INPUT_SUFFIXES:
        source = old_charge if suffix == 'clmsum' else directory/(case+'.'+suffix)
        if fixed and suffix in ('vsp', 'vns'):
            source = directory/(case+'.'+suffix+'_old')
            if not source.is_file():
                raise FileNotFoundError(f'missing pre-mixer LAPW1 potential: {source}')
        if native_inputs and suffix in native_inputs:
            source = native_inputs[suffix]
            if suffix in ('in1','in1c') and band_input and Path(band_input).read_bytes() != source.read_bytes():
                raise ValueError('supplied band input differs from the native LAPW1 snapshot')
        elif suffix == ('in1c' if complex_case else 'in1') and band_input:
            source = Path(band_input).resolve()
        if source.is_file():
            capture(source, case+'.'+suffix)
    if native_inputs:
        # Publication still belongs to the live structure, even though the
        # recorded LAPW0 geometry is the structure copied into the snapshot.
        fingerprints[directory/(case+'.struct')] = identities[case+'.struct']
    definition_bytes = definition.read_bytes()
    definition_text = definition_bytes.decode()
    fingerprints[definition] = hashlib.sha256(definition_bytes).hexdigest()
    local_def = local_definition(definition_text)
    if fixed:
        from dftRho.lapw_dft_vector import vector_parts
        from dmft2_step import replace_filenames
        units = entries(definition_text)
        klist = directory/units[4]
        process_map = directory/'_processes_'
        if units[10].endswith('_x') and process_map.is_file():
            fingerprints[process_map] = digest(process_map)
        parts = vector_parts(directory/units[10], directory, klist)
        capture(klist, case+'.klist')
        for suffix in ('scf2', 'scf1', 'clmval', 'clmcor'):
            capture(directory/(case+'.'+suffix), case+'.'+suffix)
        vector = case+'.vector'
        # Keep the actual LAPW1 range map, rebased to private filenames.
        # One rank can also produce an unsuffixed vector for a DEF ending in _x.
        if len(parts) == 1 and parts[0][1] is None:
            capture(parts[0][0], vector)
        else:
            first = 0
            rows = []
            for rank, (part, count) in enumerate(parts):
                name = f'{vector}_{rank}'
                capture(part, name)
                rows.append(f'{rank} {count} {first} {name}\n')
                first += count
            (snapshot/'_processes_').write_text(''.join(rows))
            vector += '_x'
        local_def = replace_filenames(local_def, {4: case+'.klist', 10: vector})
    (snapshot/'lapw1.def').write_text(local_def)
    identities['lapw1.def'] = digest(snapshot/'lapw1.def')
    if (snapshot/'_processes_').is_file():
        identities['_processes_'] = digest(snapshot/'_processes_')
    reference_id = hashlib.sha256(json.dumps(identities, sort_keys=True).encode()).hexdigest()
    return fingerprints, reference_id


def prepare_screened(case, root, wien_root, directory, field_backend, fields, complex_case,
                     snapshot, work, mpi, native_mpi, env):
    """Replay the converged iteration with the band, field and core exports for the adjoint."""
    solver = 'lapw1c' if complex_case else 'lapw1'
    config = dict(case=case, electronic_model='dft', reference=str(snapshot),
                  workspace=str(work/'central'), wien_root=str(wien_root),
                  field_backend=field_backend, lapw1_definition=str(snapshot/'lapw1.def'),
                  lapw1_mpi=mpi, native_mpi=native_mpi)
    library = root/'liblapw_response.so'
    if field_backend == 'edmft':
        # The band matrices must be generated by the solver defining this basis.
        # Stock LCORE supplies CLMCOR. eDMFT reconstructs its response from VSP.
        band, core = root/solver, wien_root/'lcore'
        config.update(field_library=str(library), field_fft=list(map(int, fields.groups())))
        workers = [band, core]
    else:
        band, core, pot = root/(solver+'_response'), root/'lcore_response', root/'lapw0_response'
        config['lapw0_worker'] = str(pot)
        workers = [band, core, pot]
    config.update(lapw1_worker=str(band), lcore_worker=str(core))
    for path in [*workers, library, wien_root/'x']:
        if not path.is_file():
            raise FileNotFoundError(path)
    (work/'prepare.json').write_text(json.dumps(config, indent=2)+'\n')
    prepare = [sys.executable, str(root/'lapw_response_prepare.py'), str(work/'prepare.json')]
    run_step(prepare, directory, work/'prepare.log', env=env)


def execute(case, *, root, wien_root, directory=Path('.'), field_backend='auto',
            band_input=None, report_copy=None, before_mixer=False, previous_force=False,
            mode=None, run_id=None):
    """Hold one case-wide lock through measurement, publication and cleanup."""
    if not re.fullmatch(r'[A-Za-z0-9_.+-]+', case):
        raise ValueError('invalid WIEN case name')
    directory = Path(directory).resolve()
    base = directory/(case+'.dft_response_runs')
    base.mkdir(exist_ok=True)
    fd = os.open(base, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f'a DFT measurement is already using {base}') from exc
        if before_mixer or previous_force:
            if not run_id or mode not in ('FORT', 'STRFT') or field_backend != 'wien2k':
                raise ValueError("native atomic MIXER requires FORT or STRFT and a relaxation run ID")
        if previous_force:
            from dft_mixer_response import apply_previous
            return apply_previous(case, directory, base/'current', run_id)
        owner = base/'current'/'.response-workspace.json'
        previous = owner.read_bytes() if owner.is_file() else None
        try:
            return _measure(case, root=root, wien_root=wien_root, directory=directory,
                            field_backend=field_backend, band_input=band_input, report_copy=report_copy,
                            before_mixer=before_mixer, requested=mode, run_id=run_id)
        except Exception as error:
            if owner.is_file() and owner.read_bytes() != previous:
                from stress_response_summary import progress
                progress(directory/(case+'.output2_response'), f'FAILED: {error}')
            raise
    finally:
        os.close(fd)


def _measure(case, *, root, wien_root, directory, field_backend, band_input, report_copy,
             before_mixer, requested, run_id):
    from response_cleanup import prepare_workspace
    from stress_response_summary import progress
    definition = directory/'lapw1.def'
    if not definition.is_file():
        raise ValueError('missing last-iteration lapw1.def')
    complex_case = entries(definition.read_text())[5].endswith('.in1c')
    in2 = directory / (case + ('.in2c' if complex_case else '.in2'))
    mode = in2_mode(in2)
    if requested and requested != mode:
        raise ValueError(f"requested {requested}, but active {in2.name} specifies {mode}")
    scf0 = directory/(case+'.scf0')
    fields = re.search(r'^:DFTPOT: FFT (\d+) (\d+) (\d+)$', scf0.read_text(), re.M) if scf0.is_file() else None
    native_temperature(in2)
    # The isolated screened preparation reads its own native occupations.
    # No merged live .weight file is required for split WIEN2k k points.
    if field_backend == 'auto':
        field_backend = 'edmft' if fields else 'wien2k'
    if bool(fields) != (field_backend == 'edmft'):
        raise ValueError('screened field backend must match the final charge iteration')
    allowed = ('STR', 'STRF', 'FORT', 'STRT', 'STRFT') if fields else ('FORT', 'STRT', 'STRFT')
    if mode not in allowed:
        raise ValueError(f'{field_backend} final DFT measurement requires one of {allowed} in case.in2[c]')
    fixed = mode in ('STR', 'STRF')
    tensor = mode != 'FORT'
    with_forces = mode in ('FORT', 'STRFT')
    if tensor and in2_mode(directory / (case+'.in0')) != 'STR':
        raise ValueError('DFT stress requires STR in case.in0')
    if not fields and any((directory/(case+ext)).is_file() and (directory/(case+ext)).stat().st_size
                          for ext in ('.inso', '.clmup', '.clmdn', '.incup', '.incdn')):
        raise ValueError('native screened DFT requires scalar, spin-unpolarized bands and core')
    native_inputs = native_cycle_inputs(directory, case, complex_case) if not fields else None
    old_charge = (native_inputs['clmsum'] if native_inputs else directory / (case+'.clmsum_old'))
    if not old_charge.is_file():
        raise ValueError('missing pre-mixer case.clmsum_old for the final LAPW snapshot')
    scfm = directory / (case+'.scfm')
    scf = directory / (case+'.scf')
    if not scf.is_file() or (not before_mixer and not scfm.is_file()):
        raise ValueError('MIXER must finish before the final response')
    if not before_mixer and re.search(r'^:DFT_(STRESS_RESPONSE|FIXED_INPUT_STRESS|FORCE_RESPONSE):', scfm.read_text(), re.M):
        raise ValueError('this final DFT iteration already has a response measurement')
    native = None
    if before_mixer:
        from dft_mixer_response import current_iteration
        ledger, end = current_iteration(scf, scf0)
        if tensor:
            from stress_response_publish import mixer_accumulator
            from stress_response_adjoint import RY_BOHR3_TO_GPA
            native = -mixer_accumulator(ledger) * RY_BOHR3_TO_GPA
    elif tensor and not fields:
        native = native_stress(scfm.read_text())
    work = prepare_workspace(case, directory, {}, uuid.uuid4().hex, dft=True)
    for name in ('force_predictor.json', 'measured.struct'):
        (work/name).unlink(missing_ok=True)
    summary_path = directory/(case+'.output2_response')
    summary_path.write_text(f'DFT measurement ({mode})\nWork area: {work}\n')
    snapshot = work/'reference'
    mixer_hash = None if before_mixer else digest(scfm)
    fingerprints, reference_id = capture_inputs(directory, snapshot, case, complex_case, fixed, band_input, native_inputs)
    prefix_file = directory/'mpi_prefix.dat'
    prefix = prefix_file.read_text().splitlines()[0].strip() if prefix_file.is_file() else ''
    mpi, native_mpi = resolve_launches(prefix, {}, analytic=True)
    env = os.environ | THREADS
    if fixed:
        progress(summary_path, 'Using final LAPW1 vectors, occupations and pre-mixer potential for ordinary DFT stress')
        metadata = dict(electronic_model='dft', matrix_quadrature='dftKS',
                        ordinary_dft_fft=list(map(int, fields.groups())))
        (snapshot/'preparation.json').write_text(json.dumps(metadata, indent=2)+'\n')
        central = snapshot
    else:
        progress(summary_path, 'Preparing the central fields and band matrices for screened DFT response')
        prepare_screened(case, root, wien_root, directory, field_backend, fields, complex_case,
                         snapshot, work, mpi, native_mpi, env)
        central = work/'central'
    command = [sys.executable, str(root/'lapw_total_stress_driver.py'),
               '--snapshot', str(central), '--case', case,
               '--potential-core', str(central/'potential_core.npz'),
               '--progress-file', str(summary_path),
               '--library', str(root/'liblapw_response.so'),
               '--output', str(work/'total_stress')]
    if fixed:
        command.append('--fixed-input-stress')
    if not tensor:
        command.append('--adjoint-only')
    if with_forces:
        command.append('--atomic-forces')
    if mpi:
        command = mpi + command + ['--mpi']
    run_step(command, directory, work/'response.log', env=env)
    path = work/'total_stress/report.json'
    report = json.loads(path.read_text())
    ready = (report.get('stress_approximation') == 'fixed-input' and report.get('stress_ready') is True
             if fixed else report.get('converged') is True)
    if (not ready or report.get('diagnostic_only', False)
            or (tensor and report.get('full_tensor_within_symmetry') is not True)):
        raise RuntimeError('DFT measurement is incomplete; see '+str(path))
    for source, expected in fingerprints.items():
        if digest(source) != expected:
            raise RuntimeError(f'live WIEN input changed during response: {source}')
    if not before_mixer and digest(scfm) != mixer_hash:
        raise RuntimeError('MIXER output changed during the final DFT measurement')
    if tensor:
        correction, comparison = publication(report, reference_id, native)
    else:
        correction = f'\n:DFT_FORCE_RESPONSE: {reference_id} final screened DFT forces\n'
        comparison = {}
    if with_forces:
        from structure_relaxation import structure
        from dftRho.dft_force_result import screened_force_block
        sites = structure(directory/(case+'.struct'))
        forces, rows = screened_force_block(report, sites.nat)
        comparison['screened_force_mRy_Bohr'] = forces.tolist()
        correction += rows
        if not before_mixer:
            # At fixed positions, standard WIEN consumers (including Phonopy)
            # read the last complete FGL block in SCF. A moving MIXER generates
            # that block itself from the replacement FVA rows.
            from dft_mixer_response import native_force_output
            correction += native_force_output(sites, forces)
    if report_copy is not None:
        # A relaxation's geometry record must outlive reuse of 'current'.
        shutil.copyfile(path, report_copy)
    summary = dict(reference_id=reference_id, geometry_sha256=fingerprints[directory/(case+'.struct')], report=str(report_copy or path),
                   workspace=str(work), **comparison)
    (work/'comparison.json').write_text(json.dumps(summary, indent=2)+'\n')
    if before_mixer:
        from dft_mixer_response import append_to_iteration, save_predictor
        from stress_response_publish import force_replacement_rows, replacement_rows
        injection = force_replacement_rows(ledger, report['atomic_forces'], reference_id=reference_id)
        if tensor:
            injection += replacement_rows(ledger, report['stress_Ry_Bohr3'], reference_id=reference_id,
                                          functional='Mermin DFT')
        save_predictor(work, case, directory, snapshot, forces, ledger, reference_id, run_id, complex_case)
        # Only additive input rows belong here. MIXER itself emits the total
        # force and stress once and may then change the structure.
        append_to_iteration(scf, end, injection)
        progress(summary_path, 'Screened totals supplied to native MIXER at the measured geometry')
    else:
        with scfm.open('a') as stream:
            stream.write(correction)
        with scf.open('a') as stream:
            stream.write(correction)
    reference = report.get('reference_fermi_response') or {}
    adjoint = report.get('adjoint') or {}
    lines = [f'Final DFT measurement ({mode})', f'Work area: {work}', f'Analytic report: {path}']
    if native is not None:
        lines.append(f'Native mean tensile stress: {np.trace(native)/3:.8f} GPa')
    if tensor:
        label = 'Fixed-input' if fixed else 'Screened'
        lines.extend([f'{label} tensile stress tensor in GPa:',
                      np.array2string(np.asarray(report['stress_GPa']), precision=8),
                      f'{label} mean tensile stress: {comparison["pressure_GPa"]:.8f} GPa',
                      f'Pressure (positive compression): {comparison["compression_pressure_GPa"]:.8f} GPa',
                      f'Hydrostatic explicit derivative: {report["explicit_Ry"][0]:.12g} Ry'])
        if native is not None:
            lines.extend(['Tensor correction in GPa:',
                          np.array2string(np.asarray(comparison['correction_GPa']), precision=8)])
        if not fixed:
            lines.append(f'Hydrostatic induced derivative: {report["induced_Ry"][0]:.12g} Ry')
    if reference:
        lines.extend([f'IN1 reference EF: {reference["in1_reference_Ry"]:.12g} Ry',
                      f'EF-relative radial channels: {len(reference.get("radial_slots", []))}'])
    if adjoint:
        lines.append(f'Adjoint residual: {adjoint["residual_norm"]:.6g}')
    lines.append(f'MPI ranks: {report.get("parallel", {}).get("ranks", 1)}')
    if (seconds := report.get('timings', {}).get('total_seconds')) is not None:
        lines.append(f'Response time: {seconds:.1f} s')
    if with_forces:
        lines.extend(['Screened Cartesian forces in mRy/Bohr:',np.array2string(forces, precision=9)])
    with summary_path.open('a') as stream:
        stream.write('\n'+'\n'.join(lines)+'\n')
    # Keep compact reports and logs. The next measurement can also reclaim a
    # partially prepared workspace after an interrupted solve.
    for generated in {snapshot, central}:
        try:
            shutil.rmtree(generated)
        except OSError as error:
            progress(summary_path, f'WARNING: temporary files in {generated} remain until the next measurement: {error}')
    return summary


def print_screen_summary(result):
    """Print the published Cartesian results at WIEN's five-decimal GPa precision."""
    def number(value):
        text = f'{value:.5f}'
        return '0.00000' if text == '-0.00000' else text

    def row(label, values):
        print(f'{label:>4}' + ''.join(f'{number(x):>12}' for x in values))

    axes = ''.join(f'{axis:>12}' for axis in 'xyz')
    stress = result.get('fixed_input_GPa')
    kind = 'Fixed-input'
    if stress is None:
        stress = result.get('screened_GPa')
        kind = 'Screened'
    if stress is not None:
        print(f'{kind} stress (GPa, tension positive)')
        print('    ' + axes)
        for axis, values in zip('xyz', stress):
            row(axis, values)
        print(f'Pressure (compression positive)  {number(result["compression_pressure_GPa"])} GPa')

    if 'screened_force_mRy_Bohr' in result:
        print('Screened forces (mRy/Bohr)')
        print('atom' + axes)
        for atom, values in enumerate(result['screened_force_mRy_Bohr'], 1):
            row(atom, values)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case', required=True)
    p.add_argument('--root', type=Path, default=Path(os.environ.get('WIEN_DMFT_ROOT', Path(__file__).parent)))
    p.add_argument('--wien-root', type=Path, default=Path(os.environ.get('WIENROOT', '')))
    p.add_argument('--band-input', type=Path, help='IN1 used by the final LAPW1 before MIXER')
    p.add_argument('--directory', type=Path, default=Path('.'))
    p.add_argument('--field-backend', choices=('auto','edmft','wien2k'), default='auto')
    p.add_argument('--summary', action='store_true', help='print a compact Cartesian table to stdout')
    p.add_argument('--native-lapw2', action='store_true', help='publish native ordinary stress before MIXER')
    p.add_argument('--split-vectors', action='store_true', help='use native LAPW1 parallel k lists')
    phases = p.add_mutually_exclusive_group()
    phases.add_argument('--before-mixer', action='store_true', help='supply exact screened forces to native MSR1a')
    phases.add_argument('--previous-force', action='store_true', help='apply the nearby measured force correction or exit 3')
    p.add_argument('--mode', choices=('FORT', 'STRT', 'STRFT'), help='expected screened mode in the active IN2')
    p.add_argument('--run-id', help='native relaxation invocation using the force predictor')
    a = p.parse_args()
    if a.native_lapw2:
        from dftRho.dft_native_stress import publish
        publish(a.case, a.directory, a.root.resolve(), a.wien_root.resolve(), split=a.split_vectors)
        return
    result = execute(a.case, root=a.root.resolve(), wien_root=a.wien_root.resolve(), directory=a.directory, field_backend=a.field_backend, band_input=a.band_input,
                     before_mixer=a.before_mixer, previous_force=a.previous_force, mode=a.mode, run_id=a.run_id)
    if a.previous_force:
        print('Using previous screened minus ordinary force' if result else 'Holding positions until the screened force can be measured')
        sys.exit(0 if result else 3)
    if a.summary:
        print_screen_summary(result)
    else:
        print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
