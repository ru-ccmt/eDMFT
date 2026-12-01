"""Compare the joined lattice and measured impurity G in inverse eV."""

from collections import Counter
from pathlib import Path
import shutil
from tempfile import NamedTemporaryFile

import numpy as np


def _measured_channels(cix):
    """Return zero-based Gf.out channel indices present in the solver bath.

    In particular, a lattice off-diagonal component can be absent from the
    solver CIX. A zero-filled column at its index is not a measurement.
    """
    with cix.open() as stream:
        records = (s.split('#', 1)[0].split() for s in stream)
        rows = (r for r in records if r)
        header = next(rows, [])
        if len(header) not in (4, 6):
            raise ValueError(f"unknown CIX header in {cix}")
        bold = len(header) == 6
        channels = set()
        for index in range(int(header[3 if bold else 2])):
            row = next(rows, [])
            if len(row) < 4 or int(row[0]) != index:
                raise ValueError(f"missing CIX bath row {index}")
            if bold:
                labels = row[3:4]  # orbital pair followed by its bath label
            else:
                dim = int(row[1])
                labels = row[2:2 + dim * dim]
                if dim < 1 or len(labels) != dim * dim:
                    raise ValueError(f"incomplete CIX bath matrix {index}")
            channels.update(abs(int(v.rstrip('*'))) for v in labels)
    return sorted(channels)


def _component_residuals(directory, extn, labels, settings):
    """Use the archived solver output and the current, unmixed sjoin output."""
    active = _measured_channels(directory / settings['cix'])
    lattice = np.loadtxt(directory / 'Glatt.imp', max_rows=10, ndmin=2)
    impurity = np.loadtxt(directory / (settings['Gf'] + '.' + extn), max_rows=10, ndmin=2)
    if (not active or max(active) >= len(labels) or lattice.shape[1] != 1 + 2 * len(labels)
            or impurity.shape[1] % 2 != 1 or impurity.shape[1] < 3 + 2 * max(active)):
        raise ValueError("Gf.out, Glatt.imp and the CIX bath channels do not agree")

    # sjoin writes Glatt in increasing global Sigind order. The solver's CIX
    # numbers index the local order used by iSigindDropNegative in run_dmft.
    lattice_order = sorted(labels)
    g_local = lattice[:, 1::2] + 1j * lattice[:, 2::2]
    g_imp = impurity[:, 1::2] + 1j * impurity[:, 2::2]
    omega0 = impurity[0, 0]
    if omega0 <= 0 or not np.isclose(lattice[0, 0], omega0, rtol=1e-8, atol=1e-12):
        raise ValueError("lowest positive Matsubara frequencies do not agree")

    # If a sparse lattice mesh skips any of n=0..9, keep the first-frequency
    # diagnostic. Do not substitute a higher frequency in the ten-point RMS.
    expected = omega0 * (2 * np.arange(10) + 1)
    has_ten = all(len(tab) == 10 and np.allclose(tab[:, 0], expected, rtol=1e-8, atol=1e-12)
                  for tab in (lattice, impurity))
    rows = []
    for channel in active:
        label = labels[channel]
        n = 10 if has_ten else 1
        diff = np.abs(g_imp[:n, channel] - g_local[:n, lattice_order.index(label)])
        if not np.isfinite(diff).all():
            raise ValueError(f"nonfinite Green's function for Sigind {label}")
        rms = np.sqrt(np.mean(diff**2)) if has_ten else np.nan
        rows.append((label, diff[0], rms))
    return sorted(rows)


def _wide_row(cycle, keys, values):
    """Fixed column order, including channels absent from the current CIX."""
    pairs = [values.get(key, (np.nan, np.nan)) for key in keys]
    numbers = [f'{value:12.5e}' for group in zip(*pairs) for value in group]
    return ' '.join([f'{cycle:7d}', *numbers]) + '\n'


def _convert_long_history(source, dest, keys):
    """Pivot the previous per-component layout, keeping run boundaries."""
    current = None
    values = {}
    for line in source:
        fields = line.split()
        if not fields:
            continue
        if line.startswith('# cycle step'):
            if current is not None:
                dest.write(_wide_row(current[0], keys, values))
            current, values = None, {}
            dest.write('# start of run (converted)\n')
            continue
        if line.startswith('#'):
            # Old missing-measurement comments begin with '# cycle.step imp.X:'.
            tag = fields[1].split('.') if len(fields) > 1 else []
            if len(tag) != 2 or not all(s.isdigit() for s in tag):
                dest.write(line)
                continue
            solve = tuple(map(int, tag))
        else:
            if len(fields) != 6 or not fields[2].startswith('imp.'):
                raise ValueError('unrecognized row in old info.gdiff')
            solve = (int(fields[0]), int(fields[1]))
        if current != solve:
            if current is not None:
                dest.write(_wide_row(current[0], keys, values))
            current, values = solve, {}
        if line.startswith('#'):
            dest.write(line)
        else:
            key = (int(fields[2][4:]), int(fields[3]))
            if key not in keys or key in values:
                raise ValueError('old component mapping differs from the current one')
            values[key] = (float(fields[4]), float(fields[5]))
    if current is not None:
        dest.write(_wide_row(current[0], keys, values))


def _prepare_history(path, header, keys, log):
    """Keep a single numeric schema per file, even after a restart or upgrade."""
    if not path.exists() or path.stat().st_size == 0:
        path.write_text(header)
        return
    with path.open() as source:
        old_header = source.readline()
        if old_header == header:
            return

    # Leave the complete previous history available when the layout changes.
    # Prepare the new table before moving anything out of the way.
    archive = path.with_name(path.name + '.previous')
    number = 1
    while archive.exists():
        archive = path.with_name(f'{path.name}.previous.{number}')
        number += 1
    with NamedTemporaryFile('w', dir=path.parent, delete=False) as tmp:
        stage = Path(tmp.name)
    try:
        with stage.open('w') as dest:
            dest.write(header)
            if old_header.split()[:5] == ['#', 'cycle', 'step', 'impurity', 'sigind']:
                try:
                    with path.open() as source:
                        _convert_long_history(source, dest, keys)
                except ValueError as exc:
                    dest.seek(0)
                    dest.truncate()
                    dest.write(header)
                    print(f'info.gdiff: {exc}. Starting a new table.', file=log)
        # The original remains live until the converted table is complete.
        stage.chmod(path.stat().st_mode & 0o777)
        shutil.copy2(path, archive)
        stage.replace(path)
        print(f'Updated info.gdiff layout. Previous history saved in {archive}.', file=log)
    finally:
        stage.unlink(missing_ok=True)


def record_green_difference(extn, icols, solvers, log, first_solve=False):
    """One numeric row per solve. Sigind labels refer to the original indmfi."""
    cycle = int(extn.split('.')[0])
    keys = sorted(((iat, int(label)) for iat, labels in icols.items() for label in labels),
                  key=lambda key: (key[1], key[0]))
    counts = Counter(label for _, label in keys)
    # Generated cases use globally unique positive Siginds. If a custom mapping
    # reuses a label across impurities, qualify that label only, preserving both.
    names = [str(label) if counts[label] == 1 else f'imp.{iat}:{label}' for iat, label in keys]
    columns = [f'{metric}({name})' for metric in ('abs_dG0', 'rms_dG10') for name in names]
    header = ' '.join(['# cycle', *columns]) + '\n'
    path = Path('info.gdiff')
    _prepare_history(path, header, keys, log)

    values = {}
    complete = True
    with path.open('a') as history:
        if first_solve:
            print('# Start of run. Green-function differences in 1/eV.', file=history)
            for iat, labels in icols.items():
                print(f'# imp.{iat} Sigind:', *sorted(labels), file=history)
        for iat, labels in icols.items():
            if not labels:
                continue
            solver = solvers[iat]
            try:
                rows = _component_residuals(Path(solver.dir), extn, labels, solver.sparams)
            except (OSError, ValueError, IndexError) as exc:
                message = f'{extn} imp.{iat}: G difference unavailable ({exc})'
                print('#', message, file=history)
                print(message, file=log)
                complete = False
                continue
            for label, first, rms in rows:
                values[(iat, label)] = (first, rms)
        history.write(_wide_row(cycle, keys, values))
    return float(np.mean([pair[0] for pair in values.values()])) if complete and values else np.nan
