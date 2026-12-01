"""Feed a screened DFT measurement to WIEN's atomic mixer in its native frame."""
from __future__ import annotations

import hashlib
import re
from pathlib import Path

import numpy as np

from dmft2_step import atomic_json
from structure_relaxation import (DEFAULTS, atomic_write, correction_rows, native_forces,
                                  previous_force_correction, read_json, structure)

ITERATION = re.compile(rb"^:ITE\d+:.*$", re.M)


def current_iteration(scf, scf0):
    """Read only the unprocessed iteration at the end of the native SCF ledger."""
    headers = ITERATION.findall(scf0.read_bytes())
    if len(headers) != 1:
        raise ValueError("expected one :ITE record in the current LAPW0 output")
    with scf.open('rb') as f:
        end = f.seek(0, 2)
        start, data = end, b''
        while start:
            size = min(65536, start)
            start -= size
            f.seek(start)
            data = f.read(size) + data
            # A chunk may start in the middle of a record.
            records = list(ITERATION.finditer(data, int(start != 0)))
            if records:
                block = data[records[-1].start():]
                if block.splitlines()[0] != headers[0] or re.search(rb'^:DIS\s*:', block, re.M):
                    raise ValueError("the latest SCF iteration is not awaiting MIXER")
                text = block.decode()
                if any(tag in text for tag in (':FORRESP_BEGIN:', ':STRRESP_BEGIN:', ':DFT_FPREV:')):
                    raise ValueError("a screened force has already been supplied to this MIXER iteration")
                return text, end
    raise ValueError("current LAPW0 iteration is missing from case.scf")


def append_to_iteration(scf, size, rows):
    with scf.open('a+b') as f:
        if f.seek(0, 2) != size:
            raise RuntimeError("SCF assembly changed before the screened correction was applied")
        f.write(rows.encode())


def predictor_settings(directory, case, in1, in2):
    """A radial reference EF may evolve within the same electronic model."""
    h = hashlib.sha256()
    for suffix in ('in0', in1, in2, 'inc', 'klist'):
        data = (directory / f'{case}.{suffix}').read_bytes()
        if suffix == in1:
            header, rest = data.split(b'\n', 1)
            data = header.split(b'EF=')[0] + b'\n' + rest
        h.update(suffix.encode() + b'\0' + data + b'\0')
    return h.hexdigest()


def save_predictor(work, case, directory, snapshot, forces, ledger, reference_id, run_id, complex_case):
    s = structure(snapshot / (case + '.struct'))
    in1, in2 = ('in1c', 'in2c') if complex_case else ('in1', 'in2')
    record = dict(run_id=run_id, reference_id=reference_id,
                  settings=predictor_settings(directory, case, in1, in2),
                  correction=(forces - native_forces(ledger, s)).tolist())
    atomic_write(work/'measured.struct', (snapshot/(case+'.struct')).read_bytes())
    atomic_json(work/'force_predictor.json', record)


def apply_previous(case, directory, work, run_id):
    """Return False to request a charge-only (positions held) cycle."""
    p = read_json(work/'force_predictor.json')
    if not p or p['run_id'] != run_id:
        return False
    from dmft2_step import entries
    complex_case = entries((directory/'lapw1.def').read_text())[5].endswith('.in1c')
    in1, in2 = ('in1c', 'in2c') if complex_case else ('in1', 'in2')
    if p['settings'] != predictor_settings(directory, case, in1, in2):
        return False
    s = structure(directory / (case + '.struct'))
    delta, refresh = previous_force_correction(dict(p, structure=str(work/'measured.struct')), s, DEFAULTS)
    if refresh or delta is None:
        return False
    scf = directory/(case+'.scf')
    ledger, end = current_iteration(scf, directory/(case+'.scf0'))
    native_forces(ledger, s)  # require complete ordinary forces at the current geometry
    if delta.shape != (s.nat, 3) or not np.isfinite(delta).all():
        raise ValueError("invalid cached screened force correction")
    rows = f"\n:DFT_FPREV: {p['reference_id']} using previous screened minus ordinary force\n"
    append_to_iteration(scf, end, rows + correction_rows(delta, s))
    return True


def native_force_output(s, forces):
    """Format screened Cartesian forces (mRy/Bohr) in WIEN's three output frames."""
    from force_response_modes import internal_modes
    from lapw_lattice import NativeLattice

    cart = np.asarray(forces, dtype=float)
    if not 1 <= s.nat <= 999 or cart.shape != (s.nat, 3) or not np.isfinite(cart).all():
        raise ValueError("expected finite Cartesian forces for each inequivalent WIEN atom")

    # MIXER's FORCINT uses the conventional axes for ortho cells and CXZ.
    # For H and R the explicit dimensionless matrices in FORCINT are the
    # rows of BR1 with their reciprocal lattice scales removed.
    lattice = NativeLattice.from_structure(s)
    kind = s.lattyp.strip()
    scale = np.array([s.a, s.b, s.c]) / (2 * np.pi)
    angles = np.radians([s.alpha, s.beta, s.gamma])
    tilt = np.abs(angles - np.pi / 2)
    if kind in ('R', 'H'):
        axes = scale[:, None] * lattice.reciprocal
    elif ((kind in ('P', 'S') and np.any(tilt > 1e-4))
          or (kind == 'CXZ' and tilt[2] >= 1e-4)):
        axes = lattice.reciprocal * scale
    else:
        axes = np.eye(3)

    local = np.einsum('aij,aj->ai', s.rotloc, cart)
    net = np.zeros(3)
    for atom, direction, orbit in internal_modes(s):
        net += (cart[atom - 1] @ direction) * orbit.sum(axis=0)

    # Prefix lengths and field widths are MIXER formats 750, 751 and 752.
    # Phonopy extracts three F16.9 fields from columns 30 through 77 of FGL.
    blocks = (
        ('FOR', 'TOTAL FORCE IN mRy/a.u. = |F|, Fx, Fy, Fz', 0, 15, 6,
         np.column_stack((np.linalg.norm(local, axis=1), local))),
        ('FCA', 'TOTAL FORCE WITH RESPECT TO GLOBAL CARTESIAN COORDINATES:', 15, 15, 6, cart),
        ('FGL', 'TOTAL FORCE WITH RESPECT TO THE GLOBAL COORDINATE SYSTEM:', 12, 16, 9, cart @ axes),
    )
    lines = []
    for tag, heading, skip, width, digits, rows in blocks:
        lines.append('       ' + heading)
        for atom, row in enumerate(rows, 1):
            fields = ''.join(f'{v:{width}.{digits}f}' for v in row)
            if len(fields) != len(row) * width:
                raise ValueError(f"force on atom {atom} exceeds WIEN {tag} field width")
            lines.append(f':{tag}{atom:03d}: {atom:3d}.ATOM' + ' ' * skip + fields + ' total forces')
    lines.append(':FCHECK:   Sum of forces     ' + ''.join(f'{v:16.9f}' for v in net @ axes))
    return '\n'.join(lines) + '\n'
