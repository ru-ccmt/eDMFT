"""Analytic derivative of the converged LAPW1 radial-energy search roots.

For a searched channel SELECT takes E=(E_bottom+E_top)/2, where the
physical radial slope vanishes at bottom and radial value vanishes at top.
At fixed RMT each root obeys dE=-F_V.d(rV)/F_E. This differentiates the
root continuation, not the final 1e-8-Ha staircase of native bisection.
Successful two-root searches and stable CONT branches are supported. A
missing top gives max(E_bottom,E_input); the fixed-input branch has zero
derivative, and the bottom branch has the full root derivative. Branch
crossings, HDLO or changing reference Fermi energy are not inferred.
"""

import re
from pathlib import Path
import numpy as np
from scipy.optimize import root_scalar
from lapw_radial_native import NativeRadialContext
from lapw_valence_state import _snapshot_inputs


def search_root_terms(energy, bottom, top):
    """Roots/weights of SELECT's continuous branch, using its Ry sentinels.

    SELECT writes -520 Ry for an unfound boundary. These are not eigenvalues
    and must never be sent to the radial root finder. Its CONT branch is
    exactly constant when the saved input energy is above the found bottom.
    A 0.002-Ry ambiguity margin exceeds SCF1's three-decimal root rounding.
    """
    if bottom < -260 and top < -260:
        return []
    if bottom < -260:
        raise ValueError("native SELECT has no valid bottom root")
    if top < -260:
        if energy > bottom + 0.002:
            return []
        if abs(energy - bottom) < 0.0006:
            # At the max kink this branch cannot be established from the
            # rounded SCF line alone. Require explicit policy support later.
            raise NotImplementedError(
                "CONT bottom/max branch needs the saved input energy"
            )
        raise ValueError("inconsistent native CONT branch")
    return [(bottom, 2, 0.5), (top, 0, 0.5)]


def dftks_search_inputs(path, nat):
    """Input energies passed to dftKS SELECT, in ATOM/shell/occurrence order."""
    from collections import defaultdict, deque
    lines = Path(path).read_text().splitlines()
    match = re.search(r"\bEF=\s*([-+0-9.EeDd]+)", lines[0], re.I)
    ef = float(match.group(1).replace('D','E')) if match else .5
    result = defaultdict(deque)
    pos = 2
    for a in range(nat):
        count = int(lines[pos].split()[1])
        rows = [row.split() for row in lines[pos+1:pos+1+count]]
        for j,row in enumerate(rows):
            l,e,step = int(row[0]),float(row[1]),float(row[2])
            mode = int(row[4]) if len(row)>4 else 0
            prior = int(rows[j-1][0]) if j else -1
            following = rows[j+1] if j+1<count else None
            if abs(e-.3)<1e-6 and following and l==int(following[0]):
                other=float(following[1])
                if other < -2 or other > ef:
                    e=ef-.2
                elif len(following)<5 or int(following[4])!=2:
                    e=ef+.2
            if abs(e-.3)<1e-6:
                e=ef-.2 if prior!=l else ef+.2
            if step < -1e-8:
                step=-step/10000.
            if step>1e-9 and mode!=2:
                result[a,l].append(e)
        pos += count+1
    return result


def searched_energy_derivatives(directory, case, *, complex_vectors, library, scalar_solver="wien2k24", snapshot_inputs=None):
    if scalar_solver not in ("wien2k24", "dftKS"):
        raise ValueError("unknown radial search solver")
    directory = Path(directory)
    # Native DFT snapshots have no impurity projector control file.
    m = snapshot_inputs if snapshot_inputs is not None else _snapshot_inputs(
        case, directory, complex_vectors,
        dft=not (directory / (case + ".indmfl")).is_file(),
    )
    pattern = r":E(\d+)_(\d+):\s*E\(\s*\d+\)=\s*(\S+)\s+E\(BOTTOM\)=\s*(\S+)\s+E\(TOP\)=\s*(\S+)"
    rows = re.findall(pattern, (directory / (case + ".scf1")).read_text())
    searches = (dftks_search_inputs(directory / (case + (".in1c" if complex_vectors else ".in1")), m.s.nat)
                if scalar_solver == "dftKS" or not rows else {})
    if not rows:
        # A perfectly valid fixed-energy basis has no SELECT roots to
        # transport. Its energy-coordinate derivative vanishes exactly.
        if not searches:
            return {}, []
        raise ValueError("no successful native radial searches found")
    result = {}
    details = []
    for ls, as_, es, bs, ts in rows:
        l, a = int(ls), int(as_) - 1
        e0, b0, t0 = map(float, (es, bs, ts))
        # dftKS SELECT prints the missing-root sentinel -200 Ry; native
        # WIEN2k prints -520 Ry. Preserve treatment of real core levels.
        if scalar_solver == "dftKS":
            b0 = -520. if b0 == -200. else b0
            t0 = -520. if t0 == -200. else t0
        if scalar_solver == "dftKS":
            initial = searches[a,l].popleft()
        if scalar_solver == "dftKS" and t0 == -520. and b0 != -520.:
            # Contiguous branch of max(bottom, input). Check the active root
            # against the exact vector energy below; abort at a possible kink.
            if abs(b0-initial)<0.0006:
                raise ValueError("unresolved dftKS CONT branch near the input energy")
            root_terms = [(b0,2,1.)] if b0>initial else []
        else:
            root_terms = search_root_terms(e0, b0, t0)
        if not root_terms:
            continue
        s = m.s
        r = np.geomspace(s.r0[a], s.rmt[a], s.jrj[a])
        v = m.v[a][0, 0]
        kwargs = dict(
            r0=r[0],
            dx=np.log(r[-1] / r[0]) / (len(r) - 1),
            rmt=r[-1],
            lo_energies=np.array([]),
            ell=l,
            charge=s.Znuc[a],
            relativistic=s.mode.strip() == "RELA",
            lapw=True,
            quadrature=scalar_solver,
            library=library,
        )
        derivatives = []
        roots = []
        for guess, component, weight in root_terms:

            def residual(energy):
                with NativeRadialContext(v, energy=energy, **kwargs) as c:
                    return float(c.primitive[-1, component, 0])

            width = 0.002
            while (
                residual(guess - width) * residual(guess + width) > 0 and width < 0.05
            ):
                width *= 2
            root = root_scalar(
                residual, bracket=[guess - width, guess + width], xtol=2e-13, rtol=1e-14
            ).root
            with NativeRadialContext(v, energy=root, **kwargs) as c:
                bar = np.zeros_like(c.primitive)
                bar[-1, component, 0] = 1
                gv, ge, _ = c.pullback(bar, np.zeros_like(c.lo_coefficients))
                if abs(ge) < 1e-12:
                    raise ValueError("singular radial root derivative")
                derivatives.append(-weight * gv / ge)
            roots.append(root)
        main = m.header[a][l]
        main = main - 200 if main > 150 else main
        local = m.lo[a][l, : m.ilo[a][l]] if l < 4 else np.zeros(0)
        energies = np.r_[main, local]
        slots = np.flatnonzero(abs(energies - e0) < 6e-5)
        if not len(slots):
            raise ValueError("searched energy does not match central vector header")
        root_energy = float(np.mean(roots))
        if max(abs(energies[slots] - root_energy)) > 2e-6:
            raise ValueError("native search root differs from vector energy")
        matrix = result.setdefault((a, l), np.zeros((len(energies), len(r))))
        for slot in slots:
            if np.any(matrix[slot]):
                raise ValueError("ambiguous repeated radial search")
            matrix[slot] = sum(derivatives)
        details.append(
            dict(
                atom=a,
                l=l,
                slots=slots.tolist(),
                roots_Ry=roots,
                native_energy_Ry=float(energies[slots[0]]),
                root_error_Ry=root_energy - float(energies[slots[0]]),
            )
        )
    return result, details
