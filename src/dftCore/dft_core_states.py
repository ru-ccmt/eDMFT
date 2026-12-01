"""Bound core levels for the eDMFT potential and density response.

The radial Dirac equation and discrete wave propagators are the same ones
differentiated by lapw_core_response. Solving the central boundary-value
problem supplies its eigenvalue and its two branch indices directly, without
reading a core wave, energy or matching data from a WIEN2k executable.
"""
import numpy as np

from dftCore.lapw_core_response import CorePotentialExtension, _CoreTrajectory, _origin, _outer
from dftPot.lapw_hartree_periodic import native_charge_weights


def bound_state(extension, z, n, kappa, occupation, relativistic):
    """Find a bound state by its radial node count and a matched Dirac solution.

    Energies and potentials are in Hartree. The inward trajectory starts in
    the exponential tail; the outward trajectory ends near the outer classical
    turning point. Holding both indices fixed once the Newton step becomes
    small keeps the derivative on the converged discrete branch.
    """
    r, v = extension.r, extension.central
    l = kappa if kappa > 0 else -kappa - 1
    if kappa == 0 or n <= l or z <= 0 or occupation < 0:
        raise ValueError(f'invalid core quantum numbers n={n}, kappa={kappa}')
    c = 137.0359895 if relativistic else 1e30
    if z >= abs(kappa) * c:
        raise ValueError('supercritical point-nucleus core state')
    target_nodes = n - l - 1
    effective = v + (0.5 * l * (l + 1)) / r**2
    lower = -z*z / (1.5*n*n) if l == 0 else effective.min()
    if lower >= 0:
        raise ValueError('no attractive well for core state')
    energy = -z*z / (4*n*n)
    if energy <= lower:
        energy = lower / 2
    metric = np.array([1.0, c**-2])
    match_grid = np.arange(len(r)-7, 4, -2)
    end_grid = np.arange(len(r)-1, 4, -2)
    freeze_indices = False
    for attempt in range(100):
        if not freeze_indices:
            allowed = match_grid[effective[match_grid] <= energy]
            if len(allowed) == 0:
                energy *= 0.5
                continue
            match = int(allowed[0])
        out = _CoreTrajectory(r, v, energy, kappa, c, np.arange(5),
            np.arange(5, match+1), _origin(r, z, kappa, c, energy, v[0]))
        large = out.values[:match+1, 0]
        nodes = np.count_nonzero(np.signbit(large[:-1]) != np.signbit(large[1:]))
        if nodes != target_nodes:
            energy *= 0.8 if nodes < target_nodes else 1.2
            if energy <= lower or energy >= -1.e-13:
                break
            continue
        if not freeze_indices:
            allowed = end_grid[(v[end_grid]-energy)*r[end_grid]**2 <= 300.0]
            if len(allowed) == 0 or allowed[0] <= match+5:
                raise ValueError('core grid has no usable decaying tail')
            end = int(allowed[0])
        ii = np.arange(end, end-5, -1)
        inward = _CoreTrajectory(r, v, energy, kappa, c, ii,
            np.arange(end-5, match-1, -1), _outer(r[ii], c, energy))
        at_match = out.values[match]
        scale = at_match[0] / inward.values[match, 0]
        joined = np.concatenate((out.values[:match], scale*inward.values[match:end+1]))
        norm = native_charge_weights(r[:end+1]) @ (joined**2 @ metric)
        # Wronskian / norm is the first-order eigenenergy correction. The
        # small component in _CoreTrajectory is scaled by c.
        step = at_match[0] * (at_match[1] - joined[match, 1]) / norm
        if not np.isfinite(step):
            raise ValueError('nonfinite core eigenenergy correction')
        if abs(step) <= 1.e-13 * abs(energy):
            return dict(energy_Ha=float(energy), kappa=int(kappa),
                        occupation=float(occupation), match=match, end=end)
        while energy+step >= 0:
            step *= 0.5
        freeze_indices = abs(step) <= 0.1 * abs(energy)
        energy += step
    raise ValueError(f'core state failed to converge: Z={z}, n={n}, kappa={kappa}')


def atomic_core_states(radius, spherical_potential, shift, orbitals, z, relativistic):
    """Complete the central matching data for one inequivalent atom."""
    ext = CorePotentialExtension(radius, spherical_potential, shift_ry=shift)
    return [bound_state(ext, z, n, kappa, occ, relativistic) for n, kappa, occ in orbitals]
