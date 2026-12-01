"""Ordinary scalar LAPW valence forces in the local axes used by the mixer.

At fixed radial basis and KS potential the muffin-tin contribution is the
occupied trace of -dH+epsilon*dO. Translating a site differentiates every
matching phase by iG. The wave-function surface term uses the value and
slope at RMT. Two other terms come from the integral V*grad(rho_val) in
the sphere and the moving boundary of the interstitial kinetic operator.
All occupations supplied here include spin and Brillouin-zone weight.
"""

from functools import lru_cache

import numpy as np
from scipy.special import spherical_jn

from lapw_atomic_geometry import matching_position_gradient
from lapw_augmentation_response import RadialAngularLayout, harmonics
from lapw_cubic_harmonics import cubic_potential_gaunt
from dftRho.lapw_density_response import InterstitialDensity, star_members
from dftPot.lapw_hartree_periodic import native_charge_weights
from lapw_nonspherical_response import nonspherical_radial_pairs
from dftPot.lapw_xc_response import NativeSplineDerivative
from force_response_modes import internal_modes


@lru_cache(maxsize=32)
def _angular_dipoles(lm):
    """Matrices <Y_L | n_j | Y_l> in the real WIEN harmonic convention."""
    ls = np.abs([l for l, m in lm])
    lmax = max(ls)
    z, weights = np.polynomial.legendre.leggauss(lmax + 2)
    size = 2 * lmax + 4
    azimuth = 2 * np.pi * np.arange(size) / size
    transverse = np.sqrt(1 - z * z)[:, None] * np.exp(1j * azimuth)
    xyz = np.stack(
        (transverse.real, transverse.imag, np.broadcast_to(z[:, None], transverse.shape)), axis=-1
    ).reshape(-1, 3)
    sph = {l: harmonics(l, xyz) for l in set(ls)}
    basis = []
    for sign_l, m in lm:
        value = sph[abs(sign_l)][abs(sign_l) + m]
        factor = (-1) ** m * (np.sqrt(2.0) if m else 1.0)
        basis.append(factor * (value.imag if sign_l < 0 else value.real))
    basis = np.array(basis)
    weights = np.repeat(weights, size) * 2 * np.pi / size
    return np.stack([(basis * (weights * vector)) @ basis.T for vector in xyz.T])


def density_gradient_force(density, mat, a):
    """Evaluate integral V grad(rho_val) in the MT sphere of type a (Ry/Bohr).

    For each pair of real harmonics, projection of the angular gradient on
    Cartesian direction j equals (2+l(l+1)-L(L+1))/2 times the corresponding
    dipole integral.  This handles both sine and cosine harmonics and retains
    the odd/even continuation used to differentiate CLM=r^2*rho at the origin.
    """
    # The potential and density may have different angular cutoffs. A missing
    # coefficient is zero; retain the union for dipole-allowed pairs.
    density_lm = [k[1:] for k in density.rad if k[0] == a]
    lm = tuple(dict.fromkeys([*density_lm, *mat.vns[a]]))
    radius = np.exp(density.grids[a])
    zero = np.zeros_like(radius)
    c = np.column_stack([density.rad.get((a, *h), zero) for h in lm])
    c[:, lm.index((0, 0))] /= np.sqrt(4 * np.pi)
    v = np.column_stack(
        [
            mat.v[a][h] * np.sqrt(4 * np.pi) / radius if h == (0, 0) else mat.vns[a].get(h, zero)
            for h in lm
        ]
    )
    ell = np.abs([l for l, m in lm])
    angular_momentum = ell * (ell + 1)
    weights = native_charge_weights(radius)
    full_r = np.r_[-radius[::-1], radius]
    full_c = np.concatenate([c[::-1] * (-1) ** ell, c])
    dc = NativeSplineDerivative(full_r).action(full_c)[len(radius) :]
    radial = (v * weights[:, None]).T
    scalar = radial @ (dc - 2 * c / radius[:, None])
    scalar += (
        (2 + angular_momentum[None, :] - angular_momentum[:, None])
        / 2
        * (radial @ (c / radius[:, None]))
    )
    return np.einsum("jLl,Ll->j", _angular_dipoles(lm), scalar)


class ValenceForces:
    """Geometry and primitive kernels shared by k points on the current rank."""

    def __init__(self, mat, radial, density, lattice, stars, lns):
        self.mat, self.lattice, self.stars = mat, lattice, stars
        self.s = mat.s
        self.local_projectors = np.zeros((mat.s.nat, 3, 3))
        for atom, direction, _ in internal_modes(mat.s):
            local = mat.s.rotloc[atom - 1] @ direction
            self.local_projectors[atom - 1] += np.outer(local, local)
        self.spherical = {}
        self.nonspherical = {}
        self.psi = np.zeros((mat.s.nat, 3))
        self.kinetic = np.zeros(len(density.pw), complex)
        for a, contexts in radial.items():
            if not np.any(self.local_projectors[a]):
                continue
            for l, rc in contexts.items():
                phi = rc.primitive
                s = np.einsum("rci,rc,rcj->ij", phi, rc.overlap_metric, phi, optimize=True)
                s[0, 0], s[0, 1], s[1, 0] = 1.0, 0.0, 0.0
                t = np.diag(np.r_[rc.energy, rc.energy, rc.lo_energies])
                t[0, 1] = 1.0
                k = (s @ t + t.T @ s) / 2
                # Primitive boundary arrays carry r*u and r*u'. Combining
                # these outer products accounts for the RMT^2 surface flux.
                p, dp = phi[-1, 0], phi[-1, 2]
                k += (np.outer(p, dp) + np.outer(dp, p)) / 2
                self.spherical[a, l] = k, s
            phi = {l: rc.primitive for l, rc in contexts.items() if l <= lns}
            counts = {l: p.shape[-1] for l, p in phi.items()}
            h = tuple(mat.vns[a])
            if not h:
                self.nonspherical[a] = np.empty((0, 0))
                continue
            gaunt = cubic_potential_gaunt(counts, h) if mat.s.iatnr[a] > 0 else None
            layout = RadialAngularLayout(counts, h, gaunt_matrices=gaunt)
            pairs = nonspherical_radial_pairs(
                layout, phi, phi, contexts[0].overlap_metric, np.array(list(mat.vns[a].values())).T
            )
            # Retain both Hermitian orientations, including u/udot--LO
            # couplings when only one of the two l channels has local orbitals.
            self.nonspherical[a] = layout.potential(pairs)

    def add_site(self, a, radial, zlist, local, length, phase, c, npw, groups, rates, eps, weights):
        if a not in self.nonspherical:
            return
        ns = self.nonspherical[a]
        nsz = ns @ np.concatenate(zlist)[: len(ns)]
        start = 0
        for l, flat in enumerate(zlist):
            rc = radial[l]
            z = flat.reshape(2 * l + 1, 2 + rc.nlo, -1)
            k, s = self.spherical[a, l]
            gradient = np.einsum("ij,mjb->mib", k, z)
            gradient -= np.einsum("ij,mjb->mib", s, z) * eps
            if start < len(ns):
                gradient += nsz[start : start + len(flat)].reshape(z.shape)
            start += len(flat)
            bar = 2 * gradient * weights
            self.psi[a] -= (
                matching_position_gradient(
                    l,
                    rc.rmt,
                    self.lattice.volume,
                    local,
                    length,
                    phase,
                    rates,
                    c,
                    npw,
                    groups[l],
                    rc.primitive[-1],
                    rc.lo_coefficients,
                    rc.lapw,
                    bar,
                )
                / self.s.mult[a]
            )

    def add_interstitial(self, ir, labels, q, eps, weights):
        if not self.nonspherical:
            return
        self.kinetic -= ir.density_from_occupations(eps * weights)
        for q_axis in q.T:
            c = ir.c * q_axis[:, None]
            derivative = InterstitialDensity(
                c, labels, self.lattice.volume, self.stars, cache_wavefunctions=False
            )
            self.kinetic += derivative.density_from_occupations(weights)

    def finish(self, density, parallel):
        """Sum k-point contributions, then rotate each representative locally."""
        psi = parallel.sum(self.psi)
        kinetic = parallel.sum(self.kinetic)
        va, surface = np.zeros_like(psi), np.zeros_like(psi)
        s = self.s
        reps = np.array(list(density.pw))
        owners, members, phases = star_members(
            reps, s.timat.transpose(0, 2, 1), s.tau, self.mat.complex
        )
        counts = np.bincount(owners)[owners]
        wavevector = self.lattice.momenta(members)
        g = np.linalg.norm(wavevector, axis=1)
        hats = np.divide(
            wavevector, g[:, None], out=np.zeros_like(wavevector), where=g[:, None] > 0
        )
        for a in self.nonspherical:
            va[a] = self.local_projectors[a] @ (
                psi[a] + density_gradient_force(density, self.mat, a)
            )
            pos = s.pos[sum(s.mult[:a])]
            # Fourier transform of the outward normal on the MT boundary:
            # ∮ n exp(iG·r) dS = 4π i R² j1(GR) Ĝ exp(iG·R_atom).
            factors = (
                1j * np.exp(2j * np.pi * (members @ pos)) * phases.conj() * kinetic[owners]
            ).real / counts
            surface[a] = (
                self.local_projectors[a]
                @ s.rotloc[a]
                @ ((4 * np.pi * s.rmt[a] ** 2 * spherical_jn(1, g * s.rmt[a]) * factors) @ hats)
            )
        return va, surface
