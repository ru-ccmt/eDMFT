"""Ordinary scalar DFT stress from the diagonal occupied trace.

At fixed transported input density and IN1 reference EF, each state contributes
2 w_k f_n (<n|dH|n> - e_n <n|dO|n>). There is no wavefunction derivative
or virtual-band solve. Keep geometry, explicit potential and radial SELECT
contributions separate so each can be checked against the general response.
All WIEN energies in this module are in Ry.
"""

from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path
import hashlib
import json
import time

import numpy as np
from scipy.special import expit, spherical_jn

from dftCore.lapw_core_energy import CoreEigenvalueFunctional
from dftPot.lapw_density_functional import PreparedDensityFunctional
from dftPot.lapw_strain_field import diagonal_strain_potential
from dftPot.lapw_strain_potential import read_potential_file
from dftRho.lapw_density_response import star_members
from dftRho.lapw_dft_fermi import native_temperature
from dftRho.dft_density import occupations
from dmft2_step import entries
from dftRho.lapw_dft_vector import load_vectors, vector_parts
from lapw_augmentation_response import PreparedAugmentationChannel, RadialAngularLayout
from lapw_cubic_harmonics import cubic_potential_gaunt
from lapw_geometry_response import augmentation_geometry_direction, matching_direction
from lapw_lattice import NativeLattice, native_site_frames
from lapw_nonspherical_response import nonspherical_radial_pairs
from lapw_radial_energy_policy import searched_energy_derivatives
from lapw_total_stress import invariant_strains, stress_from_contractions
from lapw_valence_state import _snapshot_inputs, prepare_radial_contexts, scalar_angular_cutoffs
from stress_response_adjoint import RY_BOHR3_TO_GPA


def trace_pair(a, b, occupation):
    """Sum the real band inner products with their occupations."""
    a = a.reshape(-1, len(occupation))
    b = b.reshape(a.shape)
    return np.einsum("ij,ij,j->", a.conj(), b, occupation).real


def gram(a, b, metric):
    return np.einsum("rci,rc,rcj->ij", a, metric, b, optimize=True)


@dataclass
class RadialDirection:
    primitive: np.ndarray
    lo: np.ndarray
    kinetic: np.ndarray
    overlap: np.ndarray
    triangle: float


class Sphere:
    """Small radial kernels shared by all sites and k points of an atom/l."""

    def __init__(self, radial):
        self.rc = radial
        phi = radial.primitive
        self.overlap = gram(phi, phi, radial.overlap_metric)
        self.overlap[0, 0] = 1
        self.overlap[0, 1] = self.overlap[1, 0] = 0
        # In the radial basis (u, du/dE, local orbitals), H(du/dE) = E du/dE + u.
        # The Hermitian part of O*T supplies the volume term; the boundary
        # form and the ordered plane-wave Wronskian are differentiated separately.
        self.t = np.diag(np.r_[radial.energy, radial.energy, radial.lo_energies])
        self.t[0, 1] = 1
        st = self.overlap @ self.t
        self.kinetic = (st + st.T) / 2
        p, d = phi[-1, 0], phi[-1, 2]
        self.w = d[0] * p[1] - p[0] * d[1]
        self.triangle = 0.5 * radial.rmt**2 * self.w * (self.w - 1) if radial.lapw else 0.0

    def tangent(self, potential, energies):
        rc = self.rc
        u, lo = rc.action(potential, energies[0], energies[1:])
        ds = gram(u, rc.primitive, rc.overlap_metric)
        ds += ds.T.copy()
        ds[0, 0] = ds[0, 1] = ds[1, 0] = 0
        dst = ds @ self.t + self.overlap * np.r_[energies[0], energies]
        p, d = rc.primitive[-1, 0], rc.primitive[-1, 2]
        dp, dd = u[-1, 0], u[-1, 2]
        dw = dd[0] * p[1] + d[0] * dp[1] - dp[0] * d[1] - p[0] * dd[1]
        triangle = 0.5 * rc.rmt**2 * (2 * self.w - 1) * dw if rc.lapw else 0.0
        return RadialDirection(u, lo, (dst + dst.T) / 2, ds, triangle)


class SphereTrace:
    """Matching amplitudes and their trace gradients for one site, l and k."""

    def __init__(self, kernel, channel, eps, f):
        rc = kernel.rc
        self.rc, self.f = rc, f
        self.ch = channel
        phi, lo = rc.primitive[-1], rc.lo_coefficients
        self.z = channel.value(phi, lo, lapw=rc.lapw)
        self.zpw = channel.value(phi, np.zeros_like(lo), lapw=rc.lapw) if rc.nlo else self.z
        # At R_MT the value leg uses the plane-wave matching, while the
        # slope leg must include the local orbitals (including APW+lo).
        self.p = np.einsum("i,min->mn", phi[0], self.zpw)
        self.d = np.einsum("i,min->mn", phi[2], self.z)
        self.gradient = np.einsum("ij,mjn->min", kernel.kinetic, self.z)
        self.gradient -= eps * np.einsum("ij,mjn->min", kernel.overlap, self.z)
        # Accumulate the radial-kernel trace once, including all magnetic m.
        self.rho = np.einsum("min,mjn,n->ij", self.z.conj(), self.z, f, optimize=True).real
        self.rho_e = np.einsum("min,mjn,n->ij", self.z.conj(), self.z, f * eps, optimize=True).real

    def matching(self, dz, dzpw):
        phi = self.rc.primitive[-1]
        dp = np.einsum("i,min->mn", phi[0], dzpw)
        dd = np.einsum("i,min->mn", phi[2], dz)
        return (
            2 * trace_pair(dz, self.gradient, self.f)
            + trace_pair(dp, self.d, self.f)
            + trace_pair(dd, self.p, self.f)
        )

    def geometry(self, dot):
        rc = self.rc
        dz = dot.value(rc.primitive[-1], rc.lo_coefficients, lapw=rc.lapw)
        dzpw = (
            dot.value(rc.primitive[-1], np.zeros_like(rc.lo_coefficients), lapw=rc.lapw)
            if rc.nlo
            else dz
        )
        return self.matching(dz, dzpw)

    def radial(self, direction):
        rc = self.rc
        du, dm = direction.primitive[-1], direction.lo
        dz = self.ch.action(rc.primitive[-1], du, dm, lapw=rc.lapw)
        dzpw = self.ch.action(rc.primitive[-1], du, np.zeros_like(dm), lapw=rc.lapw) if rc.nlo else dz
        dp = np.einsum("i,min->mn", du[0], self.zpw)
        dd = np.einsum("i,min->mn", du[2], self.z)
        return (
            self.matching(dz, dzpw)
            + trace_pair(dp, self.d, self.f)
            + trace_pair(dd, self.p, self.f)
            + np.sum(self.rho * direction.kinetic)
            - np.sum(self.rho_e * direction.overlap)
        )


class Nonspherical:
    """Integrate angular/radial kernels once per atom and strain direction."""

    def __init__(self, radials, harmonics, potentials, cubic):
        self.phi = {l: r.primitive for l, r in radials.items()}
        counts = {l: p.shape[-1] for l, p in self.phi.items()}
        self.metric = radials[0].overlap_metric
        self.layout = RadialAngularLayout(
            counts,
            harmonics,
            gaunt_matrices=cubic_potential_gaunt(counts, harmonics) if cubic else None,
        )
        self.v = potentials
        self.kernel = self.integral(self.phi, self.phi, self.v)

    def integral(self, left, right, v):
        return self.layout.potential(
            nonspherical_radial_pairs(self.layout, left, right, self.metric, v)
        )

    def tangent(self, dirs, dv=None):
        dp = {l: dirs[l].primitive for l in self.phi if l in dirs}
        # Missing SELECT directions have identically zero radial response.
        if not dp and dv is None:
            return np.zeros_like(self.kernel)
        dp = {l: dp.get(l, np.zeros_like(p)) for l, p in self.phi.items()}
        left = self.integral(dp, self.phi, self.v)
        # d<phi|V|phi> has one term from each radial leg and one from dV.
        result = left + left.conj().T
        if dv is not None:
            result += self.integral(self.phi, self.phi, dv)
        return result


class PlaneWaves:
    """Tabulate the sphere mask and its strain derivatives by G-G'.

    On the native upper triangle the factor of two includes the conjugate
    lower triangle. Use the same ordering for the LAPW Wronskian term.
    """

    def __init__(self, extent, s, reps, fields, lattice, strains, complex_case):
        self.shape = tuple(2 * extent + 1)
        labels = np.indices(self.shape).reshape(3, -1).T - extent
        self.origin = extent
        q = lattice.momenta(labels)
        length = np.linalg.norm(q, axis=1)
        self.theta = np.all(labels == 0, axis=1).astype(complex)
        self.dtheta = np.zeros((len(strains), len(q)), complex)
        self.phase = []
        start = 0
        for mult, r in zip(s.mult, s.rmt):
            phase = np.exp(-2j * np.pi * (labels @ s.pos[start : start + mult].T)).sum(axis=1)
            self.phase.append(phase)
            start += mult
            x = r * length
            form = np.divide(spherical_jn(1, x), x, out=np.full_like(x, 1 / 3), where=x != 0)
            scale = 4 * np.pi * r**3 / lattice.volume
            self.theta -= scale * form * phase
            for j, e in enumerate(strains):
                gamma = np.divide(
                    np.einsum("ni,ni->n", q @ e, q), length**2, out=np.zeros_like(x), where=x != 0
                )
                self.dtheta[j] += (
                    scale * phase * (np.trace(e) * form + gamma * (spherical_jn(0, x) - 3 * form))
                )
        owners, points, phase = star_members(reps, s.timat.transpose(0, 2, 1), s.tau, complex_case)
        use = np.all(np.abs(points) <= extent, axis=1)
        idx = np.ravel_multi_index((points[use] + extent).T, self.shape)
        # LAPW1 writes conjugated coefficients for a complex calculation.
        # Its upper Hamiltonian triangle carries CONJG(V(G_row-G_col)).
        if len(np.unique(idx)) != len(idx):
            raise ValueError("overlapping interstitial potential stars")
        self.dv = np.zeros_like(self.dtheta)
        for j, field in enumerate(fields):
            self.dv[j, idx] = (field[owners[use]] * phase[use]).conj()

    def trace(self, q, g, c, f, eps, strains, spheres, radial, volume):
        # Bound the pair arrays per rank even for a low-symmetry supercell.
        n = len(q)
        rows = max(1, min(n, 131072 // n))
        total = np.zeros((len(strains), 3))
        for first in range(0, n, rows):
            last = min(n, first + rows)
            i, j = np.triu_indices(last - first, m=n - first)
            total += self.block(
                first, last, i + first, j + first, q, g, c, f, eps, strains, spheres, radial, volume
            )
        return total

    def block(self, first, last, i, j, q, g, c, f, eps, strains, spheres, radial, volume):
        key = np.ravel_multi_index((g[i] - g[j] + self.origin).T, self.shape)
        weight = np.where(i == j, 1.0, 2.0)
        rho = ((c[first:last].conj() * f) @ c.T)[i - first, j] * weight
        rho_e = ((c[first:last].conj() * (f * eps)) @ c.T)[i - first, j] * weight
        kinetic = np.einsum("ij,ij->i", q[i], q[j])
        result = np.zeros((len(strains), 3))
        length = np.linalg.norm(q, axis=1)
        unit = np.divide(q, length[:, None], out=np.zeros_like(q), where=length[:, None] != 0)
        unit[length == 0, 2] = 1.0
        cos = np.clip(np.einsum("ij,ij->i", unit[i], unit[j]), -1, 1)
        # The Jacobi representation of the derivative stays finite at +/-1.
        from scipy.special import eval_legendre, eval_jacobi

        ls = {l for bank in spheres.values() for l, v in bank.items() if v.rc.lapw}
        for d, e in enumerate(strains):
            qe = q @ e
            dt = -2 * np.einsum("ij,ij->i", qe[i], q[j]) * self.theta[key]
            result[d, 0] = (rho @ dt + (rho * kinetic - rho_e) @ self.dtheta[d, key]).real
            result[d, 1] = (rho @ self.dv[d, key]).real
            dr = -np.einsum("ij,ij->i", qe, unit)
            du = np.divide(
                -qe - dr[:, None] * unit,
                length[:, None],
                out=np.zeros_like(qe),
                where=length[:, None] != 0,
            )
            dcos = np.einsum("ij,ij->i", du[i], unit[j]) + np.einsum("ij,ij->i", unit[i], du[j])
            for l in sorted(ls):
                leg = eval_legendre(l, cos)
                dleg = -np.trace(e) * leg
                if l:
                    dleg += 0.5 * (l + 1) * eval_jacobi(l - 1, 1, 1, cos) * dcos
                for a, bank in spheres.items():
                    op = bank[l]
                    if not op.rc.lapw:
                        continue
                    (b, slope), (db, dslope) = matching_direction(l, op.rc.rmt, length, dr)
                    pair = slope[i] * b[j] - b[i] * slope[j]
                    dpair = dslope[i] * b[j] + slope[i] * db[j] - db[i] * slope[j] - b[i] * dslope[j]
                    fac = (4 * np.pi * (2 * l + 1) / volume) * (rho * self.phase[a][key]).real
                    result[d, 0] += op.triangle * (fac @ (dleg * pair + leg * dpair))
                    triangle = fac @ (leg * pair)
                    field, search = radial[d][a]
                    result[d, 1] += field[l].triangle * triangle
                    if l in search:
                        result[d, 2] += search[l].triangle * triangle
        return result


def site_trace(
    a,
    q,
    phase,
    c,
    npw,
    eps,
    f,
    groups,
    frame,
    strains,
    spheres,
    nonspherical,
    radial,
    ns_kernels,
    volume,
):
    length = np.linalg.norm(q, axis=1)
    local = q @ frame.T
    globals_, locals_ = {}, {}
    for l, kernel in spheres.items():
        rc = kernel.rc

        def channel(directions):
            return PreparedAugmentationChannel(
                l, rc.rmt, volume, directions, length, phase, c, npw, groups[l]
            )

        globals_[l] = SphereTrace(kernel, channel(q), eps, f)
        if nonspherical is not None and l in nonspherical.phi:
            locals_[l] = channel(local)
    if locals_:
        z = np.concatenate(
            [
                ch.value(
                    spheres[l].rc.primitive[-1], spheres[l].rc.lo_coefficients, lapw=spheres[l].rc.lapw
                ).reshape(-1, len(f))
                for l, ch in locals_.items()
            ]
        )
        ns_gradient = nonspherical.kernel @ z
        ns_density = (z * f) @ z.conj().T
    totals = np.zeros((len(strains), 3))
    for d, e in enumerate(strains):
        dq = -q @ e
        dr = np.divide(
            np.einsum("ij,ij->i", q, dq), length, out=np.zeros_like(length), where=length != 0
        )
        field, search = radial[d][a]

        def geometric_channel(ch, directions, velocity, l):
            return augmentation_geometry_direction(
                ch, directions, velocity, length, dr, phase, c, npw, groups[l], volume, np.trace(e)
            )[0]

        for l, tr in globals_.items():
            totals[d, 0] += tr.geometry(geometric_channel(tr.ch, q, dq, l))
            totals[d, 1] += tr.radial(field[l])
            if l in search:
                totals[d, 2] += tr.radial(search[l])
        if locals_:
            dots = [[], [], []]
            for l, ch in locals_.items():
                rc = spheres[l].rc
                dot = geometric_channel(ch, local, dq @ frame.T, l)
                g = dot.value(rc.primitive[-1], rc.lo_coefficients, lapw=rc.lapw)
                dots[0].append(g.reshape(-1, len(f)))
                for values, bank in zip(dots[1:], (field, search)):
                    dz = (
                        ch.action(rc.primitive[-1], bank[l].primitive[-1], bank[l].lo, lapw=rc.lapw)
                        if l in bank
                        else np.zeros_like(g)
                    )
                    values.append(dz.reshape(-1, len(f)))
            for out, values in enumerate(dots):
                totals[d, out] += 2 * trace_pair(np.concatenate(values), ns_gradient, f)
            for out, dk in enumerate(ns_kernels[d][a], 1):
                totals[d, out] += np.einsum("ij,ji->", ns_density, dk).real
    return totals


def ordinary_stress(directory, case, pc, library, parallel, progress, scalar_solver="dftKS"):
    from wien_response_density import Density

    d = Path(directory)
    units = entries((d / "lapw1.def").read_text())
    complex_case = units[5].endswith(".in1c")
    parts = vector_parts(d / units[10], d, d / units[4])
    mat = _snapshot_inputs(case, d, complex_case, dft=True, vector_path=parts[0][0])
    s = mat.s
    lattice = NativeLattice.from_structure(s)
    axes, _ = native_site_frames(s)
    strains = invariant_strains(s)
    records, weights = load_vectors(d / units[10], s.nat, mat.nlo_total, parallel, parts=parts)
    in2 = d / (case + (".in2c" if complex_case else ".in2"))
    temp = native_temperature(in2)
    emin, ne = map(float, in2.read_text().splitlines()[1].split()[:2])
    mu, occupations_k = occupations(records, weights, temp, ne, emin, parallel)
    scf2 = d / (case + ".scf2")
    if scf2.is_file():
        levels = [
            float(line.split("=")[-1])
            for line in scf2.read_text().splitlines()
            if line.startswith(":FER")
        ]
        if not levels or abs(mu - levels[-1]) > 2e-9:
            raise ValueError("vector occupations disagree with the final LAPW2 Fermi level")
    # The occupation of the highest saved band bounds every higher band.
    # A partially occupied truncation requires additional LAPW1 eigenstates.
    tail = parallel.reduce(
        max(2 * (r.nbasis - r.nstored) * expit((mu - r.energies[-1]) / temp) for r in records), "max"
    )
    if tail > 1e-12:
        raise ValueError(
            "the stored LAPW1 bands do not bound the omitted thermal charge "
            f"below 1e-12 (bound {tail:.3g}); save more bands"
        )
    maps, details = searched_energy_derivatives(
        d,
        case,
        complex_vectors=complex_case,
        library=library,
        scalar_solver=scalar_solver,
        snapshot_inputs=mat,
    )
    in1 = d / (case + (".in1c" if complex_case else ".in1"))
    lmax, lns = scalar_angular_cutoffs(in1, mat.header, dftks=(scalar_solver == "dftKS"))
    reps = np.array(list(read_potential_file(d / (case + ".vns"), s.jrj).interstitial))
    select, coords = pc.hartree.native_potential_output(
        range(s.nat),
        {a: list(h) for a, h in enumerate(mat.vns) if h},
        reps,
        complex_interstitial=complex_case,
    )
    den = PreparedDensityFunctional(pc)
    core = CoreEigenvalueFunctional.from_state(pc)
    core_terms, den_terms, fields = [], [], []
    for e in strains:
        potential, pieces = diagonal_strain_potential(pc, e)
        fields.append(coords.unpack(select.matvec(potential)))
        core_terms.append(core.action(potential))
        den_terms.append(den.explicit(e, potential_parts=pieces)[0])
    # Retain the SCF residual in the same transported density coordinates as the screened report.
    raw = Density(d / (case + ".clmval"), d / (case + ".struct"))
    raw.add(Density(d / (case + ".clmcor"), d / (case + ".struct")))
    from lapw_response_policy import inm_charge_policy
    _, normalization = inm_charge_policy(d / (case + ".inm"))
    norm = pc.normalization(raw, float(np.dot(s.mult, s.Znuc)), enabled=normalization)
    residual = float(np.linalg.norm(norm.central - pc.input_density.vector()))
    extent = parallel.reduce(
        np.max([np.ptp(r.labels[:, : r.nbasis - r.nlo], axis=1) for r in records], axis=0), "max"
    )
    waves = PlaneWaves(extent, s, reps, [field[2] for field in fields], lattice, strains, complex_case)
    result = np.zeros((len(strains), 3))
    total_electrons = 0.0
    with ExitStack() as stack:
        _, radials = prepare_radial_contexts(mat, lmax, scalar_solver, stack, library)
        spheres = {a: {l: Sphere(rc) for l, rc in bank.items()} for a, bank in radials.items()}
        ns = {
            a: Nonspherical(
                {l: r for l, r in bank.items() if l <= lns},
                list(mat.vns[a]),
                np.array(list(mat.vns[a].values())).T,
                s.iatnr[a] > 0,
            )
            for a, bank in radials.items()
            if mat.vns[a]
        }
        radial, ns_kernels = [], []
        for spherical, non_spherical, _ in fields:
            dv = np.split(spherical, np.cumsum(s.jrj)[:-1])
            dirs, nsk = {}, {}
            for a, bank in spheres.items():
                field, search = {}, {}
                for l, op in bank.items():
                    field[l] = op.tangent(dv[a], np.zeros(op.rc.nlo + 1))
                    if (a, l) in maps:
                        search[l] = op.tangent(np.zeros_like(dv[a]), maps[a, l] @ dv[a])
                dirs[a] = field, search
                if a in ns:
                    nsk[a] = ns[a].tangent(field, non_spherical[a]), ns[a].tangent(search)
            radial.append(dirs)
            ns_kernels.append(nsk)
        for index, (rec, f) in enumerate(zip(records, occupations_k)):
            if index % max(1, len(records) // 10) == 0 and parallel.root:
                progress(f"Ordinary stress: k point {index + 1}/{len(records)} on rank 0")
            eps = rec.energies
            total_electrons += f.sum()
            # The diagonal trace needs no virtual eigenvectors. Drop only exact zero weights.
            active = f != 0
            if not np.any(active):
                continue
            eps, f = eps[active], f[active]
            c = np.ascontiguousarray(rec.coefficients[:, :, 0][:, active])
            if not np.any(c.imag):
                c = np.ascontiguousarray(c.real)
            if not np.all(np.isfinite(eps)) or not np.all(np.isfinite(c)):
                raise ValueError("nonfinite occupied band")
            g = rec.labels.T
            q = lattice.momenta(g + rec.reciprocal_k)
            npw = rec.nbasis - rec.nlo
            result += waves.trace(
                q[:npw], g[:npw], c[:npw], f, eps, strains, spheres, radial, lattice.volume
            )
            first = 0
            for a, mult in enumerate(s.mult):
                groups = {
                    l: [npw + mat.lo_indices[a, l, j] for j in range(op.rc.nlo)]
                    for l, op in spheres[a].items()
                }
                for site in range(first, first + mult):
                    phase = np.exp(2j * np.pi * (g @ s.pos[site]))
                    result += site_trace(
                        a,
                        q,
                        phase,
                        c,
                        npw,
                        eps,
                        f,
                        groups,
                        s.rotloc[a] @ axes[site],
                        strains,
                        spheres[a],
                        ns.get(a),
                        radial,
                        ns_kernels,
                        lattice.volume,
                    )
                first += mult
    geometry, potential, search = parallel.sum(result).T
    if abs(parallel.sum(total_electrons) - ne) > 1e-7:
        raise ValueError("occupation sum differs from the LAPW2 valence charge")
    partial = geometry + potential + search + core_terms + den_terms
    stress = stress_from_contractions(strains, partial, lattice.volume)
    gpa = stress * RY_BOHR3_TO_GPA
    return dict(
        case=case,
        observable="Mermin DFT stress at fixed material input density and fixed IN1 reference EF",
        stress_approximation="fixed-input",
        stress_ready=True,
        full_tensor_within_symmetry=True,
        charge_transport="MT radial and interstitial Fourier density transported by (V/V0)^(1/3)",
        converged=True,
        stress_applied=False,
        diagnostic_only=False,
        strains=strains.tolist(),
        derivatives_Ry=partial.tolist(),
        explicit_Ry=partial.tolist(),
        stress_Ry_Bohr3=stress.tolist(),
        stress_GPa=gpa.tolist(),
        mean_tensile_stress_GPa=float(np.trace(gpa) / 3),
        compression_pressure_GPa=float(-np.trace(gpa) / 3),
        fixed_energy_explicit_parts=dict(
            lattice_geometry_Ry=geometry.tolist(),
            lattice_explicit_potential_Ry=potential.tolist(),
            core_explicit_Ry=core_terms,
            density_explicit_Ry=den_terms,
        ),
        search_details=details,
        searched_energy_Ry=search.tolist(),
        central=dict(
            common_mu_Ry=mu,
            omitted_charge_bound=float(tail),
            kpoints=int(parallel.sum(len(records))),
            central_fixed_point_residual_norm=residual,
        ),
        parallel=dict(ranks=parallel.size, distribution="k points"),
    )


def run_ordinary(
    snapshot,
    case,
    output,
    library,
    parallel,
    progress,
    fft_shape,
    expected,
    policy,
    fixed_point_tolerance,
    start,
):
    """Build only the field and core geometry needed by the explicit derivative."""
    from dftPot.dftpot_geometry import case_geometry
    from dftPot.lapw_native_potential_export import save_geometry_core
    from lapw_potential_core_state import load_potential_core_state

    def prepare_fields():
        meta, density, structure, angular = case_geometry(snapshot, case, fft_shape)
        save_geometry_core(
            snapshot,
            case,
            archive,
            structure,
            density,
            meta["fft_shape"],
            meta["functional"],
            angular,
            meta["ncon"],
            False,
            independent=True,
        )

    archive = snapshot / "potential_core.npz"
    progress("Preparing the fixed-density potential and core derivatives")
    parallel.root_call(prepare_fields)
    pc = load_potential_core_state(archive, expected_fingerprints=expected, parallel=parallel)
    field_time = time.perf_counter() - start
    solver = json.loads((snapshot / "preparation.json").read_text()).get("matrix_quadrature", "dftKS")
    report = ordinary_stress(snapshot, case, pc, library, parallel, progress, scalar_solver=solver)
    report["matrix_quadrature"] = solver
    residual = report["central"]["central_fixed_point_residual_norm"]
    if (
        not np.isfinite(residual)
        or not np.isfinite(fixed_point_tolerance)
        or fixed_point_tolerance <= 0
    ):
        raise ValueError("invalid central charge-map residual or tolerance")
    warning = None
    if residual > fixed_point_tolerance:
        warning = f"Central charge-map residual {residual:g} exceeds {fixed_point_tolerance:g} in native density coordinates"
        progress("WARNING: " + warning)
    report["charge_fixed_point"] = dict(
        residual_norm=residual,
        warning_threshold=fixed_point_tolerance,
        within_threshold=warning is None,
        warning=warning,
        metric="unweighted Euclidean norm of native density entries",
    )
    seconds = parallel.reduce(time.perf_counter() - start, "max")
    report.update(
        physical_policy=policy.record(),
        source_fingerprints=expected,
        snapshot=str(snapshot),
        radial_library_sha256=hashlib.sha256(library.read_bytes()).hexdigest(),
        timings=dict(total_seconds=seconds, prepare_potential_core_seconds=field_time),
    )
    parallel.root_call(
        lambda: (output / "report.json").write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n"
        )
    )
    progress(f"Mean tensile stress: {report['mean_tensile_stress_GPa']:.9f} GPa")
    return report
