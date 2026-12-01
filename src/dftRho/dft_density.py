#!/usr/bin/env python3
"""Scalar nonmagnetic TEMPS valence charge from LAPW1 vectors, without LAPW2.

Use the initialized CLMSUM as the harmonic and reciprocal-star layout.
Integrate all saved bands at their true k weights, allowing variable band
counts. The radial solutions at the vector's linearization energies and the
local-orbital matching use the radial integrator and quadrature of the
selected band solver in both the SCF and response calculations.
"""

import argparse
import json
from contextlib import ExitStack
from pathlib import Path

import numpy as np
from scipy.fft import next_fast_len
from scipy.optimize import brentq
from scipy.linalg.blas import zherk
from scipy.special import entr, expit, spherical_jn
from lapw_valence_state import _snapshot_inputs, prepare_radial_contexts, scalar_angular_cutoffs
from dftRho.lapw_dft_fermi import native_temperature
from dftRho.lapw_dft_vector import load_vectors, vector_parts
from lapw_lattice import NativeLattice, native_site_frames
from lapw_augmentation_response import successive_harmonics
from dftRho.lapw_density_response import FourierStars, InterstitialDensity, MuffinTinDensity
from response_parallel import ResponseParallel
from wien_response_density import Density


def occupations(records, weights, temperature, electrons, emin, parallel):
    """The same global number equation is solved on every rank."""
    energies = [r.energies for r in records]
    if parallel.reduce(any(np.any(e < emin) for e in energies), "max"):
        raise ValueError(
            "a vector energy lies below the LAPW2 EMIN; split semicore windows unsupported"
        )
    low = parallel.reduce(min(map(np.min, energies)), "min") - 80 * temperature
    high = parallel.reduce(max(map(np.max, energies)), "max") + 80 * temperature

    def number(mu):
        local = sum(
            2 * w * np.sum(expit((mu - e) / temperature))
            for e, w in zip(energies, weights)
        )
        return parallel.sum(local) - electrons

    mu = brentq(number, low, high, xtol=1.0e-14)
    f = [2 * w * expit((mu - e) / temperature) for e, w in zip(energies, weights)]
    return mu, f


def plane_wave_matching(radial, lengths):
    """Radial matching weights shared by all equivalent sites at this k.

    Combine j_l and q*j_l' with the boundary values before projecting onto
    bands. An APW channel has only the value condition, so needs no slope.
    """
    weights = {}
    for ell, rc in radial.items():
        radius = rc.rmt
        boundary = rc.primitive[-1]
        lo = rc.lo_coefficients
        if boundary.shape != (4, 2 + rc.nlo) or lo.shape != (2 + rc.nlo, rc.nlo):
            raise ValueError("radial primitive/LO dimensions disagree")
        if any(np.iscomplexobj(x) or not np.isfinite(x).all() for x in (boundary, lo)):
            raise ValueError("invalid radial boundary values")
        bessel = spherical_jn(ell, lengths * radius)
        if rc.lapw:
            slope = lengths * spherical_jn(ell, lengths * radius, derivative=True)
            weights[ell] = (radius * (boundary[0, 1] * slope - boundary[2, 1] * bessel),
                            radius * (boundary[2, 0] * bessel - boundary[0, 0] * slope))
        else:
            if boundary[0, 0] == 0:
                raise ValueError("singular APW boundary value")
            weights[ell] = (radius * bessel / boundary[0, 0],)
    return weights


def site_coefficients(radial, weights, groups, directions, phase, coefficients, npw, volume,
                      *, work_bytes=32 * 1024**2):
    """Return Z[(l,m,radial),band] from the matching matrix times the KS vectors.

    Plane-wave and local-orbital rows enter the same product. Split the basis
    rows on large cells to bound the scratch matching matrix per MPI rank.
    Only one degree of spherical harmonics is needed at a time.
    """
    nrow = len(coefficients)
    ncomponent = sum((2 * ell + 1) * (2 + rc.nlo) for ell, rc in radial.items())
    rows_per_block = max(1, work_bytes // (16 * ncomponent))
    norm = 4 * np.pi / np.sqrt(volume)
    result = None
    for first in range(0, nrow, rows_per_block):
        stop = min(nrow, first + rows_per_block)
        npw_block = max(0, min(npw, stop) - first)
        matrix = np.zeros((stop - first, ncomponent), dtype=complex)
        column = 0
        for ell, ylm in enumerate(successive_harmonics(max(radial), directions[first:stop])):
            if ell not in radial:
                continue
            rc = radial[ell]
            width = (2 * ell + 1) * (2 + rc.nlo)
            block = matrix[:, column:column + width].reshape(stop - first, 2 * ell + 1, 2 + rc.nlo)
            angular = (norm * 1j**ell) * ylm.T.conj() * phase[first:stop, None]
            if npw_block:
                for i, weight in enumerate(weights[ell]):
                    block[:npw_block, :, i] = angular[:npw_block] * weight[first:first + npw_block, None]
            for j, indices in enumerate(groups[ell]):
                rows = indices[(indices >= first) & (indices < stop)] - first
                block[rows] = angular[rows, :, None] * (rc.rmt**2 * rc.lo_coefficients[:, j])
            column += width
        c = coefficients[first:stop]
        if np.iscomplexobj(c):
            partial = matrix.T @ c
        else:
            # For real KS vectors, one real BLAS product computes both parts
            # of the complex result. The last axis stores adjacent Re/Im pairs.
            pairs = c.T @ matrix.view(np.float64)
            partial = np.ascontiguousarray(pairs).view(np.complex128).T
        if result is None:
            result = partial
        else:
            result += partial
    return result


def inversion_partners(sites, positions, frames):
    """Visit exact inversion partners consecutively, tagging the second site.

    Check the actual coordinates and local frames used in the band expansion.
    A crystallographically equivalent atom may have a different local frame.
    """
    remaining = list(sites)
    order = []
    while remaining:
        site = remaining.pop(0)
        order.append((site, False))
        for other in remaining:
            translation = positions[site] + positions[other]
            if (np.array_equal(translation, np.rint(translation))
                    and np.array_equal(frames[other], -frames[site])):
                order.append((other, True))
                remaining.remove(other)
                break
    return order


def inversion_components(radial):
    """Row permutation m -> -m and Condon--Shortley sign, repeated for each radial function."""
    rows, signs = [], []
    offset = 0
    for ell, rc in sorted(radial.items()):
        nrad = 2 + rc.nlo
        indices = np.arange((2 * ell + 1) * nrad).reshape(-1, nrad)
        rows.extend(offset + indices[::-1].ravel())
        signs.extend(np.repeat([(-1)**m for m in range(-ell, ell + 1)], nrad))
        offset += indices.size
    return np.array(rows), np.array(signs)[:, None]


def compute(directory, case, library, parallel, complex_case=None, *, band_solver="wien2k24", force_parts=None, weight_file=None):
    d = Path(directory)
    # LAPW1 unit 10 can live under SCRATCH. Using a residual case.vector
    # in the working directory would silently mix two different band solutions.
    vector_path = d / (case + ".vector")
    klist = d / (case + ".klist")
    definition = d / "lapw1.def"
    if definition.is_file():
        from dmft2_step import entries

        units = entries(definition.read_text())
        vector_path = d / units[10]
        klist = d / units[4]
        if complex_case is None:
            complex_case = units[5].endswith(".in1c")
    if complex_case is None:
        complex_case = (d / (case + ".in1c")).is_file() and (
            d / (case + ".in1c")
        ).stat().st_size > 0
    suffix = "c" if complex_case else ""
    in2 = d / (case + ".in2" + suffix)
    temp = native_temperature(in2)
    emin, electrons = map(float, in2.read_text().splitlines()[1].split()[:2])
    parts = vector_parts(vector_path, d, klist)
    mat = _snapshot_inputs(case, d, complex_case, dft=True, vector_path=parts[0][0])
    s = mat.s
    lattice = NativeLattice.from_structure(s)
    axes, _ = native_site_frames(s)
    dens = Density(d / (case + ".clmsum"), d / (case + ".struct")).zeros()
    records, weights = load_vectors(vector_path, s.nat, mat.nlo_total, parallel, parts=parts)
    mu, f = occupations(records, weights, temp, electrons, emin, parallel)
    if weight_file is not None:
        # Only small per-band tables go to rank zero. Eigenvectors stay on their owner.
        local = [(r.kpoint, r.energies, occupation) for r, occupation in zip(records, f)]
        tables = parallel.comm.gather(local, root=0) if parallel.size > 1 else [local]
        parallel.root_call(lambda: write_weights(weight_file, tables, mu, temp, in2))

    lmax, lns = scalar_angular_cutoffs(
        d / (case + ".in1" + suffix), mat.header, dftks=band_solver == "dftKS"
    )
    reps = np.array(list(dens.pw))
    gs = [r.labels[:, : r.nbasis - r.nlo].T for r in records]
    extent = parallel.reduce(np.max([np.ptp(g, axis=0) for g in gs], axis=0), "max")
    rotations = s.timat.transpose(0, 2, 1)
    star_extent = np.max(abs(np.einsum("sij,qj->sqi", rotations, reps)), axis=(0, 1))
    shape = tuple(
        next_fast_len(int(n)) for n in 2 * np.maximum(extent, star_extent) + 1
    )
    stars = FourierStars(shape, reps, rotations, s.tau, complex_phases=complex_case)
    pw = np.zeros(len(reps), complex)
    with ExitStack() as stack:
        _, radial = prepare_radial_contexts(mat, lmax, band_solver, stack, library)
        forces = None
        if force_parts is not None:
            from dftRho.dft_valence_forces import ValenceForces

            forces = ValenceForces(mat, radial, dens, lattice, stars, lns)
        first = np.r_[0, np.cumsum(s.mult)[:-1]]
        frames = np.concatenate([s.rotloc[a] @ axes[i:i + s.mult[a]] for a, i in enumerate(first)])
        order = [inversion_partners(range(i, i + s.mult[a]), s.pos, frames) for a, i in enumerate(first)]
        inversion = [inversion_components(radial[a]) for a in range(s.nat)]
        moments = {}
        for rec, occ, g in zip(records, f, gs):
            c = rec.coefficients[..., 0]
            if not np.isfinite(c).all():
                raise ValueError("nonfinite LAPW vector coefficients")
            if not np.any(c.imag):
                c = np.ascontiguousarray(c.real)
            npw = len(g)
            q = lattice.momenta(rec.labels.T + rec.reciprocal_k)
            length = np.linalg.norm(q, axis=1)
            ir = InterstitialDensity(
                c[:npw], g, lattice.volume, stars, cache_wavefunctions=False
            )
            pw += ir.density_from_occupations(occ)
            sqrt_occ = np.sqrt(occ)
            # At q=0 the angular direction is conventional. A plane wave only
            # has l=0 there, but a local orbital need not, so evaluate such a
            # k point directly. Complex band coefficients also need both sites.
            reuse_inversion = not np.iscomplexobj(c) and not np.any(length[npw:] == 0)
            if forces is not None:
                forces.add_interstitial(ir, g, q[:npw], rec.energies, occ)
            for a in range(s.nat):
                weights_l = plane_wave_matching(radial[a], length[:npw])
                groups = {ell: [npw + mat.lo_indices[a, ell, j] for j in range(rc.nlo)]
                          for ell, rc in radial[a].items()}
                for slots in groups.values():
                    if slots:
                        rows = np.concatenate(slots)
                        if np.any(rows < npw) or np.any(rows >= len(c)) or len(np.unique(rows)) != len(rows):
                            raise ValueError("invalid or duplicate local orbital rows")
                sizes = [(2 * ell + 1) * (2 + rc.nlo) for ell, rc in sorted(radial[a].items())]
                if a not in moments:
                    count = sum(sizes)
                    moments[a] = np.zeros((count, count), dtype=complex, order="F")
                for site, partner in order[a]:
                    frame = frames[site]
                    local = q @ frame.T
                    phase = np.exp(2j * np.pi * (rec.labels.T @ s.pos[site]))
                    if partner and reuse_inversion:
                        # Opposite local q gives (-1)^l, and the site phase is
                        # conjugated. Together with i^l and Y_l,-m = (-1)^m
                        # Y_lm*, this gives Z(other,m) = (-1)^m Z(site,-m)*.
                        rows, signs = inversion[a]
                        z = signs * z[rows].conj()
                    else:
                        z = site_coefficients(radial[a], weights_l, groups, local, phase, c, npw, lattice.volume)
                    if forces is not None:
                        rates = lattice.momenta(rec.labels.T) @ frame.T
                        forces.add_site(a, radial[a], np.split(z, np.cumsum(sizes)[:-1]),
                                        local, length, phase, c, npw, groups, rates, rec.energies, occ)
                    # Z diag(f) Z† is Hermitian. Accumulate only its upper
                    # triangle, keeping every band's original TEMPS occupation.
                    weighted = np.asfortranarray(z * sqrt_occ)
                    moments[a] = zherk(1 / s.mult[a], weighted, beta=1, c=moments[a], overwrite_c=1)
        for a, upper in moments.items():
            matrix = upper + np.triu(upper, 1).conj().T
            keys = [k for k in dens.rad if k[0] == a]
            primitive = {l: rc.primitive[:, :2] for l, rc in radial[a].items()}
            small = 1 / 137.0359895**2 if "RELA" in s.mode else 4e-22
            mt = MuffinTinDensity(
                np.eye(len(matrix)),
                matrix,
                primitive,
                [k[1:] for k in keys],
                small,
            )
            dens.rad.update(zip(keys, mt.value()))
    dens.pw.update(zip(dens.pw, pw))
    # For TEMPS the scalar entering MIXER is the Mermin band free energy
    # sum f*eps - T*S, including the global k weights and spin degeneracy.
    band_free_energy = 0.0
    for rec, occ, w in zip(records, f, weights):
        prob = expit((mu - rec.energies) / temp)
        entropy = 2 * w * np.sum(entr(prob) + entr(1 - prob))
        band_free_energy += occ @ rec.energies - temp * entropy
    density = dens.from_vector(parallel.sum(dens.vector()))
    if forces is not None:
        force_parts.update(zip(("FVA","FSU"), forces.finish(density, parallel)))
    return (
        density,
        mu,
        parallel.sum(band_free_energy),
        electrons,
    )


def write_weights(path, tables, mu, temperature, in2):
    """Write WIEN2k's TEMPS weight ledger, including its two energy conventions.

    The SCF Fermi level is mu. The first number in the weight file is the
    upper energy used by LAPW2, mu + 30 kBT. The second is the highest gap
    meeting the two semicore separation criteria of the active IN2.
    """
    from tempfile import NamedTemporaryFile
    from itertools import chain

    rows = sorted(chain.from_iterable(tables), key=lambda row: row[0])
    fields = in2.read_text().splitlines()[1].split()
    # Older inputs may end after NE, followed immediately by a comment.
    gaps = [0.5, 0.05]
    for j, word in enumerate(fields[2:4]):
        try:
            gaps[j] = float(word.replace("D","E").replace("d","e"))
        except ValueError:
            break
    if gaps[0] < 1e-3:
        gaps[0] = 0.5
    count = max(len(e) for _, e, _ in rows)
    low, high = np.full(count, np.inf), np.full(count, -np.inf)
    for _, e, _ in rows:
        np.minimum(low[:len(e)], e, out=low[:len(e)])
        np.maximum(high[:len(e)], e, out=high[:len(e)])
    # WIEN scans the upper band of each candidate gap from NUME-1 to 2
    # (one-based). Its highest saved band is outside this semicore search.
    above = low[1:-1]
    below = high[:len(above)]
    separated = (below < mu - gaps[0]) & (above - gaps[1] > below)
    separation = above[separated][-1] - gaps[1] if np.any(separated) else -999.0
    with NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as handle:
        tmp = Path(handle.name)
        try:
            handle.write(f"{mu+30*temperature:23.16E} {separation:23.16E} TEMP\n")
            handle.write(f"{len(rows):8d} K-POINTS\n")
            for k, energies, occupations in rows:
                handle.write(f"K-PNT {k:8d}:{len(energies):8d} BANDS\n")
                for n, (energy, occupation) in enumerate(zip(energies, occupations), 1):
                    handle.write(f"{k:8d} {n:8d} {energy:23.16E} {occupation:23.16E}\n")
            handle.close()
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)


def write_valence(path, density):
    """WIEN CLMVAL stores the monopole divided by sqrt(4 pi)."""
    from lapw_field_io import write_field

    write_field(path, density, "clmval")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, default=Path("."))
    p.add_argument("--case", required=True)
    p.add_argument(
        "--library", type=Path, default=None, help="path to liblapw_response.so (default: installed eDMFT library)"
    )
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--band-solver", choices=("wien2k24", "dftKS"), default="wien2k24",
                   help="radial basis used to create the supplied eigenvectors")
    p.add_argument(
        "--vectors", choices=("real", "complex"), help="active LAPW1 vector convention"
    )
    p.add_argument(
        "--fermi-record",
        type=Path,
        help="save the chemical potential for response replay",
    )
    p.add_argument(
        "--scf", type=Path, help="write the charge-only SCF2 band free energy"
    )
    p.add_argument("--weight-file", type=Path, help="write the WIEN2k band occupation file")
    p.add_argument("--mpi", action="store_true")
    p.add_argument("--forces", action="store_true", help="add ordinary valence and surface forces to SCF2")
    a = p.parse_args()
    if a.forces and not a.scf:
        p.error("--forces requires --scf")
    force_parts = {} if a.forces else None
    par = ResponseParallel.world() if a.mpi else ResponseParallel()
    density, mu, band_energy, electrons = compute(
        a.directory,
        a.case,
        a.library,
        par,
        None if a.vectors is None else a.vectors == "complex",
        band_solver=a.band_solver, force_parts=force_parts, weight_file=a.weight_file,
    )
    if par.root:
        if not np.isfinite(band_energy) or not np.all(np.isfinite(density.vector())):
            raise ValueError("nonfinite DFT density or band free energy")
        write_valence(a.output, density)
        if a.scf:
            from lapw_force_io import force_rows
            forces = "" if force_parts is None else "".join(force_rows(tag, vectors) for tag,vectors in force_parts.items())
            a.scf.write_text(
                f":NOE  : NUMBER OF ELECTRONS          = {electrons:11.6f}\n"
                f":FER  : F E R M I - ENERGY(FERMI-SM.)= {mu:15.12f}\n"
                f":SUM  : SUM OF EIGENVALUES =  {band_energy:20.10f}\n" + forces
            )
        if a.fermi_record:
            a.fermi_record.write_text(json.dumps({"mu_Ry": float(mu)}) + "\n")
        print(f"Fermi energy {mu:.12f} Ry")


if __name__ == "__main__":
    main()
