#!/usr/bin/env python3
"""V K pre-edge, atomic d2 -> d3 powder quadrupole model (energies in eV).

For a five-orbital V case without spin-orbit coupling:
    v_preedge.py . --require-fulls --out preedge --plot

For a matrix CIX, use the atomic eigenenergies, creation matrices and
Probability.dat from the same impurity solve. No separate diagonalization
or DC shift is required. Also supports a Slater reconstruction from older
Ising runs with determinant labels, Trans.dat and case.outputdmf1.
Relative energies in eV. Intensities are conditional on a d2 initial ion.
Requires NumPy and SciPy. See src/doc/v_preedge/index.html.
"""

import argparse
import ast
import itertools
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import special
from scipy.linalg import eigh
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.signal import find_peaks


def require(ok, message):
    if not ok:
        raise ValueError(message)


def determinant(label):
    """Local orbital order matches Trans.dat; bits 0..4 up, 5..9 down."""
    require(re.fullmatch(r"[0ud2]{5}", label), f"Unsupported CIX determinant {label}")
    return sum(
        (1 << j if x in "u2" else 0) + (1 << (j + 5) if x in "d2" else 0) for j, x in enumerate(label)
    )


def sector(n):
    return [sum(1 << i for i in occupied) for occupied in itertools.combinations(range(10), n)]


def read_cix(path):
    lines = iter(path.read_text().splitlines())

    def row():
        return next(s for s in lines if s.partition("#")[0].strip())

    try:
        # data_rows consumes only the header, leaving determinant comments intact.
        count, largest, groups, levels = read_header(data_rows(lines))
        require(largest == 1, "Ising reconstruction requires scalar blocks.")
        states, energies = {}, {}
        for _ in range(count):
            values, _, comment = row().partition("#")
            fields = values.split()
            idx, n = map(int, fields[:2])
            label = comment.split()
            require(
                len(label) >= 2 and abs(abs(float(label[1])) - 1) < 1e-7,
                f"CIX state {idx} has no unique determinant label.",
            )
            key = determinant(label[0])
            require(
                n == key.bit_count()
                and int(fields[4]) == 1
                and idx not in states
                and key not in energies,
                f"Inconsistent CIX state {idx}.",
            )
            states[idx] = key
            energies[key] = float(fields[15])
    except (StopIteration, IndexError) as exc:
        raise ValueError(f"Incomplete/unsupported CIX file {path}") from exc
    for n in (2, 3):
        require(all(d in energies for d in sector(n)), f"CIX missing d{n} states.")
    return levels, states, energies, groups


@dataclass
class Block:
    charge: int
    states: slice  # rows in the dense matrix of this charge sector
    targets: list  # destination block per spin orbital, zero for an empty operator
    energy: np.ndarray
    spin: np.ndarray

    @property
    def size(self):
        return self.states.stop - self.states.start


def data_rows(stream):
    for line in stream:
        data = line.partition("#")[0].strip()
        if data:
            yield data.split()


def read_header(rows):
    sites, count, baths, largest = map(int, next(rows))
    require(
        sites == 1 and baths == 10 and count > 0 and largest > 0,
        "Expected one V site with ten scalar spin-orbital baths.",
    )
    groups = []
    for a in range(10):
        bath, dim, group = map(int, next(rows)[:3])
        require(bath == a and dim == 1, "Expected ten diagonal baths in up/down order.")
        groups.append(group)
    raw = np.array(next(rows), dtype=float)
    require(
        groups[:5] == groups[5:]
        and min(groups) >= 0
        and max(groups) < len(raw)
        and np.all(np.isfinite(raw)),
        "Invalid up/down bath indices or onsite energies.",
    )
    return count, largest, np.array(groups[:5]), raw[groups[:5]]


def generator_keyword(path):
    """The CIX header itself does not distinguish Full from FullS."""
    if path.is_file():
        with path.open() as stream:
            command = stream.readline()
        match = re.search(r"""\bCoulombF\s*=\s*['"]?([\w]+)""", command)
        if match:
            return match[1]
    return None


def read_blocks(rows, count, largest):
    blocks = {}
    dimensions = [0] * 11
    for idx in range(1, count + 1):
        fields = next(rows)
        number, n = map(int, fields[:2])
        size = int(fields[4])
        require(
            number == idx and 0 <= n <= 10 and 0 < size <= largest and len(fields) == 15 + 2 * size,
            f"Invalid CIX block {idx}.",
        )
        targets = list(map(int, fields[5:15]))
        energy, spin = np.array(fields[15:], dtype=float).reshape(2, size)
        require(
            np.isfinite(energy).all() and np.isfinite(spin).all(),
            f"Nonfinite energy or spin in CIX block {idx}.",
        )
        start = dimensions[n]
        dimensions[n] += size
        blocks[idx] = Block(n, slice(start, dimensions[n]), targets, energy, spin)
    require(
        dimensions[:4] == [1, 10, 45, 120],
        "The vacuum, d1, d2 and d3 sectors must be complete for this five-orbital analysis.",
    )
    return blocks, dimensions


def measured_populations(path, blocks):
    """CTQMC counts blocks from one and eigenstates inside a block from zero."""
    probabilities = {idx: np.full(block.size, np.nan) for idx, block in blocks.items()}
    with path.open() as stream:
        for fields in data_rows(stream):
            require(len(fields) >= 3, f"Invalid probability row in {path}.")
            idx, sub = map(int, fields[:2])
            p = float(fields[2])
            require(idx in blocks and 0 <= sub < blocks[idx].size, f"Unknown CIX state {idx},{sub}.")
            require(
                np.isnan(probabilities[idx][sub]) and np.isfinite(p),
                f"Duplicate or nonfinite probability for CIX state {idx},{sub}.",
            )
            probabilities[idx][sub] = p
    flat = np.concatenate(list(probabilities.values()))
    norm = flat.sum()
    require(
        np.isfinite(norm) and abs(norm - 1) < 1e-3,
        f"Missing states or incorrect Probability.dat normalization (sum {norm:.8g}).",
    )
    # MC estimates are signed. Preserve the weights (and report their negative mass)
    # rather than biasing weakly populated levels by clipping them to zero.
    neg = -flat[flat < 0].sum() / norm
    if neg > 1e-9:
        print(f"Warning: negative histogram weight {neg:.3g}; check Monte Carlo statistics.")
    for values in probabilities.values():
        values /= norm
    return probabilities


def native_matrices(rows, blocks, dimensions, probabilities):
    # F[a,f,i] = <f|d†_a|i>. Only the first three charge-sector matrices
    # are needed in memory. Stream the others to check orbital occupations.
    creators_by_n = [np.zeros((10, dimensions[n + 1], dimensions[n]), dtype=complex) for n in range(3)]
    occupation = np.zeros(10)
    for idx, block in blocks.items():
        for a, target in enumerate(block.targets):
            fields = next(rows)
            src, dst, ni, nf = map(int, fields[:4])
            require((src, dst) == (idx, target), f"CIX operator order mismatch at {idx},{a}.")
            if dst == 0:
                require((ni, nf, len(fields)) == (0, 0, 4), "Malformed empty CIX transition.")
                continue
            require(dst in blocks, f"Invalid destination block {dst}.")
            dest = blocks[dst]
            require(
                (ni, nf) == (block.size, dest.size)
                and dest.charge == block.charge + 1
                and len(fields) == 4 + ni * nf,
                f"CIX creation matrix has wrong dimensions at {idx},{a}.",
            )
            matrix = np.array(fields[4:], dtype=complex).reshape(ni, nf).T
            require(np.isfinite(matrix).all(), f"Nonfinite CIX creation matrix at {idx},{a}.")
            occupation[a] += probabilities[dst] @ np.sum(abs(matrix) ** 2, axis=1)
            if block.charge < 3:
                creators_by_n[block.charge][a, dest.states, block.states] = matrix
    return creators_by_n, occupation[:5] + occupation[5:]


def configuration_class(a, b, active):
    orbitals = {a % 5, b % 5}
    if orbitals == set(active[:2]):
        return 0
    if active[2] in orbitals and orbitals.intersection(active[:2]):
        return 1
    return 2


def native_transitions(rows, count, largest, histogram, active):
    """Use the exact CIX energies and creation matrices in the sampled basis."""
    blocks, dims = read_blocks(rows, count, largest)
    prob = measured_populations(histogram, blocks)
    (create0, create1, create2), occ = native_matrices(rows, blocks, dims, prob)
    charge = sum(block.charge * prob[idx].sum() for idx, block in blocks.items())

    # Resolve each initial state's determinant character by building
    # d†_b d†_a|vac>. The comment in a Full CIX identifies only one component.
    character = np.zeros((dims[2], 3))
    for a, b in itertools.combinations(range(10), 2):
        overlap = create1[b] @ create0[a, :, 0]
        character[:, configuration_class(a, b, active)] += abs(overlap) ** 2
    require(
        np.allclose(character.sum(axis=1), 1, atol=2e-5, rtol=0),
        "CIX creation matrices do not reconstruct normalized d2 determinants.",
    )
    w2 = np.concatenate([prob[idx] for idx, b in blocks.items() if b.charge == 2])
    pn = w2.sum()
    require(pn > 0, "Empty d2 sector in Probability.dat.")
    pop = (w2 / pn)[:, None] * character
    ei = np.concatenate([b.energy for b in blocks.values() if b.charge == 2])
    ef = np.concatenate([b.energy for b in blocks.values() if b.charge == 3])
    spin = np.concatenate([b.spin for b in blocks.values() if b.charge == 3])
    require(
        np.all(np.isclose(spin, 0.5) | np.isclose(spin, 1.5)),
        "d3 CIX states require good total spin S=1/2 or 3/2 (no SOC).",
    )
    strengths = abs(create2) ** 2
    total = strengths.sum(axis=0)  # [final, initial], summed over spins and orbitals
    require(
        np.allclose(total.sum(axis=0), 8, atol=3e-5, rtol=0),
        "The eight-hole creation sum rule failed for an initial d2 state.",
    )
    t2g = strengths[[a for a in range(10) if a % 5 in active]].sum(axis=0)
    f, i = np.nonzero(total)
    energies = (ef[f] - ef.min()) - (ei[i] - ei.min())
    lines = np.column_stack([energies, spin[f] > 1, t2g[f, i] * w2[i] / pn, total[f, i, None] * pop[i]])
    return lines, pop, pn, occ, charge


def read_histogram(path, states):
    prob = {}
    for idx, sub, value in np.loadtxt(path, usecols=(0, 1, 2), ndmin=2):
        require(
            sub == 0 and idx in states and states[idx] not in prob and np.isfinite(value) and value >= 0,
            f"Invalid histogram entry {idx}.",
        )
        prob[states[idx]] = value
    norm = sum(prob.values())
    require(
        set(prob) == set(states.values()) and abs(norm - 1) < 1e-3,
        f"Histogram/CIX mismatch or incomplete probabilities, sum={norm}.",
    )
    return {k: v / norm for k, v in prob.items()}


def complex_rows(lines):
    vals = np.array([list(map(float, s.split())) for s in lines])
    require(vals.shape == (5, 10) and np.all(np.isfinite(vals)), "Expected five complex rows.")
    return vals[:, ::2] + 1j * vals[:, 1::2]


def read_basis(path, groups):
    lines = path.read_text().splitlines()
    marker = next(i for i, s in enumerate(lines) if "Sigind follows" in s)
    sig = np.array([list(map(int, s.split())) for s in lines[marker + 1 : marker + 6]])
    require(np.array_equal(sig, np.diag(groups + 1)), "CIX bath order and Trans.dat disagree.")
    start = next(i for i, s in enumerate(lines) if "CF follows" in s)
    # atom_d: Trans.dat row i holds coefficients <Y_m|phi_i>, no conjugation.
    t = complex_rows(lines[start + 1 : start + 6]).T
    require(np.allclose(t.conj().T @ t, np.eye(5), atol=3e-6), "Non-unitary Trans.dat.")
    return t


def read_dmft1(path, site):
    lines = path.read_text().splitlines()
    density, levels = None, None
    for i, line in enumerate(lines):
        if line.startswith(":NCOR"):
            _, nf, block, size = line.partition("#")[0].split()
            if int(block) == site:
                require(int(size) == 5, "Expected five spatial orbitals.")
                density = complex_rows(lines[i + 1 : i + 6])
                require(abs(density.trace() - float(nf)) < 1e-5, "NCOR trace mismatch.")
        if re.fullmatch(r"\s*icix=\s*" + str(site) + r"\s*", line):
            levels = complex_rows(lines[i + 1 : i + 6])
    require(density is not None and levels is not None, "Missing NCOR or static impurity levels.")
    for m in (density, levels):
        require(np.allclose(m, m.conj().T, atol=1e-6), "Non-Hermitian DMFT1 block.")
    return density, levels


def spherical(degree, m, theta, phi):
    if hasattr(special, "sph_harm_y"):
        return special.sph_harm_y(degree, m, theta, phi)
    return special.sph_harm(m, degree, phi, theta)


def slater_pairs(t):
    """Antisymmetrized two-electron matrices for unit F^2 and F^4.

    For each rank k integrate <a|C_kq|c> using an angular quadrature
    exact for the harmonic products here. Contract with <d|C_kq|b>*.
    Pair basis uses lexicographic spin-orbital order, matching sector(2).
    """
    x, w = np.polynomial.legendre.leggauss(12)
    theta = np.repeat(np.arccos(x), 24)
    phi = np.tile(2 * np.pi * np.arange(24) / 24, len(x))
    weights = np.repeat(w, 24) * 2 * np.pi / 24
    orb = np.column_stack([spherical(2, m, theta, phi) for m in range(-2, 3)]) @ t
    a, b = np.array(list(itertools.combinations(range(10), 2))).T

    def direct_tensor(v, left, right):
        same_spin = (a[:, None] // 5 == left[None, :] // 5) & (b[:, None] // 5 == right[None, :] // 5)
        return v[a[:, None] % 5, b[:, None] % 5, left[None, :] % 5, right[None, :] % 5] * same_spin

    result = []
    for k in (2, 4):
        v = np.zeros((5,) * 4, complex)
        for q in range(-k, k + 1):
            harmon = np.sqrt(4 * np.pi / (2 * k + 1)) * spherical(k, q, theta, phi)
            m = orb.conj().T @ ((weights * harmon)[:, None] * orb)
            v += np.einsum("ac,db->abcd", m, m.conj())
        pair = direct_tensor(v, a, b) - direct_tensor(v, b, a)
        require(np.allclose(pair, pair.conj().T, atol=1e-10), "Slater tensor lost Hermiticity.")
        result.append(pair)
    return result


def creators(n):
    """Matrices <D_(n+1)|d†_a|D_n> including the fermionic sign."""
    src = sector(n)
    dest = {d: i for i, d in enumerate(sector(n + 1))}
    ops = np.zeros((10, len(dest), len(src)))
    for a in range(10):
        bit = 1 << a
        for j, d in enumerate(src):
            if not d & bit:
                ops[a, dest[d | bit], j] = (-1) ** ((d & (bit - 1)).bit_count())
    return ops


def lift(matrix, ops):
    """Add one spectator to an operator in antisymmetric Fock space."""
    return sum(c @ matrix @ c.T for c in ops)


def one_body(h, ops):
    return sum(h[a, b] * (ops[a] @ ops[b].T) for a, b in zip(*np.nonzero(h)))


def orbital_sum(d, levels):
    return sum(levels[i % 5] for i in range(10) if d & (1 << i))


def fit_cix_interaction(angular, levels, energies, ops):
    """Recover the generator's actual F2,F4 from all Ising d2 energies.
    A sector constant absorbs the CIX convention for the Hubbard monopole.
    Independently replay all d3 diagonal energies as an ordering/gauge check.
    """
    cols = np.column_stack([np.ones(45)] + [v.diagonal().real for v in angular])
    e2 = np.array([energies[d] - orbital_sum(d, levels) for d in sector(2)])
    coefficients, _, rank, _ = np.linalg.lstsq(cols, e2, rcond=None)
    require(rank == 3, "CIX does not resolve both Slater integrals.")
    pair = sum(x * y for x, y in zip(coefficients[1:], angular))
    e3 = np.array([energies[d] - orbital_sum(d, levels) for d in sector(3)])
    diff3 = e3 - lift(pair, ops).diagonal().real
    err = max(np.max(abs(e2 - cols @ coefficients)), np.max(abs(diff3 - diff3.mean())))
    require(
        err < 3e-5 and min(coefficients[1:]) > 0,
        f"Ising CIX cannot be reproduced by these Slater matrices (error {err:.4g} eV).",
    )
    return coefficients[1:], err


def degenerate_groups(energies, tol=1e-7):
    start = 0
    for i in range(1, len(energies) + 1):
        if i == len(energies) or energies[i] - energies[start] > tol:
            yield slice(start, i)
            start = i


def final_states(h3, ops):
    """Resolve S=3/2 and S=1/2 even in exactly degenerate d3 subspaces."""
    sp = sum(ops[i] @ ops[i + 5].T for i in range(5))
    sz = np.diag([((d & 31).bit_count() - (d >> 5).bit_count()) / 2 for d in sector(3)])
    s2 = sz @ sz + (sp @ sp.T + sp.T @ sp) / 2
    e, v = eigh(h3)
    spin2 = np.zeros(len(e))
    for g in degenerate_groups(e):
        u = v[:, g]
        spin2[g], rot = eigh(u.conj().T @ s2 @ u)
        v[:, g] = u @ rot
    require(
        np.all(np.minimum(abs(spin2 - 0.75), abs(spin2 - 3.75)) < 1e-5), "Bad d3 spin quantum numbers."
    )
    return e, v, spin2 > 2


def transitions(h, pair, pop, active):
    """Powder E2 sum: equal incoherent weights for all five orbital channels.
    The core spin trace supplies the independent sum over added spin. In
    parallel keep the subset of operators adding to the specified t2g shell.
    """
    c1, c2 = creators(1), creators(2)
    hspin = np.kron(np.eye(2), h)
    h2 = one_body(hspin, c1) + pair
    h3 = one_body(hspin, c2) + lift(pair, c2)
    ei, vi = eigh(h2)
    ef, vf, quartet = final_states(h3, c2)
    transformed = vf.conj().T @ c2
    rows = []
    for g in degenerate_groups(ei):
        # Use a projector onto the complete eigenspace. Squaring individual
        # eigenvector overlaps would spuriously depend on its choice of basis.
        u = vi[:, g]
        amps2 = abs((transformed @ u) @ u.conj().T) ** 2
        shell = amps2.sum(axis=0)
        t2g = amps2[[i for i in range(10) if i % 5 in active]].sum(axis=0)
        # pop columns: unnormalized subensembles, whose sum is conditional d2.
        by_config = shell @ pop
        t_weight = t2g @ pop.sum(axis=1)
        for j, energy in enumerate(ef - ef[0] - (ei[g].mean() - ei[0])):
            rows.append([energy, int(quartet[j]), t_weight[j], *by_config[j]])
    lines = np.array(rows)
    require(abs(lines[:, 3:].sum() - 8) < 1e-7, "Failed eight-hole d2 powder sum rule.")
    return lines


def broaden(lines, fwhm, step):
    # Deposit line strengths with linear interpolation. Gaussian is normalized
    # to unit area. Report all weights per d2 ion, in one common normalization.
    energy, quartet, t = lines[:, :3].T
    padding = 3 * fwhm
    grid = np.arange(min(energy) - padding, max(energy) + padding + step, step)
    scaled = (energy - grid[0]) / step
    left = scaled.astype(int)
    frac = scaled - left
    cfg = lines[:, 3:]
    totals = cfg.sum(axis=1)
    weights = np.column_stack(
        [totals, totals * quartet, totals * (1 - quartet), t * quartet, t * (1 - quartet), cfg]
    )
    bins = np.zeros((len(grid), weights.shape[1]))
    np.add.at(bins, left, weights * (1 - frac[:, None]))
    np.add.at(bins, left + 1, weights * frac[:, None])
    y = gaussian_filter1d(
        bins / step, fwhm / (np.sqrt(8 * np.log(2)) * step), axis=0, mode="constant", truncate=6
    )
    return grid, y


def fit_components(x, y, seeds, limits, fwhm):
    """Ordered five-Gaussian fit on a declared energy range, on total E2.
    Peak labels require physical input; an ambiguous fit is flagged.
    """
    select = (x >= limits[0]) & (x <= limits[1])
    x, y = x[select], y[select]
    c = np.asarray(seeds)
    require(
        len(x) > 30 and np.all(np.diff(c) > 0) and x[0] < c[0] and c[-1] < x[-1],
        "Five ordered peak seeds must lie inside the fit range and calculated grid.",
    )
    edges = np.r_[x[0], (c[1:] + c[:-1]) / 2, x[-1]]
    peak = max(y)
    wmin = max(2 * (x[1] - x[0]), fwhm / 3)
    wmax = x[-1] - x[0]
    require(wmax > fwhm and peak > 0, "Fit interval is too narrow or empty.")

    def shape(centers, widths):
        return np.exp(-4 * np.log(2) * ((x[:, None] - centers) / widths) ** 2)

    def residual(par):
        centers, widths, heights = par.reshape(3, 5)
        return shape(centers, widths) @ heights - y

    result = least_squares(
        residual,
        np.r_[c, [fwhm] * 5, np.interp(c, x, y)],
        bounds=(np.r_[edges[:-1], [wmin] * 5, [0.0] * 5], np.r_[edges[1:], [wmax] * 5, [2 * peak] * 5]),
        max_nfev=4000,
    )
    centers, widths, heights = result.x.reshape(3, 5)
    error = np.sqrt(np.mean(result.fun**2)) / peak
    ill = (
        np.linalg.cond(result.jac) > 1e8 or np.any(result.active_mask) or min(heights[:2]) < 0.01 * peak
    )
    print(f"Five-Gaussian fit fractional RMS/peak={error:.4g}; centers={centers.round(3)}")
    if not result.success or ill or error > 0.05:
        print("Fit poorly determined; fitted A/B withheld. Inspect spectrum and fit interval.")
    else:
        print(
            f"Five-Gaussian A-B={centers[1] - centers[0]:.4f} eV; H_A/H_B={heights[0] / heights[1]:.4f}"
        )
    return np.column_stack([centers, widths, heights]), bool(
        result.success and not ill and error <= 0.05
    )


def ising_transitions(imp, cix, histogram, static, active, args):
    levels, states, energies, groups = read_cix(cix)
    prob = read_histogram(histogram, states)
    t = read_basis(imp / "Trans.dat", groups)
    angular = slater_pairs(t)
    fk, err = fit_cix_interaction(angular, levels, energies, creators(2))
    h = np.diag(levels if args.levels is None else args.levels).astype(complex)
    require(np.all(np.isfinite(h)), "Nonfinite orbital energies.")
    if args.offdiagonal:
        h += static - np.diag(static.diagonal())
    pair = fk[0] * angular[0] + fk[1] * angular[1]
    occ = np.array(
        [sum(v * (((d >> i) & 1) + ((d >> (i + 5)) & 1)) for d, v in prob.items()) for i in range(5)]
    )
    d2 = sector(2)
    pn = sum(prob[d] for d in d2)
    require(pn > 0, "Empty d2 sector.")
    # Configurations count distinct occupied spatial orbitals, regardless of spin.
    labels = [set(active[:2]), {active[0], active[2]}, {active[1], active[2]}]
    pop = np.zeros((len(d2), 3))
    for j, d in enumerate(d2):
        occupied = {i for i in range(5) if (d | (d >> 5)) & (1 << i)}
        category = 0 if occupied == labels[0] else (1 if occupied in labels[1:] else 2)
        pop[j, category] = prob[d] / pn
    lines = transitions(h, pair, pop, active)
    print(f"Reconstructed Slater F2={fk[0]:.5f}, F4={fk[1]:.5f} eV; CIX diagonal error={err:.2e} eV")
    print("Shell levels (eV)", h.diagonal().real.round(6), "  off-diagonal terms", args.offdiagonal)
    return lines, pop, pn, occ, occ.sum()


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("case", type=Path, nargs="?", default=Path("."))
    p.add_argument("--imp", default="imp.0", help="impurity directory relative to case")
    p.add_argument(
        "--site", type=int, default=1, help="one-based DMFT1 correlated block, in Trans.dat basis"
    )
    p.add_argument("--dmft1", type=Path, help="specific outputdmf1 (default unique case.outputdmf1)")
    p.add_argument("--cix", type=Path, help="matched atomic file (default imp.0/actqmc.cix)")
    p.add_argument("--atom-log", type=Path, help="matched info_atom_d.dat with generator arguments")
    p.add_argument(
        "--require-fulls",
        action="store_true",
        help="require a matrix CIX and a generator log recording CoulombF='FullS'",
    )
    p.add_argument("--prob", type=Path, help="histogram (default imp.0/Probability.dat)")
    p.add_argument(
        "--gf",
        type=Path,
        help="matched Gf.out to verify histogram mapping (auto if alongside Probability.dat)",
    )
    p.add_argument(
        "--levels",
        type=float,
        nargs=5,
        metavar="EV",
        help="five matched solver levels for archived histogram",
    )
    p.add_argument(
        "--offdiagonal",
        action="store_true",
        help="include DMFT1 static off-diagonals in CIX orbital basis",
    )
    p.add_argument(
        "--t2g",
        type=int,
        nargs=3,
        default=[1, 2, 3],
        metavar="ORB",
        help="one-based local orbital numbers, doublet first, singlet last",
    )
    p.add_argument(
        "--fwhm", type=float, default=0.6, help="Gaussian resolution in eV (default 0.6, model choice)"
    )
    p.add_argument("--step", type=float, default=0.005, help="output energy step in eV")
    p.add_argument(
        "--fit-centers",
        type=float,
        nargs=5,
        metavar="EV",
        help="initial A,B and 3 higher Gaussian centers in output energy coordinates",
    )
    p.add_argument(
        "--fit-range",
        type=float,
        nargs=2,
        metavar="EV",
        help="energy interval used for five-Gaussian fit",
    )
    p.add_argument("--out", type=Path, required=True, help="new output directory")
    p.add_argument("--plot", action="store_true", help="also save spectrum.pdf (requires matplotlib)")
    args = p.parse_args()
    require(0 < args.step <= args.fwhm / 5 and np.isfinite(args.fwhm), "Choose 0 < step <= fwhm/5.")
    require(bool(args.fit_centers) == bool(args.fit_range), "Supply both --fit-centers and --fit-range.")
    root = args.case
    imp = root / args.imp
    cix = args.cix or imp / "actqmc.cix"
    histogram = args.prob or imp / "Probability.dat"
    # A custom archived CIX requires its own provenance. Do not use the
    # current iteration's generator log to identify an archived Hamiltonian.
    log = args.atom_log or (imp / "info_atom_d.dat" if args.cix is None else None)
    keyword = generator_keyword(log) if log is not None else None
    output = args.dmft1
    if output is None:
        files = list(root.glob("*.outputdmf1"))
        if len(files) == 1:
            output = files[0]
    active = np.asarray(args.t2g) - 1
    require(
        len(set(active)) == 3 and min(active) >= 0 and max(active) < 5, "Invalid t2g orbital numbers."
    )
    with cix.open() as stream:
        rows = data_rows(stream)
        count, largest, groups, levels = read_header(rows)
        native = largest > 1
        if args.require_fulls:
            require(
                native and keyword == "FullS",
                "--require-fulls needs a matrix CIX and its matching FullS generator log (--atom-log).",
            )
        if native:
            if histogram.name.startswith("Probability.dat.") and args.cix is None:
                raise ValueError("Pass the CIX saved with this archived histogram using --cix.")
            require(
                not args.offdiagonal and args.levels is None,
                "--offdiagonal and --levels are only available for an Ising reconstruction. "
                "A native CIX already fixes the atomic Hamiltonian.",
            )
            require(
                keyword is None or not keyword.startswith("Ising"),
                "Matrix CIX and generator keyword disagree. Check the snapshot.",
            )
            lines, pop, pn, occ, charge = native_transitions(rows, count, largest, histogram, active)
    if output is not None:
        rho, static = read_dmft1(output, args.site)
        print(f"DMFT1 {output}, block {args.site}; lattice occupations", rho.diagonal().real.round(5))
    if native:
        print(
            f"Using native CIX energies and creation matrices ({keyword or 'interaction unverified'}), "
            f"{count} superstates, largest dimension {largest}."
        )
    else:
        require(output is not None, "Ising reconstruction needs --dmft1 or one case.outputdmf1.")
        require(
            keyword is None or keyword.startswith("Ising"),
            "Scalar CIX and generator keyword disagree. Check the snapshot.",
        )
        lines, pop, pn, occ, charge = ising_transitions(imp, cix, histogram, static, active, args)
        print("Using an Ising histogram with a reconstructed Slater atom.")
    print(f"CIX {cix}; histogram {histogram}; mean charge {charge:.6f}")
    print("Impurity occupations from diagonal histogram", occ.round(6))
    x, y = broaden(lines, args.fwhm, args.step)
    grouped = np.array([sum(occ[groups == g]) for g in sorted(set(groups))])
    print("Impurity bath-group occupations", grouped.round(6))
    gf = args.gf
    if gf is None and histogram.name.startswith("Probability.dat"):
        candidate = histogram.with_name("Gf.out" + histogram.name[len("Probability.dat") :])
        gf = candidate if candidate.is_file() else None
    if gf is not None:
        with gf.open() as stream:
            match = re.search(r"\bmom\s*=\s*(\[[^\]]*\])", stream.readline())
        require(match is not None, f"No occupation vector in {gf}.")
        recorded = np.asarray(ast.literal_eval(match[1]))
        require(
            recorded.shape == grouped.shape
            and np.isfinite(recorded).all()
            and abs(charge - recorded.sum()) <= 5e-4,
            f"Mean impurity charge disagrees with {gf}; check the CIX and histogram iteration.",
        )
        if np.allclose(grouped, recorded, atol=5e-4, rtol=0):
            print("Verified grouped occupations against", gf)
        elif native:
            print(
                f"Total charge agrees with {gf}; measured bath occupations {recorded.round(6)}. "
                "The histogram retains only diagonal populations. Check snapshot and sector truncation."
            )
        else:
            raise ValueError(f"Histogram occupations disagree with {gf}; check CIX/iteration mapping.")
    print(f"P(d2)={pn:.6f}; conditional pi-pi, pi-a1g, other =", pop.sum(axis=0).round(5))
    print(f"Powder quadrupole area={np.sum(y[:, 0]) * args.step:.6f}; Gaussian FWHM={args.fwhm:g} eV")
    require(np.max(y[:, 3]) > 0 and np.max(y[:, 4]) > 0, "No quartet or doublet addition intensity.")
    qa = int(np.argmax(y[:, 3]))
    db = int(np.argmax(y[:, 4]))
    print(
        f"Dominant t2g quartet/doublet component maxima {x[qa]:.3f}, {x[db]:.3f} eV; "
        f"separation={x[db] - x[qa]:.3f} eV; component height ratio={y[qa, 3] / y[db, 4]:.4f}"
    )
    peaks = find_peaks(y[:, 0], prominence=0.02 * y[:, 0].max())[0]
    print("Resolved total-spectrum maxima (>2% prominence, eV):", x[peaks].round(3))
    if len(peaks) >= 2 and db > qa:
        a, b = [peaks[np.argmin(abs(peaks - i))] for i in (qa, db)]
        if a < b and max(abs(a - qa), abs(b - db)) < (db - qa) / 2:
            print(
                f"Nearby resolved total peaks {x[a]:.3f}, {x[b]:.3f} eV; "
                f"separation={x[b] - x[a]:.3f} eV; raw total height ratio={y[a, 0] / y[b, 0]:.4f}"
            )
        else:
            print("No unique pair of resolved total peaks close to quartet/doublet maxima.")
    fit, fit_valid = (
        fit_components(x, y[:, 0], args.fit_centers, args.fit_range, args.fwhm)
        if args.fit_centers
        else (None, False)
    )
    args.out.mkdir(parents=True, exist_ok=False)
    header = (
        f"{keyword or 'unverified interaction'}; {'native CIX' if native else 'Ising reconstruction'}.\n"
        f"E is relative to lowest d2 -> lowest d3 energy, eV. "
        f"Intensity per d2 ion, P(d2)={pn:.8f}, Gaussian FWHM={args.fwhm} eV.\n"
    )
    np.savetxt(
        args.out / "spectrum.dat",
        np.column_stack([x, y]),
        fmt="%.9g",
        header=header
        + "E total quartet doublet t2g_quartet t2g_doublet from_pi_pi from_pi_a1g from_other",
    )
    np.savetxt(
        args.out / "lines.dat",
        lines,
        fmt="%.10g",
        header="E_eV quartet_flag t2g_addition_weight all_orbitals_from_pi_pi from_pi_a1g from_other",
    )
    if fit is not None:
        np.savetxt(
            args.out / "fit.dat",
            fit,
            header=f"fit_accepted={fit_valid}\ncenter_eV FWHM_eV height (rows A,B,3,4,5)",
        )
    if args.plot:
        import matplotlib

        matplotlib.use("Agg")
        from matplotlib import pyplot as plt

        fig, ax = plt.subplots(layout="constrained")
        ax.plot(x, y[:, 0], color="black", label="All five orbitals")
        ax.plot(x, y[:, 3], label="Addition to t₂g, quartet")
        ax.plot(x, y[:, 4], label="Addition to t₂g, doublet")
        if fit is not None:
            fitgrid = x[(x >= args.fit_range[0]) & (x <= args.fit_range[1])]
            ax.plot(
                fitgrid,
                sum(amp * np.exp(-4 * np.log(2) * ((fitgrid - c) / w) ** 2) for c, w, amp in fit),
                "--",
                label="Five-Gaussian fit",
            )
        ax.set(
            xlabel="Relative excitation energy (eV)",
            ylabel="Powder E2 intensity (arb. units)",
            title="V K pre-edge · atomic d² → d³",
        )
        ax.legend(frameon=False)
        fig.savefig(args.out / "spectrum.pdf")
        plt.close(fig)
    print("Saved", args.out)


if __name__ == "__main__":
    try:
        main()
    except StopIteration:
        raise SystemExit("Input error: missing expected CIX or orbital records.")
    except (ValueError, OSError, IndexError) as exc:
        raise SystemExit(f"Input/output error: {exc}")
