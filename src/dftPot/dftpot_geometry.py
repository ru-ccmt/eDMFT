"""Generate the LAPW angular quadrature and its real-harmonic derivatives."""

import re
import numpy as np


def angular_grid(lm, cutoff, cubic, gga):
    from scipy.integrate import lebedev_rule
    from scipy.special import sph_harm_y
    from lapw_cubic_harmonics import cubic_maps

    # The default LAPW0 grid is the largest tabulated rule fitting 2(l+1)^2
    # with at least 266 nodes. Listed pairs are (node count, exactness).
    orders = [
        (266, 27),
        (302, 29),
        (350, 31),
        (434, 35),
        (590, 41),
        (770, 47),
        (974, 53),
        (1202, 59),
        (1454, 65),
        (1730, 71),
        (2030, 77),
        (2354, 83),
        (2702, 89),
        (3074, 95),
        (3470, 101),
        (3890, 107),
        (4334, 113),
        (4802, 119),
        (5294, 125),
        (5810, 131),
    ]
    size = max(266, 2 * (1 + max(cutoff, max(abs(l) for l, m in lm))) ** 2)
    order = max(order for count, order in orders if count <= size)
    xyz, weights = lebedev_rule(order)
    x, y, z = xyz / np.linalg.norm(xyz, axis=0)
    sine = np.hypot(x, y)
    theta, phi = np.arctan2(sine, z), np.arctan2(y, x)
    at_pole = sine < 1e-10
    tables = np.zeros((6 if gga else 1, len(weights), len(lm)))
    for i, (ell, m) in enumerate(lm):
        l = abs(ell)
        if gga:
            val, grad, hess = sph_harm_y(l, m, theta, phi, diff_n=2)
            terms = (
                val,
                grad[:, 0],
                hess[:, 0, 0],
                grad[:, 1],
                hess[:, 1, 1],
                hess[:, 0, 1],
            )
        else:
            terms = (sph_harm_y(l, m, theta, phi),)
        factor = (-1.0) ** m * (np.sqrt(2.0) if m else 1.0)
        for j, v in enumerate(terms):
            tables[j, :, i] = factor * (v.imag if ell < 0 else v.real)
        if gga:
            # On the polar axis the native spherical-gradient convention picks
            # a common azimuthal branch; the l,0 polar curvature is -l Y_l0.
            tables[1:, at_pole, i] = 0.0
            if not m:
                tables[2, at_pole, i] = -l * tables[0, at_pole, i]
    if cubic:
        compress, _ = cubic_maps(lm)
        compact = tables @ compress.T
        tables.fill(0.0)
        tables[:, :, : len(compress)] = compact
    data = dict(angular=tables[0], weights=weights)
    if gga:
        data.update(sine=sine, cosine=z, angular_derivatives=tables[1:])
    return data


def fft_shape(density, rotations, lines):
    """WIEN scalar grid from charge stars, IN0 minima and enhancement.

    A nonzero IN0 entry replaces that dimension of the reciprocal-extent
    estimate. LAPW0 truncates after multiplying and rounds up to an integer
    whose prime factors are 2, 3 and 5.
    """
    active = re.split(r"[(!#]", lines[1])[0].upper().split()
    requested = [0, 0, 0]
    factor = 1.0
    if "IFFT" in active:
        if len(lines) < 3:
            raise ValueError("IFFT requires an FFT parameter line in case.in0")
        values = lines[2].split()
        requested = list(map(int, values[:3]))
        factor = float(values[3].upper().replace("D", "E"))
    if not np.isfinite(factor) or factor <= 0:
        raise ValueError("invalid FFT enhancement in case.in0")
    maximum = np.zeros(3, dtype=int)
    if min(requested) <= 0:
        reps = np.asarray(list(density.pw))
        for rot in rotations:
            maximum = np.maximum(maximum, np.max(reps @ rot, axis=0))
    result = []
    for n, g in zip(requested, maximum):
        value = int((n if n > 0 else 2 * (g + 1)) * factor)
        if value < 1:
            raise ValueError("invalid FFT dimension in case.in0")
        while True:
            remainder = value
            for prime in (2, 3, 5):
                while remainder % prime == 0:
                    remainder //= prime
            if remainder == 1:
                break
            value += 1
        result.append(value)
    return tuple(result)


FUNCTIONALS = {"XC_LDA": "LDA", "XC_PBE": "PBE", "XC_PBESOL": "PBESOL"}


def unsupported_in0(lines):
    """Return a native LAPW0 feature that the independent SCF writer cannot supply."""
    header = lines[0].upper().split() if lines else []
    if len(header) < 2 or header[0] not in ("TOT", "STR") or header[1] not in FUNCTIONALS:
        return "WIEN2k potential or XC functional"
    options = re.split(r"[(!#]", lines[1].upper())[0].split() if len(lines) > 1 else []
    if not options or options[0] != "NR2V":
        return "native potential output (R2V)"
    if any(word in ("HYBR", "EECE") for word in options):
        return "hybrid or EECE potential"
    if any(line.strip().upper().startswith("STAGFIELD") for line in lines[2:]):
        return "staggered field"
    if any(abs(int(word)) > 100 for word in options if re.fullmatch(r"-?\d+", word)):
        return "nonstandard angular quadrature"
    return None


def case_geometry(directory, case, fft):
    from dftPot.lapw_native_potential_export import _pseudocharge_ncon
    from lapw_lattice import native_structure
    from lapw_charge_response import native_mixer_inversion
    from wien_response_density import Density
    from wstruct import Struct

    struct = directory / (case + ".struct")
    s = Struct()
    s.ReadStruct(str(struct))
    s = native_structure(s)
    density = Density(directory / (case + ".clmsum"), struct)
    lines = (directory / (case + ".in0")).read_text().splitlines()
    functional = FUNCTIONALS.get(
        lines[0].split()[1].upper()
    )
    if functional is None:
        raise ValueError("supported functionals are XC_LDA, XC_PBE and XC_PBESOL")
    if fft is None:
        fft = fft_shape(density, s.timat, lines)
    if len(fft) != 3 or min(fft) <= 0:
        raise ValueError("positive global FFT dimensions required")
    if any(line.strip().upper().startswith("STAGFIELD") for line in lines[2:]):
        raise NotImplementedError("staggered external fields are not supported")
    active = re.split(r"[(!#]", lines[1])[0].split()
    if any(word.upper() in ("HYBR", "EECE") for word in active):
        raise NotImplementedError("hybrid/EECE potential not supported")
    cutoff = next((abs(int(i)) for i in active if re.fullmatch(r"-?\d+", i)), 13)
    if cutoff > 100:
        raise NotImplementedError("nonstandard angular quadrature selection")
    meta = dict(
        functional=functional,
        fft_shape=fft,
        ncon=_pseudocharge_ncon(lines),
        inversion=native_mixer_inversion(s),
        rho_min=(2e-8, 1e-9),
    )
    angular = []
    for a in range(s.nat):
        lm = [(l, m) for aa, l, m in density.rad if aa == a]
        angular.append(angular_grid(lm, cutoff, s.iatnr[a] > 0, functional != "LDA"))
    return meta, density, s, angular
