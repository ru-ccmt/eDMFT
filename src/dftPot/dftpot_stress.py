"""LAPW0 density contribution to the WIEN stress ledger, in Ry/Bohr^3.

Use the central Coulomb and XC fields evaluated for this charge. In a sphere
the Cartesian dyad u_a u_b, u=r/|r|, resolves the radial Coulomb virial and
the nuclear (Madelung) terms. In the interstitial the corresponding dyad is
G_a G_b/G^2. The scalar XC integral is isotropic; the explicit GGA metric
contributes -2 df/d|grad n|^2 grad_a n grad_b n. MIXER adds DENS once.
"""
import numpy as np

from dftPot.lapw_hartree_periodic import native_charge_weights, native_local_axes
from dftPot.lapw_xc_response import InterstitialXCGrid
from lapw_lattice import native_site_frames


def weighted_dyad(gradient, weight):
    g = gradient.reshape(-1, 3)
    return g.T @ (weight.reshape(-1, 1) * g)


def sphere_virial(grid, directions, fields, potential, nuclear_charge, rows):
    """One representative site; this rank owns radial shell indices rows."""
    r = grid.r
    dr = native_charge_weights(r)[rows]
    n_r2 = fields[..., 0] * r[rows, None]**2
    v = potential[rows].copy()
    v[:, 0] *= np.sqrt(4 * np.pi) / r[rows]
    v = v @ grid.Y.T
    # Native CHARGE integrates c_lm = r^2 n_lm. The monopole potential
    # on disk is r V_spherical; the other coefficients already have units Ry.
    radial = -.5 * (dr @ (n_r2 * v))
    radial += nuclear_charge * ((dr * (1 / r[rows] - 1 / r[-1])) @ n_r2)
    result = np.zeros((3, 3))
    if len(dr) and rows.stop == grid.nr:
        radial += nuclear_charge * v[-1] / (8 * np.pi)
        result += np.eye(3) * nuclear_charge**2 / (3 * r[-1])
    result += weighted_dyad(directions, grid.weights * radial)
    if grid.functional != 'LDA' and len(dr):
        # Rotate (r, theta, phi) derivatives to fixed local Cartesian axes.
        x, y, z = directions.T
        sine = np.hypot(x, y)
        cp = np.divide(x, sine, out=np.ones_like(x), where=sine > 1e-10)
        sp = np.divide(y, sine, out=np.zeros_like(y), where=sine > 1e-10)
        theta = np.stack((z * cp, z * sp, -sine), axis=-1)
        phi = np.stack((-sp, cp, np.zeros_like(sp)), axis=-1)
        inv_sine = np.divide(1., sine, out=np.zeros_like(sine), where=sine > 1e-10)
        grad = (fields[..., 1, None] * directions
                + fields[..., 3, None] * theta / r[rows, None, None]
                + fields[..., 5, None] * phi * (inv_sine / r[rows, None])[..., None])
        factor = grid._point(fields, rows, 'metric')
        result -= weighted_dyad(grad, (dr * r[rows]**2)[:, None] * grid.weights * factor)
    return result


def crystal_sphere_sum(structure, local):
    frames, _ = native_site_frames(structure)
    total = np.zeros((3, 3))
    first = 0
    for a, count in enumerate(structure.mult):
        axes = native_local_axes(structure.rotloc[a])
        for frame in frames[first:first + count]:
            rotation = axes @ frame
            total += rotation.T @ local[a] @ rotation
        first += count
    return total


def interstitial_coulomb(hartree, potential_stars, density_stars):
    stars = hartree.stars
    g = stars.members @ hartree.lattice.reciprocal.T
    norm = np.linalg.norm(g, axis=1)
    unit = np.divide(g, norm[:, None], out=np.zeros_like(g), where=norm[:, None] > 0)
    # REAN4 is linear. Apply its adjoint to the charge once, then do all
    # six Cartesian contractions on the unmasked Poisson star coefficients.
    paired = (hartree.reanalysis.pullback(density_stars).conj() * potential_stars).real
    return -.5 * hartree.volume * weighted_dyad(unit, (paired / stars.sizes)[stars.owners])


def interstitial_metric(grid):
    """Unpolarized GGA metric. Bound workspace even for a large global FFT."""
    result = np.zeros((3, 3))
    width = max(1, 32768 // (grid.shape[1] * grid.shape[2]))
    for start in range(0, grid.shape[0], width):
        rows = slice(start, start + width)
        f = grid._slab_fields(grid.density, rows, grid.offsets, grid.fit)
        factor = InterstitialXCGrid.point_values(f, grid.functional, 'metric')
        result += weighted_dyad(f[..., 1:4], grid.reanalysis.mask_real[rows] * factor)
    return result / grid.reanalysis.points
