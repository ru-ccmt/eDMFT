"""Contiguous radial shells and periodic FFT grid tiles for the LAPW potential calculation."""

import numpy as np


def slab(length, rank, size):
    width, extra = divmod(length, size)
    start = width * rank + min(rank, extra)
    return slice(start, start + width + int(rank < extra))


def all_rows(parallel, values, length):
    """Restore global radial/FFT order for downstream replicated field operators."""
    values = np.ascontiguousarray(values, dtype=np.float64)
    if parallel.size == 1:
        return values
    from mpi4py import MPI

    counts = np.array(
        [
            slab(length, r, parallel.size).stop - slab(length, r, parallel.size).start
            for r in range(parallel.size)
        ]
    )
    counts *= int(np.prod(values.shape[1:]))
    offsets = np.cumsum(counts) - counts
    result = np.empty((length,) + values.shape[1:], dtype=values.dtype)
    parallel.comm.Allgatherv(values, [result, counts, offsets, MPI.DOUBLE])
    return result


def grid_tiles(shape, ranks):
    """Recursively bisect the longest available dimension in proportion to ranks.

    Boxes cover the periodic FFT mesh disjointly for arbitrary shapes and rank
    counts. All ranks are usable even for a grid with fewer x planes than ranks.
    """

    def split(lo, hi, n):
        if n == 1:
            return [tuple(slice(a, b) for a, b in zip(lo, hi))]
        axis = int(np.argmax(hi - lo))
        mid = lo.copy()
        width = hi[axis] - lo[axis]
        nleft = n // 2
        if width == 1:
            return [tuple(slice(a, b) for a, b in zip(lo, hi))] + [None] * (n - 1)
        cut = max(1, min(width - 1, round(width * nleft / n)))
        mid[axis] += cut
        left_hi = hi.copy()
        left_hi[axis] = mid[axis]
        # Give each nonempty box at most one rank per point while possible.
        if n <= np.prod(hi - lo):
            left_capacity = int(np.prod(left_hi - lo))
            right_capacity = int(np.prod(hi - mid))
            nleft = max(n - right_capacity, min(nleft, left_capacity))
        return split(lo, left_hi, nleft) + split(mid, hi, n - nleft)

    return split(np.zeros(3, dtype=int), np.asarray(shape), ranks)


def _stress_points(fields, functional, mask):
    from dftPot.lapw_xc_response import InterstitialXCGrid
    from dftPot.dftpot_stress import weighted_dyad

    points, factor = InterstitialXCGrid.point_values(fields, functional, "both_metric")
    tensor = weighted_dyad(fields[..., 1:4], mask * factor)
    return points, tensor


def interstitial_points(
    parallel, density, shape, offsets, fit, functional, quantity="potential", *, mask=None
):
    """Send each rank its real-space tile including periodic stencil halos.

    FFTs stay on the owning rank. The gathered point potential is then used
    for a *global* vacuum average and the two native star transforms.
    For GGA stress, "both_metric" also integrates the masked gradient dyad
    over each tile interior. Only the root supplies the real interstitial mask.
    """
    from dftPot.lapw_xc_response import InterstitialXCGrid

    with_metric = quantity == "both_metric"
    if parallel.size == 1:
        if with_metric:
            # Bound temporary gradient and XC arrays independently of cell size.
            points = np.empty(tuple(shape) + (2,))
            tensor = np.zeros((3, 3))
            width = max(1, 32768 // (shape[1] * shape[2]))
            for start in range(0, shape[0], width):
                rows = slice(start, start + width)
                fields = InterstitialXCGrid._slab_fields(density, rows, offsets, fit)
                points[rows], contribution = _stress_points(fields, functional, mask[rows])
                tensor += contribution
            return points, tensor / np.prod(shape)
        return InterstitialXCGrid.evaluate_slab(
            density, slice(None), offsets, fit, functional, quantity
        )
    from mpi4py import MPI

    halo = np.max(abs(offsets), axis=0) if fit is not None else np.zeros(3, int)
    tiles = grid_tiles(shape, parallel.size)
    shapes = [
        np.array([s.stop - s.start for s in tile]) if tile else np.zeros(3, int)
        for tile in tiles
    ]
    buffers = [
        tuple(n + 2 * halo) if tile else (0, 0, 0) for tile, n in zip(tiles, shapes)
    ]
    halo_counts = np.array([np.prod(n) for n in buffers], int)
    point_counts = np.array([np.prod(n) for n in shapes], int)
    counts = halo_counts + point_counts if with_metric else halo_counts
    displs = np.cumsum(counts) - counts
    send = None
    if parallel.root:
        send = np.empty(counts.sum())
        for tile, start, count, padded in zip(tiles, displs, counts, halo_counts):
            if tile:
                indices = [
                    np.arange(s.start - h, s.stop + h) % size
                    for s, h, size in zip(tile, halo, shape)
                ]
                send[start : start + padded] = density[np.ix_(*indices)].ravel()
                if with_metric:
                    send[start + padded : start + count] = mask[tile].ravel()
    received = np.empty(counts[parallel.rank])
    parallel.comm.Scatterv(
        [send, counts, displs, MPI.DOUBLE] if parallel.root else None, received, root=0
    )
    del send
    padded = halo_counts[parallel.rank]
    block = received[:padded].reshape(buffers[parallel.rank])
    n = shapes[parallel.rank]
    channel_shape = (2,) if quantity in ("both", "both_metric") else ()
    points = np.empty(tuple(n) + channel_shape)
    if with_metric:
        tensor = np.zeros((3, 3))
    if tiles[parallel.rank]:
        bounds = tuple(slice(h, h + w) for h, w in zip(halo, n))
        center = block[bounds]
        if fit is None:
            fields = center[..., None]
        else:
            fields = np.zeros(tuple(n) + (10,))
            fields[..., 0] = center
            for shift, weight in zip(offsets, fit.T):
                neighbor = tuple(
                    slice(h + d, h + d + w) for h, d, w in zip(halo, shift, n)
                )
                fields[..., 1:] += (block[neighbor] - center)[..., None] * weight
        if with_metric:
            points, tensor = _stress_points(fields, functional, received[padded:].reshape(n))
        else:
            points = InterstitialXCGrid.point_values(fields, functional, quantity)
    counts = point_counts * (2 if channel_shape else 1)
    displs = np.cumsum(counts) - counts
    packed = np.empty(sum(counts)) if parallel.root else None
    parallel.comm.Gatherv(
        np.ascontiguousarray(points),
        [packed, counts, displs, MPI.DOUBLE] if parallel.root else None,
        root=0,
    )
    if with_metric:
        # Only the FFT owner assembles the stress. Halos never contribute.
        total = np.empty((3, 3)) if parallel.root else None
        parallel.comm.Reduce(tensor, total, op=MPI.SUM, root=0)
    out = None
    if parallel.root:
        out = np.empty(tuple(shape) + channel_shape)
        for tile, n, start, count in zip(tiles, shapes, displs, counts):
            if tile:
                out[tile] = packed[start : start + count].reshape(
                    tuple(n) + channel_shape
                )
    if with_metric:
        return out, total / np.prod(shape) if parallel.root else None
    return out
