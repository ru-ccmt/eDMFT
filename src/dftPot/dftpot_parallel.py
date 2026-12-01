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


def interstitial_points(
    parallel, density, shape, offsets, fit, functional, quantity="potential"
):
    """Send each rank its real-space tile including periodic stencil halos.

    FFTs stay on the owning rank. The gathered point potential is then used
    for a *global* vacuum average and the two native star transforms.
    """
    from dftPot.lapw_xc_response import InterstitialXCGrid

    if parallel.size == 1:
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
    counts = np.array([np.prod(n) for n in buffers], int)
    displs = np.cumsum(counts) - counts
    send = None
    if parallel.root:
        send = np.empty(counts.sum())
        for tile, start, count in zip(tiles, displs, counts):
            if tile:
                indices = [
                    np.arange(s.start - h, s.stop + h) % size
                    for s, h, size in zip(tile, halo, shape)
                ]
                send[start : start + count] = density[np.ix_(*indices)].ravel()
    block = np.empty(buffers[parallel.rank])
    parallel.comm.Scatterv(
        [send, counts, displs, MPI.DOUBLE] if parallel.root else None, block, root=0
    )
    del send
    n = shapes[parallel.rank]
    channel_shape = (2,) if quantity == "both" else ()
    points = np.empty(tuple(n) + channel_shape)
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
        points = InterstitialXCGrid.point_values(fields, functional, quantity)
    counts = np.array([np.prod(n) for n in shapes], int) * (2 if channel_shape else 1)
    displs = np.cumsum(counts) - counts
    packed = np.empty(sum(counts)) if parallel.root else None
    parallel.comm.Gatherv(
        np.ascontiguousarray(points),
        [packed, counts, displs, MPI.DOUBLE] if parallel.root else None,
        root=0,
    )
    if parallel.root:
        out = np.empty(tuple(shape) + channel_shape)
        for tile, n, start, count in zip(tiles, shapes, displs, counts):
            if tile:
                out[tile] = packed[start : start + count].reshape(
                    tuple(n) + channel_shape
                )
        return out
