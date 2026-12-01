"""Read native WIEN2k LAPW vectors for projector-free DFT response.

The inventory pass reads only record headers, so MPI ranks may seek directly
to their assigned k points without duplicating all eigenvectors in memory.
"""

from itertools import groupby, takewhile
from pathlib import Path
import shlex
from types import SimpleNamespace
import struct

import numpy as np


def _record(stream, *, skip=False):
    head = stream.read(4)
    if not head:
        return None
    if len(head) != 4:
        raise ValueError("truncated WIEN vector record header")
    n = struct.unpack("<i", head)[0]
    if n < 0 or n > 2**31 - 8:
        raise ValueError("invalid WIEN vector record length")
    if skip:
        stream.seek(n, 1)
        payload = b""
    else:
        payload = stream.read(n)
        if len(payload) != n:
            raise ValueError("truncated WIEN vector record")
    tail = stream.read(4)
    if len(tail) != 4 or struct.unpack("<i", tail)[0] != n:
        raise ValueError("mismatched WIEN vector record marker")
    return payload


def _header(data):
    if data is None:
        return None
    if len(data) != struct.calcsize("<ddd10siid"):
        raise ValueError("unsupported WIEN vector k header")
    kx, ky, kz, name, nbasis, nbands, weight = struct.unpack("<ddd10siid", data)
    if nbasis < 1 or nbands < 1 or not np.isfinite(weight) or weight <= 0:
        raise ValueError("invalid WIEN vector k point")
    return kx, ky, kz, name, nbasis, nbands, weight


def vector_parts(path, directory, klist):
    """Resolve dftKS unit 10 using its global k-point map for split output."""
    path = Path(path)
    if not path.name.endswith("_x"):
        return [(path, None)]
    base = path.with_name(path.name[:-2])
    nk = sum(1 for line in takewhile(lambda s: s.strip() != "END", klist.read_text().splitlines())
             if line.strip())
    map_file = directory / "_processes_"
    if not map_file.is_file():
        # In single-rank mode dftKS strips _x without writing a process map.
        if base.is_file() and not base.with_name(base.name + "_0").exists():
            return [(base, nk)]
        raise ValueError(f"{path}: split vectors require the _processes_ from this LAPW1 run")
    parts = []
    seen = set()
    for line in map_file.read_text().splitlines():
        fields = shlex.split(line)
        if not fields:
            continue
        if len(fields) < 4:
            raise ValueError(f"{map_file}: incomplete LAPW1 vector assignment")
        rank, count, first = map(int, fields[:3])
        part = directory / fields[3]
        if rank in seen or rank < 0 or count < 0 or part.resolve() != base.with_name(f"{base.name}_{rank}").resolve():
            raise ValueError(f"{map_file}: invalid vector assignment for {path}")
        seen.add(rank)
        if count:
            parts.append((first, part, count))
    covered = 0
    result = []
    for first, part, count in sorted(parts):
        if first != covered:
            raise ValueError(f"{map_file}: incomplete or overlapping k-point ranges")
        result.append((part, count))
        covered += count
    if not result or covered != nk:
        raise ValueError(f"{map_file}: covers {covered} of {nk} k points")
    return result


def load_vectors(path, nat, nlo, parallel, *, parts=None):
    parts = [(Path(path), None)] if parts is None else parts

    def inventory():
        result = []
        reference = None
        for part, expected_count in parts:
            start = len(result)
            with part.open("rb") as stream:
                radial = [_record(stream) for _ in range(2 * nat)]
                if None in radial or (reference is not None and radial != reference):
                    raise ValueError("incomplete or inconsistent WIEN vector radial header")
                reference = radial
                while True:
                    offset = stream.tell()
                    header = _header(_record(stream))
                    if header is None:
                        break
                    if _record(stream, skip=True) is None:
                        raise ValueError("missing reciprocal labels")
                    for _ in range(header[5]):
                        _record(stream, skip=True)
                        _record(stream, skip=True)
                    result.append((offset, header[4], header[5], header[6], part))
            if expected_count is not None and len(result)-start != expected_count:
                raise ValueError(f"{part}: k-point count differs from its LAPW1 assignment")
        if not result:
            raise ValueError("empty WIEN vector file")
        return result

    all_k = parallel.root_call(inventory)
    ownership = parallel.partition([float(nbasis) ** 3 for _, nbasis, _, _, _ in all_k])
    total_weight = sum(row[3] for row in all_k)
    records, weights = [], []
    for part, indices in groupby(ownership, key=lambda i: all_k[i][4]):
        with part.open("rb") as stream:
            for index in indices:
                offset, nbasis, nbands, weight, _ = all_k[index]
                stream.seek(offset)
                kx, ky, kz, name, n0, n, w = _header(_record(stream))
                if (n0, n, w) != (nbasis, nbands, weight):
                    raise ValueError("WIEN vector changed during response inventory")
                labels = np.frombuffer(_record(stream), "<i4").copy()
                if labels.size != 3 * n0:
                    raise ValueError("incorrect WIEN vector labels")
                labels = labels.reshape((3, n0), order="F")
                energies = np.empty(n)
                coefficients = np.empty((n0, n, 1), complex)
                for band in range(n):
                    number, energy = struct.unpack("<id", _record(stream))
                    if number != band + 1:
                        raise ValueError("out-of-order WIEN vector bands")
                    data = _record(stream)
                    if len(data) == 8 * n0:
                        col = np.frombuffer(data, "<f8")
                    elif len(data) == 16 * n0:
                        col = np.frombuffer(data, "<c16")
                    else:
                        raise ValueError("unsupported WIEN vector coefficient type")
                    energies[band] = energy
                    coefficients[:, band, 0] = col
                records.append(SimpleNamespace(
                    kpoint=int(index + 1), nbasis=n0, nlo=nlo, nstored=n,
                    energies=energies, coefficients=coefficients, labels=labels,
                    reciprocal_k=np.array([kx, ky, kz]),
                ))
                weights.append(weight / total_weight)
    if abs(parallel.sum(sum(weights)) - 1) > 1e-10:
        raise ValueError("incomplete DFT k-point partition")
    return records, np.asarray(weights)
