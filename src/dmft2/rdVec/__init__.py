"""WIEN vector, energy and projector records. The public calls use Fortran unit numbers."""
import operator
from pathlib import Path
import struct
import sys

import numpy as np


_units = {}
_native = "<" if sys.byteorder == "little" else ">"


class _Records:
    def __init__(self, stream, writing=False):
        self.stream = stream
        self.endian = _native
        self.marker = struct.Struct(_native + "i")
        if not writing:
            self._detect_format()

    def _detect_format(self):
        stream = self.stream
        size = stream.seek(0, 2)
        if size == 0:
            return
        for endian in (_native, ">" if _native == "<" else "<"):
            for code in ("i", "q"):
                marker = struct.Struct(endian + code)
                stream.seek(0)
                raw = stream.read(marker.size)
                if len(raw) != marker.size:
                    continue
                n = abs(marker.unpack(raw)[0])
                if not 0 < n <= size - 2*marker.size:
                    continue
                stream.seek(n, 1)
                if marker.unpack(stream.read(marker.size))[0] == n:
                    self.endian, self.marker = endian, marker
                    stream.seek(0)
                    return
        raise ValueError("unrecognized Fortran record markers")

    def read(self):
        pieces = []
        while True:
            raw = self.stream.read(self.marker.size)
            if not raw and not pieces:
                raise EOFError("end of Fortran records")
            if len(raw) != self.marker.size:
                raise ValueError("truncated Fortran record marker")
            n = self.marker.unpack(raw)[0]
            payload = self.stream.read(abs(n))
            trailer = self.stream.read(self.marker.size)
            expected = -abs(n) if pieces else abs(n)
            if len(payload) != abs(n) or trailer != self.marker.pack(expected):
                raise ValueError("truncated or mismatched Fortran record")
            if n >= 0 and not pieces:
                return payload
            pieces.append(payload)
            if n >= 0:
                return b"".join(pieces)

    def write(self, payload):
        marker = self.marker.pack(len(payload))
        self.stream.write(marker)
        self.stream.write(payload)
        self.stream.write(marker)

    def array(self, dtype, n):
        values = np.frombuffer(self.read(), self.endian + dtype)
        if len(values) != n:
            raise ValueError(f"expected {n} values in record, found {len(values)}")
        return values.astype(dtype, copy=True)


def _open(unit, filename, mode, binary=True):
    unit = operator.index(unit)
    if unit in _units:
        fclose(unit)
    stream = Path(filename.decode() if isinstance(filename, bytes) else filename).open(mode)
    try:
        handle = _Records(stream, mode == "wb") if binary else stream
    except BaseException:
        stream.close()
        raise
    _units[unit] = handle
    return handle


def fclose(fhp):
    handle = _units.pop(fhp, None)
    if handle is not None:
        (handle.stream if isinstance(handle, _Records) else handle).close()


fvclose = fwclose = feclose = fclose


def fopen(fhp, filename):
    handle = _open(fhp, filename, "rb")
    try:
        return tuple(handle.array("i4", 3))
    except BaseException:
        fclose(fhp)
        raise


def read1(fhp, norbitals):
    return _units[fhp].array("i4", norbitals)


def read2(fhp):
    return tuple(_units[fhp].array("i4", 5))


def read3(fhp):
    return int(_units[fhp].array("i4", 1)[0])


def read4(fhp, nbands):
    return _units[fhp].array("c16", nbands)


def fvopen(fh, filename, nat, *, full_header=False):
    """The historical two-number result, or every atom's full APW/LO arrays."""
    h = _open(fh, filename, "rb")
    try:
        header = tuple(np.frombuffer(h.read(), h.endian+"f8").astype("f8") for _ in range(2*nat))
        if not header or any(row.size == 0 for row in header):
            raise ValueError("empty radial energy header")
        return header if full_header else np.array([header[-2][0], header[-1][0]])
    except BaseException:
        fclose(fh)
        raise


def fwopen(fh, filename, nat, elinear):
    if len(elinear) == 2 and all(np.ndim(row) == 0 for row in elinear):
        elinear = list(elinear) * nat
    if len(elinear) != 2*nat:
        raise ValueError("expected two radial records per atom")
    records = [np.asarray(row, dtype="=f8").tobytes() for row in elinear]
    h = _open(fh, filename, "wb")
    for record in records:
        h.write(record)


def _end():
    return np.zeros(3), b"", 0., -1, 0, 0


def fvread1(fh):
    h = _units[fh]
    try:
        header = h.read()
    except EOFError:
        return _end()
    x, y, z, name, n0, ne, weight = struct.unpack(h.endian+"3d10siid", header)
    return np.array([x, y, z]), name.rstrip(b" "), weight, 0, n0, ne


def _name(value):
    return (value.encode("ascii") if isinstance(value, str) else bytes(value))[:10].ljust(10)


def fvwrite1(fh, k, kname, wgh, n0, ne):
    h = _units[fh]
    h.write(struct.pack(h.endian+"3d10siid", *k, _name(kname), n0, ne, wgh))
    return 0


def fvread2(fh, n0):
    return _units[fh].array("i4", 3*n0).reshape((3, n0), order="F")


def fvwrite2(fh, gs, n0=None):
    a = np.asarray(gs, dtype="=i4")
    if a.ndim != 2 or a.shape[0] != 3 or (n0 is not None and a.shape[1] != n0):
        raise ValueError("reciprocal labels must have shape (3, n0)")
    _units[fh].write(a.tobytes(order="F"))


def _read_band(fh, n0, dtype):
    h = _units[fh]
    number, ek = struct.unpack(h.endian+"id", h.read())
    payload = h.read()
    if dtype is None:
        if len(payload) == 8 * n0:
            dtype = "f8"
        elif len(payload) == 16 * n0:
            dtype = "c16"
        else:
            raise ValueError(f"invalid coefficient record for {n0} basis functions")
    values = np.frombuffer(payload, h.endian + dtype)
    if values.size != n0:
        raise ValueError(f"expected {n0} coefficients, found {values.size}")
    return number, ek, values.astype(dtype, copy=True)


def fvread_band(fh, n0):
    """Read real or complex coefficients using the record length."""
    return _read_band(fh, n0, None)


def fvread3(fh, n0):
    return _read_band(fh, n0, "f8")


def fvread3c(fh, n0):
    return _read_band(fh, n0, "c16")


def _write_band(fh, num, ek, a, n0, dtype):
    h = _units[fh]
    values = np.asarray(a, dtype=dtype)
    if n0 is not None and values.size != n0:
        raise ValueError("band size differs from n0")
    h.write(struct.pack(h.endian+"id", num, ek))
    h.write(values.tobytes())


def fvwrite3(fh, num, ek, a, n0=None):
    _write_band(fh, num, ek, a, n0, "=f8")


def fvwrite3c(fh, num, ek, a, n0=None):
    _write_band(fh, num, ek, a, n0, "=c16")


def feopen(fh, filename, nat):
    h = _open(fh, filename, "rb", binary=False)
    rows = [h.readline() for _ in range(2*nat)]
    if not all(rows):
        feclose(fh)
        raise ValueError("truncated energy radial header")
    lines = [row.rstrip(b"\r\n") for row in rows]
    dtype = f"S{max([400] + [len(line) for line in lines])}"
    return np.array(lines[::2], dtype=dtype), np.array(lines[1::2], dtype=dtype)


def fweopen(fh, filename, parseline1, parseline2, nat=None):
    if len(parseline1) != len(parseline2) or (nat is not None and len(parseline1) != nat):
        raise ValueError("expected two energy headers per atom")
    h = _open(fh, filename, "wb", binary=False)
    for pair in zip(parseline1, parseline2):
        for line in pair:
            h.write((line.encode("ascii") if isinstance(line, str) else bytes(line)) + b"\n")


def _real(field):
    return float(field.replace(b"D", b"E").replace(b"d", b"e"))


def feread1(fh):
    line = _units[fh].readline()
    if not line:
        return _end()
    k = np.array([_real(line[i:i+19]) for i in (0, 19, 38)])
    return k, line[57:67].rstrip(), _real(line[79:84]), 0, int(line[67:73]), int(line[73:79])


def feread2(fh, nen):
    return np.array([_real(_units[fh].readline().split()[1]) for _ in range(nen)])


def fewrite1(fh, k, kname, wgh, n0, nen):
    fields = "".join(f"{x:19.12E}" for x in k).encode("ascii")
    _units[fh].write(fields + _name(kname) + f"{n0:6d}{nen:6d}{wgh:5.2f}\n".encode("ascii"))
    return 0


def fewrite2(fh, ek, nen=None):
    if nen is not None and len(ek) != nen:
        raise ValueError("expected nen eigenvalues")
    for band, value in enumerate(ek, 1):
        _units[fh].write(f"{band} {float(value):.17g}\n".encode("ascii"))
