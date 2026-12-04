"""Screened LDA exchange and correlation in Ry, using the original Fortran kernels."""
import ctypes as ct
import operator
from pathlib import Path

import numpy as np


_lib = ct.CDLL(str(Path(__file__).with_name("libyw_excor.so")))
_double = ct.c_double
_vector = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED"))
_pointer = ct.POINTER(_double)


def _bind(name, arguments, result=None):
    fn = getattr(_lib, "c_" + name)
    fn.argtypes = arguments
    fn.restype = result
    return fn


def _vector_kernel(name, nscalars):
    fn = _bind(name, [ct.c_int, _vector] + [_double] * nscalars + [_vector, _vector])

    def evaluate(values, n, *scalars):
        values = np.require(values, dtype=np.float64, requirements=["C", "A"]).reshape(-1)
        if n is not None and operator.index(n) != values.size:
            raise ValueError("n must equal the length of the input array")
        if values.size > np.iinfo(np.int32).max:
            raise OverflowError("array exceeds the Fortran interface size")
        energy = np.empty_like(values)
        potential = np.empty_like(values)
        fn(values.size, values, *scalars, energy, potential)
        return energy, potential
    return evaluate


_exchangelda = _vector_kernel("exchangelda", 1)


def exchangelda(rs_1, lmbda, n=None):
    return _exchangelda(rs_1, n, lmbda)


_fexchange = _vector_kernel("fexchange", 0)


def fexchange(xs, n=None):
    return _fexchange(xs, n)


_corrlda = _vector_kernel("corrlda", 1)


def corrlda(rsi, lmbda, n=None):
    return _corrlda(rsi, n, lmbda)


_corrlda_2 = _vector_kernel("corrlda_2", 2)


def corrlda_2(rs, lmbda, eps, n=None):
    return _corrlda_2(rs, n, lmbda, eps)


_ecvc_reduce = _vector_kernel("ecvc_reduce", 1)


def ecvc_reduce(rsi, lmbda, n=None):
    return _ecvc_reduce(rsi, n, lmbda)


_ecvc_reduce_di_2 = _vector_kernel("ecvc_reduce_di_2", 1)


def ecvc_reduce_di_2(rs, eps, n=None):
    return _ecvc_reduce_di_2(rs, n, eps)


_ecvc_reduce_yw_2 = _vector_kernel("ecvc_reduce_yw_2", 1)


def ecvc_reduce_yw_2(rs, lmbda, n=None):
    return _ecvc_reduce_yw_2(rs, n, lmbda)


_ecvc_reduce_yw_2_bad = _vector_kernel("ecvc_reduce_yw_2_bad", 1)


def ecvc_reduce_yw_2_bad(rs, lmbda, n=None):
    return _ecvc_reduce_yw_2_bad(rs, n, lmbda)

def _coefficients(values, length):
    a = np.require(values, dtype=np.float64, requirements=["C", "A"]).reshape(-1)
    if len(a) != length:
        raise ValueError(f"expected {length} screening coefficients")
    return a


_f1 = _bind("f1", [_vector] + [_double] * 4, _double)


def f1(coef, x, x2, x4, x6):
    return _f1(_coefficients(coef, 5), x, x2, x4, x6)


_f2 = _bind("f2", [_vector] + [_double] * 3, _double)


def f2(coef, x2, x3, x4):
    return _f2(_coefficients(coef, 4), x2, x3, x4)


_f3 = _bind("f3", [_vector] + [_double] * 3, _double)


def f3(coef, x2, x3, x4):
    return _f3(_coefficients(coef, 3), x2, x3, x4)


_f4 = _bind("f4", [_vector] + [_double] * 2, _double)


def f4(coef, x2, x4):
    return _f4(_coefficients(coef, 2), x2, x4)

_corlda = _bind("corlda", [_double, _pointer, _pointer])
_gcor = _bind("gcor", [_double] * 7 + [ct.c_int, _pointer, _pointer])


def corlda(rs):
    ec, vc = _double(), _double()
    _corlda(rs, ct.byref(ec), ct.byref(vc))
    return ec.value, vc.value


def gcor(rs, a, a1, b1, b2, b3, b4, p):
    gg, ggrs = _double(), _double()
    _gcor(rs, a, a1, b1, b2, b3, b4, operator.index(p), ct.byref(gg), ct.byref(ggrs))
    return gg.value, ggrs.value
