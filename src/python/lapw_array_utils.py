"""Shape, Hermiticity and ownership checks shared by LAPW response operators."""

import numpy as np


def herm(a):
    return (a + a.conj().T) / 2


def checked(a, shape, name, real=False, hermitian=False):
    a = np.asarray(a)
    if a.shape != shape or not np.all(np.isfinite(a)):
        raise ValueError("invalid " + name)
    if real and np.iscomplexobj(a):
        raise ValueError(name + " must be real")
    if hermitian and np.linalg.norm(a - a.conj().T) > 1e-11 * max(
        1.0, np.linalg.norm(a)
    ):
        raise ValueError(name + " must be Hermitian")
    return a


def stored_coefficients(value, shape, name, *, share=False):
    """Store an immutable native complex matrix; independent callers get a copy."""
    array = checked(value, shape, name)
    if share:
        if array.flags.writeable or array.dtype != np.complex128:
            raise ValueError("shared coefficients must be read-only complex128: " + name)
    else:
        array = np.array(array, dtype=complex, copy=True)
    array.setflags(write=False)
    return array
