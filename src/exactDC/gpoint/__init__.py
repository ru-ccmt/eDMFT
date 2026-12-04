"""Gauss–Legendre sphere grids in the ordering used by the exact-DC routines."""
import operator

import numpy as np


def grule(n):
    """Nonnegative abscissae, in descending order, and their weights."""
    n = operator.index(n)
    nodes, weights = np.polynomial.legendre.leggauss(n)
    return nodes[::-1][:(n+1)//2].copy(), weights[::-1][:(n+1)//2].copy()


def tfpoint(ln):
    ln = operator.index(ln)
    nodes, weights = np.polynomial.legendre.leggauss(ln + 1)
    phi = np.pi * (2 * np.arange(2*ln+1) / (2*ln+1) + np.exp(-4.0))
    return np.arccos(nodes[::-1]), phi, weights[::-1].copy()


def apoint(ln):
    theta, phi, weights = tfpoint(ln)
    angles = np.array([np.repeat(theta, phi.size), np.tile(phi, theta.size)], order="F")
    return angles, np.repeat(weights, phi.size) * (2*np.pi / phi.size)


def gpoint(ln):
    theta, phi, weights = tfpoint(ln)
    st, ct = np.sin(theta), np.cos(theta)
    points = np.array([(np.cos(phi)[:, None]*st).ravel(),
                       (np.sin(phi)[:, None]*st).ravel(),
                       np.tile(ct, phi.size)], order="F")
    return points, np.tile(weights, phi.size) * (2*np.pi / phi.size)
