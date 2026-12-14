# -*- coding: utf-8 -*-
"""
Gauss-Lobatto-Legendre (GLL) points and weights on [-1, 1].
"""
import numpy as np
from numpy.polynomial import legendre as L


def gll(N):
    """Return the N+1 GLL collocation points and quadrature weights.

    The points are -1, 1 and the roots of P'_N(x), where P_N is the
    Legendre polynomial of degree N. The weights are
    w_i = 2 / (N (N+1) P_N(x_i)^2).

    Parameters
    ----------
    N : int
        Polynomial order (N >= 1). Gives N+1 points.

    Returns
    -------
    xi : ndarray, shape (N+1,)
        Collocation points in ascending order.
    wi : ndarray, shape (N+1,)
        Quadrature weights.
    """
    if N < 1:
        raise ValueError("N must be >= 1")
    PN = np.zeros(N + 1)
    PN[N] = 1.0                       # Legendre series coefficients of P_N
    inner = L.legroots(L.legder(PN))  # roots of P'_N
    xi = np.concatenate(([-1.0], np.sort(inner.real), [1.0]))
    wi = 2.0 / (N * (N + 1) * L.legval(xi, PN) ** 2)
    return xi, wi
