"""Composite Gauss-Legendre quadrature."""

from __future__ import annotations

from functools import lru_cache

import numpy as np


@lru_cache(maxsize=None)
def _gl(n: int):
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def composite_nodes(a: float, b: float, pieces: int, order: int):
    """Nodes and weights for integrating over [a, b] (b < a allowed: weights
    come out negative, as the orientation of the integral requires)."""
    x, w = _gl(order)
    edges = np.linspace(a, b, pieces + 1)
    lo, hi = edges[:-1, None], edges[1:, None]
    half = (hi - lo) / 2.0
    nodes = (lo + hi) / 2.0 + half * x[None, :]
    weights = half * w[None, :]
    return nodes.ravel(), weights.ravel()


def composite_nodes_batch(a: np.ndarray, b: np.ndarray, pieces: int, order: int):
    """Same as composite_nodes, but for many intervals [a_i, b_i] at once.

    Returns nodes, weights of shape (len(a), pieces * order).
    """
    x, w = _gl(order)
    a = np.asarray(a, dtype=float)[:, None]
    b = np.asarray(b, dtype=float)[:, None]
    k = np.arange(pieces)[None, :]
    lo = a + (b - a) * k / pieces
    hi = a + (b - a) * (k + 1) / pieces
    half = ((hi - lo) / 2.0)[..., None]
    mid = ((hi + lo) / 2.0)[..., None]
    nodes = mid + half * x[None, None, :]
    weights = half * w[None, None, :]
    n = a.shape[0]
    return nodes.reshape(n, -1), weights.reshape(n, -1)
