"""Batched Poisson fit at one fixed frequency (NumPy), used by the diagnostics.

Same model as the canonical scanner; the frequency is never searched here.
"""

from __future__ import annotations

import numpy as np

import etv


def fit(Y, B, ell, k=etv.K_REF, iters=40):
    """Y [T, n]; B [n] or [T, n]. Returns (beta0 [T,2], beta1 [T,4], mu0, mu1)."""
    Y = np.atleast_2d(np.asarray(Y, float))
    B = np.maximum(np.broadcast_to(B, Y.shape), etv.canon.EPS)
    z = etv.canon.design_poly(ell, 1)[:, 1]
    X1 = np.column_stack([np.ones_like(z), z, np.cos(k * ell), np.sin(k * ell)])
    out = []
    for X in (X1[:, :2], X1):
        p = X.shape[1]
        beta = np.zeros((len(Y), p))
        beta[:, 0] = np.log(np.maximum(Y.sum(1), 1e-12) / B.sum(1))
        outer = (X[:, :, None] * X[:, None, :]).reshape(len(z), p * p)
        for _ in range(iters):
            mu = B * np.exp(np.clip(beta @ X.T, -10, 10))
            H = (mu @ outer).reshape(len(Y), p, p) + 1e-8 * np.eye(p)
            step = np.linalg.solve(H, ((Y - mu) @ X)[..., None])[..., 0]
            beta += step
            if np.abs(step).max() < 1e-9:
                break
        out.append((beta, B * np.exp(np.clip(beta @ X.T, -10, 10))))
    return out[0][0], out[1][0], out[0][1], out[1][1]


def deviance_gain(Y, mu0, mu1):
    Y = np.atleast_2d(np.asarray(Y, float))
    return 2.0 * np.sum(Y * np.log(mu1 / mu0) - (mu1 - mu0), axis=1)
