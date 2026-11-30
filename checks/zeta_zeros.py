#!/usr/bin/env python3
"""Zeros of the Riemann zeta function on the critical line by the Riemann-Siegel formula (numpy).

Z(t) = 2 sum_{n<=N} n^(-1/2) cos(theta(t) - t log n) + R(t),  N = floor(sqrt(t/2pi)),
R(t) = (-1)^(N-1) a^(-1/4) [C0(p) + C1(p) a^(-1/2) + C2(p) a^(-1)],  a = t/2pi, p = sqrt(a) - N,
C0 = Psi(p) = cos(2pi(p^2 - p - 1/16))/cos(2pi p),  C1 = -Psi'''/(96 pi^2),  C2 = Psi^(6)/(18432 pi^4) + Psi''/(64 pi^2).
The Taylor coefficients of Psi at p = 1/2 are computed with mpmath (Cauchy integral), not taken from tables.
Zeros below T0 = 200 come from mpmath.zetazero.  The count is checked against theta(T)/pi + 1.

usage: python3 zeta_zeros.py GAMMA_MAX OUTFILE.npy
"""
import sys
import numpy as np
import mpmath as mp


def psi_series(K=48):
    mp.mp.dps = 40
    M = 256
    def Psi(p):
        return mp.cos(2 * mp.pi * (p * p - p - mp.mpf(1) / 16)) / mp.cos(2 * mp.pi * p)
    r = mp.mpf(1)
    vals = [Psi(mp.mpf(1) / 2 + r * mp.expjpi(mp.mpf(2 * j) / M)) for j in range(M)]
    c = []
    for k in range(K):
        s = sum(vals[j] * mp.expjpi(-mp.mpf(2 * j * k) / M) for j in range(M)) / M
        c.append(mp.re(s) / r ** k)
    return c


def deriv(c, m):
    c = list(c)
    for _ in range(m):
        c = [k * c[k] for k in range(1, len(c))]
    return c


_c = psi_series()
_pi = mp.pi
C0 = np.array([float(x) for x in _c])
C1 = np.array([float(-x / (96 * _pi ** 2)) for x in deriv(_c, 3)])
_d6 = deriv(_c, 6)
_d2 = deriv(_c, 2)
L = min(len(_d6), len(_d2))
C2 = np.array([float(_d6[k] / (18432 * _pi ** 4) + _d2[k] / (64 * _pi ** 2)) for k in range(L)])


def poly(c, u):
    out = np.zeros_like(u)
    for a in c[::-1]:
        out = out * u + a
    return out


def theta(t):
    return t / 2 * np.log(t / (2 * np.pi)) - t / 2 - np.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3) + 31 / (80640 * t ** 5)


def Z_block(t, N):
    """Z(t) for an array t with floor(sqrt(t/2pi)) == N for all entries."""
    n = np.arange(1, N + 1, dtype=np.float64)
    th = theta(t)
    out = np.empty_like(t)
    step = max(1, 4000000 // N)
    ln = np.log(n)
    w = 1 / np.sqrt(n)
    for i in range(0, len(t), step):
        tt = t[i:i + step]
        out[i:i + step] = 2 * (np.cos(th[i:i + step, None] - tt[:, None] * ln[None, :]) @ w)
    a = t / (2 * np.pi)
    p = np.sqrt(a) - N
    u = p - 0.5
    R = poly(C0, u) + poly(C1, u) / np.sqrt(a) + poly(C2, u) / a
    return out + (-1) ** (N - 1) * a ** (-0.25) * R


def Z(t):
    t = np.asarray(t, dtype=np.float64)
    N = np.floor(np.sqrt(t / (2 * np.pi))).astype(np.int64)
    out = np.empty_like(t)
    for Nv in np.unique(N):
        m = (N == Nv)
        out[m] = Z_block(t[m], int(Nv))
    return out


def find_zeros(T0, T1, h):
    t = np.arange(T0, T1 + h, h)
    z = Z(t)
    idx = np.nonzero(z[:-1] * z[1:] < 0)[0]
    lo = t[idx].copy()
    hi = t[idx + 1].copy()
    flo = z[idx].copy()
    for _ in range(40):
        mid = (lo + hi) / 2
        fm = Z(mid)
        left = (flo * fm <= 0)
        hi = np.where(left, mid, hi)
        lo = np.where(left, lo, mid)
        flo = np.where(left, flo, fm)
    return (lo + hi) / 2


def main():
    G = float(sys.argv[1])
    out = sys.argv[2]
    T0 = 200.0
    low = []
    k = 1
    while True:
        g = float(mp.im(mp.zetazero(k)))
        if g > T0:
            break
        low.append(g)
        k += 1
    mp.mp.dps = 15
    # accuracy of Z against mpmath
    rng = np.random.default_rng(1)
    ts = np.concatenate([rng.uniform(200, 2000, 6), rng.uniform(2000, G, 6)])
    err = max(abs(float(mp.siegelz(float(x))) - float(Z(np.array([x]))[0])) for x in ts)
    print(f"max |Z - mpmath.siegelz| at 12 random points in [200, {G:.0f}]: {err:.2e}")
    zs = find_zeros(T0, G, 0.02)
    # count check on windows; refine windows where zeros are missing
    edges = np.arange(T0, G + 1e-9, 250.0)
    if edges[-1] < G:
        edges = np.append(edges, G)
    expect = theta(edges) / np.pi + 1
    cnt = len(low) + np.searchsorted(zs, edges)
    dev = cnt - expect
    bad = [i for i in range(1, len(edges)) if round(dev[i] - dev[i - 1]) <= -2 + 1e-9 and (dev[i] - dev[i - 1]) < -1.5]
    fixed = 0
    for i in bad:
        a, b = edges[i - 1], edges[i]
        z2 = find_zeros(a, b, 0.002)
        if len(z2) > np.count_nonzero((zs >= a) & (zs < b)):
            zs = np.sort(np.concatenate([zs[(zs < a) | (zs >= b)], z2]))
            fixed += 1
    cnt = len(low) + np.searchsorted(zs, edges)
    dev = cnt - expect
    print(f"zeros found up to {G:.0f}: {len(low) + len(zs)};  theta(G)/pi + 1 = {expect[-1]:.2f};  "
          f"max |count - (theta/pi+1)| at window edges: {np.max(np.abs(dev)):.2f};  windows refined: {fixed}")
    allz = np.concatenate([np.array(low), zs])
    gaps = np.diff(allz)
    j = int(np.argmin(gaps))
    print(f"smallest gap: {gaps[j]:.4f} at {allz[j]:.3f}")
    np.save(out, allz)


if __name__ == "__main__":
    main()
