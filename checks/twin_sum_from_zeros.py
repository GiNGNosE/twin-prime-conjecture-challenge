#!/usr/bin/env python3
"""Smoothed prime density and the twin-prime sum, computed from the zeros of zeta.

D(x) = sum_n Lambda(n) n^(-1) phi_tau(log(n/x)),  phi_tau = Gaussian of standard deviation tau
       (a Gaussian bump of width sigma(x) = tau*x and mass Lambda(n) at every prime power n).
Explicit formula (exact up to O(x^-3)):  D(x) = 1 - Z(x),
       Z(x) = sum_rho x^(rho-1) exp(tau^2 (rho-1)^2 / 2).
J_c = int_N^{2N} D(x) D(x+c) dx.   2 sqrt(pi) tau J_2  ~  sum_{N<n<2N} Lambda(n) Lambda(n+2) / n.
On the zero side  J_c = N + L_c + Q_c,  L_c = -int Z(x) - int Z(x+c),  Q_c = int Z(x) Z(x+c).

usage: python3 twin_sum_from_zeros.py N ZEROS.npy [sigma_max ...]     (ZEROS.npy from zeta_zeros.py; docs/26)
"""
import sys
import numpy as np


def prime_powers(lo, hi):
    """dict n -> Lambda(n) for prime powers lo <= n <= hi."""
    sieve = np.ones(hi + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, int(hi ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = False
    out = {}
    for p in np.nonzero(sieve)[0]:
        q = int(p)
        while q <= hi:
            if q >= lo:
                out[q] = float(np.log(p))
            q *= int(p)
    return out


def Z_from_zeros(x, gam, tau):
    A = np.exp(tau * tau * (0.25 - gam * gam) / 2)
    keep = A > 1e-14
    g = gam[keep]
    A = A[keep]
    ph = tau * tau * g / 2
    lx = np.log(x)
    out = np.empty_like(x)
    step = max(1, 6000000 // len(g))
    for i in range(0, len(x), step):
        out[i:i + step] = np.cos(lx[i:i + step, None] * g[None, :] - ph[None, :]) @ A
    return 2 * out / np.sqrt(x), len(g)


def D_from_primes(x, tau, pp):
    out = np.zeros_like(x)
    lx = np.log(x)
    for n, lam in pp.items():
        y = (np.log(n) - lx) / tau
        m = np.abs(y) < 9
        if m.any():
            out[m] += lam / n * np.exp(-y[m] ** 2 / 2) / (tau * np.sqrt(2 * np.pi))
    return out


def integral(f, dx):
    return dx * (np.sum(f) - 0.5 * (f[0] + f[-1]))


def main():
    N = int(sys.argv[1])
    gam = np.load(sys.argv[2])
    sigmas = [float(s) for s in sys.argv[3:]] or [0.3]
    CMAX = 6
    S2 = 1.3203236316937391
    for smax in sigmas:
        tau = smax / (2 * N)
        dx = min(0.04, tau * N / 3.75)
        x = np.arange(N, 2 * N + CMAX + dx / 2, dx)
        need = 6 / tau
        Zx, used = Z_from_zeros(x, gam, tau)
        Dz = 1 - Zx
        pp = prime_powers(max(2, N - 40), 2 * N + CMAX + 40)
        Dp = D_from_primes(x, tau, pp)
        print(f"== N = {N}, sigma(x) = tau x from {tau * N:.3f} to {tau * 2 * N:.3f} (tau = {tau:.3e}); zeros used: {used} "
              f"(height <= {gam[used - 1]:.0f}; needed about {need:.0f}; available {gam[-1]:.0f})")
        print(f"   max |D_zeros - D_primes| on {len(x)} grid points: {np.max(np.abs(Dz - Dp)):.2e}   (max D_primes = {Dp.max():.2f})")
        nx = int(round(N / dx))
        norm = 2 * np.sqrt(np.pi) * tau
        print("   c   2sqrt(pi)tau*J_c (zeros)   (primes)    sum Lambda(n)Lambda(n+c)/n, N<n<=2N    L_c/N     Q_c/N")
        for c in range(0, CMAX + 1):
            k = int(round(c / dx))
            Jz = integral(Dz[:nx + 1] * Dz[k:k + nx + 1], dx)
            Jp = integral(Dp[:nx + 1] * Dp[k:k + nx + 1], dx)
            Lc = -integral(Zx[:nx + 1], dx) - integral(Zx[k:k + nx + 1], dx)
            Qc = integral(Zx[:nx + 1] * Zx[k:k + nx + 1], dx)
            direct = sum(lam * pp.get(n + c, 0.0) / n for n, lam in pp.items() if N < n <= 2 * N)
            print(f"   {c}   {norm * Jz:12.5f}           {norm * Jp:10.5f}      {direct:12.5f}                    {Lc / N:9.5f}  {Qc / N:9.5f}")
        if smax == sigmas[-1]:
            print(f"   baseline 2sqrt(pi)tau*N = {norm * N:.5f};  Hardy-Littlewood prediction for c = 2:  S log 2 = {S2 * np.log(2):.5f}")
            # a window around a twin pair and a non-twin prime
            print("   D(n) at integers (zeros | primes | Lambda(n)):")
            n0 = next(n for n in sorted(pp) if n > 1.01 * N and (n + 2) in pp)
            for n in range(n0 - 3, n0 + 6):
                i = int(round((n - N) / dx))
                print(f"     n = {n}:  {Dz[i]:9.4f} | {Dp[i]:9.4f} | {pp.get(n, 0.0):.4f}")


main()
