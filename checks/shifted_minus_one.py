#!/usr/bin/env python3
"""Prime predecessors p-1 with a prescribed number of prime factors (docs/53).

Usage: python3 shifted_minus_one.py [X]
       (default 10000000; about 10 s, under 1 GB)

Model for the shift -1: even u with weight
    S(u) = 2*C2 * prod_{q | u, q > 2} (q-1)/(q-2),   C2 = twin prime constant
(the same formula as for p+2, but supported on even instead of odd integers).

Part 1: for each k compares
    P_k = sum_{X < p <= 2X, omega(p-1) = k} log p   with
    M_k = sum_{X-1 < u <= 2X-1, u even, omega(u) = k} S(u),
and the same for Omega.
Part 2: closed-form constants
    lam_minus(z)       = z * lam(z),
    lam_minus_Omega(z) = z/(2-z) * lam_Omega(z)      (0 < z < 2),
where lam, lam_Omega are the constants for p+2 (docs/43, docs/45), and the
model sum of z^omega, z^Omega against the Selberg--Delange main term.
Part 3: sum of z^omega(p-1), z^Omega(p-1) against the model; the case z = 2
against the classical value  sum_{p<=x} 2^omega(p-1) ~ x.
Part 4: p-1 = m*q with q = P^+(p-1) and even cofactor m: counts for individual
m against the Hardy--Littlewood prediction, and the sum over m <= M.

These are checks of the main term (the weight S on even integers and the
constants).  They are not evidence for the Type II estimate (Hypothesis H_{-1}).
"""
import sys
from math import gamma, log

import numpy as np

C2 = 0.6601618158468696


def prime_table(n):
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for q in range(2, int(n ** 0.5) + 1):
        if is_p[q]:
            is_p[q * q::q] = False
    return is_p


def factor_data(n):
    """omega(u), Omega(u), S(u)/(2*C2), largest prime factor, for all u <= n."""
    om = np.zeros(n + 1, dtype=np.int8)
    bo = np.zeros(n + 1, dtype=np.int8)
    sg = np.ones(n + 1, dtype=np.float64)
    rem = np.arange(n + 1, dtype=np.int64)
    pl = np.ones(n + 1, dtype=np.int64)
    small = prime_table(int(n ** 0.5) + 1)
    for q in np.nonzero(small)[0]:
        q = int(q)
        om[q::q] += 1
        pl[q::q] = q
        if q > 2:
            sg[q::q] *= (q - 1.0) / (q - 2.0)
        pk = q
        while pk <= n:
            rem[pk::pk] //= q
            bo[pk::pk] += 1
            pk *= q
    big = rem > 1
    om[big] += 1
    bo[big] += 1
    r = rem[big].astype(np.float64)
    sg[big] *= (r - 1.0) / (r - 2.0)
    pl[big] = rem[big]
    return om, bo, sg, pl


def lam_plus2(z, omega=True, pmax=2_000_000):
    """lam(z) (omega) or lam_Omega(z) for the shift +2, by a truncated Euler product."""
    ps = np.nonzero(prime_table(pmax))[0][1:].astype(np.float64)
    if omega:
        f = (1 + z / (ps - 2)) * (1 - 1 / ps) ** z
    else:
        f = (ps * (ps - 2) + z) / ((ps - 2) * (ps - z)) * (1 - 1 / ps) ** z
    return 2 * C2 * 2.0 ** (-z) * float(np.prod(f)) / gamma(1 + z)


def main():
    X = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000_000
    n = 2 * X
    is_p = prime_table(n)
    om, bo, sg, pl = factor_data(n)
    S = 2 * C2 * sg
    L, l2 = log(X), log(log(X))

    p = np.nonzero(is_p[X + 1:n + 1])[0] + X + 1
    lp = np.log(p.astype(np.float64))
    up = p - 1
    u = np.arange(X, n, dtype=np.int64)
    u = u[u % 2 == 0]

    print(f"X = {X}: {len(p)} primes in (X, 2X];  sum log p = {lp.sum():.1f};"
          f"  model total sum_(u even) S(u) = {S[u].sum():.1f}")

    print("\nPart 1.  P_k = sum log p [omega(p-1)=k]  vs  M_k = sum_(u even) S(u) [omega(u)=k]")
    print("   k        P_k          M_k      P/M   |       P^Omega_k     M^Omega_k    P/M")
    for k in range(1, 12):
        a = lp[om[up] == k].sum()
        b = S[u][om[u] == k].sum()
        c = lp[bo[up] == k].sum()
        d = S[u][bo[u] == k].sum()
        r1 = f"{a / b:7.4f}" if b > 0 else "     - "
        r2 = f"{c / d:7.4f}" if d > 0 else "     - "
        print(f"  {k:2d} {a:12.1f} {b:12.1f} {r1}   |  {c:12.1f} {d:12.1f} {r2}")

    print("\nPart 2.  constants (shift -1):  lam_minus(z) = z*lam(z),  lam_minus_Omega(z) = z/(2-z)*lam_Omega(z)")
    for z in (0.25, 0.5, 1.0, 1.5, 2.0, 3.0):
        lm = z * lam_plus2(z, True)
        s = f"  z = {z:4.2f}:  lam_minus = {lm:.6f}"
        if z < 2:
            s += f"   lam_minus_Omega = {z / (2 - z) * lam_plus2(z, False):.6f}"
        print(s)
    print("  model sum over even u <= 2X of z^omega(u) S(u), divided by x (log x)^(z-1) at x = 2X,")
    print("  against z*lam_minus(z) (the relative error of the main term is of order 1/log x):")
    ue = np.arange(2, n + 1, 2)
    for z in (0.5, 1.0, 1.5, 2.0):
        tot = float((S[ue] * z ** om[ue].astype(np.float64)).sum())
        s = f"   z = {z:3.1f}:  omega: {tot / (n * log(n) ** (z - 1)):.4f}  vs {z * z * lam_plus2(z, True):.4f}"
        if z < 2:
            tot = float((S[ue] * z ** bo[ue].astype(np.float64)).sum())
            s += f"    Omega: {tot / (n * log(n) ** (z - 1)):.4f}  vs {z * z / (2 - z) * lam_plus2(z, False):.4f}"
        print(s)

    print("\nPart 3.  sum log p z^omega(p-1)  vs  sum_(u even) z^omega(u) S(u)   (and Omega)")
    for z in (0.5, 1.5, 2.0, -1.0):
        a = (lp * z ** om[up].astype(np.float64)).sum()
        b = (S[u] * z ** om[u].astype(np.float64)).sum()
        s = f"  z = {z:5.2f}:  omega: {a:14.1f} {b:14.1f}  ratio {a / b:8.4f}"
        if abs(z) < 2:
            c = (lp * z ** bo[up].astype(np.float64)).sum()
            d = (S[u] * z ** bo[u].astype(np.float64)).sum()
            s += f"   Omega: {c:14.1f} {d:14.1f}  ratio {c / d:8.4f}"
        print(s)
    t = (2.0 ** om[up].astype(np.float64)).sum()
    print(f"  classical check: sum_(X<p<=2X) 2^omega(p-1) = {t:.0f};  divided by X: {t / X:.4f}"
          f"  (limit 1; for p+2 the limit is 1/2)")

    print("\nPart 4.  p-1 = m*q, q = P^+(p-1), m even.  Count vs  S(m) * sum_(q in (X/m,2X/m], q prime) 1/log(m q)")
    q_of = pl[up]
    m_of = up // q_of
    ok = (m_of < q_of)                      # q is the largest prime factor and q does not divide m
    pr = np.nonzero(is_p)[0]
    lpr = np.log(pr.astype(np.float64))

    def predict(m):
        lo, hi = np.searchsorted(pr, [X // m + 1, n // m + 1])
        return S[m] * float((1.0 / (log(m) + lpr[lo:hi])).sum())

    print("     m    count    predicted   ratio")
    for m in (2, 4, 6, 8, 10, 12, 30):
        c = int(((m_of == m) & ok).sum())
        pm = predict(m)
        print(f"  {m:4d} {c:8d} {pm:11.1f} {c / pm:7.4f}")
    print("     M   count(m<=M)  predicted   ratio   share of primes")
    for M in (2, 10, 100, 1000):
        c = int(((m_of <= M) & ok).sum())
        pm = sum(predict(m) for m in range(2, M + 1, 2))
        print(f"  {M:4d} {c:11d} {pm:11.1f} {c / pm:7.4f} {c / len(p):10.4f}")
    y = 10 ** 6
    ev = np.arange(2, y + 1, 2)
    print(f"  sum_(m <= {y}, m even) S(m) = {S[ev].sum():.1f}   (expected {y} + O(sqrt))")


if __name__ == "__main__":
    main()
