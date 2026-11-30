#!/usr/bin/env python3
"""P(x) = sum_{p<=x} log p * Lambda(p+2) log(p+2),  E(x) = sum_{p<=x} log p * (Lambda*Lambda)(p+2).
P + E = sum_{p<=x} log p * Lambda_2(p+2)  (Lambda_2 = mu * log^2), the quantity a sieve with level
x^(1-eps) evaluates asymptotically (Bombieri's asymptotic sieve): P + E ~ 2 S x log x, S = 1.3203236...
usage: python3 split.py [X]
"""
import sys
import numpy as np

S = 1.3203236316937391


def main():
    X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10 ** 7
    n = (X + 4) // 2 + 1                    # index i <-> odd number 2i+1
    spf = np.zeros(n, dtype=np.uint32)       # smallest prime factor of composite odd numbers, 0 for primes (and 1)
    lim = int((X + 4) ** 0.5) + 1
    for q in range(3, lim + 1, 2):
        if spf[q >> 1] == 0:
            sl = slice((q * q) >> 1, n, q)
            seg = spf[sl]
            seg[seg == 0] = q
            spf[sl] = seg
    odd = 2 * np.arange(n, dtype=np.int64) + 1
    isprime = (spf == 0)
    isprime[0] = False
    p = odd[isprime & (odd <= X)]
    m = p + 2
    sm = spf[m >> 1].astype(np.int64)
    logp = np.log(p)
    val_P = np.where(sm == 0, logp * np.log(m) ** 2, 0.0)
    # composite m: strip the smallest prime s, then the next prime t
    comp = sm > 0
    mc = m[comp]
    s = sm[comp]
    r = mc.copy()
    k = np.zeros(len(mc), dtype=np.int64)
    while True:
        mask = (r % s == 0)
        if not mask.any():
            break
        r[mask] //= s[mask]
        k[mask] += 1
    v = np.zeros(len(mc))
    pure = (r == 1)
    v[pure] = (k[pure] - 1) * np.log(s[pure]) ** 2
    rest = ~pure
    rr = r[rest]
    t = spf[rr >> 1].astype(np.int64)
    t[t == 0] = rr[t == 0]
    r2 = rr.copy()
    while True:
        mask = (r2 % t == 0)
        if not mask.any():
            break
        r2[mask] //= t[mask]
    vv = np.where(r2 == 1, 2 * np.log(s[rest]) * np.log(t), 0.0)
    v[rest] = vv
    val_E = np.zeros(len(p))
    val_E[comp] = v * logp[comp]
    cP = np.cumsum(val_P)
    cE = np.cumsum(val_E)
    twins = np.cumsum(sm == 0)
    e2 = np.cumsum(val_E > 0)
    print("       x      twin pairs   p with p+2=E2-type      P/(S x log x)   E/(S x log x)   (P+E)/(S x log x)   E/(P+E)")
    x = 10 ** 4
    while x <= X:
        i = np.searchsorted(p, x, side="right") - 1
        d = S * x * np.log(x)
        print(f"{x:10d}  {twins[i]:10d}  {e2[i]:12d}         {cP[i] / d:10.4f}      {cE[i] / d:10.4f}      {(cP[i] + cE[i]) / d:10.4f}       {cE[i] / (cP[i] + cE[i]):8.4f}")
        x *= 10


main()
