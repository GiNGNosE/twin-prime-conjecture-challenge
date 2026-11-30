"""The twin prime sum written with the Moebius function on both sides.

    T = sum_{n <= x} Lambda(n) Lambda(n+2)
      = sum_n sum_{d1 | n, d2 | n+2} mu(d1) mu(d2) log(n/d1) log((n+2)/d2).

The four variables d1, m1 = n/d1, d2, m2 = (n+2)/d2 satisfy d2 m2 - d1 m1 = 2;
d1, d2 carry mu and m1, m2 carry a smooth weight.  The script groups the terms
by theta = log(d1 d2) / log x and prints the partial sums

    S(theta) = (contribution of all terms with d1 d2 <= x^theta) / x.

docs/20 records which ranges of theta are covered by known estimates.

usage: python3 twin_sum_by_divisor_product.py [x] [bins_per_unit]
"""
import sys
from math import log

import numpy as np

x = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**6
bpu = int(sys.argv[2]) if len(sys.argv) > 2 else 10          # bins per unit of theta
n_max = x + 2
L = log(x)

spf = np.zeros(n_max + 1, dtype=np.int32)
for i in range(2, int(n_max**0.5) + 1):
    if spf[i] == 0:
        sl = spf[i * i::i]
        sl[sl == 0] = i
idx = np.arange(n_max + 1, dtype=np.int32)
spf[spf == 0] = idx[spf == 0]
spf = spf.tolist()


def sqfree_divisors(n):
    """arrays (log d, mu(d)) over squarefree divisors d of n."""
    ld = np.zeros(1)
    mu = np.ones(1)
    m = n
    while m > 1:
        p = spf[m]
        while m % p == 0:
            m //= p
        ld = np.concatenate((ld, ld + log(p)))
        mu = np.concatenate((mu, -mu))
    return ld, mu


nbins = 2 * bpu + 2
hist = np.zeros(nbins)
abs_hist = np.zeros(nbins)
T = 0.0
# regions in the plane (u1, u2) = (log d1, log d2) / log x:
#   A : min(u1, u2) <= 1/2          (one divisor below sqrt(x): primes in progressions)
#   K : 1/2 < u1, u2 <= KL          (both slightly above sqrt(x): Kloosterman fractions)
#   U : the rest                    (both above sqrt(x), not both <= x^KL)
KL = 0.532
reg = np.zeros(3)
reg_abs = np.zeros(3)
prev = {}
for n in range(2, x + 1):
    a = prev.pop(n, None) or sqfree_divisors(n)
    b = sqfree_divisors(n + 2)
    prev[n + 2] = b
    ld1, mu1 = a
    ld2, mu2 = b
    w1 = mu1 * (log(n) - ld1)
    w2 = mu2 * (log(n + 2) - ld2)
    vals = np.outer(w1, w2).ravel()
    theta = np.add.outer(ld1, ld2).ravel() / L
    k = np.minimum((theta * bpu).astype(np.int64), nbins - 1)
    hist += np.bincount(k, weights=vals, minlength=nbins)
    abs_hist += np.bincount(k, weights=np.abs(vals), minlength=nbins)
    T += w1.sum() * w2.sum()
    u1 = np.repeat(ld1, len(ld2)) / L
    u2 = np.tile(ld2, len(ld1)) / L
    lo, hi = np.minimum(u1, u2), np.maximum(u1, u2)
    r = np.where(lo <= 0.5, 0, np.where(hi <= KL, 1, 2))
    reg += np.bincount(r, weights=vals, minlength=3)
    reg_abs += np.bincount(r, weights=np.abs(vals), minlength=3)

print(f"x = {x}:  T / x = {T / x:+.4f}   (2 C_2 = 1.3203)")
print(" theta <=   S(theta)    shell      sum of |terms| in shell   (all divided by x)")
cum = 0.0
for j in range(nbins):
    cum += hist[j]
    hi = (j + 1) / bpu
    if abs_hist[j] == 0.0:
        continue
    print(f"  {hi:5.2f}   {cum / x:+9.4f}  {hist[j] / x:+9.4f}   {abs_hist[j] / x:12.2f}")
print("by region of (u1, u2) = (log d1, log d2)/log x   (value / x,  sum of |terms| / x):")
for name, j in (("A: one divisor <= x^(1/2)", 0), (f"K: both in (x^(1/2), x^{KL}]", 1), ("U: the rest", 2)):
    print(f"  {name:34s} {reg[j] / x:+9.4f}   {reg_abs[j] / x:9.2f}")
