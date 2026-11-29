"""Is the statement behind the marked estimates still true when the mark is a
single prime far above exp(sqrt(log X))?

For a set A of primes in [Y, 2Y) and a mean-zero model of the primes
    g(u) = 1_{(u,W)=1} * ( 1_prime(u) * log(u) * phi(W)/W - 1 ),
put G(h) = sum_{a in A} g(1 + a h) for h < X / (2Y).  The marked estimates need
    Q = sum_h G(h)^2
to be close to its diagonal part  sum_h sum_a g(1+ah)^2.  This script measures
the off-diagonal part against (i) its trivial bound and (ii) the size expected
if the signs were independent.  It tests whether the statement is true at
accessible X; it says nothing about whether it can be proved.

usage: python3 large_marks_offdiag.py [X] [w]
"""
import sys
from math import exp, log, sqrt

import numpy as np

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 4 * 10**6
w = int(sys.argv[2]) if len(sys.argv) > 2 else 7

sieve = np.ones(X + 2, dtype=bool)
sieve[:2] = False
for i in range(2, int((X + 1) ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = False
primes = np.flatnonzero(sieve)

small = [int(p) for p in primes if p <= w]
W = int(np.prod(small))
phiW = int(np.prod([p - 1 for p in small]))
coprime = np.ones(X + 2, dtype=bool)
for p in small:
    coprime[::p] = False

u_all = np.arange(X + 2, dtype=np.float64)
u_all[:2] = 2.0
g = np.where(coprime, np.where(sieve, np.log(u_all) * phiW / W, 0.0) - 1.0, 0.0)

print(f"X = {X}, W = {W}, exp(sqrt(log X)) = {exp(sqrt(log(X))):.0f}")
print(f"mean of g over u coprime to W: {g[coprime].mean():+.4f}")
print(" Y      #A   #h      off/trivial   off/(independent-sign size)")
for Y in (4, 16, 64, 256, 1024, 4096, 16384):
    A = [int(a) for a in primes if Y <= a < 2 * Y and a > w]
    hmax = X // (2 * Y)
    if len(A) < 2 or hmax < 50:
        continue
    h = np.arange(1, hmax, dtype=np.int64)
    vals = np.stack([g[1 + a * h] for a in A])          # shape (#A, #h)
    G = vals.sum(axis=0)
    diag = (vals ** 2).sum(axis=0)
    off = float((G ** 2 - diag).sum())
    absum = np.abs(vals).sum(axis=0)
    trivial = float((absum ** 2 - diag).sum())
    # variance of the off-diagonal sum if the entries had independent signs
    indep = sqrt(2.0 * float((diag ** 2 - (vals ** 4).sum(axis=0)).sum()))
    print(f"{Y:6d} {len(A):5d} {hmax:7d}   {off / trivial:+.4f}        {off / indep:+.2f}")
