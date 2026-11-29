"""Pairs (n, n+2) with no prime factor <= z, classified by the number of prime
factors of n and of n+2 (with multiplicity), weighted by log n * log(n+2).

Writing pp, pc, cp, cc for the weighted counts of (prime, prime),
(prime, composite), (composite, prime), (composite, composite) pairs,

    pp - cc = (pp + pc) + (pp + cp) - (pp + pc + cp + cc),

and the three sums on the right are sieve counts.  The script prints the table
by type and both sides of this identity (docs/18).

usage: python3 rough_pair_types.py [x] [z]
"""
import sys
from math import log

import numpy as np

x = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**7
z = int(sys.argv[2]) if len(sys.argv) > 2 else 47
n_max = x + 2

spf = np.zeros(n_max + 1, dtype=np.int32)
for i in range(2, int(n_max**0.5) + 1):
    if spf[i] == 0:
        sl = spf[i * i::i]
        sl[sl == 0] = i
idx = np.arange(n_max + 1, dtype=np.int32)
spf[spf == 0] = idx[spf == 0]
spf[:2] = 0

rough = spf > z
n = np.arange(z + 1, x + 1)
both = n[rough[n] & rough[n + 2]]


def big_omega(m):
    k = 0
    while m > 1:
        m //= int(spf[m])
        k += 1
    return k


CAP = 4
table = np.zeros((CAP + 1, CAP + 1))
for m in both:
    m = int(m)
    i, j = min(big_omega(m), CAP), min(big_omega(m + 2), CAP)
    table[i, j] += log(m) * log(m + 2)
table /= x

print(f"x = {x}, z = {z}: {len(both)} pairs (n, n+2) with no prime factor <= z")
print("weighted counts / x by (number of prime factors of n, of n+2); last row/column means >= 4")
print("        " + "".join(f"  n+2:{j}{'+' if j == CAP else ' '}" for j in range(1, CAP + 1)))
for i in range(1, CAP + 1):
    print(f"  n:{i}{'+' if i == CAP else ' '}  " + "".join(f"{table[i, j]:8.4f}" for j in range(1, CAP + 1)))
pp = table[1, 1]
pc = table[1, 2:].sum()
cp = table[2:, 1].sum()
cc = table[2:, 2:].sum()
print(f"pp = {pp:.4f}, pc = {pc:.4f}, cp = {cp:.4f}, cc = {cc:.4f}")
print(f"pp - cc = {pp - cc:+.4f};  (pp+pc) + (pp+cp) - (all) = {(pp + pc) + (pp + cp) - (pp + pc + cp + cc):+.4f}")
print(f"share of cc among all rough pairs: {cc / (pp + pc + cp + cc):.3f}")
