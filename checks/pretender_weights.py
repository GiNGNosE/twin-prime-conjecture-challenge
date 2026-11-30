#!/usr/bin/env python3
"""Two decompositions of the twin prime sum over shifted primes n = p + 2 (docs/30, sections 3-4).

(a) Cut at y = sqrt(x):  Lambda = Lambda_flat + Lambda_sharp,
      Lambda_flat(n) = - sum_{d | n, d <= y} mu(d) log d   (divisors up to sqrt(x): level-1/2 information),
    T = sum_p Lambda(p+2),  A = sum_p Lambda_flat(p+2),  B = T - A.
    Lambda_flat vanishes at primes n > y, so A is a weighted count over composite p + 2.
    Printed: T, A, B divided by pi(x), and the share of A by the number of prime factors of p + 2.

(b) Pretender weight for psi = chi_{-4}:  Lambda_psi(n) = sum_{d | n} psi(d) log(n/d).
    On squarefree n all of whose prime factors are 3 mod 4 it equals Lambda(n).
    Sift p + 2 by all primes = 1 mod 4 below sqrt(x) and split the weighted sum by the shape of p + 2:
    prime, or (prime 3 mod 4 below sqrt(x)) * (prime 1 mod 4 above sqrt(x)), or other.

usage: python3 pretender_weights.py [X]
"""
import sys
from math import log, isqrt
import numpy as np

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10 ** 7
N = X + 2
y = isqrt(X)
spf = np.zeros(N + 1, dtype=np.int32)
for i in range(2, isqrt(N) + 1):
    if spf[i] == 0:
        sl = spf[i * i::i]
        sl[sl == 0] = i
is_prime = spf == 0
is_prime[:2] = False
spf[is_prime] = np.nonzero(is_prime)[0]
primes = np.nonzero(is_prime[:X + 1])[0].tolist()
spf_l = spf.tolist()
pi = len(primes)
C2 = 0.6601618158468696

T = A = 0.0
byk = {}
S_prime = S_cross = S_other = 0.0
n_cross = n_other = 0
for p in primes:
    if p == 2:
        continue
    n = p + 2
    m = n
    fs = []
    exps = []
    while m > 1:
        q = spf_l[m]
        e = 0
        while m % q == 0:
            m //= q
            e += 1
        fs.append(q)
        exps.append(e)
    k = len(fs)
    sqfree = all(e == 1 for e in exps)
    # (a)
    if k == 1:
        T += log(fs[0])
    if k == 1 and sqfree:
        flat = 0.0 if n > y else log(n)
    else:
        divs = [(1, 1)]
        for q in fs:
            divs += [(d * q, -s) for d, s in divs if d * q <= y]
        flat = -sum(s * log(d) for d, s in divs if d > 1)
    A += flat
    c = byk.setdefault(k if sqfree else -1, [0, 0.0])
    c[0] += 1
    c[1] += flat
    # (b) sift by primes = 1 mod 4 below y
    if any(q % 4 == 1 and q < y for q in fs):
        continue
    if not sqfree:
        continue
    # Lambda_psi(n) = sum_{d | n} psi(d) log(n/d), psi = chi_{-4}
    divs = [(1, 1)]
    for q in fs:
        s_q = 1 if q % 4 == 1 else -1
        divs += [(d * q, s * s_q) for d, s in divs]
    w = sum(s * log(n / d) for d, s in divs)
    if k == 1:
        S_prime += w
    elif k == 2 and fs[0] % 4 == 3 and fs[0] < y and fs[1] % 4 == 1 and fs[1] >= y:
        S_cross += w
        n_cross += 1
    else:
        S_other += w
        n_other += abs(w) > 1e-9

print(f"X = {X}, y = {y}, pi(X) = {pi}, 2 C_2 = {2 * C2:.4f}")
print(f"(a) T / pi = {T / pi:.4f}   A / pi = {A / pi:.4f}   B / pi = {(T - A) / pi:.4f}")
print("    share of A / pi by the number k of prime factors of p + 2 (squarefree); k = -1: not squarefree")
for key in sorted(byk):
    c = byk[key]
    print(f"      k = {key:2d}: {c[0]:9d} primes, {c[1] / pi:+.4f}")
tot = S_prime + S_cross + S_other
print(f"(b) sifted sum of Lambda_psi(p+2) / pi = {tot / pi:.4f}:  p+2 prime {S_prime / pi:.4f},  "
      f"p+2 = (small prime 3 mod 4)(large prime 1 mod 4) {S_cross / pi:.4f} ({n_cross} primes),  "
      f"other {S_other / pi:.4f} ({n_other} with nonzero weight)")
print(f"    share of the cross term: {100 * S_cross / tot:.1f}%;  heuristic value (ln 2)/2 of the prime term = "
      f"{log(2) / 2:.3f}, observed {S_cross / S_prime:.3f}")
