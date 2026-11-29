"""Split of sum_p Lambda(p+2) into a part computable from divisors d <= alpha
and a remainder, separately for p+2 with / without a prime factor in a window.

For N = p+2 write N0 for N with all window primes removed.  With
    Lam_a(N) = - sum_{d | N, d <= alpha} mu(d) log d      (truncated divisor sum)
the identity Lambda(N) = Lam_a(N) + G_a(N) holds, G_a being the sum over d > alpha.

Prediction recorded in docs/16 (follows if mu-type cancellation holds on numbers
carrying window primes):
    sum over p with N != N0 of [ Lam_a(N) + Lambda(N0) - Lam_a(N0) ]  =  o(pi(x)).
The analogous statement for N == N0 (no window prime) is the open part.

usage: python3 marked_unmarked_split.py [x] [theta] [window_lo] [window_hi]
"""
import sys
from math import log

import numpy as np

x = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**7
theta = float(sys.argv[2]) if len(sys.argv) > 2 else 0.4
wlo = int(sys.argv[3]) if len(sys.argv) > 3 else 5
whi = int(sys.argv[4]) if len(sys.argv) > 4 else 47
alpha = x**theta

n = x + 3
spf = np.zeros(n, dtype=np.int32)
for i in range(2, int(n**0.5) + 1):
    if spf[i] == 0:
        sl = spf[i * i::i]
        sl[sl == 0] = i
spf[spf == 0] = np.arange(n, dtype=np.int32)[spf == 0]
spf = spf.tolist()


def distinct_primes(m):
    ps = []
    while m > 1:
        q = spf[m]
        ps.append(q)
        while m % q == 0:
            m //= q
    return ps


def lam_trunc(ps):
    """- sum over squarefree d | prod(ps), d <= alpha, of mu(d) log d."""
    divs = [(1, 1)]
    for q in ps:
        divs += [(d * q, -s) for d, s in divs if d * q <= alpha]
    return -sum(s * log(d) for d, s in divs if d > 1)


def von_mangoldt(m, ps):
    return log(ps[0]) if len(ps) == 1 else 0.0


pi_x = 0
A = B = C = 0.0          # N has a window prime
T = S = 0.0              # N has no window prime
n_marked = 0
for p in range(3, x + 1, 2):
    if spf[p] != p:
        continue
    pi_x += 1
    N = p + 2
    ps = distinct_primes(N)
    ps0 = [q for q in ps if not (wlo <= q <= whi)]
    if len(ps0) == len(ps):
        T += von_mangoldt(N, ps)
        S += lam_trunc(ps)
    else:
        n_marked += 1
        A += lam_trunc(ps)
        B += von_mangoldt(0, ps0) if ps0 else 0.0
        C += lam_trunc(ps0) if ps0 else 0.0

print(f"x = {x}, alpha = x^{theta} = {alpha:.0f}, window primes in [{wlo}, {whi}], pi(x) = {pi_x}")
print(f"share of p whose p+2 has a window prime: {n_marked / pi_x:.3f}")
print("with a window prime (all sums divided by pi(x)):")
print(f"  A = sum Lam_a(N)   = {A / pi_x:+.4f}")
print(f"  B = sum Lambda(N0) = {B / pi_x:+.4f}")
print(f"  C = sum Lam_a(N0)  = {C / pi_x:+.4f}")
print(f"  A + B - C          = {(A + B - C) / pi_x:+.4f}")
print("without a window prime:")
print(f"  T = sum Lambda(N)  = {T / pi_x:+.4f}")
print(f"  S = sum Lam_a(N)   = {S / pi_x:+.4f}")
print(f"  T - S              = {(T - S) / pi_x:+.4f}")
print(f"total: (T) vs (S + A) = {T / pi_x:+.4f} vs {(S + A) / pi_x:+.4f}")
