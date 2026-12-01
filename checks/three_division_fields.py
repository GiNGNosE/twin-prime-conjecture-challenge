#!/usr/bin/env python3
"""The 3-division fields of E_p: y^2 = x (x - p) (x + 2) and the parity of omega(p+2) (docs/34).

psi(x) = 3 x^4 + 4 (2 - p) x^3 - 12 p x^2 - 4 p^2 is the 3-division polynomial.
K_p = Q[x]/psi (quartic; one root for each line of E[3]),  L_p = K_p(sqrt(f(theta))) (octic; one embedding for each nonzero point of E[3]).

  T1  the root number counts only the prime factors r of p + 2 with split reduction, i.e. r = 1, 3 mod 8:
      for p = 5 mod 8:  w = (-1)^s,  for p = 7 mod 8:  w = -(-1)^s,   s = #{r | p+2 : r = 1, 3 mod 8}   (p + 2 squarefree).
  T2  local picture at a prime r | p + 2 (r >= 5):  r O_K = P1 * P2^3 (degrees 1), and
      P2 splits in L_p / K_p  <=>  r = 1, 3 mod 8.
      So s = (number of primes of L_p with ramification index 3 above p + 2) - omega(p+2).
  T3  class groups for small p (PARI bnfinit, which assumes GRH): 3-rank of Cl(K_p) and Cl(L_p),
      next to omega(p+2), the root number and the analytic rank.

usage: python3 three_division_fields.py [PMAX_T3] [PMAX_T2]     (defaults 120 and 1000; docs/34 uses 330 and 1500, about 2 minutes)
needs cypari
"""
import sys
from cypari import pari

PMAX3 = int(sys.argv[1]) if len(sys.argv) > 1 else 120
PMAX2 = int(sys.argv[2]) if len(sys.argv) > 2 else 1000


def curve(p):
    return pari.ellinit([0, 2 - p, 0, -2 * p, 0])


def primes_in_class(lo, hi):
    for p in range(lo, hi):
        if pari.isprime(p) and p % 8 in (5, 7) and pari.issquarefree(p + 2):
            yield p


def prime_factors(m):
    f = pari.factor(m)
    return [int(f[i, 0]) for i in range(f.nrows())]


# T1
bad = cnt = 0
for p in primes_in_class(11, 6000):
    s = sum(1 for r in prime_factors(p + 2) if r % 8 in (1, 3))
    w = int(pari.ellrootno(curve(p)))
    cnt += 1
    bad += w != ((-1) ** s if p % 8 == 5 else -(-1) ** s)
print(f"T1  primes p = 5, 7 mod 8, 11 <= p < 6000, p + 2 squarefree: {cnt} curves, failures of the split-prime formula: {bad}")

# T2 and T3 use the monic quartic Q(y) = y^4 + 4 a2 y^3 + 18 a4 y^2 - 27 a4^2 (root 3 theta) and
# L_p = K_p(sqrt(3 (y^3 + 3 a2 y^2 + 9 a4 y)))   (same square class as f(theta))
pari.allocatemem(1500000000)


def fields(p):
    a2, a4 = 2 - p, -2 * p
    quartic = pari(f"y^4 + 4*({a2})*y^3 + 18*({a4})*y^2 - 27*({a4})^2")
    octic = pari(f"rnfequation(y^4 + 4*({a2})*y^3 + 18*({a4})*y^2 - 27*({a4})^2, x^2 - 3*(y^3 + 3*({a2})*y^2 + 9*({a4})*y))")
    return quartic, pari.polredbest(octic)


def decomposition(nf, r):
    dec = pari.idealprimedec(nf, r)
    return sorted((int(pari("(P)->P.e")(P)), int(pari("(P)->P.f")(P))) for P in dec)


# T2
bad = cnt = 0
shapes = {}
for p in primes_in_class(11, PMAX2):
    quartic, octic = fields(p)
    nfK = pari.nfinit(quartic)
    nfL = pari.nfinit(octic)
    for r in prime_factors(p + 2):
        if r < 5:
            continue
        cnt += 1
        dK = decomposition(nfK, r)
        dL = decomposition(nfL, r)
        n3 = sum(1 for e, f in dL if e == 3)
        split = r % 8 in (1, 3)
        shapes.setdefault((tuple(dK), tuple(dL), split), 0)
        shapes[(tuple(dK), tuple(dL), split)] += 1
        bad += dK != [(1, 1), (3, 1)] or (n3 == 2) != split or n3 not in (1, 2)
print(f"T2  p < {PMAX2}: {cnt} primes r >= 5 dividing p + 2; failures of (r O_K = P1 P2^3, and P2 splits in L/K <=> r = 1, 3 mod 8): {bad}")
for key in sorted(shapes, key=str):
    print(f"      (e, f) in K: {list(key[0])}, in L: {list(key[1])}, r = 1,3 mod 8: {key[2]}: {shapes[key]} primes")

# T3
print("T3  p, p+2, omega, s, root number, analytic rank | 3-rank of Cl(K_p), 3-rank of Cl(L_p), class numbers")


def rank3(cyc):
    return sum(1 for c in cyc if int(c) % 3 == 0)


for p in primes_in_class(11, PMAX3 + 1):
    E = curve(p)
    w = int(pari.ellrootno(E))
    ar = int(pari.ellanalyticrank(E)[0])
    quartic, octic = fields(p)
    K = pari.bnfinit(quartic, 1)
    L = pari.bnfinit(octic, 1)
    hK, cK = int(pari("(b)->b.no")(K)), list(pari("(b)->b.cyc")(K))
    hL, cL = int(pari("(b)->b.no")(L)), list(pari("(b)->b.cyc")(L))
    pf = prime_factors(p + 2)
    s = sum(1 for r in pf if r % 8 in (1, 3))
    print(f"      {p}, {'*'.join(map(str, pf))}, omega={len(pf)}, s={s}, w={w:+d}, rank={ar} | {rank3(cK)}, {rank3(cL)}, h(K)={hK}, h(L)={hL}", flush=True)
