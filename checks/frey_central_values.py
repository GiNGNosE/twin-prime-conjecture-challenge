#!/usr/bin/env python3
"""Central values L(E_p, 1) of the curves E_p: y^2 = x (x - p) (x + 2) at primes p (docs/32, section 5).

docs/21 section 4.1: for odd n with n, n + 2 squarefree, the root number is  w(E_n) = -(-2/n) mu(n) mu(n+2).
For a prime p this is  w(E_p) = (-2/p) mu(p+2).  So for p = 5, 7 mod 8:  w(E_p) = -mu(p+2), and

    L(E_p, 1) != 0   implies   p + 2 has an odd number of prime factors.

  T1  the root number formula at primes p < PMAX (p + 2 squarefree), against PARI's ellrootno.
  T2  primes p = 5, 7 mod 8, p + 2 squarefree: L(E_p, 1) by PARI's lfun.  Counts by omega(p+2):
      how many values are zero (forced when omega is even), the smallest and largest nonzero value.

usage: python3 frey_central_values.py [PMAX]     (default 3000; about a minute)
needs cypari
"""
import sys
from cypari import pari

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3000


def curve(n):
    # y^2 = x (x - n) (x + 2) = x^3 + (2 - n) x^2 - 2 n x
    return pari.ellinit([0, 2 - n, 0, -2 * n, 0])


bad = cnt = 0
rows = {}
for p in range(3, PMAX):
    if not pari.isprime(p) or not pari.issquarefree(p + 2):
        continue
    E = curve(p)
    w = int(pari.ellrootno(E))
    mu = int(pari.moebius(p + 2))
    cnt += 1
    bad += w != int(pari.kronecker(-2, p)) * mu
    if p % 8 in (5, 7):
        om = int(pari.omega(p + 2))
        val = float(pari.lfun(E, 1))
        rows.setdefault(om, []).append((p, val))
print(f"T1  primes p < {PMAX} with p + 2 squarefree: {cnt} curves, w(E_p) != (-2/p) mu(p+2): {bad}")
print("T2  primes p = 5, 7 mod 8:  omega(p+2), number of p, number with |L(E_p,1)| < 1e-8, min and max of the other values")
for om in sorted(rows):
    vals = rows[om]
    zero = [p for p, v in vals if abs(v) < 1e-8]
    nz = [v for p, v in vals if abs(v) >= 1e-8]
    extra = f", min {min(nz):.4f}, max {max(nz):.4f}" if nz else ""
    note = f"   (zeros at p = {zero})" if zero and om % 2 == 1 else ""
    print(f"      omega = {om}: {len(vals)} primes, {len(zero)} zeros{extra}{note}")
neg = [(p, v) for om in rows for p, v in rows[om] if v < -1e-8]
print(f"    negative central values: {len(neg)}")
