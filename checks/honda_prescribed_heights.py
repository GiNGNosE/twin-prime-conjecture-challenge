#!/usr/bin/env python3
"""Formal groups over Z with prescribed heights (Honda's construction), docs/25 section 3.

Given integers a_p (one for each prime), define a_n by
    sum a_n n^-s = prod_p (1 - a_p p^-s + p^(1-2s))^-1,
f(x) = sum a_n x^n / n  (logarithm),  E = f^{-1} = sum c_a z^a  (exponential),  A_a = a! c_a.
Honda's theorem (quoted from memory, checked here numerically): F(x,y) = E(f(x) + f(y)) has integer
coefficients; the height at p is 2 if p | a_p and 1 otherwise.

Three choices of a_p:
  (i)   a_p = 0 for all p            (height 2 everywhere; f = sum lambda(m) x^(m^2) / m)
  (ii)  a_p = 0 iff p + 2 is prime   (height 2 exactly at the smaller member of a twin prime pair)
  (iii) a_p = 1 for all p            (height 1 everywhere; control)
For each: integrality of A_a and of the group law, the p-adic valuations of A_a against the
prediction a (1/(p-1) - 1/(p^h-1)), the size of A_a, and the Hankel determinants of E
(they do not decay: E has a branch point on its circle of convergence, so the complex side gives nothing).

usage: python3 honda_prescribed_heights.py [n] [T]     (series to order n, group law to total degree T; needs cypari)
"""
import sys
from fractions import Fraction
from math import log, factorial
import cypari
pari = cypari.pari
pari.allocatemem(1000000000)


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def is_prime(n):
    return n >= 2 and all(n % q for q in range(2, int(n ** 0.5) + 1))


def dirichlet_coeffs(ap, n):
    a = [0] * (n + 1)
    a[1] = 1
    ps = primes_upto(n)
    # prime powers
    pp = {}
    for p in ps:
        vals = [1, ap(p)]
        q = p * p
        while q <= n:
            vals.append(ap(p) * vals[-1] - p * vals[-2])
            q *= p
        pp[p] = vals
    for m in range(2, n + 1):
        x = m
        v = 1
        for p in ps:
            if p * p > x:
                break
            if x % p == 0:
                k = 0
                while x % p == 0:
                    x //= p
                    k += 1
                v *= pp[p][k]
        if x > 1:
            v *= pp[x][1]
        a[m] = v
    return a


def vp(m, p):
    if m == 0:
        return 10 ** 9
    v = 0
    while m % p == 0:
        m //= p
        v += 1
    return v


def group_law_check(fc, ec, T):
    """integrality of F(x,y) = E(f(x)+f(y)) up to total degree T (dict polynomials)."""
    def mul(A, B):
        C = {}
        for (i, j), u in A.items():
            for (k, l), v in B.items():
                if i + j + k + l <= T:
                    C[(i + k, j + l)] = C.get((i + k, j + l), 0) + u * v
        return C
    S = {}
    for n in range(1, T + 1):
        if fc[n]:
            S[(n, 0)] = fc[n]
            S[(0, n)] = fc[n]
    F = {}
    P = {(0, 0): Fraction(1)}
    for a in range(1, T + 1):
        P = mul(P, S)
        if ec[a]:
            for k, v in P.items():
                F[k] = F.get(k, 0) + ec[a] * v
    bad = sum(1 for v in F.values() if v.denominator != 1)
    return len(F), bad


def run(name, ap, n, T, M):
    print(f"== {name}")
    a = dirichlet_coeffs(ap, n)
    fc = [Fraction(0)] + [Fraction(a[k], k) for k in range(1, n + 1)]
    fpol = pari("+".join(f"({a[k]}/{k})*x^{k}" for k in range(1, n + 1) if a[k]))
    ser = pari.serreverse(fpol + pari(f"O(x^{n + 1})"))
    ec = [Fraction(0)] * (n + 1)
    for k in range(1, n + 1):
        c = pari.polcoef(ser, k)
        ec[k] = Fraction(int(pari.numerator(c)), int(pari.denominator(c)))
    A = [ec[k] * factorial(k) for k in range(n + 1)]
    nonint = sum(1 for k in range(1, n + 1) if A[k].denominator != 1)
    print(f"  first a_n: {a[1:13]}")
    print(f"  A_a = a! c_a non-integers for a <= {n}: {nonint}")
    terms, bad = group_law_check(fc, ec, T)
    print(f"  group law F(x,y) to total degree {T}: {terms} coefficients, non-integral: {bad}")
    # valuations at the top index (take the max over the last few nonzero A_a to avoid accidents)
    tops = [k for k in range(n, n - 12, -1) if A[k] != 0][:6]
    print(f"  p : a_p : height : min_k v_p(A_k)/k over k in {tops[-1]}..{tops[0]} : predicted 1/(p-1) - 1/(p^h-1)")
    for p in primes_upto(43):
        h = 2 if ap(p) % p == 0 else 1
        rate = min(vp(A[k].numerator, p) / k for k in tops)
        pred = 1 / (p - 1) - 1 / (p ** h - 1)
        print(f"  {p:3d} : {ap(p):2d} : {h} : {rate:7.4f} : {pred:7.4f}")
    # size
    k = tops[0]
    k2 = tops[-1]
    r1 = abs(ec[k]) ** (-1 / k)
    print(f"  radius estimate |c_a|^(-1/a) at a={k}: {float(r1):.5f}")
    tot = log(abs(A[k].numerator))
    ss = sum(vp(A[k].numerator, p) * log(p) for p in primes_upto(k) if ap(p) % p == 0)
    print(f"  a={k}: log|A_a| = {tot:.1f}, part from height-2 primes = {ss:.1f} (share {ss / tot:.3f}); "
          f"sum over height-2 p<=a of log p * p/(p^2-1) = {sum(log(p) * p / (p * p - 1) for p in primes_upto(k) if ap(p) % p == 0):.4f};  "
          f"log|A_a|/a = {tot / k:.4f}")
    # Hankel decay
    g = [ec[j + 1] for j in range(2 * M - 1)]
    out = []
    for m in (4, 8, 12, 16, 20, 24, 32, 40):
        if m > M:
            break
        mat = pari.matrix(m, m, [pari(f"{g[i + j].numerator}/{g[i + j].denominator}") for i in range(m) for j in range(m)])
        d = pari.matdet(mat)
        N = abs(int(pari.numerator(d)))
        D = int(pari.denominator(d))
        if N == 0:
            out.append((m, None))
        else:
            out.append((m, (log(N) - log(D)) / (m * m)))
    print("  Hankel: log|H_m|/m^2 :", ", ".join(f"m={m}: {'zero' if v is None else format(v, '.4f')}" for m, v in out))


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    T = int(sys.argv[2]) if len(sys.argv) > 2 else 18
    M = min(40, n // 2)
    run("(i) a_p = 0 for all p  (f = sum lambda(m) x^(m^2)/m)", lambda p: 0, n, T, M)
    run("(ii) a_p = 0 iff p+2 prime, else 1", lambda p: 0 if is_prime(p + 2) else 1, n, T, M)
    run("(iii) control: a_p = 1 for all p", lambda p: 1, n, T, M)


main()
