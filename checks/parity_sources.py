#!/usr/bin/env python3
"""Where a factor -1 per prime can come from over the integers (docs/29, sections 4-5).

T5  Integer analogue of a Sawin-Shusterman line: m = n0 + g^3, g = 1..G.  Correlation of mu(m) with
    quadratic symbols built from the data of the line (n0, 3, delta_3(n0), n0', g, ...).  Expected: null.
T6  Gross-Zagier factorization of differences of singular moduli:
      Res(H_d1, H_d2)^2 = prod_{x^2 < d1 d2, x^2 = d1 d2 mod 4} F((d1 d2 - x^2)/4),
      F(m) = prod_{n n' = m} n^eps(n'),   eps = genus character of the pair (d1, d2).
    Also checked: F(m) != 1 exactly when m has exactly one prime with eps = -1 to an odd power,
    and log F(m) = sum_{n | m} eps(m/n) log n  (a convolution of log with a character).
T7  Real quadratic fields with a tiny unit: D = 4 n (n+2), unit n + 1 + sqrt(n(n+2)).
    Regulator, 2-part of the class number, and the criterion "n, n+2 both prime  <=>  4 does not divide h".
T8  Imaginary side: (2 - chi(2)) h(-N) = sum_{0 < a < N/2} (-N / a) for N = n(n+2), and 2^(omega(N)-1) | h(-N).

T9  Number of newforms: for squarefree N > 1,
      dim S_2^new(Gamma_0(N)) = mu(N) + phi(N)/12 - (1/4) prod_{p|N} ((-4/p) - 1) - (1/3) prod_{p|N} ((-3/p) - 1).

usage: python3 parity_sources.py [G] [N7]
needs cypari
"""
import sys
from math import log, sqrt
from random import Random
from cypari import pari

pari.allocatemem(400000000)


def factor(n):
    M = pari.factor(n)
    return {int(M[i, 0]): int(M[i, 1]) for i in range(M.nrows())}


def kron(a, b):
    return int(pari.kronecker(a, b))


def t5(G):
    rng = Random(11)
    print(f"T5  m = n0 + g^3, g = 1..{G}: |sum mu(m) s(m)| / sqrt(#squarefree)  (null is about 1; 3 would be notable)")
    worst = 0.0
    for _ in range(6):
        n0 = rng.randrange(10 ** 10, 10 ** 11) | 1
        while n0 % 3 == 0:
            n0 += 2
        f0 = factor(n0)
        nd = sum(n0 // p * e for p, e in f0.items())           # arithmetic derivative of n0
        d3 = (n0 - n0 ** 3) // 3                                 # delta_3(n0)
        ms = [n0 + g ** 3 for g in range(1, G + 1)]
        mus = [int(pari.moebius(m)) for m in ms]
        nsq = sum(1 for u in mus if u)
        cands = {"1": lambda g, m: 1, "(-1/m)": lambda g, m: kron(-1, m), "(2/m)": lambda g, m: kron(2, m),
                 "(3/m)": lambda g, m: kron(3, m), "(n0/m)": lambda g, m: kron(n0, m),
                 "(-3n0/m)": lambda g, m: kron(-3 * n0, m), "(d3/m)": lambda g, m: kron(d3, m),
                 "(n0'/m)": lambda g, m: kron(nd, m), "(g/m)": lambda g, m: kron(g, m),
                 "(g+1/m)": lambda g, m: kron(g + 1, m), "(m/n0)": lambda g, m: kron(m, n0),
                 "(m/n0')": lambda g, m: kron(m, nd) if nd % 2 else 0, "(m/n0+2)": lambda g, m: kron(m, n0 + 2)}
        row = []
        for name, s in cands.items():
            c = abs(sum(u * s(g, m) for g, (m, u) in enumerate(zip(ms, mus), start=1) if u)) / sqrt(nsq)
            row.append((c, name))
        row.sort(reverse=True)
        worst = max(worst, row[0][0])
        print(f"    n0 = {n0}: squarefree {nsq}, largest three: " + ", ".join(f"{name} {c:.2f}" for c, name in row[:3]))
    print(f"    largest normalized correlation over all lines and symbols: {worst:.2f}")


def t6():
    print("T6  Gross-Zagier: Res(H_d1, H_d2)^2 versus prod F((d1 d2 - x^2)/4)")
    pairs = [(-7, -8), (-7, -11), (-8, -11), (-11, -19), (-7, -15), (-15, -23), (-23, -31), (-20, -23), (-24, -43), (-35, -47)]
    allok = True
    one_inert_ok = conv_ok = True
    for d1, d2 in pairs:
        R = pari.polresultant(pari.polclass(d1), pari.polclass(d2))
        lhs = {p: 2 * e for p, e in factor(abs(int(R))).items()}

        def eps(l):
            return kron(d1, l) if d1 % l else kron(d2, l)

        rhs = {}
        D = d1 * d2
        x = 0
        while x * x < D:
            if (D - x * x) % 4 == 0:
                m = (D - x * x) // 4
                fm = factor(m)
                # F(m) = prod_{n n' = m} n^eps(n'):  exponent of each prime l
                expo = {}
                divs = [1]
                for p, e in fm.items():
                    divs = [d * p ** k for d in divs for k in range(e + 1)]
                logF = 0.0
                for n in divs:
                    e_ = 1
                    for p, k in factor(m // n).items():
                        e_ *= eps(p) ** k
                    logF += e_ * log(n)
                    for p, k in factor(n).items():
                        expo[p] = expo.get(p, 0) + e_ * k
                expo = {p: e for p, e in expo.items() if e}
                inert_odd = [p for p, e in fm.items() if eps(p) == -1 and e % 2]
                one_inert_ok &= (len(expo) > 0) == (len(inert_odd) == 1)
                conv_ok &= abs(logF - sum(e * log(p) for p, e in expo.items())) < 1e-6
                mult = 1 if x == 0 else 2
                for p, e in expo.items():
                    rhs[p] = rhs.get(p, 0) + mult * e
            x += 1
        ok = lhs == rhs
        allok &= ok
        show = " ".join(f"{p}^{e}" for p, e in sorted(lhs.items()))
        print(f"    ({d1},{d2}): h = {int(pari.qfbclassno(d1))},{int(pari.qfbclassno(d2))}  Res^2 = {show}  match: {ok}")
    print(f"    all pairs match: {allok};  F(m) != 1 iff exactly one eps-inert prime to an odd power: {one_inert_ok};"
          f"  log F = (eps * log)(m): {conv_ok}")


def t7(N7):
    print(f"T7  D = 4 n (n+2), odd n < {N7} with n(n+2) squarefree")
    cnt = unit_ok = div_ok = 0
    cnt35 = twin35 = 0
    twin_v = {}
    nontwin_min = 99
    crit_ok = True
    for n in range(3, N7, 2):
        N = n * (n + 2)
        if not pari.issquarefree(N):
            continue
        D = 4 * N
        q = pari.quadclassunit(D)
        h, reg = int(q[0]), float(q[3])
        cnt += 1
        unit_ok += abs(reg - log(n + 1 + sqrt(N))) < 1e-6 * reg
        w = int(pari.omega(N))
        v = 0
        while h % 2 == 0:
            h //= 2
            v += 1
        div_ok += v >= w - 1
        twin = w == 2
        if twin:
            twin_v.setdefault(n % 8, set()).add(v)
        else:
            nontwin_min = min(nontwin_min, v)
        if n % 8 in (3, 5):
            cnt35 += 1
            twin35 += twin
            crit_ok &= (v <= 1) == twin
    print(f"    {cnt} fields; regulator = log(n+1+sqrt(n(n+2))) in {unit_ok}; 2^(omega(n)+omega(n+2)-1) | h in {div_ok}")
    print(f"    twin primes: values of v_2(h) by n mod 8: " + ", ".join(f"{r}: {sorted(s)}" for r, s in sorted(twin_v.items())))
    print(f"    non-twin n: smallest v_2(h) = {nontwin_min};  for n = 3, 5 mod 8 ({cnt35} fields, {twin35} twin pairs): (4 does not divide h) <=> twin: {crit_ok}")


def t8():
    ok = True
    cnt = 0
    twin_v = {}
    nontwin_min = 99
    for n in range(3, 1500, 2):
        N = n * (n + 2)                      # N = 3 mod 4, so -N is a fundamental discriminant when N is squarefree
        if not pari.issquarefree(N):
            continue
        h = int(pari.qfbclassno(-N))
        w = int(pari.omega(N))
        cnt += 1
        if n < 300:
            S = sum(kron(-N, a) for a in range(1, (N + 1) // 2))
            ok &= S == (2 - kron(-N, 2)) * h
        ok &= h % (2 ** (w - 1)) == 0
        v = 0
        while h % 2 == 0:
            h //= 2
            v += 1
        if w == 2:
            twin_v.setdefault(n % 8, set()).add(v)
        else:
            nontwin_min = min(nontwin_min, v)
    print(f"T8  N = n(n+2): (2 - chi(2)) h(-N) = sum_(0 < a < N/2) (-N/a) (n < 300) and 2^(omega(N)-1) | h(-N) (n < 1500), {cnt} cases: {ok}")
    print("    twin primes: values of v_2(h(-N)) by n mod 8: " + ", ".join(f"{r}: {sorted(t)}" for r, t in sorted(twin_v.items()))
          + f";  non-twin n: smallest v_2 = {nontwin_min}")


def t9():
    from fractions import Fraction
    ok = True
    cnt = generic = 0
    for N in range(2, 700):
        if not pari.issquarefree(N):
            continue
        f = factor(N)
        phi = 1
        e2 = e3 = 1
        for p in f:
            phi *= p - 1
            e2 *= kron(-4, p) - 1
            e3 *= kron(-3, p) - 1
        rhs = int(pari.moebius(N)) + Fraction(phi, 12) - Fraction(e2, 4) - Fraction(e3, 3)
        d = int(pari.mfdim(pari(f"[{N},2]"), 0))
        cnt += 1
        generic += e2 == 0 and e3 == 0
        ok &= rhs == d
    print(f"T9  squarefree N < 700: dim S_2^new(N) = mu(N) + phi(N)/12 - elliptic terms in all {cnt} cases: {ok}"
          f"  ({generic} cases with both elliptic terms zero, where mu(N) = dim - phi(N)/12)")


def main():
    G = int(float(sys.argv[1])) if len(sys.argv) > 1 else 20000
    N7 = int(float(sys.argv[2])) if len(sys.argv) > 2 else 4000
    t5(G)
    t6()
    t7(N7)
    t8()
    t9()


main()
