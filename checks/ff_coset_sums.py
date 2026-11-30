#!/usr/bin/env python3
"""How much cancellation is there on derivative cosets when q is small?

F_3[T], cosets  r + H,  H = { s in F_3[T^3], deg s < d },  |H| = 3^(d/3).
For random monic r of degree d, computes
   S1(r) = sum_{s in H} mu(r+s),      S2(r) = sum_{s in H} mu(r+s) mu(r+s+1),
with mu from Pellet's formula (resultant with the constant derivative r').
Prints root-mean-square of S/sqrt|H| (1 would be "random signs"), the largest
|S|/|H|, and how many cosets show no cancellation at all.

The proven bound (Sawin-Shusterman Thm 2.1) is  ~ C(d-2, d/3) * 3^(d/6),
which for q = 3 is far above the trivial bound |H|; this script only measures
what is true, it proves nothing.

usage: python3 ff_coset_sums.py [cosets_per_degree] [seed] [degrees, e.g. 6,9,12,15,18]
"""
import itertools
import math
import random
import sys

from ff_coset_character import CHI, P, add, deg, deriv, res, trim


def main():
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 7)
    one = (1,)
    print(" d   |H|  cosets  rms(S1)/sqrt|H|  rms(S2)/sqrt|H|  max|S1|/|H|  max|S2|/|H|  "
          "no-cancel(S2)  proven bound/|H|")
    degrees = [int(v) for v in (sys.argv[3] if len(sys.argv) > 3 else '6,9,12,15,18').split(',')]
    for d in degrees:
        pos = list(range(0, d, 3))
        H = P ** len(pos)
        sgn_d = (-1) ** d
        sgn_disc = (-1) ** (d * (d - 1) // 2)
        s1s, s2s = [], []
        nocancel = 0
        for _ in range(K):
            while True:
                r = tuple(random.randrange(P) for _ in range(d)) + (1,)
                rp = deriv(r)
                if deg(rp) >= 1:
                    break
            S1 = S2 = 0
            for cs in itertools.product(range(P), repeat=len(pos)):
                s = [0] * d
                for k, c in zip(pos, cs):
                    s[k] = c
                f = add(r, trim(s))
                m0 = sgn_d * CHI[sgn_disc * res(f, rp) % P]
                m1 = sgn_d * CHI[sgn_disc * res(add(f, one), rp) % P]
                S1 += m0
                S2 += m0 * m1
            s1s.append(S1)
            s2s.append(S2)
            nocancel += abs(S2) == H
        rms = lambda v: math.sqrt(sum(x * x for x in v) / len(v) / H)
        bound = math.comb(d - 2, d // 3) * (math.sqrt(P) + 1) * P ** (d / 6) / H
        print(f"{d:2d} {H:5d} {K:7d} {rms(s1s):16.3f} {rms(s2s):16.3f} "
              f"{max(map(abs, s1s)) / H:12.3f} {max(map(abs, s2s)) / H:12.3f} "
              f"{nocancel:14d} {bound:17.1f}")


if __name__ == "__main__":
    main()
