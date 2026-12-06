#!/usr/bin/env python3
"""Is there a common offset between measured and predicted bias? (docs/61, section 5)

Usage: python3 prime_pair_residue_bias_offset.py      (about 8 minutes, about 2 GB of memory)

Pairs (p, p+h) up to 2^28, h = 2, 4, 6, 8, 10, 12, 14, 16, 18, 30, both members, 3000 prime
moduli (101 <= m <= 27739).  Prints measured and predicted values, the residual averaged over
the 20 series in bins of m, and the correlation between the 20 series across m (they are not
independent, so the error of the 20-average must be taken from the spread of the per-modulus
averages).

Numerical observation only.
"""
import math

import numpy as np

from prime_pair_residue_bias import is_prime, small_primes
from prime_pair_residue_bias_more import pairs_up_to

X = 1 << 28
HS = (2, 4, 6, 8, 10, 12, 14, 16, 18, 30)
NM = 3000


def main():
    ps = small_primes(1 << 16)
    qs = [int(q) for q in ps if q > 3 and q * q <= X]
    pairs = pairs_up_to(X, ps[ps <= (1 << 14) + 1], HS)
    mods = [int(m) for m in ps if m > 100][:NM]
    tabs = []
    for m in mods:
        chi = -np.ones(m)
        chi[(np.arange(1, m, dtype=np.int64) ** 2) % m] = 1
        chi[0] = 0
        tabs.append(chi)
    T = np.zeros((len(HS), 2, NM))
    pred = np.zeros((len(HS), 2))
    print("  h   chi(p): measured, predicted     chi(p+h): measured, predicted")
    for i, h in enumerate(HS):
        a = pairs[h].astype(np.uint32)
        n = len(a)
        pred[i, 0] = -0.5 * sum(1 for q in qs if is_prime(q * q + h))
        pred[i, 1] = -0.5 * sum(1 for q in qs if q * q > h and is_prime(q * q - h))
        for j, m in enumerate(mods):
            chi = tabs[j]
            r = a % np.uint32(m)
            r2 = (r + np.uint32(h)) % np.uint32(m)
            nn = n - int(((r == 0) | (r2 == 0)).sum())
            T[i, 0, j] = chi[r].sum() + chi[(-h) % m] * nn / (m - 2)
            T[i, 1, j] = chi[r2].sum() + chi[h % m] * nn / (m - 2)
        se = [T[i, s].std() / math.sqrt(NM) for s in (0, 1)]
        print(f"  {h:2d}   {T[i, 0].mean():7.1f} +- {se[0]:4.1f}  {pred[i, 0]:7.1f}        {T[i, 1].mean():7.1f} +- {se[1]:4.1f}  {pred[i, 1]:7.1f}", flush=True)
    R = T - pred[:, :, None]
    per = R.mean(axis=(0, 1))
    print("\nresidual (measured - predicted) averaged over the 20 series, by bins of m:")
    edges = [0, 300, 600, 1000, 1500, 2000, 2500, 3000]
    for lo, hi in zip(edges[:-1], edges[1:]):
        print(f"  m from {mods[lo]:5d} to {mods[hi - 1]:5d}: {per[lo:hi].mean():7.1f} +- {per[lo:hi].std() / math.sqrt(hi - lo):.1f}")
    print(f"  all 3000 moduli: {per.mean():.1f} +- {per.std() / math.sqrt(NM):.1f}")
    indep = math.sqrt((R.std(axis=2) ** 2).mean() / 20)
    C = np.corrcoef(R.reshape(20, -1))
    print(f"\nsd over m of the 20-average: {per.std():.1f}   (if the 20 series were independent: {indep:.1f})")
    print(f"mean correlation between different series across m: {(C.sum() - 20) / 380:.4f}")


if __name__ == "__main__":
    main()
