#!/usr/bin/env python3
"""Prime pairs (p, p+h) for all even shifts h <= H at one scale X (docs/27 section 3).

pi_h(X) = #{p <= X : p + h prime} against the Hardy-Littlewood prediction
    S(h) * int_2^X dt / (log t * log(t+h)),   S(h) = 2 C_2 prod_{p | h, p > 2} (p-1)/(p-2).
Under GRH the circle method (as in Kaczorowski-Perelli-Pintz for sums of two primes) gives the
asymptotic for all but O(H^(1/2) log^3 X) even h <= H once H / log^6 X -> infinity.
The script only illustrates the statement: it lists the largest relative deviations.

usage: python3 prime_pairs_short_shifts.py [X] [H]
"""
import sys
import numpy as np

C2 = 0.6601618158468696


def main():
    X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10 ** 8
    H = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
    n = (X + H) // 2 + 2
    isp = np.ones(n, dtype=bool)          # index i <-> 2i+1
    isp[0] = False
    for q in range(3, int((X + H) ** 0.5) + 1, 2):
        if isp[q >> 1]:
            isp[(q * q) >> 1::q] = False
    m = X // 2 + 1                         # odd numbers <= X  (p odd; p = 2 ignored)
    small = [p for p in range(3, H + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
    t = np.linspace(2.0, float(X), 2000001)
    inv = 1 / np.log(t)
    devs = []
    for h in range(2, H + 1, 2):
        k = h // 2
        cnt = int(np.count_nonzero(isp[1:m - 0] & isp[1 + k:m + k]))
        S = 2 * C2
        for p in small:
            if h % p == 0:
                S *= (p - 1) / (p - 2)
        f = inv / np.log(t + h)
        integral = float(np.sum((f[1:] + f[:-1]) / 2) * (t[1] - t[0]))
        devs.append((cnt / (S * integral) - 1, h, cnt))
    d = np.array([x[0] for x in devs])
    print(f"X = {X}, even h <= {H}: {len(devs)} shifts;  log^6 X = {np.log(X) ** 6:.3g},  H^(1/2) log^3 X = {H ** 0.5 * np.log(X) ** 3:.3g}")
    print(f"  relative deviation count/prediction - 1:  mean {d.mean():+.5f},  rms {np.sqrt((d ** 2).mean()):.5f},  max |.| {np.abs(d).max():.5f}")
    for thr in (0.01, 0.003, 0.001):
        print(f"  shifts with |deviation| > {thr}: {int(np.count_nonzero(np.abs(d) > thr))}")
    worst = sorted(devs, key=lambda x: -abs(x[0]))[:5]
    print("  largest deviations (h, count, deviation):", [(h, c, round(v, 5)) for v, h, c in worst])
    print("  h = 2:", [(h, c, round(v, 5)) for v, h, c in devs if h == 2][0])


main()
