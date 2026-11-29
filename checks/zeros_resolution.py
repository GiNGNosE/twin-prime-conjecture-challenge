"""Round 9, test D: 'a function built from complex numbers that predicts primes' = explicit formula with zeta zeros.
Landau: sum_{0<gamma<=T} x^{rho} = -(T/2pi) Lambda(x) + error.  So
   Lam_T(n) := -(2pi/T) sqrt(n) sum_{0<gamma<=T} cos(gamma log n)   ->  Lambda(n)   as T -> infinity.
Question: how large must T be (how many zeros) to recognise the primes / the twin primes near N?"""
import json, numpy as np, math
g = np.array(json.load(open("zeros.json")))
def is_pp(n):
    for p in range(2, n + 1):
        if n % p == 0:
            while n % p == 0: n //= p
            return n == 1
    return False
def isprime(n): return n > 1 and all(n % p for p in range(2, int(n ** 0.5) + 1))
print("zeros available: %d (up to height %.0f)" % (len(g), g[-1]))
print("N-window   T   #zeros   fraction of integers in [N/2,N] classified correctly (prime power or not; threshold log(n)/2)   twin pairs: found/true (false alarms)")
for N in (50, 100, 200, 400, 800, 1600):
    ns = np.arange(N // 2, N + 1)
    truth = np.array([is_pp(int(n)) for n in ns])
    twins_true = [int(n) for n in ns if isprime(int(n)) and isprime(int(n) + 2) and n + 2 <= N]
    for T in (N / 8, N / 2, N, 2 * N, 4 * N, 8 * N):
        if T > g[-1] or T < 30: continue
        gg = g[g <= T]
        w = 1 - gg / T                                   # Fejer weights (reduce ringing); normalisation 4pi/T
        val = np.array([-(4 * math.pi / T) * math.sqrt(n) * np.sum(w * np.cos(gg * math.log(n))) for n in ns])
        pred = val > np.log(ns) / 2
        acc = (pred == truth).mean()
        found = sum(1 for n in twins_true if pred[n - N // 2] and pred[n + 2 - N // 2])
        false_al = sum(1 for i, n in enumerate(ns[:-2]) if pred[i] and pred[i + 2] and int(n) not in twins_true and n % 2 == 1)
        print("%5d  %6.0f  %5d     %.3f      %d/%d (%d)" % (N, T, len(gg), acc, found, len(twins_true), false_al))
