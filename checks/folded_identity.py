"""Round 17, experiment 2.  A folded identity with divisors below sqrt(n) only.
 For squarefree n with an odd number of prime factors, mu(n/d) = -mu(d), so the divisors above sqrt(n) fold onto those below:
        Lambda(n) = (1 - lambda(n))/2 * Lstar(n),      Lstar(n) = sum_{d | n, d < sqrt(n)} mu(d) log(n / d^2).
 Hence, with T = sum_p log p * Lambda(p+2):
        T = S1 - S_lambda,   S1 = 1/2 sum_p log p * Lstar(p+2)   (untwisted, divisors < sqrt x: Bombieri-Vinogradov range),
                             S_lambda = 1/2 sum_p log p * lambda(p+2) * Lstar(p+2)   (the same sum twisted by the Liouville function).
 Checked here at x = 10^7 (exact for squarefree p+2; the others are listed separately), with S_lambda split by the size of d."""
import numpy as np, math, time
t0 = time.time()
x = 10_000_000; N = x + 3
spf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, int(N ** 0.5) + 1):
    if spf[p] == 0:
        seg = spf[p * p::p]; seg[seg == 0] = p
idx = np.arange(N + 1, dtype=np.int32)
spf[spf == 0] = idx[spf == 0]; spf[0] = 0; spf[1] = 1
cur = idx.copy(); Om = np.zeros(N + 1, dtype=np.int8); mu = np.ones(N + 1, dtype=np.int8); last = np.zeros(N + 1, dtype=np.int32)
while True:
    m = cur > 1
    if not m.any(): break
    p = spf[cur[m]]
    mu[m] = np.where(p == last[m], 0, -mu[m]); last[m] = p
    cur[m] //= p; Om[m] += 1
mu[0] = 0
isp = (Om == 1)
logs = np.log(np.maximum(np.arange(N + 1), 1).astype(np.float64))
lam = np.where(Om % 2 == 0, 1.0, -1.0)
D = int(math.isqrt(N))
edges = [1, 10, 100, 1000, D + 1]
Lpart = [np.zeros(N + 1) for _ in range(len(edges) - 1)]
for d in range(1, D + 1):
    if mu[d] == 0: continue
    j = max(i for i in range(len(edges) - 1) if d >= edges[i])
    n = np.arange(d * (d + 1), N + 1, d)              # multiples of d with d < sqrt(n)  (n > d^2)
    Lpart[j][n] += mu[d] * (logs[n] - 2 * logs[d])
Ls = sum(Lpart)
pr = np.nonzero(isp[:x + 1])[0]; n2 = pr + 2; lp = logs[pr]
Lam2 = np.where(isp[n2], logs[n2], 0.0)
T = float((lp * Lam2).sum()); S1 = 0.5 * float((lp * Ls[n2]).sum()); SL = 0.5 * float((lp * lam[n2] * Ls[n2]).sum())
sqf = (mu[n2] != 0)
print("x = 10^7:  T/x = %.4f ;  S1/x = %.4f ;  S_lambda/x = %+.4f ;  (S1 - S_lambda)/x = %.4f" % (T / x, S1 / x, SL / x, (S1 - SL) / x))
err = lp * (Lam2 - 0.5 * (1 - lam[n2]) * Ls[n2])
print("   the identity holds exactly on squarefree p+2: max |error| = %.2e ; non-squarefree p+2 contribute %+.4f x to T - (S1 - S_lambda)" % (np.abs(err[sqf]).max(), float(err[~sqf].sum()) / x))
print("   S_lambda by size of d:  " + " ; ".join("d in [%d, %d): %+.4f x" % (edges[i], edges[i + 1], 0.5 * float((lp * lam[n2] * Lpart[i][n2]).sum()) / x) for i in range(len(edges) - 1)))
print("   S1 by size of d:        " + " ; ".join("d in [%d, %d): %+.4f x" % (edges[i], edges[i + 1], 0.5 * float((lp * Lpart[i][n2]).sum()) / x) for i in range(len(edges) - 1)))
tot = 0.5 * float((lp * np.abs(Ls[n2])).sum())
print("   size of the twisted sum if lambda did not cancel: 1/2 sum_p log p |Lstar(p+2)| = %.3f x ; by number of prime factors of p+2:" % (tot / x))
for k in (1, 2, 3, 4, 5, 6):
    sel = (Om[n2] == k) if k < 6 else (Om[n2] >= 6)
    print("      Omega %s: 1/2 sum log p * Lstar = %+.4f x   (absolute %.4f x)" % (k if k < 6 else ">=6", 0.5 * float((lp * Ls[n2])[sel].sum()) / x, 0.5 * float((lp * np.abs(Ls[n2]))[sel].sum()) / x))
print("time %.0fs" % (time.time() - t0))
