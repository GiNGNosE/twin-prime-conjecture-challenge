"""Round 12, experiment 5.  One-sided formulation.
 Lambda(m) = sum_{d|m} mu(d) log(m/d) = L_small(m) + L_large(m),   L_small: d <= D = sqrt(x),  L_large: d > D.
 T  = sum_{n<=x} Lambda(n) Lambda(n+2)  =  S1 + S2,   S1 = sum Lambda(n) L_small(n+2)  (computable from primes in progressions to moduli <= sqrt x),
 S2 = sum Lambda(n) L_large(n+2) = sum_{e < sqrt x} log e * sum_{d > D} mu(d) Lambda(e d - 2).
 Also  U(e) = sum_{p <= x, p = -2 mod e} mu((p+2)/e)."""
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
Lam = np.where(isp, logs, 0.0)       # prime powers ignored (their contribution is O(sqrt x log^2 x))
D = int(math.isqrt(x))
Ls = np.zeros(N + 1)
for d in range(1, D + 1):
    if mu[d]:
        Ls[d::d] += mu[d] * (logs[d::d] - logs[d])
# full Lambda via the same formula would need all d; for squarefree-supported check use Lam directly
n = np.arange(2, x + 1)
T = float(np.dot(Lam[2:x + 1], Lam[4:x + 3]))
S1 = float(np.dot(Lam[2:x + 1], Ls[4:x + 3]))
S2 = T - S1
print("x = 10^7, D = %d:  T/x = %.4f   S1/x = %.4f   S2/x = %+.4f   (2*C2 = 1.3203)   [%.0fs]" % (D, T / x, S1 / x, S2 / x, time.time() - t0))
Ll = Lam - Ls            # L_large on primes is 0; on other numbers equals -L_small
Ll = np.where(isp, 0.0, -Ls)
row = []
for k in (2, 3, 4, 5, 6):
    sel = (Om[4:x + 3] == k) if k < 6 else (Om[4:x + 3] >= 6)
    row.append("Omega=%s: %+.4f" % (k if k < 6 else ">=6", float(np.dot(Lam[2:x + 1] * sel, Ll[4:x + 3])) / x))
print("S2/x split by the number of prime factors of n+2:  " + " ;  ".join(row))
print("U(e) = sum_{p<=x, p=-2 (e)} mu((p+2)/e):   e, number of primes, U(e), U/count, U/sqrt(count)")
pr = np.nonzero(isp[:x + 1])[0]
for e in (1, 3, 5, 7, 9, 15, 21, 45, 105, 1001, 3003):
    sel = pr[(pr + 2) % e == 0]
    vals = mu[(sel + 2) // e].astype(np.int64)
    U = int(vals.sum()); c = len(sel)
    print("   %5d  %8d  %+7d  %+.5f  %+.2f" % (e, c, U, U / c, U / math.sqrt(c)))
print("time %.0fs" % (time.time() - t0))
