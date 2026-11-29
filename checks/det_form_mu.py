"""Round 11, experiment 1a.  The four-variable form on the determinant equation
       M(f) = sum_{ad - bc = 2,  a,b,c,d in [T,2T)} f(a) f(b) f(c) f(d)
for f = mu, lambda, random signs, and f = mu restricted to integers coprime to 2*3*5*7 ("rough").
Writing U(n) = sum_{ad = n} f(a) f(d), this is the two-point correlation  sum_n U(n) U(n+2).
N = number of solutions on the support (same sum with |f|)."""
import numpy as np, math, sys, time
def mobius_lambda(N):
    mu = np.ones(N + 1, dtype=np.int8); lam = np.ones(N + 1, dtype=np.int8)
    isp = np.ones(N + 1, dtype=bool); isp[:2] = False
    for p in range(2, N + 1):
        if isp[p]:
            isp[2 * p::p] = False
            mu[p::p] *= -1
            pk = p
            while pk <= N:
                lam[pk::pk] *= -1; pk *= p
            if p * p <= N: mu[p * p::p * p] = 0
    mu[0] = 0; lam[0] = 0
    return mu, lam
def corr(f, T):
    U = np.zeros(4 * T * T + 3, dtype=np.int32)
    d = np.arange(T, 2 * T)
    fd = f[T:2 * T].astype(np.int32)
    for a in range(T, 2 * T):
        if f[a]: U[a * d] += int(f[a]) * fd
    return int(np.dot(U[:-2].astype(np.int64), U[2:].astype(np.int64)))
rng = np.random.default_rng(3)
print("   T     #solutions(all)   f=mu: M, N, M/N, 1/sqrt(N)      f=lambda: M/N      random signs: M/N     rough mu (coprime to 210): M, N, M/N, 1/sqrt(N)")
for T in (250, 500, 1000, 2000, 4000):
    t0 = time.time()
    mu, lam = mobius_lambda(2 * T)
    one = np.ones(2 * T + 1, dtype=np.int8)
    Nall = corr(one, T)
    M = corr(mu, T); N = corr(np.abs(mu), T)
    Ml = corr(lam, T)
    rnd = rng.choice([-1, 1], 2 * T + 1).astype(np.int8)
    Mr = corr(rnd, T)
    idx = np.arange(2 * T + 1)
    rough = mu * (np.gcd(idx, 210) == 1)
    Mq = corr(rough, T); Nq = corr(np.abs(rough), T)
    print("%5d  %12d   %9d %11d %+.5f %.5f   %+.5f   %+.5f   %8d %9d %+.5f %.5f   [%.0fs]"
          % (T, Nall, M, N, M / N, 1 / math.sqrt(N), Ml / Nall, Mr / Nall, Mq, Nq, Mq / max(Nq, 1), 1 / math.sqrt(max(Nq, 1)), time.time() - t0), flush=True)
