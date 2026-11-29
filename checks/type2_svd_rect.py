"""Round 15, experiment D (unbalanced ranges).  Same test as type2_svd.py with m short and n long:
 W[m, n] = log(mn) * 1[mn - 2 prime] - c_z * 1[mn - 2 has no prime factor <= z],  z = 100.
 sigma_1(W) against a random matrix with independent entries of the same chances."""
import numpy as np, math, time
rng = np.random.default_rng(6)
def run(mlo, mhi, nlo, nhi):
    t0 = time.time()
    m = np.arange(mlo, mhi, dtype=np.int64); n = np.arange(nlo, nhi, dtype=np.int64)
    K = int(m[-1]) * int(n[-1]) + 3
    sieve = np.ones(K, dtype=bool); sieve[:2] = False
    for p in range(2, int(K ** 0.5) + 1):
        if sieve[p]: sieve[p * p::p] = False
    z = 100; rough = np.ones(K, dtype=bool); cz = 1.0
    for p in range(2, z + 1):
        if sieve[p]: rough[p::p] = False; cz /= (1 - 1 / p)
    k = m[:, None] * n[None, :]
    logk = np.log(k.astype(np.float64)); pred = cz * rough[k - 2]
    W = logk * sieve[k - 2] - pred
    s = np.linalg.svd(W, compute_uv=False)
    Wn = logk * (rng.random(W.shape) < np.clip(pred / logk, 0, 1)) - pred
    sn = np.linalg.svd(Wn, compute_uv=False)
    M, N = W.shape
    print("m in [%d, %d), n in [%d, %d): exponent of m about %.2f ; sigma_1 = %.1f, %.1f, %.1f ; random model %.1f, %.1f, %.1f ; sigma_1/sqrt(MN) = %.3f (random %.3f)   [%.0fs]"
          % (mlo, mhi, nlo, nhi, math.log((mlo + mhi) / 2) / math.log((mlo + mhi) / 2 * (nlo + nhi) / 2), s[0], s[1], s[2], sn[0], sn[1], sn[2],
             s[0] / math.sqrt(M * N), sn[0] / math.sqrt(M * N), time.time() - t0), flush=True)
run(20, 40, 250000, 500000)
run(100, 200, 50000, 100000)
run(400, 800, 12500, 25000)
