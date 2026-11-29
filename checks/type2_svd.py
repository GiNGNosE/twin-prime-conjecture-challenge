"""Round 15, experiment D.  The Type II sum that would suffice, measured directly in the balanced range.
     B(alpha, beta) = sum_{m, n} alpha_m beta_n W[m, n],   W[m, n] = log(mn) * 1[mn - 2 prime] - E(mn),
 two choices of the prediction E:
   (a) 'divisibility only':  E(k) = S * g(k), g(k) = 1[k odd] * prod_{p | k, p > 2} (p-1)/(p-2), S = 1.3203...  (uses only which primes divide k);
   (b) 'pre-sieved':         E(k) = c_z * 1[k - 2 has no prime factor <= z], c_z = prod_{p <= z} (1 - 1/p)^(-1), z = 100
       (uses the residue of k modulo the primes up to z; this is the comparison that a Type II statement has to be made against).
 For any coefficients |alpha|, |beta| <= 1:  |B| <= sigma_1(W) * sqrt(M N), while the main term is about M N.
 So the Type II statement in this range is  sigma_1(W) = o(sqrt(M N)).
 Compared with: a random matrix with the same predicted chances (independent entries), and the 'parity' direction lambda(m) lambda(n)."""
import numpy as np, math, sys, time
rng = np.random.default_rng(5)
S2 = 1.3203236316937391
def run(lo, hi):
    t0 = time.time()
    m = np.arange(lo, hi, dtype=np.int64); M = len(m)
    K = int(m[-1]) ** 2 + 3
    sieve = np.ones(K, dtype=bool); sieve[:2] = False
    for p in range(2, int(K ** 0.5) + 1):
        if sieve[p]: sieve[p * p::p] = False
    # g on [0, hi) and Liouville on [lo, hi)
    g1 = np.ones(hi); lam = np.ones(hi, dtype=np.int64)
    for p in range(2, hi):
        if sieve[p]:
            if p > 2: g1[p::p] *= (p - 1) / (p - 2)
            q = p
            while q < hi:
                lam[q::q] *= -1; q *= p
    g1[0] = 1.0
    k = m[:, None] * m[None, :]
    gg = g1[m][:, None] * g1[m][None, :] / g1[np.gcd.outer(m, m)]
    odd = (k % 2 == 1)
    logk = np.log(k.astype(np.float64)); isprime = sieve[k - 2]
    z = 100; rough = np.ones(K, dtype=bool); cz = 1.0
    for p in range(2, z + 1):
        if sieve[p]: rough[p::p] = False; cz /= (1 - 1 / p)
    preds = {"(a) divisibility only": S2 * gg * odd, "(b) pre-sieved, z = 100": cz * rough[k - 2]}
    del k
    print("m, n in [%d, %d): M = N = %d, products up to %.2g   [%.0fs]" % (lo, hi, M, float(m[-1]) ** 2, time.time() - t0))
    for name, pred in preds.items():
        W = logk * isprime - pred
        U, s, Vt = np.linalg.svd(W, compute_uv=True)
        prob = np.clip(pred / logk, 0, 1)
        Wn = logk * (rng.random(W.shape) < prob) - pred
        sn = np.linalg.svd(Wn, compute_uv=False)
        print("   %s: mean(observed)/mean(prediction) = %.4f" % (name, (logk * isprime).mean() / pred.mean()))
        print("      singular values of W: %.1f, %.1f, %.1f ; random model with the same chances: %.1f, %.1f, %.1f" % (s[0], s[1], s[2], sn[0], sn[1], sn[2]))
        print("      sigma_1 / sqrt(M N) = %.3f  (random model %.3f)" % (s[0] / M, sn[0] / M))
    lm = lam[m].astype(np.float64)
    one = np.ones(M)
    def bil(a, b): return float(a @ W @ b) / (M * M)
    chi3 = np.where(m % 3 == 1, 1.0, np.where(m % 3 == 2, -1.0, 0.0)); chi4 = np.where(m % 4 == 1, 1.0, np.where(m % 4 == 3, -1.0, 0.0))
    print("   with prediction (b):  B(alpha, beta) / (M N) for special coefficients:  constants %+.4f ; lambda x lambda %+.4f ; chi_3 x chi_3 %+.4f ; chi_-4 x chi_-4 %+.4f ; lambda x 1 %+.4f"
          % (bil(one, one), bil(lm, lm), bil(chi3, chi3), bil(chi4, chi4), bil(lm, one)))
    u = U[:, 0]; v = Vt[0]
    def corr(a, b): return abs(float(a @ b)) / (np.linalg.norm(a) * np.linalg.norm(b))
    print("   top singular vector u: correlation with constants %.3f, lambda %.3f, chi_3 %.3f, chi_-4 %.3f, g %.3f ; noise level %.3f"
          % (corr(u, one), corr(u, lm), corr(u, chi3), corr(u, chi4), corr(u, g1[m] - g1[m].mean()), 1 / math.sqrt(M)))
run(1500, 2500)
run(3000, 5000)
if len(sys.argv) > 1: run(7000, 12000)
