"""Round 16, experiment 2.  Type II as a count of rectangles.
 P[m, n] = 1 if mn - 2 is prime (a bipartite graph between m in [M, 2M') and n in [N, 2N')).
 Proper rectangles: C4(P) = #{(m1, m2, n1, n2), m1 != m2, n1 != n2: all four m_i n_j - 2 prime}  (trace((P^T P)^2) minus degenerate terms).
 Model: E[m, n] = chance that mn - 2 is prime given its residues modulo the primes up to z (z = 100).
 Up to degenerate terms, C4(P) - C4(E) is the sum of sigma_i(P - E)^4, so an excess of rectangles is exactly a failure of the Type II bound;
 in the parity world (edges kept only where lambda(m) lambda(n) = +1, with doubled chances) the number of rectangles is twice the model's.
 Printed: C4(P)/C4(E), the same for an independent random graph with chances E, and for the parity world built from a random graph."""
import numpy as np, math, time
rng = np.random.default_rng(7)
def run(lo, hi):
    t0 = time.time()
    m = np.arange(lo, hi, dtype=np.int64); M = len(m)
    K = int(m[-1]) ** 2 + 3
    sieve = np.ones(K, dtype=bool); sieve[:2] = False
    for p in range(2, int(K ** 0.5) + 1):
        if sieve[p]: sieve[p * p::p] = False
    z = 100; rough = np.ones(K, dtype=bool); cz = 1.0
    for p in range(2, z + 1):
        if sieve[p]: rough[p::p] = False; cz /= (1 - 1 / p)
    lam = np.ones(hi, dtype=np.int64)
    for p in range(2, hi):
        if sieve[p]:
            q = p
            while q < hi:
                lam[q::q] *= -1; q *= p
    k = m[:, None] * m[None, :]
    E = cz * rough[k - 2] / np.log(k.astype(np.float64))
    P = sieve[k - 2].astype(np.float64)
    del k
    def c4(X):
        """proper rectangles: m1 != m2 and n1 != n2 (for a 0/1 matrix: sum over m1 != m2 of c(c-1), c = number of common neighbours)"""
        Gm = X @ X.T; X2 = X * X; D = X2 @ X2.T
        T4 = Gm * Gm - D
        return float(T4.sum() - np.trace(T4))
    cE = c4(E); cP = c4(P)
    R = (rng.random(P.shape) < E).astype(np.float64); cR = c4(R)
    l = lam[m].astype(np.float64)
    # parity world: keep an edge of a random graph with chances 2E only where lambda(m) lambda(n) = +1  (same expected number of edges)
    R2 = ((rng.random(P.shape) < np.clip(2 * E, 0, 1)) & (np.outer(l, l) > 0)).astype(np.float64); cF = c4(R2)
    s = np.linalg.svd(P - E, compute_uv=False)
    print("m, n in [%d, %d): edges %d (model %.0f) ; proper rectangles %.4g ; ratio to the model: real %.4f ; random graph %.4f ; parity world %.4f"
          % (lo, hi, P.sum(), E.sum(), cP, cP / cE, cR / cE, cF / cE))
    print("      (sigma_1(P-E) / sigma_1(E))^4 = %.6f ; sum_i sigma_i(P-E)^4 / sum_i sigma_i(E)^4 = %.4f   [%.0fs]"
          % ((s[0] / np.linalg.svd(E, compute_uv=False)[0]) ** 4, float((s ** 4).sum()) / float((np.linalg.svd(E, compute_uv=False) ** 4).sum()), time.time() - t0), flush=True)
run(1500, 2500)
run(3000, 5000)
run(7000, 12000)
