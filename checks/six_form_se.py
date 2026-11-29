"""Round 15, experiment C (addendum).  Is the value of the six-variable sum with Liouville / Moebius in all places significant?
 G(lambda) = sum over m of W(m) lambda(m) lambda(m+2), W(m) = R(m) R(m+2), R(m) = number of (d,e,f) in [T,2T)^3 with def = m.
 The solutions come in clusters (one pair (m, m+2) carries W(m) of them), so the natural noise level is sqrt(sum W^2)/sum W, not 1/sqrt(N)."""
import numpy as np, math, sys
for T in (100, 150, 200):
    r = np.arange(T, 2 * T, dtype=np.int64)
    P = np.sort((r[:, None, None] * r[None, :, None] * r[None, None, :]).ravel())
    vals, R = np.unique(P, return_counts=True)
    j = np.searchsorted(vals, vals + 2); ok = (j < len(vals)); ok[ok] &= vals[j[ok]] == vals[ok] + 2
    m = vals[ok]; W = (R[ok] * R[j[ok]]).astype(np.float64)
    # Liouville of m and m+2 by trial division with primes < 2T (all prime factors of a product of numbers < 2T are < 2T)
    primes = [p for p in range(2, 2 * T) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
    def lam(v):
        v = v.copy(); s = np.ones(len(v), dtype=np.int64); sqf = np.ones(len(v), dtype=bool)
        for p in primes:
            c = np.zeros(len(v), dtype=np.int64)
            while True:
                d = (v % p == 0)
                if not d.any(): break
                v[d] //= p; c[d] += 1
            s[c % 2 == 1] *= -1; sqf &= (c <= 1)
        assert (v == 1).all()
        return s, sqf
    l0, q0 = lam(m); l2, q2 = lam(m + 2)
    N = W.sum(); se = math.sqrt((W ** 2).sum()) / N
    gl = (W * l0 * l2).sum() / N; gm = (W * l0 * l2 * q0 * q2).sum() / N
    print("T = %d: N = %d solutions in %d pairs (m, m+2); largest weight %d ; noise level sqrt(sum W^2)/N = %.4f" % (T, N, len(m), W.max(), se))
    print("     Liouville: %+.4f = %+.1f noise levels ;  Moebius: %+.4f = %+.1f noise levels" % (gl, gl / se, gm, gm / se))
