"""Round 14, experiment 2.  Do closed-walk moments at small integers agree with the independent residue model?
 Toy operator as in bloch_check.py with P = primes <= 97 (25 primes, sum 1/p = 1.80), damping q = 1/2.
 m_k(I) = (1/|I|) * sum_{n in I} (R^{2k})(n,n) = (1/|I|) * sum_{n in I} |R^k e_n|^2.
 'Physical' windows I = [X, 2X) with X from 500 to 10^6: a closed walk of length 2k involves up to 2k primes, product up to 97^{2k},
 far above X (so the Chinese-remainder step of the proof does not apply).
 'Haar' windows: the residues of the left endpoint modulo each p are independent and uniform (an exact sample of the residue model)."""
import numpy as np, math, sys
rng = np.random.default_rng(1)
P = [p for p in range(2, 98) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
q = 0.5; K = 6; PM = max(P)
def setup(res0, length):
    # res0[p] = residue of the left endpoint of the padded window; returns arrays for positions 0..length-1
    i = np.arange(length)
    div = {p: ((res0[p] + i) % p == 0) for p in P}
    om = sum(div[p].astype(np.int32) for p in P)
    w = q ** (om / 2.0)
    return div, w
def apply(F, div, w):
    # F: (length, m) array; returns R F
    G = np.zeros_like(F); wF = w[:, None] * F
    for p in P:
        c = (div[p] - 1.0 / p)[:, None]
        S = np.zeros_like(F); S[:-p] += wF[p:]; S[p:] += wF[:-p]
        G += c * S
    return w[:, None] * G
def moments(res0, start, size, probes):
    # window I = [start, start+size) inside padded array beginning at 'left'; margins K*PM on both sides
    pad = K * PM; length = size + 2 * pad
    r0 = {p: (res0[p] - pad) % p for p in P}
    div, w = setup(r0, length)
    if probes is None:                 # exact: all basis vectors of I
        F = np.zeros((length, size)); F[pad + np.arange(size), np.arange(size)] = 1.0; scale = 1.0
    else:
        F = np.zeros((length, probes)); F[pad:pad + size] = rng.choice([-1.0, 1.0], size=(size, probes)); scale = 1.0 / probes
    out = []
    for k in range(1, K + 1):
        F = apply(F, div, w)
        out.append(float((F ** 2).sum()) * scale / size)
    return np.array(out)
print("primes:", len(P), " sum 1/p = %.3f" % sum(1 / p for p in P))
print("values shown: m_k^(1/(2k)) for k = 1..%d" % K)
rows = []
for X in (500, 2000, 10**4, 10**5, 10**6):
    res0 = {p: X % p for p in P}
    if X <= 2000: m = moments(res0, X, X, None)
    else:
        m = moments(res0, X, min(X, 200000), 40)
    rows.append((X, m))
    print("physical [%7d, 2X)%s: " % (X, "" if X <= 200000 else " (first 2*10^5)") + " ".join("%.4f" % (m[k] ** (1 / (2 * k + 2))) for k in range(K)))
hs = []
for t in range(12):
    res0 = {p: int(rng.integers(0, p)) for p in P}
    hs.append(moments(res0, 0, 100000, 40))
hs = np.array(hs); hm = hs.mean(0); he = hs.std(0) / math.sqrt(len(hs))
print("Haar, 12 windows of 10^5 : " + " ".join("%.4f" % (hm[k] ** (1 / (2 * k + 2))) for k in range(K)))
print("   spread between Haar windows (std of m_k / mean): " + " ".join("%.3f" % (hs[:, k].std() / hm[k]) for k in range(K)))
print("ratio m_k(physical)/m_k(Haar):")
for X, m in rows:
    print("   X = %7d: " % X + " ".join("%.3f" % (m[k] / hm[k]) for k in range(K)))
