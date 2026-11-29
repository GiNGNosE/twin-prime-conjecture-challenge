"""Round 11, experiment 1b.  Which bounded sequences make the four-variable determinant form large?
     F(al,be,ga,de) = sum_{ad - bc = 2; a,b,c,d in [T,2T)}  al(a) de(d) conj(be(b)) conj(ga(c)),   |al|=|be|=|ga|=|de|=1.
 * coordinate ascent (each sequence in turn is set to the phase that maximises the form) from random starts and from structured starts
 * for the sequences found: largest correlation with a 'multiplicative wave' n^{it} (t scanned up to T^2) and with residue classes."""
import numpy as np, math, sys, time
T = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
rng = np.random.default_rng(11)
t0 = time.time()
r = np.arange(T, 2 * T, dtype=np.int64)
PN = (r[:, None] * r[None, :]).ravel()            # b*c
order = np.argsort(PN, kind="stable"); PNs = PN[order]
QN = PN - 2                                        # a*d - 2 (same index layout: a = i, d = j)
lo = np.searchsorted(PNs, QN, "left"); hi = np.searchsorted(PNs, QN, "right")
cnt = hi - lo
qi = np.repeat(np.arange(T * T), cnt)
off = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
pi = order[np.repeat(lo, cnt) + off]
A = qi // T; D = qi % T; B = pi // T; C = pi % T
N4 = len(A)
assert ((A + T) * (D + T) - (B + T) * (C + T) == 2).all()
print("T=%d: %d solutions (%.1f per value of one variable)  [%.0fs]" % (T, N4, N4 / T, time.time() - t0), flush=True)

def val(al, be, ga, de): return (al[A] * de[D] * np.conj(be[B]) * np.conj(ga[C])).sum()
def bc(idx, w): return np.bincount(idx, weights=w.real, minlength=T) + 1j * np.bincount(idx, weights=w.imag, minlength=T)
def ph(z):
    a = np.abs(z); out = np.ones_like(z); nz = a > 0; out[nz] = z[nz] / a[nz]; return out
def ascend(al, be, ga, de, rounds=40):
    last = 0
    for _ in range(rounds):
        al = np.conj(ph(bc(A, de[D] * np.conj(be[B]) * np.conj(ga[C]))))
        de = np.conj(ph(bc(D, al[A] * np.conj(be[B]) * np.conj(ga[C]))))
        be = ph(bc(B, al[A] * de[D] * np.conj(ga[C])))
        ga = ph(bc(C, al[A] * de[D] * np.conj(be[B])))
        v = abs(val(al, be, ga, de))
        if v - last < 1e-9 * N4: break
        last = v
    return v / N4, (al, be, ga, de)

G = 1 << 24; span = 4 * math.log(2)
ubin = np.round(np.log(np.arange(T, 2 * T) / T) / span * G).astype(np.int64)
def best_wave(seq):
    """max_t |sum_n seq(n) n^{-it}| / T over t in [-T^2, T^2] (grid spacing 2 pi / span = 2.27)"""
    buf = np.zeros(G, dtype=np.complex64); buf[ubin] = seq
    F = np.abs(np.fft.fft(buf))
    k = int(F.argmax()); kk = k if k < G // 2 else k - G
    return F[k] / T, 2 * math.pi * kk / span
def best_class(seq):
    best = (0, 0)
    n = np.arange(T, 2 * T)
    for q in range(2, 31):
        m = np.array([abs(seq[n % q == a].sum()) for a in range(q)]).sum() / T    # sum over classes of |class sum|
        if m > best[0]: best = (m, q)
    return best

n = np.arange(T, 2 * T).astype(np.float64)
print("reference values of |F|/N:")
one = np.ones(T, dtype=complex)
print("   all ones: %.3f" % (abs(val(one, one, one, one)) / N4))
for t in (10.0, 1e3, 1e5, 0.05 * T * T, 0.5 * T * T, 2.0 * T * T):
    w = np.exp(1j * t * np.log(n))
    print("   wave n^{it}, t=%.3g (= %.2f T^2): %.3f" % (t, t / T / T, abs(val(w, w, w, w)) / N4))
sg = np.sign(np.cos(1e3 * np.log(n))).astype(complex)
print("   sign(cos(1000 log n)): %.3f" % (abs(val(sg, sg, sg, sg)) / N4))
print("coordinate ascent from random phases (10 starts):")
res = []
for s in range(10):
    start = [np.exp(2j * math.pi * rng.random(T)) for _ in range(4)]
    v, seqs = ascend(*start)
    w, tt = best_wave(seqs[0]); c, q = best_class(seqs[0])
    res.append(v)
    print("   start %d: |F|/N = %.3f ; best correlation of alpha with a wave n^{it}: %.3f (t=%.0f) ; class structure %.3f (q=%d)" % (s, v, w, tt, c, q), flush=True)
print("   random sequences without ascent: |F|/N ~ %.4f ; wave correlation of a random sequence ~ %.3f" % (abs(val(*[np.exp(2j * math.pi * rng.random(T)) for _ in range(4)])) / N4, best_wave(np.exp(2j * math.pi * rng.random(T)))[0]))
print("coordinate ascent from structured starts:")
for label, w in (("n^{it}, t=1000", np.exp(1j * 1e3 * np.log(n))), ("n^{it}, t=0.3 T^2", np.exp(1j * 0.3 * T * T * np.log(n))),
                 ("n^{it} with 30%% of the phases randomised", None)):
    if w is None:
        w = np.exp(1j * 1e3 * np.log(n)); m = rng.random(T) < 0.3; w = w.copy(); w[m] = np.exp(2j * math.pi * rng.random(m.sum()))
    v0 = abs(val(w, w, w, w)) / N4
    v, seqs = ascend(w.copy(), w.copy(), w.copy(), w.copy())
    wv, tt = best_wave(seqs[0])
    print("   %s: before %.3f, after %.3f ; wave correlation %.3f (t=%.0f)" % (label, v0, v, wv, tt), flush=True)
print("time %.0fs" % (time.time() - t0))
