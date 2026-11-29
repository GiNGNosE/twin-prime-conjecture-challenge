"""Round 15, experiment C.  The six-variable analogue of the determinant form:
     G(u1..u6) = sum over abc - def = 2, all six in [T, 2T), of  u1(a) u2(b) u3(c) conj(u4(d) u5(e) u6(f)),   |u_i| = 1.
 With all u_i = 1 this is a piece of sum d_3(n) d_3(n+2) (all variables 'smooth'), whose asymptotic is not known for a fixed shift.
 Question: which bounded sequences make |G| a positive proportion of the number N of solutions?
 Tested: constants, multiplicative waves n^{it}, real characters of small modulus, the Moebius function, and coordinate ascent from random
 starts (each sequence in turn is replaced by the phases maximising |G|)."""
import numpy as np, math, sys, time
T = int(sys.argv[1]) if len(sys.argv) > 1 else 100
rng = np.random.default_rng(15)
t0 = time.time()
r = np.arange(T, 2 * T, dtype=np.int64)
P = (r[:, None, None] * r[None, :, None] * r[None, None, :]).ravel()
order = np.argsort(P, kind="stable"); Ps = P[order]
lo = np.searchsorted(Ps, P - 2, "left"); hi = np.searchsorted(Ps, P - 2, "right")
cnt = hi - lo
qi = np.repeat(np.arange(T ** 3), cnt)
off = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
pi = order[np.repeat(lo, cnt) + off]
I = [qi // (T * T), (qi // T) % T, qi % T, pi // (T * T), (pi // T) % T, pi % T]      # a, b, c, d, e, f (indices 0..T-1)
N = len(qi)
assert ((I[0] + T) * (I[1] + T) * (I[2] + T) - (I[3] + T) * (I[4] + T) * (I[5] + T) == 2).all()
print("T = %d: N = %d solutions of abc - def = 2 (%.0f per value of one variable); N / T^3 = %.3f   [%.0fs]" % (T, N, N / T, N / T ** 3, time.time() - t0), flush=True)
sgn = [1, 1, 1, -1, -1, -1]
def term(u, skip=None):
    w = np.ones(N, dtype=complex)
    for k in range(6):
        if k == skip: continue
        w *= u[k][I[k]] if sgn[k] > 0 else np.conj(u[k][I[k]])
    return w
def val(u): return term(u).sum()
def ph(z):
    a = np.abs(z); out = np.ones_like(z); nz = a > 0; out[nz] = z[nz] / a[nz]; return out
def ascend(u, rounds=60):
    u = [x.copy() for x in u]; last = 0.0
    for _ in range(rounds):
        for k in range(6):
            w = term(u, skip=k)
            s = np.bincount(I[k], weights=w.real, minlength=T) + 1j * np.bincount(I[k], weights=w.imag, minlength=T)
            u[k] = np.conj(ph(s)) if sgn[k] > 0 else ph(s)
        v = abs(val(u))
        if v - last < 1e-9 * N: break
        last = v
    return abs(val(u)) / N, u
n = np.arange(T, 2 * T).astype(np.float64)
GB = 1 << 22; span = 4 * math.log(2)
ubin = np.round(np.log(n / T) / span * GB).astype(np.int64)
def best_wave(seq):
    buf = np.zeros(GB, dtype=np.complex64); buf[ubin] = seq
    F = np.abs(np.fft.fft(buf)); k = int(F.argmax()); kk = k if k < GB // 2 else k - GB
    return F[k] / T, 2 * math.pi * kk / span
def best_class(seq):
    best = (0.0, 0); m = np.arange(T, 2 * T)
    for q in range(2, 16):
        s = sum(abs(seq[m % q == a].sum()) for a in range(q)) / T
        if s > best[0]: best = (s, q)
    return best
one = np.ones(T, dtype=complex)
print("reference values of |G|/N:")
print("   constants: %.3f" % (abs(val([one] * 6)) / N))
for t in (10.0, 1e3, 0.01 * T ** 3, 0.1 * T ** 3, 1.0 * T ** 3):
    w = np.exp(1j * t * np.log(n)); print("   wave n^{it}, t = %.3g (%.2f T^3): %.3f" % (t, t / T ** 3, abs(val([w] * 6)) / N))
# Moebius and Liouville
M = 2 * T + 1
mu = np.ones(M, dtype=np.int64); lamv = np.ones(M, dtype=np.int64); rem = np.arange(M)
for p in range(2, M):
    if all(p % d for d in range(2, int(p ** 0.5) + 1)):
        mu[p::p] *= -1; mu[p * p::p * p] = 0
        q = p
        while q < M:
            lamv[q::q] *= -1; q *= p
muT = mu[T:2 * T].astype(complex); laT = lamv[T:2 * T].astype(complex)
print("   Moebius in all six places: %+.4f ;  Liouville in all six places: %+.4f ;  1/sqrt(N) = %.4f" % (val([muT] * 6).real / N, val([laT] * 6).real / N, 1 / math.sqrt(N)))
for q in (3, 4, 5, 7, 8, 11, 13):
    chi = np.array([0 if math.gcd(int(m), q) > 1 else (1 if pow(int(m), (q - 1) // 2, q) == 1 else -1) if q % 2 and all(q % d for d in range(2, q)) else 0 for m in n], dtype=complex)
    if q == 4: chi = np.array([0 if m % 2 == 0 else (1 if m % 4 == 1 else -1) for m in n], dtype=complex)
    if q == 8: chi = np.array([0 if m % 2 == 0 else (1 if m % 8 in (1, 7) else -1) for m in n], dtype=complex)
    print("   real character mod %d in all six places: %.3f" % (q, abs(val([chi] * 6)) / N))
print("random phases without ascent: %.4f" % (abs(val([np.exp(2j * math.pi * rng.random(T)) for _ in range(6)])) / N))
print("coordinate ascent from random phases:")
res = []
for s in range(8):
    v, u = ascend([np.exp(2j * math.pi * rng.random(T)) for _ in range(6)])
    w, tt = best_wave(u[0]); c, q = best_class(u[0])
    res.append(v)
    print("   start %d: |G|/N = %.3f ; correlation of u1 with the best wave: %.3f (t = %.0f) ; class structure %.3f (q = %d)   [%.0fs]" % (s, v, w, tt, c, q, time.time() - t0), flush=True)
print("   mean %.3f ; for comparison 3.64*sqrt(T/N) = %.3f, sqrt(6T/N) = %.3f ; wave correlation of a random sequence ~ %.3f"
      % (np.mean(res), 3.64 * math.sqrt(T / N), math.sqrt(6 * T / N), best_wave(np.exp(2j * math.pi * rng.random(T)))[0]))
print("coordinate ascent from perturbed structured starts:")
for label, base in (("wave t = 1000 with 40% of phases randomised", np.exp(1j * 1e3 * np.log(n))), ("constants with 40% of phases randomised", one)):
    u = []
    for k in range(6):
        w = base.copy(); m = rng.random(T) < 0.4; w[m] = np.exp(2j * math.pi * rng.random(int(m.sum()))); u.append(w)
    v0 = abs(val(u)) / N; v, uu = ascend(u); w, tt = best_wave(uu[0])
    print("   %s: start %.3f -> %.3f ; wave correlation of u1: %.3f (t = %.0f)" % (label, v0, v, w, tt))
print("three places free, three places constant (d = e = f = 1 fixed): ascent")
for s in range(3):
    u = [np.exp(2j * math.pi * rng.random(T)) for _ in range(3)] + [one, one, one]
    last = 0
    for _ in range(40):
        for k in range(3):
            w = term(u, skip=k); sacc = np.bincount(I[k], weights=w.real, minlength=T) + 1j * np.bincount(I[k], weights=w.imag, minlength=T)
            u[k] = np.conj(ph(sacc))
    v = abs(val(u)) / N; w, tt = best_wave(u[0])
    print("   start %d: |G|/N = %.3f ; wave correlation of u1: %.3f (t = %.0f)" % (s, v, w, tt))
print("time %.0fs" % (time.time() - t0))
