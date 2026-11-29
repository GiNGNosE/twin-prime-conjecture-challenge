"""Round 12, experiments 2-4 on  F = sum_{ad-bc=2} al(a) de(d) conj(be(b) ga(c)),  T = 1500.
 2. near-extremal sequences: how 1 - |F|/N relates to the best correlation with a wave n^{it}
 3. three free sequences, the fourth one smooth (de = 1): what makes the form large
 4. harder search for non-wave sequences: structured starting points followed by coordinate ascent"""
import numpy as np, math, sys, time
src = open("det_form_worst.py").read().split("n = np.arange(T, 2 * T).astype(np.float64)")[0]
exec(src.replace('T = int(sys.argv[1]) if len(sys.argv) > 1 else 1500', 'T = 1500'))
n = np.arange(T, 2 * T).astype(np.float64); ni = np.arange(T, 2 * T)
def F4(f): return abs(val(f, f, f, f)) / N4
wave = np.exp(1j * 1000 * np.log(n))
print("2. near-extremal sequences (same sequence in all four places):")
print("   wave with a fraction rho of phases replaced by random ones:   rho, |F|/N, best wave correlation c, c^4")
for rho in (0.02, 0.05, 0.1, 0.2, 0.4, 0.6):
    w = wave.copy(); m = rng.random(T) < rho; w[m] = np.exp(2j * math.pi * rng.random(int(m.sum())))
    c, _ = best_wave(w); print("      %.2f  %.3f  %.3f  %.3f" % (rho, F4(w), c, c ** 4))
print("   wave with Gaussian phase noise sigma:   sigma, |F|/N, c, c^4")
for sg in (0.2, 0.5, 1.0, 1.5):
    w = wave * np.exp(1j * sg * rng.standard_normal(T)); c, _ = best_wave(w); print("      %.1f  %.3f  %.3f  %.3f" % (sg, F4(w), c, c ** 4))
# completely multiplicative functions equal to -1 on a sparse set of primes, +1 elsewhere ("pretending to be 1")
isp = np.ones(2 * T, dtype=bool); isp[:2] = False
for i in range(2, int((2 * T) ** 0.5) + 1):
    if isp[i]: isp[i * i::i] = False
primes = np.nonzero(isp)[0]
def cmult(values):      # values: dict prime -> value (default 1)
    f = np.ones(2 * T, dtype=complex)
    for p, v in values.items():
        pk = p
        while pk < 2 * T: f[pk::pk] *= v; pk *= p
    return f[T:2 * T]
print("   completely multiplicative, -1 on a set B of primes:   B, sum_{p in B} 1/p, |F|/N, c")
for Bset in ([3], [5, 7], [11, 13, 17, 19], [3, 5], [2, 3, 5, 7]):
    f = cmult({p: -1 for p in Bset}); c, _ = best_wave(f)
    print("      %-16s %.3f  %.3f  %.3f" % (Bset, sum(1 / p for p in Bset), F4(f), c))
f = cmult({int(p): np.exp(2j * math.pi * rng.random()) for p in primes}); c, _ = best_wave(f)
print("   completely multiplicative with independent random phases at all primes: |F|/N = %.4f, c = %.3f" % (F4(f), c))

print("3. three free sequences, de = 1 (smooth):")
one = np.ones(T, dtype=complex)
def val3(al, be, ga): return (al[A] * np.conj(be[B]) * np.conj(ga[C])).sum()
def ascend3(al, be, ga, rounds=40):
    last = 0
    for _ in range(rounds):
        al = np.conj(ph(bc(A, np.conj(be[B]) * np.conj(ga[C]))))
        be = ph(bc(B, al[A] * np.conj(ga[C])))
        ga = ph(bc(C, al[A] * np.conj(be[B])))
        v = abs(val3(al, be, ga))
        if v - last < 1e-9 * N4: break
        last = v
    return v / N4, (al, be, ga)
print("   all ones: %.3f ; waves t=1: %.3f ; t=5: %.3f ; t=30: %.3f ; t=1000: %.4f"
      % tuple(abs(val3(np.exp(1j * tt * np.log(n)), np.exp(1j * tt / 2 * np.log(n)), np.exp(1j * tt / 2 * np.log(n)))) / N4 for tt in (0, 1, 5, 30, 1000)))
vs = []
for s in range(6):
    v, seqs = ascend3(*[np.exp(2j * math.pi * rng.random(T)) for _ in range(3)])
    vs.append(v)
c, tt = best_wave(seqs[0])
print("   ascent from random phases (6 starts): %.3f .. %.3f ; wave correlation of the last one %.3f (random level 0.10)" % (min(vs), max(vs), c))
v, seqs = ascend3(*[one * np.exp(1j * 0.8 * rng.standard_normal(T)) for _ in range(3)])
print("   ascent from noisy constants: %.3f ; correlation with the constant sequence: %.3f" % (v, abs(seqs[0].sum()) / T))

print("4. structured starting points for the four-sequence form, then ascent:   start, |F|/N before, after, wave correlation after")
def chi3(): return np.array([0, 1, -1])[ni % 3].astype(complex)
starts = {
    "random completely multiplicative": lambda: cmult({int(p): np.exp(2j * math.pi * rng.random()) for p in primes}),
    "character mod 3 times wave": lambda: np.where(ni % 3 == 0, 1, chi3()) * wave,
    "character mod 5 (order 4)": lambda: np.array([1, 1, 1j, -1j, -1])[ni % 5],
    "chirp exp(i 40 log^2 n)": lambda: np.exp(1j * 40 * np.log(n) ** 2),
    "two waves glued at 1.5T": lambda: np.where(n < 1.5 * T, wave, np.exp(1j * 5000 * np.log(n))),
    "e(n/7)": lambda: np.exp(2j * math.pi * n / 7),
    "sign of sin(sqrt n)": lambda: np.sign(np.sin(np.sqrt(n) * 3)).astype(complex),
}
for name, mk in starts.items():
    f = mk(); v0 = F4(f)
    v, seqs = ascend(f.copy(), f.copy(), f.copy(), f.copy())
    c, tt = best_wave(seqs[0])
    # allow a character twist: test correlation of seq * conj(chi) for real characters mod 3,4,5,7 and order-4 mod 5
    best = c
    for q, tab in ((3, [0, 1, -1]), (4, [0, 1, 0, -1]), (5, [0, 1, -1, -1, 1]), (5, [0, 1, 1j, -1j, -1]), (7, [0, 1, 1, -1, 1, -1, -1])):
        ch = np.array(tab, dtype=complex)[ni % q]
        best = max(best, best_wave(seqs[0] * np.conj(ch))[0])
    print("   %-36s %.3f  %.3f  %.3f (with a character twist allowed: %.3f)" % (name, v0, v, c, best), flush=True)
print("time %.0fs" % (time.time() - t0))
