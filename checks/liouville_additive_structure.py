"""Round 9, test C: is there any 'additive direction' along which the integer Liouville function is structured?
 (1) autocorrelation C(h) = (1/N) sum_n lam(n) lam(n+h), all shifts 1<=h<=10^4, N = 2^23.
 (2) analogue of the F_q[t] statement: for fixed n0, is m -> lam(n0 + m^3) periodic with a small period?
     Fourier transform of s(m) = lam(n0+m^3), m=1..M: compare the largest peak with random signs."""
import numpy as np, math, time
from sympy import factorint
t0 = time.time()
N = 1 << 23
spf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, int(N ** 0.5) + 1):
    if spf[p] == 0:
        seg = spf[p * p::p]; seg[seg == 0] = p
idx = np.arange(N + 1, dtype=np.int32)
spf[spf == 0] = idx[spf == 0]; spf[0] = 0; spf[1] = 1
cur = idx.copy(); Om = np.zeros(N + 1, dtype=np.int8)
while True:
    mask = cur > 1
    if not mask.any(): break
    cur[mask] //= spf[cur[mask]]; Om[mask] += 1
lam = (1 - 2 * (Om & 1)).astype(np.float64); lam[0] = 0
print("sieve done %.0fs; sum lam(n), n<=N: %d  (sqrt N = %.0f)" % (time.time() - t0, int(lam.sum()), N ** 0.5))
F = np.fft.rfft(lam[1:], 2 * N)
ac = np.fft.irfft(np.abs(F) ** 2, 2 * N)
H = 10_000
C = ac[1:H + 1] / N
z = C * math.sqrt(N)
print("(1) autocorrelation, shifts 1..%d: C(2)=%.2e  max|C(h)|=%.2e at h=%d ; in units of 1/sqrt(N): C(2)->%.2f, max->%.2f, rms->%.2f"
      % (H, C[1], np.abs(C).max(), int(np.abs(C).argmax()) + 1, z[1], np.abs(z).max(), z.std()))
print("    expected for random signs: rms 1, max over 10^4 shifts about %.2f" % math.sqrt(2 * math.log(H)))

# (2) cubes
M = 2048
rng = np.random.default_rng(1)
sim = np.array([np.abs(np.fft.rfft(rng.choice([-1.0, 1.0], M))[1:]).max() ** 2 / M for _ in range(400)])
print("(2) lam(n0+m^3), m=1..%d: largest |Fourier coefficient|^2/M (excluding frequency 0); random signs give median %.1f, 95%% %.1f" % (M, np.median(sim), np.quantile(sim, 0.95)))
for n0 in (10**9 + 7, 123456789, 987654321012, 31415926535):
    s = np.array([(-1.0) ** sum(factorint(n0 + m ** 3).values()) for m in range(1, M + 1)])
    Fs = np.abs(np.fft.rfft(s)) ** 2 / M
    k = int(Fs[1:].argmax()) + 1
    # small periods q<=30: mean of s on residue classes
    best = max((abs(s[r::q].mean()) * math.sqrt(len(s[r::q])), q, r) for q in range(2, 31) for r in range(q))
    print("    n0=%d: mean %.3f, largest peak %.1f at frequency %d/%d ; most biased residue class m=%d mod %d: %.2f sigma (of %d classes tested)"
          % (n0, s.mean(), Fs[k], k, M, best[2], best[1], best[0], sum(range(2, 31))), flush=True)
print("time %.0fs" % (time.time() - t0))
