"""Round 11, experiment 1c/2.  (i) how the level reached by coordinate ascent from random starts scales with T;
(ii) value of the form on a list of structured sequences that are NOT multiplicative waves;
(iii) singular values of K(a,b) = #{(c,d) primes in [T,2T): ad - bc = 2}  (two arbitrary variables, two prime variables)."""
import numpy as np, math, sys, time
exec(open("det_form_worst.py").read().split("n = np.arange(T, 2 * T).astype(np.float64)")[0].replace('T = int(sys.argv[1]) if len(sys.argv) > 1 else 1500', 'T = int(sys.argv[1])'))
n = np.arange(T, 2 * T).astype(np.float64); ni = np.arange(T, 2 * T)
vs = []
for s in range(3):
    v, _ = ascend(*[np.exp(2j * math.pi * rng.random(T)) for _ in range(4)]); vs.append(v)
print("(i) T=%d: ascent from random phases reaches %.3f ; sqrt(T/N) scale: %.3f ; ratio %.2f" % (T, np.mean(vs), math.sqrt(T / N4), np.mean(vs) / math.sqrt(T / N4)))
if T == 1500:
    def show(label, f): print("   %-42s |F|/N = %.4f" % (label, abs(val(f, f, f, f)) / N4))
    print("(ii) structured sequences that are not waves (noise level for random phases ~ %.4f):" % (2 / math.sqrt(N4)))
    show("e(n/3)", np.exp(2j * math.pi * n / 3)); show("e(sqrt2 n)", np.exp(2j * math.pi * math.sqrt(2) * n))
    show("e(n^2 sqrt3)", np.exp(2j * math.pi * math.sqrt(3) * n * n)); show("e(1000/n)", np.exp(2j * math.pi * 1000 / n))
    show("e(sqrt(n) * 7)", np.exp(2j * math.pi * 7 * np.sqrt(n)))
    for q in (3, 4, 5, 7, 8, 11, 13):
        # a real character mod q (Kronecker symbol via quadratic residues); for q=4, 8 use standard ones
        if q == 4: chi = np.array([0, 1, 0, -1])[ni % 4]
        elif q == 8: chi = np.array([0, 1, 0, -1, 0, -1, 0, 1])[ni % 8]
        else:
            qr = set((x * x) % q for x in range(1, q)); chi = np.array([0 if r == 0 else (1 if r in qr else -1) for r in range(q)])[ni % q]
        show("real character mod %d" % q, chi.astype(complex))
    from sympy import factorint
    lam = np.array([(-1) ** sum(factorint(int(m)).values()) for m in ni], dtype=complex)
    show("Liouville lambda", lam); show("lambda(n) n^{1000 i}", lam * np.exp(1j * 1e3 * np.log(n)))
    show("sign of (n mod 97 < 48)", np.where(ni % 97 < 48, 1.0, -1.0).astype(complex))
    show("(-1)^(number of binary digits 1)", np.array([(-1) ** bin(int(m)).count("1") for m in ni], dtype=complex))
    # (iii)
    isp = np.ones(2 * T, dtype=bool); isp[:2] = False
    for i in range(2, int((2 * T) ** 0.5) + 1):
        if isp[i]: isp[i * i::i] = False
    m = isp[C + T] & isp[D + T]
    K = np.zeros((T, T)); np.add.at(K, (A[m], B[m]), 1.0)
    sv = np.linalg.svd(K, compute_uv=False)
    deg = K.sum(1).mean()
    print("(iii) matrix K(a,b) with prime c,d: %d entries, mean row sum %.2f ; singular values: %s ; sigma_2/sigma_1 = %.3f ; 2*sqrt(row sum)/row sum = %.3f"
          % (int(m.sum()), deg, np.round(sv[:6], 2), sv[1] / sv[0], 2 / math.sqrt(deg)))
    K0 = np.zeros((T, T)); np.add.at(K0, (A, B), 1.0)
    sv0 = np.linalg.svd(K0, compute_uv=False); deg0 = K0.sum(1).mean()
    print("      same with all integers c,d: mean row sum %.1f ; singular values %s ; sigma_2/sigma_1 = %.3f" % (deg0, np.round(sv0[:6], 1), sv0[1] / sv0[0]))
