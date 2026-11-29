"""Finite model of the 'residual ideal operator' (Theorem 4.1 of the companion paper).
Labels are independent; each group has 2 possible labels (toy 'primes') and M = J + l slots.
Raw pattern: first J slots shared, last l resampled, multiplier e(Theta * D), D = product of first-J labels.
Comparison (A, B): probes in A (block 1) and B (block 2) are freed; with an exact reproducing kernel
(delta kernel) the free product D_A equals the target labels in A and D_B the source labels in B.
Coefficient  -(-1)^(|A|+|B|).
Prediction: on symmetric functions  || raw + comparisons || <= theta^(s1/2) + theta^(s2/2),
theta = max_j (j)_m (M-j)_l / (M)_{m+l}; the raw operator alone has norm about 1.
"""
import sys, itertools, math
import numpy as np


def ff(x, k):
    r = 1
    for i in range(k):
        r *= (x - i)
    return r


def run(s1, s2, J, l, m, thetas, seed=0):
    G = s1 + s2
    M = J + l
    vals = [(3, 5), (7, 11), (13, 17), (19, 23), (29, 31), (37, 41)][:G]
    mu = [np.array([1 / a, 1 / b]) / (1 / a + 1 / b) for a, b in vals]
    nax = G * M
    ax = lambda g, s: g * M + s
    shape = (2,) * nax

    def bro(vec, axis):
        sh = [1] * nax
        sh[axis] = 2
        return vec.reshape(sh)

    # full measure
    meas = np.ones(shape)
    for g in range(G):
        for s in range(M):
            meas = meas * bro(mu[g], ax(g, s))

    def avg(H, axes, lead):
        """average over the given label axes (with weights), keep dims; lead = number of leading batch axes"""
        for a in axes:
            w = mu[a // M]
            sh = [1] * H.ndim
            sh[lead + a] = 2
            H = (H * w.reshape(sh)).sum(axis=lead + a, keepdims=True)
        return H

    # D = product of first-J labels
    logD = np.zeros(shape)
    for g in range(G):
        for s in range(J):
            logD = logD + bro(np.log(np.array(vals[g], dtype=float)), ax(g, s))
    Dval = np.rint(np.exp(logD))          # depends only on first-J axes (constant along last axes)

    last_axes = [ax(g, s) for g in range(G) for s in range(J, M)]
    probes1 = [ax(g, s) for g in range(s1) for s in range(m)]
    probes2 = [ax(g, s) for g in range(s1, G) for s in range(m)]

    # orthonormal basis of symmetric functions: per group, indicator of 'number of label 1' = c
    per_group = []
    for g in range(G):
        cnt = np.zeros((2,) * M)
        for s in range(M):
            sh = [1] * M
            sh[s] = 2
            cnt = cnt + np.array([0, 1]).reshape(sh)
        fs = []
        for c in range(M + 1):
            ind = (cnt == c).astype(float)
            p = math.comb(M, c) * mu[g][1] ** c * mu[g][0] ** (M - c)
            fs.append(ind / math.sqrt(p))
        per_group.append(fs)
    basis = []
    for combo in itertools.product(range(M + 1), repeat=G):
        f = np.ones(shape)
        for g, c in enumerate(combo):
            sh = [1] * nax
            for s in range(M):
                sh[ax(g, s)] = 2
            f = f * per_group[g][c].reshape(sh)
        basis.append(f)
    S = np.stack(basis)                    # (nb, 2,...,2)
    nb = S.shape[0]
    Sflat = (S * meas).reshape(nb, -1)     # for inner products

    subsetsA = [c for r in range(1, len(probes1) + 1) for c in itertools.combinations(probes1, r)]
    subsetsB = [c for r in range(1, len(probes2) + 1) for c in itertools.combinations(probes2, r)]

    theta_m = max(ff(j, m) * ff(M - j, l) / ff(M, m + l) for j in range(M + 1))
    bound = theta_m ** (s1 / 2) + theta_m ** (s2 / 2)
    out = []
    for Th in thetas:
        phi = np.exp(2j * np.pi * Th * Dval)
        H1 = np.broadcast_to(avg(S, last_axes, 1), S.shape)
        raw = phi * H1
        tot = raw.copy()
        for B in subsetsB:
            H2 = np.broadcast_to(avg(H1, list(B), 1), S.shape)
            G2 = phi * H2
            for A in subsetsA:
                sign = -((-1) ** (len(A) + len(B)))
                R = np.broadcast_to(avg(G2, list(A), 1), S.shape)
                tot = tot + sign * R
        Graw = Sflat.conj() @ raw.reshape(nb, -1).T      # <S_a, T S_b>
        Gtot = Sflat.conj() @ tot.reshape(nb, -1).T
        nr = np.linalg.svd(Graw, compute_uv=False)[0]
        nt = np.linalg.svd(Gtot, compute_uv=False)[0]
        out.append((Th, nr, nt))
    print(f"blocks ({s1},{s2}) groups, J={J}, l={l}, probes m={m}: dim sym = {nb}, comparisons = {len(subsetsA) * len(subsetsB)}")
    print(f"   theta_m = {theta_m:.4f}, predicted bound theta^(s1/2)+theta^(s2/2) = {bound:.4f}")
    for Th, nr, nt in out:
        print(f"   Theta={Th:<12.6g} ||raw|| = {nr:.4f}   ||raw + comparisons|| = {nt:.4f}")
    return bound, out


if __name__ == "__main__":
    rng = np.random.default_rng(5)
    thetas = [0.0, 1 / 3, 0.123456789, 1 / 7 + 1e-4, float(rng.random()), float(rng.random()), 1e-6, 0.5]
    run(1, 1, 2, 1, 1, thetas)
    run(2, 2, 2, 1, 1, thetas)
    if len(sys.argv) > 1:
        run(2, 2, 3, 1, 2, thetas[:5])
