"""Round 14, experiment 1.  Exact transference by periodicity (Bloch-Floquet).
 Toy dilation-graph operator on l^2(Z):   (R f)(n) = w(n) * sum_{p in P} (1_{p|n} - 1/p) * ( w(n+p) f(n+p) + w(n-p) f(n-p) ),
 w(n) = q^{omega_P(n)/2}  (damping).  Its coefficients depend on n only through n mod Q, Q = prod P.
 Claim: norm on l^2(Z) = max over theta in [0, 1/Q) of the norm of the twisted operator on functions of the residue n mod Q
        (R_theta g)(r) = w(r) * sum_p (1_{p|r} - 1/p) * ( e(theta p) w(r+p) g(r+p) + e(-theta p) w(r-p) g(r-p) ).
 The residue space with uniform measure is the 'independent residue model'.
 Check: norms on finite windows [X, X+Y) (dense eigenvalue computation) stay below the Bloch value and approach it as Y grows."""
import numpy as np, sys
q = 0.5
for P in ((2, 3, 5), (2, 3, 5, 7), (3, 5, 7, 11)):
    Q = int(np.prod(P))
    r = np.arange(Q)
    om = sum((r % p == 0).astype(int) for p in P)
    w = q ** (om / 2)
    best = 0.0; arg = 0.0
    for th in np.linspace(0, 1 / Q, 41):
        M = np.zeros((Q, Q), dtype=complex)
        for p in P:
            c = ((r % p == 0) - 1 / p) * w
            np.add.at(M, (r, (r + p) % Q), c * w[(r + p) % Q] * np.exp(2j * np.pi * th * p))
            np.add.at(M, (r, (r - p) % Q), c * w[(r - p) % Q] * np.exp(-2j * np.pi * th * p))
        assert np.allclose(M, M.conj().T)
        v = np.abs(np.linalg.eigvalsh(M)).max()
        if v > best: best, arg = v, th
    out = []
    for X, Y in ((10**6, 200), (10**6, 1000), (10**6, 5000), (123456789, 5000)):
        n = np.arange(X, X + Y)
        omn = sum((n % p == 0).astype(int) for p in P); wn = q ** (omn / 2)
        A = np.zeros((Y, Y))
        for p in P:
            c = ((n % p == 0) - 1 / p) * wn
            i = np.arange(Y - p); A[i, i + p] += c[i] * wn[i + p]
            i = np.arange(p, Y); A[i, i - p] += c[i] * wn[i - p]
        assert np.allclose(A, A.T)
        out.append("Y=%d at X=%d: %.5f" % (Y, X, np.abs(np.linalg.eigvalsh(A)).max()))
    print("P = %s, Q = %d: Bloch value = %.5f (attained at theta*Q = %.3f)\n     windows: %s" % (P, Q, best, arg * Q, "; ".join(out))); sys.stdout.flush()
