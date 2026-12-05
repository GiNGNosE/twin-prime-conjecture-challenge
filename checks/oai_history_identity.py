#!/usr/bin/env python3
"""Brute-force test, in a small abstract model, of the identity of Section 4.2 of the
OpenAI manuscript "The Poisson-Dirichlet law for prime predecessors" (docs/55, section 7):

    independent-line path sum  =  (prod_p b'_p) * <b, G_0 E_0 G_1 ... E_{N-1} G_N b>,
                                   the right side with globally distinct births.

Usage: python3 oai_history_identity.py [trials]      (default 6 per configuration; about 25 s)

The model (one group of marked primes; everything else is abstract):
  * a finite set of positions 0..n_pos-1 (position 0 plays the role of e_1);
  * marked "primes" 0..n_pr-1; prime p has n_lines[p] lines (the role of p+1), and a random
    map line[p][z] (the role of the projective line [z]_p);
  * an arbitrary positive V, arbitrary q, rho in (0,1), q_j = sqrt(q) at j = 0, N and q otherwise;
  * active lists of length M = J+1 (J shared slots are copied along an edge, the last slot is
    dropped at the source and refilled at the target);
  * random complex edge multipliers kappa_j(z, z', D, b, a), set to zero unless
    line[p][z] = line[p][z'] for every shared prime p (in the manuscript this follows from
    p | D => det(z,z') = 0 mod p), and unless the cross-edge ban a != b, a not shared holds.

LEFT side ("physical"), for a fixed assignment l of a line to every prime:
  states (z, ordered list of M distinct primes, each with l_p = line[p][z]);
  inner product with measure V^{-M};  T_j g(X) = sum over targets Y of V^{-1} kappa_j * damping * g(Y),
  damping = sqrt(q)^{#inactive primes hitting z} * sqrt(q)^{#inactive primes hitting z'};
  A_j = S T_j S with S the average over permutations of the list;  u = 1 on the states at position 0;
  the moment is <u, A_1 ... A_N u>, averaged over independent uniform lines l.
RIGHT side ("memory"): the operators G_j, E_j as described in the manuscript, expanded history by
  history: nu(p) = 1/(V n_lines[p] b'_p), b'_p = 1 - sum_j (1-q_j)/n_lines[p]; ghost deletion
  -eta_j/rho, surviving hit q_j/rho^2, ghost birth -eta_j V/rho with measure nu (unordered batch);
  edge: rho per old pending hit at the source, store or drop the unshared source slot, promote
  (1/V, requires a hit at the target, not a particle stored on this edge) or draw freshly (nu),
  rho per remaining pending hit at the target; births (initial entries, fresh draws, ghosts)
  globally distinct; E_j = S C_j S; boundary vector b = 1 at position 0 with empty memory.

Agreement to rounding error for random data is evidence that the bookkeeping of that identity
(measures, V factors, rho factors, factorials, symmetrisation) is right.  It is a test in a small
model, not a proof, and it does not touch the analytic estimates.
"""
import itertools
import math
import random
import sys


def run(seed, n_pos, n_pr, J, N, verbose=False, mutation=None):
    rng = random.Random(seed)
    M = J + 1
    n_lines = [rng.choice([2, 3]) for _ in range(n_pr)]
    line = [[rng.randrange(n_lines[p]) for _ in range(n_pos)] for p in range(n_pr)]
    V = rng.uniform(0.5, 1.5)
    q = rng.uniform(max(0.2, 1 - 1.6 / (N + 1)), 0.9)      # keeps b'_p > 0 when a prime has only 2 lines
    rho = rng.uniform(0.3, 0.95)
    qj = [math.sqrt(q) if j in (0, N) else q for j in range(N + 1)]
    eta = [1 - x for x in qj]
    bprime = [1 - sum(eta) / n_lines[p] for p in range(n_pr)]
    assert all(b > 0 for b in bprime)
    nu = [1 / (V * n_lines[p] * bprime[p]) for p in range(n_pr)]
    kap_cache = {}

    def kappa(j, z, z2, shared, b, a):
        """Edge multiplier of edge j from z to z2; shared = tuple of copied primes."""
        if a == b or a in shared:
            return 0.0
        if any(line[p][z] != line[p][z2] for p in shared):
            return 0.0
        key = (j, z, z2, frozenset(shared), b, a)       # depends on D only through the set of its primes
        if key not in kap_cache:
            kap_cache[key] = complex(rng.uniform(-1, 1), rng.uniform(-1, 1))
        return kap_cache[key]

    # ---------------- LEFT side ----------------
    lists = [t for t in itertools.permutations(range(n_pr), M)]

    def left_fixed_lines(l):
        hit = lambda p, z: l[p] == line[p][z]
        states = [(z, t) for z in range(n_pos) for t in lists if all(hit(p, z) for p in t)]
        idx = {s: i for i, s in enumerate(states)}

        def nhit_inactive(z, t):
            return sum(1 for p in range(n_pr) if p not in t and hit(p, z))

        def S(vec):
            out = [0j] * len(states)
            for (z, t), i in idx.items():
                perms = list(itertools.permutations(t))
                out[i] = sum(vec[idx[(z, pt)]] for pt in perms) / len(perms)
            return out

        def T(j, vec):
            out = [0j] * len(states)
            for (z, t), i in idx.items():
                shared, b = t[:J], t[J]
                acc = 0j
                for (z2, t2), i2 in idx.items():
                    if t2[:J] != shared:
                        continue
                    a = t2[J]
                    k = kappa(j, z, z2, shared, b, a)
                    if k == 0:
                        continue
                    damp = math.sqrt(q) ** (nhit_inactive(z, t) + nhit_inactive(z2, t2))
                    acc += k * damp / V * vec[i2]
                out[i] = acc
            return out

        vec = [1.0 + 0j if z == 0 else 0j for (z, t) in states]
        for j in range(N - 1, -1, -1):                 # row convention: apply the last operator first
            vec = S(T(j, S(vec)))
        return sum(V ** (-M) * vec[i] for (z, t), i in idx.items() if z == 0)

    left = 0j
    for l in itertools.product(*[range(n) for n in n_lines]):
        left += left_fixed_lines(l)
    left /= math.prod(n_lines)

    # ---------------- RIGHT side ----------------
    all_pr = list(range(n_pr))

    def ghost(j, z, act, mem, born, w, cont):
        """mem: frozenset of (prime, anchor).  cont(z, act, mem, born, w) continues the history."""
        hits = [x for x in mem if x[1] == line[x[0]][z]]
        for r in range(len(hits) + 1):
            for dele in itertools.combinations(hits, r):
                surv = qj[j] / rho if mutation == 'survive' else qj[j] / rho ** 2
                w1 = w * (-eta[j] / rho) ** r * surv ** (len(hits) - r)
                mem1 = mem - frozenset(dele)
                free = [p for p in all_pr if p not in born]
                for l in range(len(free) + 1):
                    for batch in itertools.combinations(free, l):      # unordered batch: nu^l / l! over ordered tuples
                        w2 = w1 * (-eta[j] * (1.0 if mutation == 'ghostV' else V) / rho) ** l
                        for p in batch:
                            w2 *= nu[p]
                        mem2 = mem1 | frozenset((p, line[p][z]) for p in batch)
                        cont(z, act, mem2, born | frozenset(batch), w2)

    def edge(j, z, act, mem, born, w, cont):
        perms = list(itertools.permutations(act))
        for src in perms:                                              # source symmetrisation
            w0 = w / len(perms)
            if len(set(src)) < M:
                continue
            shared, b = src[:J], src[J]
            old = mem
            w1 = w0 * rho ** sum(1 for x in old if x[1] == line[x[0]][z])
            for store in (False, True):
                mem1 = old | frozenset([(b, line[b][z])]) if store else old
                for z2 in range(n_pos):
                    # promotion of an old particle hitting z2, or a fresh draw
                    options = []
                    for x in old:
                        if x[1] == line[x[0]][z2]:
                            options.append((x[0], 1.0 if mutation == 'promo' else 1 / V, mem1 - frozenset([x]), born))
                    for p in all_pr:
                        if p not in born or mutation == 'nodistinct':
                            options.append((p, nu[p], mem1, born | frozenset([p])))
                    for a, wa, mem2, born2 in options:
                        k = kappa(j, z, z2, shared, b, a)
                        if k == 0:
                            continue
                        cnt = old if mutation == 'newstored' else mem2          # mutation: ignore newly stored particles
                        w2 = w1 * wa * k * rho ** sum(1 for x in mem2 if x in cnt and x[1] == line[x[0]][z2])
                        tgt = shared + (a,)
                        tperms = list(itertools.permutations(tgt))
                        for tp in tperms:                              # target symmetrisation
                            cont(z2, tp, mem2, born2, w2 / len(tperms))

    total = [0j]

    def step(k, z, act, mem, born, w):
        # operations in order: G_0, E_0, G_1, ..., E_{N-1}, G_N ; k indexes this sequence
        if k == 2 * N + 1:
            if z == 0 and not mem:
                total[0] += w
            return
        j = k // 2
        nxt = lambda z_, a_, m_, b_, w_: step(k + 1, z_, a_, m_, b_, w_)
        if k % 2 == 0:
            ghost(j, z, act, mem, born, w, nxt)
        else:
            edge(j, z, act, mem, born, w, nxt)

    for init in itertools.permutations(all_pr, M):                     # initial active entries are births
        w = 1.0 + 0j
        for p in init:
            w *= nu[p]
        step(0, 0, tuple(init), frozenset(), frozenset(init), w)
    right = total[0] * math.prod(bprime)
    if verbose:
        print(f"    seed {seed}: left = {left:.10f}, right = {right:.10f}")
    return left, right


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    configs = [  # (n_pos, n_pr, J, N)
        (3, 3, 0, 1), (3, 3, 0, 2), (3, 3, 0, 3), (2, 4, 0, 3),
        (3, 3, 1, 1), (3, 3, 1, 2), (3, 4, 1, 2), (2, 4, 1, 3),
    ]
    for cfg in configs:
        worst, scale = 0.0, 0.0
        for t in range(trials):
            l, r = run(1000 * configs.index(cfg) + t, *cfg)
            worst = max(worst, abs(l - r))
            scale = max(scale, abs(l))
        print(f"positions {cfg[0]}, primes {cfg[1]}, shared slots J = {cfg[2]}, edges N = {cfg[3]}: "
              f"{trials} trials, max |left - right| = {worst:.2e}, max |left| = {scale:.3f}")
    print("Sensitivity: the same comparison after changing one rule of the memory side (3 primes, 3 positions, N = 3, J = 0;")
    print("and N = 2, J = 1).  A large difference means the test detects that change.")
    names = {"promo": "promotion pays 1 instead of 1/V", "ghostV": "ghost birth without the factor V",
             "survive": "surviving hit pays q/rho instead of q/rho^2",
             "newstored": "newly stored particles not charged rho at the target",
             "nodistinct": "fresh draws may repeat a prime already born"}
    for mut, desc in names.items():
        d = []
        for cfg in ((3, 3, 0, 3), (3, 3, 1, 2)):
            worst = 0.0
            for t in range(4):
                l, r = run(77 + t, *cfg, mutation=mut)
                worst = max(worst, abs(l - r) / max(abs(l), 1e-12))
            d.append(worst)
        print(f"  {desc}: max relative difference {d[0]:.3f} (J = 0), {d[1]:.3f} (J = 1)")


if __name__ == "__main__":
    main()
