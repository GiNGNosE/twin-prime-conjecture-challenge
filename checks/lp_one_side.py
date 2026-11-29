"""Lower bound for primes N when the available bilinear information on N = m*n
covers only min(m, n) <= x^nu (docs/13, section 3): the situation of weights
u = c*q with a structured part c of size x^nu and a large prime q.
Uses the linear programme of sieve_lp.py (run inside checks/)."""
import sys
from sieve_lp import solve
G = int(sys.argv[1]) if len(sys.argv) > 1 else 120
g0 = G // 20
for nu in (0.30, 0.25, 0.20, 0.18, 0.17, 0.15):
    v, nfree, ncons = solve(G, g0, 0.5, [(g0 / G, nu)])
    print(f"G = {G}, structured part up to x^{nu:.2f}: lower bound for primes = {v:.3f} of the expected number", flush=True)
