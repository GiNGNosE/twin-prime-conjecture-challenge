"""Round 9, test F: an integer 'Pellet formula' with the arithmetic derivative D (D(p)=1, Leibniz rule).
For odd squarefree n:  Jacobi(D(n)/n) = (-1)^{t(t-1)/2},  t = #{p | n : p = 3 mod 4}.
(So the 'discriminant' sees t mod 4 only, and D itself is defined through the factorisation.)"""
from sympy import factorint, jacobi_symbol
bad = 0; cnt = 0; byt = {}
for n in range(3, 200001, 2):
    f = factorint(n)
    if any(e > 1 for e in f.values()): continue
    D = sum(n // p for p in f)
    t = sum(1 for p in f if p % 4 == 3)
    j = jacobi_symbol(D % n, n) if n > 1 else 1
    cnt += 1
    if j != (-1) ** (t * (t - 1) // 2): bad += 1
    byt[t % 4] = byt.get(t % 4, 0) + 1
print("odd squarefree n < 200001: %d cases, failures %d ; distribution of t mod 4: %s" % (cnt, bad, dict(sorted(byt.items()))))
