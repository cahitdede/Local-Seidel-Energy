import sys, ast, mpmath as mp, numpy as np, sympy as sp
from op3_class_search import decode
mp.mp.dps = 60
x = sp.symbols('x')
def energy_exact(S):
    E, Q = mp.eigsy(mp.matrix([[int(v) for v in row] for row in S]))
    return mp.fsum(abs(E[i]) for i in range(E.rows))
def eS_hp(g6, n):
    A = decode([g6.encode()], n)[0]
    S = (1 - np.eye(n, dtype=int) - 2 * A).astype(int)
    SE = energy_exact(S)
    cards = [energy_exact(np.delete(np.delete(S, v, 0), v, 1)) for v in range(n)]
    return SE, sum(cards), n * SE - sum(cards)
if __name__ == "__main__":
    out = sys.argv[1]; n = int(sys.argv[2])
    for line in open(out):
        r = ast.literal_eval(line)
        if r['n'] != n: continue
        for a, b, val in r['eS_coincidences_noncospectral']:
            sa, ca, ea = eS_hp(a, n); sb, cb, eb = eS_hp(b, n)
            print(a, b, "e_S diff = %.3e" % float(abs(ea - eb)), " SE diff = %.3e" % float(abs(sa - sb)), flush=True)
