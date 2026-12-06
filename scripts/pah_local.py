import numpy as np, networkx as nx
from collections import defaultdict
from benzenoids import DIRS, skeleton, polyhexes
def add(*v): return tuple(sum(c[i] for c in v) for i in range(3))
O = (0, 0, 0); d = DIRS
named = {
 "benzene": [O], "naphthalene": [O, d[0]], "anthracene": [O, d[0], add(d[0], d[0])],
 "phenanthrene": [O, d[0], add(d[0], d[1])],
 "pyrene": [O, d[0], d[1], d[5]],
 "tetracene": [O, d[0], add(d[0], d[0]), add(d[0], d[0], d[0])],
 "chrysene": [O, d[0], add(d[0], d[1]), add(d[0], d[0], d[1])],
 "benz[a]anthracene": [O, d[0], add(d[0], d[0]), add(d[0], d[0], d[1])],
 "benzo[c]phenanthrene": [O, d[0], add(d[0], d[1]), add(d[0], d[1], d[2])],
 "triphenylene": [O, d[0], d[2], d[4]],
 "pentacene": [O] + [add(*([d[0]] * k)) for k in range(1, 5)],
 "coronene": [O] + list(d),
}
def energies(A):
    return np.abs(np.linalg.eigvalsh(A)).sum()
def local(M):
    n = len(M); tot = energies(M)
    return tot, np.array([tot - energies(np.delete(np.delete(M, v, 0), v, 1)) for v in range(n)])
def mol(cells):
    n, edges, holes = skeleton(cells)
    G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
    A = nx.to_numpy_array(G, nodelist=range(n)); S = np.ones((n, n)) - np.eye(n) - 2 * A
    SE, ls = local(S); E, la = local(A)
    deg = A.sum(1)
    return n, len(edges), G, SE, ls, E, la, deg
rows = []
allS, allA = [], []
for name, cells in named.items():
    n, m, G, SE, ls, E, la, deg = mol(cells)
    r = np.corrcoef(ls, la)[0, 1] if np.std(ls) > 1e-12 and np.std(la) > 1e-12 else float('nan')
    rows.append((name, n, m, SE, n * SE - sum(SE - ls), ls.min(), ls.max(), ls[deg == 2].mean(), ls[deg == 3].mean() if (deg == 3).any() else float('nan'), E, la.min(), la.max(), r))
    allS += list(ls); allA += list(la)
print("%-22s %3s %3s %8s %8s %6s %6s %7s %7s %8s %6s %6s %6s" % ("molecule", "n", "m", "SE", "e_S", "minL", "maxL", "L(CH)", "L(C)", "E_pi", "minEl", "maxEl", "r"))
for r in rows:
    print("%-22s %3d %3d %8.4f %8.4f %6.3f %6.3f %7.3f %7.3f %8.4f %6.3f %6.3f %6.3f" % r)
print("pooled atom-level correlation (named PAHs):", np.corrcoef(allS, allA)[0, 1])
# all benzenoids h<=7: atom-level pooled correlation and molecule-level SE vs E within isomer groups
P = polyhexes(7); grp = defaultdict(list); aS, aA, dg = [], [], []
for h in range(1, 8):
    for cells in P[h]:
        n, m, G, SE, ls, E, la, deg = mol(list(cells))
        if m - n - h + 1: continue
        grp[(n, h)].append((SE, E, n * SE - sum(SE - ls)))
        aS += list(ls); aA += list(la); dg += list(deg)
aS, aA, dg = map(np.array, (aS, aA, dg))
print("benzenoids h<=7: atoms", len(aS), " corr(local Seidel, local Hueckel) =", round(np.corrcoef(aS, aA)[0, 1], 4))
print("   mean local Seidel  CH atoms: %.4f  C(internal) atoms: %.4f" % (aS[dg == 2].mean(), aS[dg == 3].mean()))
print("   mean local Hueckel CH atoms: %.4f  C(internal) atoms: %.4f" % (aA[dg == 2].mean(), aA[dg == 3].mean()))
for key in sorted(grp):
    v = np.array(grp[key])
    if len(v) >= 5:
        print("isomers C%d (h=%d): %d  corr(SE,E_pi)=%.3f  corr(e_S,E_pi)=%.3f" % (key[0], key[1], len(v), np.corrcoef(v[:, 0], v[:, 1])[0, 1], np.corrcoef(v[:, 2], v[:, 1])[0, 1]))
