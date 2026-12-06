"""
Enumeration of polyhexes (geometrically planar benzenoid systems) with h hexagons and
construction of their carbon skeletons (molecular graphs of benzenoid hydrocarbons).
Cells are hexagons of the hexagonal lattice in cube coordinates (x, y, z), x + y + z = 0.
A carbon atom is a lattice vertex, i.e. a triple of pairwise adjacent cells.
Polyhexes with holes (coronoids) are separated by the Euler characteristic
holes = m - n - h + 1.
"""
import itertools
DIRS = [(1, -1, 0), (1, 0, -1), (0, 1, -1), (-1, 1, 0), (-1, 0, 1), (0, -1, 1)]  # cyclic order

def add(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])

def canon(cells):
    best = None
    pts = list(cells)
    for refl in (False, True):
        P = [(x, z, y) if refl else (x, y, z) for (x, y, z) in pts]
        for _ in range(6):
            P = [(-z, -x, -y) for (x, y, z) in P]           # rotation by 60 degrees
            mx = min(p[0] for p in P); my = min(p[1] for p in P)
            Q = tuple(sorted((x - mx, y - my, -(x - mx) - (y - my)) for (x, y, z) in P))
            if best is None or Q < best: best = Q
    return best

def polyhexes(hmax):
    level = {canon([(0, 0, 0)])}
    out = {1: level}
    for h in range(2, hmax + 1):
        nxt = set()
        for P in level:
            S = set(P)
            for c in P:
                for d in DIRS:
                    q = add(c, d)
                    if q not in S: nxt.add(canon(S | {q}))
        out[h] = nxt; level = nxt
    return out

def skeleton(cells):
    S = set(cells); verts = {}; edges = set()
    for c in cells:
        corners = []
        for i in range(6):
            t = frozenset((c, add(c, DIRS[i]), add(c, DIRS[(i + 1) % 6])))
            corners.append(verts.setdefault(t, len(verts)))
        for i in range(6):
            a, b = corners[i], corners[(i + 1) % 6]
            edges.add((min(a, b), max(a, b)))
    n = len(verts); m = len(edges)
    holes = m - n - len(cells) + 1
    return n, sorted(edges), holes

if __name__ == "__main__":
    P = polyhexes(9)
    for h in range(1, 10):
        sc = sum(1 for p in P[h] if skeleton(p)[2] == 0)
        print(h, "polyhexes:", len(P[h]), " benzenoids (no holes):", sc)
