"""
Analyse the deck groups with more than one two-graph class (noneq_groups.txt from stage 2):
  * spectral relation of the members (cospectral / anti-cospectral, exact power sums),
  * whether the cards can be matched as pairwise cospectral (resp. anti-cospectral),
  * whether a Godsil-McKay switching on a 4-set C (Lemma 5), after Seidel switching,
    maps the first member to the switching class of the other or of its complement.
Usage: python3 analyze_noneq.py n noneq_groups.txt
"""
import sys, itertools, numpy as np
from collections import Counter
from op3_class_search import decode, class_keys

def seidel_from_h(h, n):
    A = np.zeros((n, n), np.int64); A[:n - 1, :n - 1] = decode([h.encode()], n - 1)[0]
    return 1 - np.eye(n, dtype=np.int64) - 2 * A

def psums(S):
    n = len(S); P = S.copy(); out = []
    for k in range(2, n + 1):
        P = P @ S; out.append(int(np.trace(P)))
    return tuple(out)

def flip(ps):  # power sums of -S
    return tuple(v if (k + 2) % 2 == 0 else -v for k, v in enumerate(ps))

def card_ps(S):
    n = len(S)
    return [psums(np.delete(np.delete(S, v, 0), v, 1)) for v in range(n)]

def gm_explains(S1, key2, n):
    for C in itertools.combinations(range(n), 4):
        out = [w for w in range(n) if w not in C]
        for signs in itertools.product((1, -1), repeat=3):
            d = np.ones(n, np.int64); d[list(C)] = (1,) + signs
            S = S1 * d[:, None] * d[None, :]
            if not np.all(np.isin(S[np.ix_(out, list(C))].sum(1), (0, 4, -4))): continue
            SC = S[np.ix_(C, C)]
            if len(set(SC.sum(1).tolist())) != 1: continue
            Q = np.eye(n); Q[np.ix_(C, C)] = 0.5 * np.ones((4, 4)) - np.eye(4)
            Si = np.rint(Q @ S @ Q).astype(np.int64)
            if class_keys(Si[None])[0] == key2: return C
    return None

if __name__ == "__main__":
    n = int(sys.argv[1]); groups = []
    for line in open(sys.argv[2]):
        parts = line.split("  ")[0].split()
        groups.append(parts)
    stats = Counter(); sizes = Counter(); unexplained = []
    for g in groups:
        sizes[len(g)] += 1
        S = [seidel_from_h(h, n) for h in g]
        p0 = psums(S[0]); c0 = Counter(card_ps(S[0]))
        k = class_keys(np.array(S))
        for j in range(1, len(g)):
            pj = psums(S[j])
            rel = "cos" if pj == p0 else ("anti" if pj == flip(p0) else "NEITHER")
            cj = Counter(card_ps(S[j]))
            cards = "cos" if cj == c0 else ("anti" if cj == Counter({flip(c): m for c, m in c0.items()}) else "mixed/none")
            C = gm_explains(S[0], k[j], n)
            stats[(rel, cards, C is not None)] += 1
            if C is None: unexplained.append((g[0], g[j], rel, cards))
    print("groups:", len(groups), " group sizes:", dict(sizes))
    for key, v in sorted(stats.items(), key=lambda t: -t[1]):
        print("  graphs:", key[0], "| cards:", key[1], "| explained by one 4-set GM switching:", key[2], "->", v)
    print("unexplained examples:", unexplained[:10])
