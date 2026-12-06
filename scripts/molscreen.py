"""
Screening of molecular graph classes for the Seidel energy-deck problem.

For all graphs of a class and fixed order n (graph6 input) we compute SE(G), the deck
M_S(G) = sorted {SE(G-v)}, e_S(G) and the extreme local Seidel energies.  Equal decks are
detected on two shifted grids of mesh 1e-6 (genuinely equal decks always meet in one grid).
Inside every deck group we compare Seidel spectra exactly (integer power sums tr S^k,
2<=k<=n, odd ones sign-normalised, so cospectrality and anti-cospectrality are detected
together) and count two-graph classes up to complementation (nauty labelg).
"""
import sys, subprocess, numpy as np
from collections import defaultdict
from op3_class_search import decode, class_keys

def exact_key(S):
    n = S.shape[0]
    M = [[int(x) for x in row] for row in S]
    P = M
    ps = []
    for k in range(2, n + 1):
        P = [[sum(P[i][t] * M[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        ps.append(sum(P[i][i] for i in range(n)))
    odd = [i for i in range(len(ps)) if (i + 2) % 2 == 1]
    first = next((ps[i] for i in odd if ps[i] != 0), 1)
    if first < 0:
        for i in odd: ps[i] = -ps[i]
    return tuple(ps)

def float_data(lines, n, chunk=40000):
    N = len(lines)
    SE = np.empty(N); deck = np.empty((N, n)); locmin = np.empty(N); locmax = np.empty(N)
    for s in range(0, N, chunk):
        A = decode(lines[s:s + chunk], n)
        S = (1 - np.eye(n) - 2 * A).astype(float)
        se = np.abs(np.linalg.eigvalsh(S)).sum(1)
        d = np.empty((len(A), n))
        for v in range(n):
            keep = [u for u in range(n) if u != v]
            d[:, v] = np.abs(np.linalg.eigvalsh(S[:, keep][:, :, keep])).sum(1)
        loc = se[:, None] - d
        locmin[s:s + chunk] = loc.min(1); locmax[s:s + chunk] = loc.max(1)
        SE[s:s + chunk] = se; d.sort(1); deck[s:s + chunk] = d
    return SE, deck, locmin, locmax

def seidel(lines, idx, n):
    A = decode([lines[i] for i in idx], n)
    return 1 - np.eye(n, dtype=np.int64) - 2 * A

def analyse(lines, n, label):
    SE, deck, locmin, locmax = float_data(lines, n)
    eS = n * SE - deck.sum(1)
    res = dict(label=label, n=n, graphs=len(lines))
    groups = []
    for off in (0.0, 0.5):
        G = defaultdict(list)
        for i, row in enumerate(np.floor(deck * 1e6 + off).astype(np.int64)):
            G[row.tobytes()].append(i)
        groups.append(G)
    res['distinct_decks'] = min(len(groups[0]), len(groups[1]))
    counter, noneq, ex = [], 0, []
    seen = set()
    for G in groups:
        for idx in G.values():
            if len(idx) < 2: continue
            key = tuple(sorted(idx))
            if key in seen: continue
            seen.add(key)
            S = seidel(lines, idx, n)
            keys = [exact_key(S[t]) for t in range(len(idx))]
            # split into exactly-equal deck sub-groups (tolerance 1e-8)
            if len(set(keys)) > 1 and np.abs(deck[idx] - deck[idx[0]]).max() < 1e-8:
                counter.append([lines[i].decode() for i in idx])
            ck = class_keys(S)
            if len(set(ck)) > 1:
                noneq += 1
                if len(ex) < 3: ex.append([lines[i].decode() for i in idx])
    res['deck_groups_with_spectral_disagreement'] = counter
    res['deck_groups_with_>1_class'] = noneq
    res['examples'] = ex
    # e_S coincidences between graphs that are not cospectral/anti-cospectral
    order = np.argsort(eS); hits = []
    for a, b in zip(order[:-1], order[1:]):
        if abs(eS[a] - eS[b]) < 1e-9:
            S = seidel(lines, [a, b], n)
            if exact_key(S[0]) != exact_key(S[1]):
                hits.append((lines[a].decode(), lines[b].decode(), float(eS[a])))
    res['eS_coincidences_noncospectral'] = hits
    res['local_min'] = float(locmin.min()); res['local_max'] = float(locmax.max())
    res['bound_2sqrt'] = float(2 * np.sqrt(n - 1))
    return res

def generate(kind, n):
    if kind == "tree":     # chemical trees (alkane carbon skeletons): trees with max degree <= 4
        t = subprocess.run(["nauty-gentreeg", "-q", "-D4", str(n)], capture_output=True).stdout
        return subprocess.run(["nauty-copyg", "-gq"], input=t, capture_output=True).stdout.split()
    if kind == "subcubic": # connected graphs with max degree <= 3 (conjugated hydrocarbon skeletons)
        return subprocess.run(["nauty-geng", "-q", "-c", "-D3", str(n)], capture_output=True).stdout.split()
    raise ValueError(kind)

if __name__ == "__main__":
    kind = sys.argv[1]
    for n in range(int(sys.argv[2]), int(sys.argv[3]) + 1):
        r = analyse(generate(kind, n), n, kind)
        print(r, flush=True)
