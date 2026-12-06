import itertools, numpy as np
from op3_class_search import class_keys
from analyze_noneq import seidel_from_h
def gm_moves(S1, n, sizes=(4, 6)):
    res = []
    for k in sizes:
        for C in itertools.combinations(range(n), k):
            out = [w for w in range(n) if w not in C]
            for signs in itertools.product((1, -1), repeat=k - 1):
                d = np.ones(n, np.int64); d[list(C)] = (1,) + signs
                S = S1 * d[:, None] * d[None, :]
                if not np.all(np.isin(S[np.ix_(out, list(C))].sum(1), (0, k, -k))): continue
                if len(set(S[np.ix_(C, C)].sum(1).tolist())) != 1: continue
                Q = np.eye(n); Q[np.ix_(C, C)] = (2.0 / k) * np.ones((k, k)) - np.eye(k)
                Sp = Q @ S @ Q; Si = np.rint(Sp).astype(np.int64)
                if np.abs(Sp - Si).max() > 1e-9: continue
                res.append(((k, C), Si))
    return res
n = 12
for a, b in [('JCQbRNW\\}v_', 'J?B@fAon?z_'), ('J?b@bbcydV_', 'J?`afAYta^_'), ('J?B@dROS}u?', 'J?B@dR_S~U?'), ('J?`adMYitn_', 'JCOedZglfp_')]:
    S1, S2 = seidel_from_h(a, n), seidel_from_h(b, n)
    k1, k2 = class_keys(np.array([S1, S2]))
    m1 = gm_moves(S1, n)
    keys1 = class_keys(np.array([s for _, s in m1])) if m1 else []
    seen = {}
    for (mv, s), kk in zip(m1, keys1):
        if kk != k1 and kk not in seen: seen[kk] = (mv, s)
    found = None
    for kk, (mv, s) in seen.items():
        m2 = gm_moves(s, n)
        if not m2: continue
        keys2 = class_keys(np.array([t for _, t in m2]))
        for (mv2, _), kk2 in zip(m2, keys2):
            if kk2 == k2: found = (mv, mv2); break
        if found: break
    print(a, b, "GM moves from G1:", len(m1), "distinct new classes:", len(seen), "two-step path:", found, flush=True)
