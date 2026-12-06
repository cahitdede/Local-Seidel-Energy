import itertools, numpy as np, ast, sys
from collections import Counter
from op3_class_search import class_keys
from analyze_noneq import seidel_from_h, psums, flip, card_ps
def gm_any(S1, key2, n, sizes=(4, 6, 8)):
    for k in sizes:
        m = k // 2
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
                if class_keys(Si[None])[0] == key2: return k, C
    return None
pairs = [('JCQbRNW\\}v_', 'J?B@fAon?z_'), ('J?`DT`qjQ|?', 'J?`DbP[[\\]?'), ('J?b@bbcydV_', 'J?`afAYta^_'), ('JCQv@rKX\\V?', 'J?ovDp[ZRf?'), ('JCp`fPUjdj?', 'JCQv@rK\\eu?'), ('J?`beaklQ~?', 'J?`e`rkfeY_'), ('J?B@dROS}u?', 'J?B@dR_S~U?'), ('J?bBD`e|@m_', 'J?bBD`e|Fb_'), ('JCQ`e`l[vk_', 'J?B@`YXyBy_'), ('J?`adMYitn_', 'JCOedZglfp_')]
n = 12
for a, b in pairs:
    S1, S2 = seidel_from_h(a, n), seidel_from_h(b, n)
    k2 = class_keys(S2[None])[0]
    sym = psums(S1) == flip(psums(S1))
    c1 = card_ps(S1); c2 = card_ps(S2)
    # per-card matching: each card of G2 cos or anti to a distinct card of G1 (greedy multiset check)
    pool = Counter(c1); ok = True
    for c in c2:
        if pool[c] > 0: pool[c] -= 1
        elif pool[flip(c)] > 0: pool[flip(c)] -= 1
        else: ok = False
    print(a, b, "symmetric spectrum:", sym, "| cards matched cos/anti per card:", ok, "| GM(4,6,8):", gm_any(S1, k2, n), flush=True)
