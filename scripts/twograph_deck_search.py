#!/usr/bin/env python3
"""
Exhaustive search over all two-graphs of order n (designed for n = 12) for the Seidel
energy-deck problem:  does M_S(G) = {SE(G-v)} determine SE(G)?

Representatives.  Every switching class of order n contains G = H + K1 with H of order n-1
(nauty geng).  The descendants of G are D_u = G^{N(u)} - u (u in V); their isomorphism types
depend only on the two-graph.  We keep H iff H is the canonical descendant of its two-graph:
    (number of edges, canonical graph6)  is minimal among all descendants.
Edges of D_u are computed without building D_u:  e(D_u) = (C(n-1,2) - (S^3)_{uu}/2)/2.
Only descendants of minimal edge number are canonically labelled (nauty labelg), so the
expensive step is rare.  Exactly one H per two-graph survives; the survivors are counted
and checked against Mallows-Sloane (n = 12: 87 723 296 two-graphs).

For every survivor we store: two-graph key, key of the complementary two-graph, SE(G), the
sorted deck (n card energies), and a 64-bit hash of the Seidel spectrum up to sign
(integer power sums tr S^k, 2<=k<=n, odd ones sign-normalised).  Records are written to
B buckets according to the deck sum (records within 1e-7 of a bucket boundary go to both
neighbouring buckets), so equal decks always meet in some bucket.

Usage
  stage 1 (embarrassingly parallel; one job per shard):
      python3 twograph_deck_search.py stage1 N RES MOD OUTDIR
  stage 2 (after all shards are done):
      python3 twograph_deck_search.py stage2 N MOD OUTDIR
Environment: GENG, LABELG name the nauty binaries (default nauty-geng / nauty-labelg).
Disk: about 140 bytes per two-graph (about 12 GB for n = 12).
"""
import os, sys, subprocess, hashlib, numpy as np
from collections import defaultdict

GENG = os.environ.get("GENG", "nauty-geng")
LABELG = os.environ.get("LABELG", "nauty-labelg")
B = 64          # buckets
SCALE = 100.0   # bucket width 0.01 in the deck sum
CHUNK = 50000

def decode(lines, m):
    L = len(lines[0])
    raw = np.frombuffer(b"".join(lines), dtype=np.uint8).reshape(len(lines), L)[:, 1:] - 63
    bits = np.unpackbits(raw[..., None], axis=-1)[..., 2:].reshape(len(lines), -1)[:, : m * (m - 1) // 2]
    I, J = zip(*[(i, j) for j in range(m) for i in range(j)])
    A = np.zeros((len(lines), m, m), dtype=np.int64)
    A[:, I, J] = bits; A[:, J, I] = bits
    return A

def encode(A):
    N, m, _ = A.shape
    I, J = zip(*[(i, j) for j in range(m) for i in range(j)])
    bits = A[:, I, J].astype(np.uint8)
    pad = (-bits.shape[1]) % 6
    bits = np.concatenate([bits, np.zeros((N, pad), np.uint8)], 1).reshape(N, -1, 6)
    vals = (bits * np.array([32, 16, 8, 4, 2, 1], np.uint8)).sum(-1).astype(np.uint8) + 63
    arr = np.concatenate([np.full((N, 1), m + 63, np.uint8), vals], 1)
    return [bytes(r) for r in arr]

def canon(gs):
    if not gs: return []
    out = subprocess.run([LABELG, "-q"], input=b"\n".join(gs) + b"\n", capture_output=True).stdout.split()
    assert len(out) == len(gs)
    return out

def descendants_batch(S, ks, us):
    """adjacency matrices of the descendants D_u of the graphs ks (vectorised; ks, us arrays)"""
    n = S.shape[1]; J = len(ks)
    if J == 0: return np.zeros((0, n - 1, n - 1), np.int64)
    X = S[ks, us].copy(); X[np.arange(J), us] = 1
    Sp = S[ks] * X[:, :, None] * X[:, None, :]
    base = np.arange(n - 1)[None, :]
    keep = base + (base >= us[:, None])                    # all w != u
    Sp = Sp[np.arange(J)[:, None, None], keep[:, :, None], keep[:, None, :]]
    return ((1 - np.eye(n - 1, dtype=np.int64))[None] - Sp) // 2

def complement_keys(S, e):
    """key of the complementary two-graph for every graph in S (e = descendant edge counts)"""
    N, n, _ = S.shape; m = n - 1; tot = m * (m - 1) // 2
    ks, us = np.nonzero(e == e.max(1)[:, None])
    D = (1 - np.eye(m, dtype=np.int64))[None] - descendants_batch(S, ks, us)
    cs = canon(encode(D)); best = {}
    for k, c in zip(ks, cs):
        if k not in best or c < best[k]: best[k] = c
    return [b"%03d" % (tot - int(e[k].max())) + best[k] for k in range(N)]

def spec_hash(S):
    N, n, _ = S.shape
    P = S.copy(); ps = []
    for k in range(2, n + 1):
        P = np.matmul(P, S); ps.append(np.trace(P, axis1=1, axis2=2))
    ps = np.stack(ps, 1)
    odd = [t for t in range(ps.shape[1]) if (t + 2) % 2 == 1]
    o = ps[:, odd]; nz = o != 0
    first = np.where(nz.any(1), o[np.arange(N), nz.argmax(1)], 1)
    ps[:, odd] *= np.sign(first)[:, None]
    return np.array([int.from_bytes(hashlib.blake2b(r.tobytes(), digest_size=8).digest(), "little", signed=True) for r in ps], dtype=np.int64)

def stage1(n, res, mod, outdir):
    m = n - 1; tot = m * (m - 1) // 2
    os.makedirs(outdir, exist_ok=True)
    proc = subprocess.Popen([GENG, "-q", str(m), f"{res}/{mod}"], stdout=subprocess.PIPE)
    recs = defaultdict(list); nreps = 0; nkept = 0; nself = 0
    while True:
        lines = [l.rstrip(b"\n") for l in (proc.stdout.readline() for _ in range(CHUNK)) if l]
        if not lines: break
        N = len(lines); nreps += N
        A = np.zeros((N, n, n), np.int64); A[:, :m, :m] = decode(lines, m)
        S = 1 - np.eye(n, dtype=np.int64) - 2 * A
        d3 = np.einsum('kij,kji->ki', np.matmul(S, S), S)
        e = (tot - d3 // 2) // 2                               # edges of D_u
        assert (e[:, n - 1] == A.sum((1, 2)) // 2).all()
        # canonical labelling of the minimal-edge descendants of the candidates
        ks, us = np.nonzero((e == e.min(1)[:, None]) & (e[:, n - 1] == e.min(1))[:, None])
        cs = canon(encode(descendants_batch(S, ks, us))) if len(ks) else []
        best, own = {}, {}
        for k, u, c in zip(ks, us, cs):
            if k not in best or c < best[k]: best[k] = c
            if u == n - 1: own[k] = c
        keep = [k for k in own if own[k] == best[k]]
        if not keep: continue
        keep = np.array(sorted(keep)); nkept += len(keep)
        Sk = S[keep]; ek = e[keep]
        ckey = [b"%03d" % int(ek[i].min()) + best[k] for i, k in enumerate(keep)]
        pkey = complement_keys(Sk, ek)
        nself += sum(a == b for a, b in zip(ckey, pkey))
        Sf = Sk.astype(float)
        SE = np.abs(np.linalg.eigvalsh(Sf)).sum(1)
        deck = np.empty((len(keep), n))
        for v in range(n):
            kk = [w for w in range(n) if w != v]
            deck[:, v] = np.abs(np.linalg.eigvalsh(Sf[:, kk][:, :, kk])).sum(1)
        deck.sort(1)
        sh = spec_hash(Sk)
        s = deck.sum(1) * SCALE; b0 = np.floor(s).astype(np.int64)
        for i in range(len(keep)):
            bs = {b0[i]}
            if s[i] - b0[i] < 1e-5: bs.add(b0[i] - 1)
            if b0[i] + 1 - s[i] < 1e-5: bs.add(b0[i] + 1)
            for bb in bs:
                recs[int(bb) % B].append((ckey[i], pkey[i], SE[i], deck[i], sh[i], bb == b0[i], lines[keep[i]]))
    for bb, R in recs.items():
        np.savez(os.path.join(outdir, f"shard{res:05d}_bucket{bb:03d}.npz"),
                 ckey=np.array([r[0] for r in R]), pkey=np.array([r[1] for r in R]),
                 SE=np.array([r[2] for r in R]), deck=np.array([r[3] for r in R]),
                 sh=np.array([r[4] for r in R]), primary=np.array([r[5] for r in R]),
                 g6=np.array([r[6] for r in R]))
    with open(os.path.join(outdir, f"shard{res:05d}.done"), "w") as f:
        f.write(f"{nreps} {nkept} {nself}\n")
    print(f"shard {res}/{mod}: representatives {nreps}, two-graphs {nkept}, self-complementary {nself}", flush=True)

def stage2(n, mod, outdir):
    reps = kept = selfc = 0
    for r in range(mod):
        a, b, c = map(int, open(os.path.join(outdir, f"shard{r:05d}.done")).read().split())
        reps += a; kept += b; selfc += c
    pairs = (kept + selfc) // 2
    print(f"n={n}: representatives H+K1: {reps}; two-graphs: {kept}; self-complementary: {selfc}; "
          f"two-graphs up to complementation: {pairs}")
    groups_seen = set(); extra = 0; noneq = []; counter = []; spec_hashes = []
    for bb in range(B):
        files = [os.path.join(outdir, f) for f in os.listdir(outdir) if f.endswith(f"_bucket{bb:03d}.npz")]
        if not files: continue
        Z = [np.load(f) for f in files]
        ck = np.concatenate([z["ckey"] for z in Z]); pk = np.concatenate([z["pkey"] for z in Z])
        deck = np.concatenate([z["deck"] for z in Z]); SE = np.concatenate([z["SE"] for z in Z])
        sh = np.concatenate([z["sh"] for z in Z]); g6 = np.concatenate([z["g6"] for z in Z])
        pair = np.where(ck < pk, ck, pk)
        prim = np.concatenate([z["primary"] for z in Z])
        spec_hashes.append(sh[prim])
        for off in (0.0, 0.5):
            G = defaultdict(list)
            for i, row in enumerate(np.floor(deck * 1e6 + off).astype(np.int64)):
                G[row.tobytes()].append(i)
            for idx in G.values():
                ps = sorted(set(pair[idx]))
                if len(ps) < 2: continue
                key = tuple(ps)
                if key in groups_seen: continue
                groups_seen.add(key)
                if np.abs(deck[idx] - deck[idx[0]]).max() > 1e-8: continue
                extra += len(ps) - 1
                rep = {p: g6[[i for i in idx if pair[i] == p][0]].decode() for p in ps}
                spec = {p: int(sh[[i for i in idx if pair[i] == p][0]]) for p in ps}
                se = {p: float(SE[[i for i in idx if pair[i] == p][0]]) for p in ps}
                noneq.append((list(rep.values()), len(set(spec.values())) == 1, list(se.values())))
                if len(set(spec.values())) > 1:
                    counter.append((list(rep.values()), list(se.values())))
    print(f"distinct Seidel spectra up to sign (64-bit hashes): {len(np.unique(np.concatenate(spec_hashes)))}")
    print(f"distinct energy decks: {pairs - extra}")
    print(f"deck groups containing >1 two-graph (up to complementation): {len(noneq)}")
    print(f"   ... of which the Seidel spectra (up to sign) differ: {len(counter)}  <-- candidate counterexamples")
    with open(os.path.join(outdir, "noneq_groups.txt"), "w") as f:
        for reps_, samespec, se in noneq:
            f.write(" ".join(reps_) + f"  same_spectrum_up_to_sign={samespec}  SE={se}\n")
    with open(os.path.join(outdir, "candidate_counterexamples.txt"), "w") as f:
        for reps_, se in counter:
            f.write(" ".join(reps_) + f"  SE={se}\n")
    print("lists written to noneq_groups.txt and candidate_counterexamples.txt (H in graph6; G = H + K1)")

if __name__ == "__main__":
    if sys.argv[1] == "stage1":
        stage1(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
    elif sys.argv[1] == "stage2":
        stage2(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
