"""
Open Problem 3, class-level check.

For every two-graph on n vertices (up to complementation) we compute the multiset
M_S(G) = {SE(G-v)} and test whether two different classes share the same multiset.
Representatives: G = H + K1, H over all graphs on n-1 vertices (nauty-geng).
Class key (switching + complementation invariant):
  * n odd : canonical form (nauty-labelg) of the unique Eulerian graph in the switching
            class, minimised with that of its complement;
  * n even: minimum canonical form over all 2n descendants (switch so that v is isolated,
            delete v), for S and -S.
Deck energies are rounded on two offset grids, so truly equal decks always meet in at
least one grid. Also records min/max local Seidel energy over all graphs of order n.
"""
import os, sys, subprocess, numpy as np

GENG = os.environ.get("GENG", "nauty-geng")      # plain "geng" on most non-Debian installs
LABELG = os.environ.get("LABELG", "nauty-labelg")
from collections import defaultdict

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
    out = subprocess.run([LABELG, "-q"], input=b"\n".join(gs) + b"\n",
                         capture_output=True).stdout.split()
    assert len(out) == len(gs)
    return out

def class_keys(S):
    N, n, _ = S.shape
    eye = np.eye(n, dtype=np.int64)
    if n % 2 == 1:
        A = (1 - eye - S) // 2
        d = np.where(A.sum(2) % 2 == 1, -1, 1)
        SE_ = S * d[:, :, None] * d[:, None, :]
        AE = (1 - eye - SE_) // 2
        assert (AE.sum(2) % 2 == 0).all()
        c = canon(encode(AE) + encode(1 - eye - AE))
        return [min(c[k], c[N + k]) for k in range(N)]
    m = n - 1
    gs = []
    for sgn in (1, -1):
        T = sgn * S
        for v in range(n):
            dv = T[:, v, :].copy(); dv[:, v] = 1
            Sw = T * dv[:, :, None] * dv[:, None, :]
            keep = [u for u in range(n) if u != v]
            gs += encode(((1 - np.eye(m, dtype=np.int64)) - Sw[:, keep][:, :, keep]) // 2)
    c = np.array(canon(gs), dtype=object).reshape(2 * n, N)
    return [min(c[:, k]) for k in range(N)]

def main(n, chunk=100000):
    m = n - 1
    proc = subprocess.Popen([GENG, "-q", str(m)], stdout=subprocess.PIPE)
    classes = {}
    total, loc_min, loc_max = 0, np.inf, -np.inf
    while True:
        lines = [l.rstrip(b"\n") for l in (proc.stdout.readline() for _ in range(chunk)) if l]
        if not lines:
            break
        N = len(lines); total += N
        A = np.zeros((N, n, n), np.int64); A[:, :m, :m] = decode(lines, m)
        S = 1 - np.eye(n, dtype=np.int64) - 2 * A
        Sf = S.astype(float)
        SE = np.abs(np.linalg.eigvalsh(Sf)).sum(1)
        deck = np.empty((N, n))
        for v in range(n):
            keep = [u for u in range(n) if u != v]
            deck[:, v] = np.abs(np.linalg.eigvalsh(Sf[:, keep][:, :, keep])).sum(1)
        loc = SE[:, None] - deck
        loc_min = min(loc_min, loc.min()); loc_max = max(loc_max, loc.max())
        deck.sort(1)
        g0 = np.floor(deck * 1e6).astype(np.int64)
        g1 = np.floor(deck * 1e6 + 0.5).astype(np.int64)
        keys = class_keys(S)
        for k in range(N):
            if keys[k] not in classes:
                classes[keys[k]] = (g0[k].tobytes(), g1[k].tobytes(), SE[k], lines[k])
        print(f"  ... {total} reps, {len(classes)} classes", file=sys.stderr, flush=True)
    print(f"n={n}: representatives={total}, two-graphs up to complementation={len(classes)}")
    print(f"  local Seidel energy over all graphs of order {n}: min={loc_min:.10f}, "
          f"max={loc_max:.10f}, 2*sqrt(n-1)={2*np.sqrt(n-1):.10f}")
    for g in (0, 1):
        by = defaultdict(list)
        for key, val in classes.items():
            by[val[g]].append(key)
        shared = [v for v in by.values() if len(v) > 1]
        print(f"  grid {g}: distinct energy decks={len(by)}, decks shared by >1 class={len(shared)}")
        for v in shared[:3]:
            for key in v:
                _, _, se, h = classes[key]
                print(f"     H={h.decode()} (G=H+K1) SE={se:.9f}")

if __name__ == "__main__":
    # usage: python3 op3_class_search.py n      (n = order of G, e.g. 5..11)
    main(int(sys.argv[1]))
