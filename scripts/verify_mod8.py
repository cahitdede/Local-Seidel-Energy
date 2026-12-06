# Check GKMS Thm 3.5: det S = det(J-2A-I) == (-1)^n (1-n) + 4 e n (mod 8), for all graphs n<=9,
# and the card argument: sum_v tr S(G-v)^3 = (n-3) tr S(G)^3 ; |Omega| == e (mod 2) for odd n.
import subprocess, numpy as np
from op3_class_search import decode
bad = 0
for n in range(2, 10):
    lines = subprocess.run(["nauty-geng", "-q", str(n)], capture_output=True).stdout.split()
    A = decode(lines, n)
    S = 1 - np.eye(n, dtype=np.int64) - 2 * A
    det = np.rint(np.linalg.det(S.astype(float))).astype(np.int64)
    e = A.sum((1, 2)) // 2
    pred = ((-1) ** n * (1 - n) + 4 * e * n)
    b1 = int(((det - pred) % 8 != 0).sum())
    t3 = np.einsum('kij,kjl,kli->k', S, S, S)
    cards = sum(np.einsum('kij,kjl,kli->k', *(3 * [S[:, [u for u in range(n) if u != v]][:, :, [u for u in range(n) if u != v]]])) for v in range(n))
    b2 = int((cards != (n - 3) * t3).sum()) if n >= 4 else 0
    from math import comb
    Om = (comb(n, 3) - t3 // 6) // 2
    b3 = int(((Om - e) % 2 != 0).sum()) if n % 2 == 1 else 0
    print(f"n={n}: graphs={len(lines)}  mod8 violations={b1}  card-trace violations={b2}  |Omega|-e parity violations (odd n)={b3}")
    bad += b1 + b2 + b3
print("ALL OK" if bad == 0 else "PROBLEM")
