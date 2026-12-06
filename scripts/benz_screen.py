import sys, numpy as np, networkx as nx
from collections import defaultdict
from benzenoids import polyhexes, skeleton
from molscreen import analyse

def benzenoid_graphs(hmax):
    P = polyhexes(hmax); byn = defaultdict(list)
    for h in range(1, hmax + 1):
        for cells in P[h]:
            n, edges, holes = skeleton(cells)
            if holes: continue
            G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
            byn[n].append((h, nx.to_graph6_bytes(G, header=False).strip()))
    return byn

if __name__ == "__main__":
    hmax = int(sys.argv[1])
    byn = benzenoid_graphs(hmax)
    for n in sorted(byn):
        lines = [g for _, g in byn[n]]
        hs = sorted({h for h, _ in byn[n]})
        r = analyse(lines, n, "benzenoid")
        r['h_values'] = hs
        print(r, flush=True)
