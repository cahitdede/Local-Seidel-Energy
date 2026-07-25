import random
import time
import itertools
from collections import defaultdict

def fast_multiset_and_energy(G):
    """Calculates multisets using RDF for rapid randomized filtering."""
    n = G.order()
    A = G.adjacency_matrix().change_ring(RDF)
    J = ones_matrix(RDF, n, n)
    I = identity_matrix(RDF, n)
    S = J - I - 2*A
    
    glob_E = sum(abs(ev) for ev in S.eigenvalues())
    sub_E_list = []
    for v in range(n):
        S_sub = S.delete_rows([v]).delete_columns([v])
        sub_E = sum(abs(ev) for ev in S_sub.eigenvalues())
        sub_E_list.append(round(sub_E, 5))
        
    return round(glob_E, 5), tuple(sorted(sub_E_list))

def exact_multiset_and_energy_safe(G):
    """Calculates exact multisets using QQbar to verify anomalies."""
    n = G.order()
    S = ones_matrix(ZZ, n, n) - identity_matrix(ZZ, n) - 2*G.adjacency_matrix()
    
    roots_glob = S.charpoly().roots(ring=QQbar, multiplicities=True)
    glob_E_qqbar = sum(abs(r) * m for r, m in roots_glob)
    
    sub_E_list = []
    for v in range(n):
        S_sub = S.delete_rows([v]).delete_columns([v])
        roots_sub = S_sub.charpoly().roots(ring=QQbar, multiplicities=True)
        sub_E_list.append(sum(abs(r) * m for r, m in roots_sub))
        
    safe_glob_E = str(glob_E_qqbar.n(digits=100))
    sorted_sub_qqbar = sorted(sub_E_list, key=lambda x: x.n())
    safe_multi = tuple(str(x.n(digits=100)) for x in sorted_sub_qqbar)
    
    return safe_glob_E, safe_multi, glob_E_qqbar

def randomized_multiset_search(min_n=10, max_n=56, iterations_per_n=10000):
    print("=========================================================")
    print(f" RANDOMIZED MULTISET SWEEP ({min_n} <= n <= {max_n}) ")
    print(" Model: G(n, p) where p ~ U(0.2, 0.8)")
    print("=========================================================\n")
    
    # System time inherently seeds the random generator, avoiding structural bias.
    
    for n in range(min_n, max_n + 1):
        print(f">>> Running {iterations_per_n} iterations for order n={n}...")
        multiset_dict = defaultdict(list)
        start_time = time.time()
        
        for i in range(iterations_per_n):
            # Sample edge probability uniformly from [0.2, 0.8] to maximize diversity
            p = random.uniform(0.2, 0.8)
            G = graphs.RandomGNP(n, p)
            
            fast_gE, fast_multi = fast_multiset_and_energy(G)
            
            # Real-time anomaly detection (Stage 1)
            if fast_multi in multiset_dict:
                for G_prev in multiset_dict[fast_multi]:
                    if not G.is_isomorphic(G_prev):
                        # Trigger exact algebraic verification (Stage 2)
                        s_gE1, s_m1, r_gE1 = exact_multiset_and_energy_safe(G_prev)
                        s_gE2, s_m2, r_gE2 = exact_multiset_and_energy_safe(G)
                        
                        if s_m1 == s_m2:
                            if s_gE1 != s_gE2:
                                print(f"\n!!! COUNTEREXAMPLE FOUND (n={n}) !!!")
                                print(f"    Iteration: {i+1}, Edge Probability (p): {p:.3f}")
                                print(f"    G1 (Graph6): {G_prev.graph6_string()}")
                                print(f"    G2 (Graph6): {G.graph6_string()}")
                                print(f"    Exact Global Energy G1 : {r_gE1}")
                                print(f"    Exact Global Energy G2 : {r_gE2}")
                                return
                            
            multiset_dict[fast_multi].append(G)
            
            if (i + 1) % 2500 == 0:
                elapsed = time.time() - start_time
                print(f"    -> {i + 1} graphs tested for n={n}. (Elapsed: {elapsed:.2f} s)")
                
        print(f"    [COMPLETE] No anomalies detected for n={n} across {iterations_per_n} random graphs.\n")

if __name__ == "__main__":
    # For demonstration, runs n=10 to n=12. Extend to n=56 for the full paper scope.
    randomized_multiset_search(min_n=10, max_n=12, iterations_per_n=10000)
