import itertools
import time
from collections import defaultdict

def fast_multiset_and_energy(G):
    """
    Stage 1 Filter: Calculates the multiset of vertex-deleted Seidel energies 
    and global Seidel energy using fast floating-point arithmetic (RDF).
    """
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
    """
    Stage 2 Verification: Calculates exact algebraic values using QQbar.
    Returns 100-digit string representations to safely group algebraic 
    numbers in dictionaries without triggering infinite loops in equality testing.
    """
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

def ultimate_exhaustive_search(min_n=8, max_n=9, connected_only=False):
    print("=========================================================")
    print(f" ULTIMATE EXHAUSTIVE SWEEP ({min_n} <= n <= {max_n}) ")
    if connected_only:
        print(" (Scanning Connected Graphs Only)")
    else:
        print(" (Scanning All Non-Isomorphic Graphs via nauty)")
    print("=========================================================\n")
    
    for n in range(min_n, max_n + 1):
        t_start_total = time.time()
        
        geng_args = f"-c {n}" if connected_only else f"{n}"
        graph_generator = graphs.nauty_geng(geng_args)
        
        print(f">>> Scanning search space for n={n}...")
        multiset_dict = defaultdict(list)
        
        # --- STAGE 1: Fast RDF Filtering ---
        print("    [STAGE 1] Initiating fast RDF filtering...")
        t_stage1 = time.time()
        
        for i, G in enumerate(graph_generator):
            fast_gE, fast_multi = fast_multiset_and_energy(G)
            multiset_dict[fast_multi].append(G)
            
            if (i + 1) % 5000 == 0:
                elapsed_lap = time.time() - t_stage1
                print(f"        -> {i + 1} graphs filtered. (Elapsed time: {elapsed_lap:.3f} s)")
                
        print(f"    [STAGE 1 COMPLETE] Total filtering time: {time.time() - t_start_total:.3f} s\n")
        
        # --- STAGE 2: Exact Algebraic Verification (QQbar) ---
        suspicious_multisets = {k: v for k, v in multiset_dict.items() if len(v) > 1}
        total_suspicious = len(suspicious_multisets)
        
        print(f"    [STAGE 2] Investigating {total_suspicious} potential alias pools...")
        
        found_any = False
        current_ms = 0
        
        for multi_float, g_list in suspicious_multisets.items():
            current_ms += 1
            t_ms_start = time.time()
            exact_dict = defaultdict(list)
            
            for G in g_list:
                safe_gE, safe_multi, raw_gE = exact_multiset_and_energy_safe(G)
                exact_dict[safe_multi].append((G, safe_gE, raw_gE))
                
            for safe_multi_key, exact_elements in exact_dict.items():
                if len(exact_elements) > 1:
                    for (G1, s_gE1, r_gE1), (G2, s_gE2, r_gE2) in itertools.combinations(exact_elements, 2):
                        if not G1.is_isomorphic(G2):
                            if s_gE1 != s_gE2:
                                print(f"\n!!! COUNTEREXAMPLE FOUND (n={n}) !!!")
                                print(f"    G1 (Graph6): {G1.graph6_string()}")
                                print(f"    G2 (Graph6): {G2.graph6_string()}")
                                print(f"    Exact Global Energy G1 : {r_gE1}")
                                print(f"    Exact Global Energy G2 : {r_gE2}")
                                found_any = True
            
            t_ms_elapsed = time.time() - t_ms_start
            if t_ms_elapsed > 0.5: # Only print if the exact calculation took notable time
                print(f"        -> Alias pool {current_ms}/{total_suspicious} verified ({len(g_list)} graphs). Time: {t_ms_elapsed:.3f} s")
        
        t_end_total = time.time()
        elapsed_total = t_end_total - t_start_total
        
        if not found_any:
            print(f"\n    --> RESULT: No reconstruction counterexamples found for n={n} outside exact spectral constraints.")
        print(f"    --> TOTAL SWEEP TIME FOR n={n}: {int(elapsed_total//60)} m {elapsed_total%60:.3f} s\n")

if __name__ == "__main__":
    # Execute the exhaustive search (Adjust ranges as needed for verification)
    ultimate_exhaustive_search(min_n=8, max_n=10, connected_only=False)
