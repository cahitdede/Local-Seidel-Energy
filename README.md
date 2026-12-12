# Local Seidel Energy: scripts and data

This repository contains the code and data for the paper

> C. Dede, [*Reconstructing the Seidel energy from vertex-deleted subgraphs: theory and an exhaustive search over two-graphs*](manuscript.pdf) (submitted 2026),
> with [*Supplementary Materials*](upplementary_Materials.pdf)

The local Seidel energy of a vertex is SE_G(v) = SE(G) − SE(G − v), and the energy deck of G is the multiset {SE(G − v) : v ∈ V(G)}.
The scripts check whether the energy deck determines the Seidel energy, by an exhaustive search over all two-graphs of order n ≤ 12,
by screening alkane skeletons, conjugated skeletons and benzenoids, and by comparing local Seidel energies with Hückel local π-electron energies.

## Requirements

* Python 3 with NumPy, SciPy, SymPy, mpmath and NetworkX
* nauty (`geng`, `gentreeg`, `copyg`, `labelg`)

On Debian/Ubuntu (`apt install nauty`) the nauty programs are called `nauty-geng`, `nauty-labelg`, and so on.
On other systems set `GENG=geng LABELG=labelg` (for `twograph_deck_search.py` and `op3_class_search.py`) and edit the program names in `molscreen.py`.

## Folder `scripts/`

| Script | Purpose |
|---|---|
| `twograph_deck_search.py` | Exhaustive energy-deck search over all two-graphs of order n (one representative per two-graph). Stage 1 runs in independent shards, stage 2 merges them. |
| `run_n12.sh` | Driver for n = 12 (restartable; `MOD` shards, `P` parallel workers). About 5 core-hours and 15 GB of temporary disk space. |
| `op3_class_search.py` | Search for n ≤ 11 (two-graph keys up to complementation); also provides the functions `decode` and `class_keys`. |
| `analyze_noneq.py` | Analyses the shared energy decks listed in `noneq_groups.txt`: exact spectral relation, card matching, Godsil–McKay switching on 4-sets (Lemma 5). |
| `gm_larger_sets.py`, `gm_two_steps.py` | Godsil–McKay switching on 6- and 8-sets and two consecutive switchings, for the order-12 pairs not related by one switching on a 4-set. |
| `molscreen.py` | Energy decks of alkane skeletons (`tree`) and conjugated skeletons (`subcubic`), e.g. `python3 molscreen.py tree 4 20`. |
| `benzenoids.py`, `benz_screen.py` | Enumeration of polyhexes and benzenoids and their energy decks, e.g. `python3 benz_screen.py 9`. |
| `pah_local.py` | Local Seidel and Hückel energies of polycyclic aromatic hydrocarbons; statistics for benzenoid isomers. |
| `verify_es.py` | Recomputes pairs with close values of e_S with 60 significant digits. |
| `verify_mod8.py` | Checks det S ≡ (−1)^n (1 − n) + 4n·\|E\| (mod 8) and Eqs. (5)–(6) of the paper for all graphs with n ≤ 9. |

## Folder `data/`

| File | Content |
|---|---|
| `n11_shared_pairs.txt` | The 18 pairs of non-equivalent graphs of order 11 with the same energy deck (Supplementary Table S1). |
| `n12_noneq_groups.txt` | The 1 321 shared energy decks of order 12. One line per deck: the graphs H (graph6 format, G = H + K1) of the 2 or 3 classes with this deck, a flag stating that their Seidel spectra agree up to sign, and their Seidel energies. |
| `n12_pairs_tableS3.txt` | The 10 pairs of order 12 that are not related by one Godsil–McKay switching on 4 vertices (Supplementary Table S3). |

Two graphs are *equivalent* if one is switching equivalent to the other or to its complement; the equivalence classes are the two-graphs up to complementation.
An energy deck is *shared* if it is the energy deck of graphs from at least two different classes.

## Reproducing the order-12 search

On a machine with 8 cores:

    cd scripts
    MOD=256 P=8 OUT=n12 sh run_n12.sh
    cat n12/summary.txt
    python3 analyze_noneq.py 12 n12/noneq_groups.txt

The intermediate shard files (about 13 GB) are not stored in this repository; `run_n12.sh` regenerates them.
Expected results for n = 12: 87 723 296 two-graphs (25 112 self-complementary), 43 874 204 classes,
35 694 648 Seidel spectra up to sign, 43 872 879 energy decks, 1 321 shared energy decks,
and 0 shared decks whose classes have different Seidel spectra up to sign.

## Earlier SageMath scripts

`exhaustive_search.sage` and `randomized_search.sage` (in the root folder) are the SageMath scripts of an earlier version of this work.
`exhaustive_search.sage` compares energy decks and Seidel energies of all graphs up to a given order;
`randomized_search.sage` does the same for Erdős–Rényi random graphs G(n, p), 10 ≤ n ≤ 56, with p uniform in [0.2, 0.8].
Run them with `sage exhaustive_search.sage` and `sage randomized_search.sage`.

## Citation

If you use these scripts, please cite the paper above. The graph generation relies on nauty:
B. D. McKay and A. Piperno, Practical graph isomorphism, II, *J. Symbolic Comput.* 60 (2014) 94–112.
