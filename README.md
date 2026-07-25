# Vertex-Deleted Seidel Spectra and Aggregate Local Seidel Energy

This repository contains the SageMath scripts used for the computational sweeps in the paper *"Vertex-Deleted Seidel Spectra and Aggregate Local Seidel Energy"*. 

The scripts are designed to investigate whether the equality of aggregate local Seidel energies implies the equality of global Seidel energies (Open Problem 3). We provide two distinct search methodologies: an exact exhaustive search for small graphs and a high-precision randomized sweep for larger graphs.

## Prerequisites
- [SageMath](https://www.sagemath.org/) (Version 9.0 or higher is recommended)

## Files in this Repository

### 1. `exhaustive_search.sage`
This script performs a complete, exact-arithmetic sweep of all non-isomorphic graphs up to a given order $n$. 
- **Graph Generation:** It utilizes the `nauty_geng` generator integrated within SageMath to efficiently produce exhaustive lists of non-isomorphic graphs.
- **Precision:** To avoid algebraic identity testing lock-ups when checking characteristic polynomial roots in `QQbar`, the algorithm employs a highly optimized two-stage filtering process. It first uses floating-point approximations (`RDF`) and subsequently verifies potential aliases using 100-digit precision string mappings of exact algebraic values.
- **Citation:** The exhaustive generation relies on nauty/Traces. If you use this script, please cite: 
  > B. D. McKay and A. Piperno, "Practical graph isomorphism, II", *Journal of Symbolic Computation*, 60 (2014), pp. 94-112.

### 2. `randomized_search.sage`
This script executes Monte Carlo simulations for larger graphs (e.g., $10 \le n \le 56$).
- **Graph Model:** Uses the Erdős-Rényi random graph model $G(n, p)$.
- **Edge Probability:** To maximize topological diversity, the edge probability $p$ is uniformly sampled from the interval $[0.2, 0.8]$ for each iteration.
- **Randomness:** No fixed random seed is applied; the script relies on system-generated entropy to prevent structural bias.

## How to Run
You can run these scripts directly from your terminal using SageMath:
```bash
sage exhaustive_search.sage
sage randomized_search.sage
