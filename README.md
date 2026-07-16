# Code and Data for Network Percolation and Generalized-Edge Closure Analysis

This repository contains MATLAB code and network data used to compute
simulation-based and theoretical site-percolation thresholds, as well as
generalized-edge closure coefficients (GECCs), for both synthetic and empirical
networks.

The main quantities computed by the scripts are:

- \(q_c^{\mathrm{sim}}\): critical point estimated from direct site-percolation simulations;
- \(q_c^{(\mathrm{tree})}\): tree-like theoretical approximation;
- \(q_c^{(1)}\): first-order local-structure approximation;
- \(q_c^{(2)}\): second-order local-structure approximation;
- \(\mathrm{GECC}^{(1)}\): first-order generalized-edge closure coefficient;
- \(\mathrm{GECC}^{(2)}\): second-order generalized-edge closure coefficient.

---

## Repository contents

### GECC estimation

| File | Purpose | Output quantity |
|---|---|---|
| `edge_fengbi_sampling_S1uv.m` | Estimates the first-order generalized-edge closure coefficient by randomly sampling node pairs satisfying \(v \in S_1(u)\). | \(\mathrm{GECC}^{(1)}\) |
| `edge_fengbi_sampling_S2uv.m` | Estimates the second-order generalized-edge closure coefficient by randomly sampling node pairs satisfying \(v \in S_2(u)\). | \(\mathrm{GECC}^{(2)}\) |

Here, \(S_1(u)\) and \(S_2(u)\) denote the first- and second-order local node
sets around node \(u\), respectively. For each sampled pair \((u,v)\), the code
computes the overlap \(S_n(u)\cap S_n(v)\), enumerates node pairs within this
overlap, and estimates the fraction of internal node pairs whose induced
generalized-edge overlaps differ from the original overlap. The sample mean is
reported as the corresponding GECC estimate.

---

### Percolation-threshold calculations

| File | Purpose | Output quantity |
|---|---|---|
| `simu_yigan.m` | Performs independent site-percolation simulations and estimates the critical point from the susceptibility peak. | \(q_c^{\mathrm{sim}}\) |
| `q_junheng_tree_yijie.m` | Computes the tree-like and first-order theoretical approximations. | \(q_c^{(\mathrm{tree})}\), \(q_c^{(1)}\) |
| `q_junheng_vx.m` | Computes the second-order theoretical approximation. | \(q_c^{(2)}\) |

The simulation script estimates the susceptibility as

\[
\chi =
\frac{\sum_{s\neq s_{\max}} s^2 n_s}
{\sum_{s\neq s_{\max}} s n_s},
\]

where the largest connected component is excluded. The simulated threshold
\(q_c^{\mathrm{sim}}\) is identified as the value of \(q\) at which the mean
susceptibility is maximal.

---

### Plotting scripts

| File | Purpose |
|---|---|
| `image_shengcheng.m` | Generates figures for synthetic networks. |
| `image_real.m` | Generates figures for empirical networks. |

These scripts combine the computed values of \(q_c^{\mathrm{sim}}\),
\(q_c^{(\mathrm{tree})}\), \(q_c^{(1)}\), \(q_c^{(2)}\),
\(\mathrm{GECC}^{(1)}\), and \(\mathrm{GECC}^{(2)}\) to produce the comparison
figures.

---

## Network data

The repository includes the following empirical network datasets:

| File | Network |
|---|---|
| `facebook.txt` | Facebook social network |
| `github.txt` | GitHub social coding network |
| `p2p-Gnutella25.txt` | Gnutella peer-to-peer network |
| `Email-Enron.txt` | Enron email communication network |

Each network is provided as an edge list with two columns. Lines beginning with
`#` are treated as comments when present. During preprocessing, the scripts
remove self-loops, remap node labels to consecutive integers, symmetrize the
edge list, remove duplicate edges, and analyze the resulting undirected simple
graph.

---

## Requirements

The code was written for MATLAB and uses standard graph functions such as
`graph`, `degree`, `neighbors`, `conncomp`, and `simplify`.

Recommended environment:

- MATLAB R2021a or later;
- Parallel Computing Toolbox for scripts using `parfor`;
- Sufficient memory for storing local neighborhoods of large networks.

The number of parallel workers can be adjusted using the parameter
`numWorkers` in the corresponding scripts.

---

## Usage and reproducibility workflow

Before running a script, set the input network file by modifying the variable
`fname` near the beginning of the script. For example,

```matlab
fname = 'facebook.txt';
```

A typical workflow is as follows.

### 1. Estimate the simulation-based threshold

Run:

```matlab
simu_yigan
```

This computes \(q_c^{\mathrm{sim}}\) from the peak of the mean susceptibility.

### 2. Compute tree-like and first-order theoretical thresholds

Run:

```matlab
q_junheng_tree_yijie
```

This computes \(q_c^{(\mathrm{tree})}\) and \(q_c^{(1)}\).

### 3. Compute the second-order theoretical threshold

Run:

```matlab
q_junheng_vx
```

This computes \(q_c^{(2)}\).

### 4. Estimate GECC values

Run:

```matlab
edge_fengbi_sampling_S1uv
```

to estimate \(\mathrm{GECC}^{(1)}\), and run:

```matlab
edge_fengbi_sampling_S2uv
```

to estimate \(\mathrm{GECC}^{(2)}\).

### 5. Generate figures

For synthetic-network figures, run:

```matlab
image_shengcheng
```

For empirical-network figures, run:

```matlab
image_real
```

---

## Parameters

Several scripts contain user-adjustable parameters near the beginning of the
file.

Common parameters include:

| Parameter | Meaning |
|---|---|
| `fname` | Input edge-list file |
| `numWorkers` | Number of MATLAB parallel workers |
| `targetValidSamples` | Target number of valid sampled pairs for GECC estimation |
| `batchDraw` | Number of random candidate pairs drawn per sampling batch |
| `NsampleTotal` | Total number of samples used in theoretical threshold estimation |
| `q_list` | List of occupation probabilities used in simulations |
| `nTrials` | Number of independent percolation trials |
| `nBoot` | Number of bootstrap samples used to estimate uncertainty |

For large networks, `numWorkers` should be chosen conservatively to avoid
excessive memory usage.

---

## Notes on stochastic computations

Several scripts use random sampling or Monte Carlo simulations. Random seeds are
specified in the scripts when reproducibility is required. Small numerical
differences may occur across MATLAB versions, hardware configurations, or
parallel-execution settings.

---

## Citation

If this code or data is used, please cite the associated paper.

---

## Contact

For questions about the code or data, please contact the corresponding author
of the associated paper.
