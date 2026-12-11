# Total coloring with three extra colors in large maximum degree

Qian Peng and Peiwei Wu, December 11, 2026.

[Read the preprint](total-coloring-delta-plus-three.pdf) | [LaTeX source](paper/main.tex) | [Verification script](verification/verify_delta3.py)

Every finite simple graph $G$ of sufficiently large maximum degree $d \ge d_0$ satisfies
$$\chi''(G) \le d + 3,$$
where the threshold $d_0$ is absolute and independent of $|V(G)|$. This closes the large-maximum-degree $d+3$ bound across both chromatic-index classes, within one color of the Behzad–Vizing Total Coloring Conjecture.

## Method overview

- **Dense-block decomposition and balanced exterior seed**: Following a Reed-type decomposition of nonsparse neighborhoods into dense blocks $D_i$ with early and late rows, an edge coloring of the exterior using $q = d + 1$ colors is balanced across cuts and refined via dynamic small-cut thresholds ($\kappa = (\log q)^{-10}$, $b = (\log q)^{-3}$, $\theta = (\log q)^{-4}$).
- **Equalized pinning and capacity-two heads**: Assigning an equalized subset of vertices their missing edge colors lets each pinned vertex accept up to two incoming conflicts while keeping the conflict graph at maximum degree two. A discrete Bernoulli clock ($\gamma = p/4$) maintains a linear supply of unused zero-load destinations through the final ordinary stage.
- **Zero-cycle graph surgery and dense-core completion**: Simultaneous redirection of one representative per odd conflict cycle into pairwise distinct zero-load destinations eliminates all odd cycles without creating new cycles or raising the maximum degree above two, so the exterior conflicts can be resolved with two fresh colors. Late rows are placed by permutation and each dense block is completed via the ordinary prescribed-edge-palettes theorem ([Chen, Folz, and Shan](https://arxiv.org/abs/2611.32763); [Peng and Wu, Theorem 1.2](https://doi.org/10.5281/zenodo.24989181)).
- **Fixed-seed obstructions to $d+2$**: Section 9 records an infinite Class 1 fixed-seed family on $K_{2^k}$ ($k \ge 2$) where every proper cap-one vertex assignment creates an odd conflict cycle, together with a $C_4$-free prime-field bipartite incidence obstruction for equal-missing-color Kempe switches.

## Reproduce the exact-rational and finite checks

Run from the repository root using Python 3.8 or later (standard library only, deterministic output):

```sh
OMP_NUM_THREADS=1 python3 -I -B verification/verify_delta3.py
```

The script checks the backward generating-function potential $H(x) = x/2 + x^2/8$ and its truncation tail, exact rational enclosures matching all entries of the Section 10 parameter and margin tables across $\zeta \in \{10^{-7}, 10^{-8}, 10^{-10}, 10^{-12}\}$, 500 seeded zero-cycle graph surgery trials, twin-matching reduced rows, small-cut light-mass recurrences, exhaustive $K_4$ and $K_8$ cap-one enumerations, and the $C_4$-free prime-field incidence graph with repeated Kempe interchanges.

## Build and verify the manuscript

The manuscript builds with Tectonic and its default TeX bundle to zero warnings and zero overfull or underfull boxes:

```sh
shasum -a 256 -c SHA256SUMS.txt
SOURCE_DATE_EPOCH=1796947200 tectonic paper/main.tex
cmp paper/main.pdf total-coloring-delta-plus-three.pdf
```

## Authors and licenses

- Qian Peng, corresponding author, qianpeng@student.unimelb.edu.au. [ORCID](https://orcid.org/0009-0009-2486-2485)
- Peiwei Wu. [ORCID](https://orcid.org/0009-0008-3096-1669)

The manuscript, LaTeX source, and documentation are licensed under CC BY 4.0. The Python verification script is licensed under the MIT license.
[License text](LICENSE) | [Citation metadata](CITATION.cff)
