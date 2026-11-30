# Which Random Walk Is the Most Random?

### Path Counting, the Perron Eigenvector, and Entropy

**Author:** Tanmay Pratap Singh, B.Tech. (second year), Computer Science and Engineering, Indian Institute of Technology Mandi

**Context:** Submission to STEMvibe: Vedanta Ganita Samanwaya (VGS), Round 2, November 2026

**Materials:** [Report (PDF, 34 pages)](final_report.pdf) · [LaTeX source](paper/final_report.tex) · [Verification script](computation/computational_verification.py) · [Recorded output](computation/verify_output.txt)

---

## Abstract

This report studies which stationary random walk on a finite network has the largest entropy rate. The uniform choice of neighbour (the simple random walk) is the natural candidate, but it is not optimal in general. For an irreducible graph with adjacency matrix $A$, Perron eigenvalue $\lambda$ and Perron eigenvector $v$, the report proves three things:

- the maximal entropy rate is $\log\lambda$;
- it is attained by a unique walk, the Parry walk;
- every other stationary walk falls short by exactly its average relative entropy from the Parry walk.

Several consequences follow from this identity:

- a closed-form expression for the loss of the simple walk as a weighted average of arithmetic-to-geometric-mean ratios;
- a complete characterisation of the undirected graphs on which the simple walk is optimal;
- an exact solution for a cycle with one antipodal chord.

On that family, the optimal walk places a limiting fraction $1/\sqrt5$ of its stationary mass on the two endpoints of the chord. The entropy-maximising walk therefore localises rather than spreads. All statements are proved in full, and every numerical claim is reproduced by an accompanying script.

## Summary

| Aspect | Description |
|---|---|
| Area | Markov chains, information theory, spectral graph theory (Perron–Frobenius theory) |
| Nature of the work | Expository and exploratory mathematics with complete proofs, plus a computational verification suite |
| Main tools | Relative entropy, Gibbs' inequality, telescoping under stationarity, AM–GM inequality, explicit eigenvector constructions |
| Exact solutions derived | Cycle with an antipodal chord; cycle with a pendant vertex; binary strings without $k$ consecutive ones; paths |
| Verification | 13 numerical checks, including 2,000 to 3,000 random directed graphs per identity and an exhaustive search over all 995 connected graphs on 2 to 7 vertices |
| Originality | No result is claimed as new (see [Scope and originality](#scope-and-originality)) |

## Setting and notation

Let $G$ be a finite graph, directed or undirected, with irreducible adjacency matrix $A$. A walk on $G$ is a stationary Markov chain $(P,\pi)$ whose transition matrix is supported on $A$. Its entropy rate is

$$h(P,\pi) = -\sum_i \pi_i \sum_j P_{ij}\log P_{ij}.$$

Write $\lambda$ for the Perron eigenvalue of $A$, and $v>0$ and $u>0$ for its right and left Perron eigenvectors. The **Parry walk** is

$$Q_{ij} = \frac{A_{ij}\,v_j}{\lambda\,v_i},$$

with stationary distribution $\rho_i \propto u_i v_i$.

## Main results

The theorem numbering below is local to this summary; the report uses its own numbering.

**Theorem 1 (Gap identity).** For every stationary chain $(P,\pi)$ supported on $A$,

$$\log\lambda - h(P,\pi) = \sum_i \pi_i\, D\big(P_{i\cdot}\,\|\,Q_{i\cdot}\big).$$

The proof uses only the eigenvector equation $Av=\lambda v$ and stationarity. It holds for directed and periodic graphs, and for chains that place zero probability on some permitted transitions.

**Theorem 2 (Maximal entropy).** For every stationary chain supported on $A$:
- $h(P,\pi)\le\log\lambda$;
- equality holds if and only if $(P,\pi)=(Q,\rho)$.

Uniqueness extends to all stationary processes supported on $A$, Markov or not (Parry, 1964). This is proved in Appendix B.

**Theorem 3 (Loss of the simple walk).** Let $P$ be the simple walk, with stationary distribution $\pi$. Write $\mathrm{AM}_i$ and $\mathrm{GM}_i$ for the arithmetic and geometric means of $\{v_j : j \in N(i)\}$. Then

$$\log\lambda - h_{\mathrm{simple}} = \sum_i \pi_i \log\frac{\mathrm{AM}_i}{\mathrm{GM}_i}.$$

**Theorem 4 (Characterisation).** For a connected undirected graph, the following are equivalent:
- the simple walk attains $\log\lambda$;
- $d_i d_j$ is constant over all edges $\{i,j\}$;
- the graph is regular, or bipartite with constant degree on each side.

For directed graphs, a chain with the same support as $A$ equals the Parry walk if and only if every cycle of length $k$ has probability $\mu^{-k}$ for some $\mu>0$; then $\mu=\lambda$.

**Theorem 5 (Cycle with an antipodal chord).** For the cycle $C_{2m}$ with one antipodal chord, let $\theta_m>0$ be the unique solution of $2\sinh\theta\,\tanh(m\theta/2)=1$. Then:
- $\lambda=2\cosh\theta_m$;
- the Perron eigenvector is $v_k=\cosh\!\big(\theta_m(k-\tfrac m2)\big)$, where $k$ is the distance from one chord endpoint.

As $m\to\infty$:
- $\lambda\to\sqrt5$;
- the loss of the simple walk tends to $\log(\sqrt5/2)\approx0.1116$;
- the Parry walk's stationary mass on the two chord endpoints tends to $1/\sqrt5\approx0.4472$, while the simple walk's tends to $0$.

**Further results (appendices).** The appendices also treat:
- a cycle with a pendant vertex, where $\lambda\to\varphi^{3/2}$;
- binary strings without $k$ consecutive ones, where $2^k$ times the gap tends to $\log2-\tfrac12$;
- paths, where the loss of the simple walk is maximised at $n=8$;
- a clique with an attached path, showing that the loss is unbounded.

## Scope and originality

- **Proved in the report:** every lemma, proposition, theorem and corollary, including the part of the Perron–Frobenius theorem that is used. No theorem is taken on trust.
- **Classical results:** the maximal entropy rate and the optimality of the Parry walk (Shannon, 1948; Parry, 1964). Localisation of the maximal-entropy random walk on diluted lattices is due to Burda, Duda, Luck and Waclaw (2009).
- **Independently derived:** the remaining results. No claim of novelty is made, as they may appear in the literature.
- **Computed only:** table entries beyond the proved limits, the exhaustive search over small graphs, and the diluted-lattice experiment.

## Structure of the report

| Part | Content |
|---|---|
| Sections 1–3 | Problem statement, setting, and the upper bound $\log\lambda$ via path counting |
| Sections 4–5 | A motivating example (binary strings without "11") and the construction of the Parry walk |
| Section 6 | Gap identity and main theorem |
| Section 7 | Resolution of the motivating example |
| Section 8 | Optimality of the simple walk: AM–GM formula, characterisation, closed-walk criterion |
| Section 9 | Cycle with an antipodal chord: exact solution and localisation |
| Section 10 | Conclusion |
| Appendix A | Background proofs, including the required part of Perron–Frobenius theory |
| Appendix B | Structure theorems: uniqueness among stationary processes, closed-walk criterion, characterisation |
| Appendices C–E | Cycles with one defect; strings without $k$ consecutive ones; bounds on the loss |
| Appendix F | Computational checks |

## Numerical verification

The script [`computation/computational_verification.py`](computation/computational_verification.py) reproduces every number, table and figure in the report. Numerical agreement is treated as supporting evidence, not as proof.

| Check | Statement tested | Outcome |
|---|---|---|
| T1 | Binary strings without "11": transition probabilities, entropy rates, divergence | Agrees with the analytical values |
| T2 | Theorem 3 on 2,000 random strongly connected digraphs | Maximum deviation $4\times10^{-15}$ |
| T3 | Closed-walk criterion; zero gap versus the cycle condition on 3,000 random digraphs | No disagreement (382 cases with zero gap) |
| T4 | Theorem 5: closed form versus direct diagonalisation, $2m=4$ to $2000$ | Agreement to order $10^{-15}$; limits confirmed |
| T5 | Cycle with a pendant vertex | Limit $\varphi^{3/2}$ confirmed |
| T6 | Strings without $k$ consecutive ones, $k=2,\dots,12$ | Scaled gap approaches $\log2-\tfrac12$ |
| T7 | Clique with an attached path | Unbounded loss confirmed |
| T8 | Paths, $n=3,\dots,19$ | Loss maximised at $n=8$ |
| T9 | Star graph | Oscillation of $W_n/\lambda^n$ in the periodic case |
| T10 | A non-Markov stationary process | Entropy rate does not exceed $\log\varphi$ |
| T11 | All 995 connected graphs on 2 to 7 vertices | The three optimality criteria agree on every graph |
| T12 | Diluted $40\times40$ periodic lattice | Localisation of the Parry walk (participation ratio 92 versus 1,556) |
| T13 | Theorem 1 with forbidden transitions, 2,000 random trials | Maximum deviation $2.4\times10^{-15}$ |

## Reproducibility

**Requirements:** Python 3.10 or later, with the packages in [`requirements.txt`](requirements.txt) (NumPy, NetworkX, mpmath, Matplotlib).

```bash
pip install -r requirements.txt
python computation/computational_verification.py > computation/verify_output.txt
```

The script runs in about one minute on a laptop and writes the figures to `paper/figures/`. Deviations at the level of $10^{-15}$ can differ slightly across machines because of floating-point round-off in the underlying linear-algebra library. All reported values are unaffected.

To compile the report:

```bash
cd paper
pdflatex final_report.tex && pdflatex final_report.tex
```

## Repository layout

```
.
├── README.md
├── final_report.pdf                       compiled report
├── paper/
│   ├── final_report.tex                   LaTeX source
│   └── figures/
│       ├── fig_loss.pdf                   per-vertex decomposition of the loss (Theorem 3)
│       ├── fig_ring.pdf                   stationary distributions on a 40-cycle with a chord
│       └── fig_lattice.png                localisation on a diluted lattice
├── computation/
│   ├── computational_verification.py      checks T1–T13 and all figures
│   └── verify_output.txt                  recorded output
└── requirements.txt
```

The version submitted to VGS Round 2 is preserved under the tag [`vgs-round2-submission`](../../tree/vgs-round2-submission).

## References

1. C. E. Shannon. A mathematical theory of communication. *Bell System Technical Journal*, 27:379–423, 623–656, 1948.
2. W. Parry. Intrinsic Markov chains. *Transactions of the American Mathematical Society*, 112:55–66, 1964.
3. Z. Burda, J. Duda, J. M. Luck, and B. Waclaw. Localization of the maximal entropy random walk. *Physical Review Letters*, 102:160602, 2009.
4. Z. Burda, J. Duda, J. M. Luck, and B. Waclaw. The various facets of random walk entropy. *Acta Physica Polonica B*, 41:949–987, 2010.
5. T. M. Cover and J. A. Thomas. *Elements of Information Theory*, 2nd ed. Wiley, 2006.
6. D. Lind and B. Marcus. *An Introduction to Symbolic Dynamics and Coding*. Cambridge University Press, 1995.
7. R. A. Horn and C. R. Johnson. *Matrix Analysis*, 2nd ed. Cambridge University Press, 2013.
8. E. Seneta. *Non-negative Matrices and Markov Chains*, 2nd ed. Springer, 1981.

## Citation

```bibtex
@misc{singh2026mostrandomwalk,
  author = {Tanmay Pratap Singh},
  title  = {Which Random Walk Is the Most Random? Path Counting, the Perron Eigenvector, and Entropy},
  year   = {2026},
  note   = {Submission to STEMvibe: Vedanta Ganita Samanwaya, Round 2},
  url    = {https://github.com/DhmalTPS/Eigenvector-Guided-Entropy-Walks}
}
```
