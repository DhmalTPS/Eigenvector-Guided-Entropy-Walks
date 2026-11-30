# Which Random Walk Is the Most Random?

**Path counting, the Perron eigenvector, and entropy**

Tanmay Pratap Singh · 2nd-year B.Tech, Computer Science and Engineering, IIT Mandi
Submission for STEMvibe: Vedanta Ganita Samanwaya (VGS), Round 2 · November 2026

📄 **[Read the report (PDF, 34 pages)](final_report.pdf)** · 🧮 [Verification script](computation/computational_verification.py) · 📋 [Recorded output](computation/verify_output.txt)

---

## The question

A walker moves along the edges of a finite network. Among all stationary random walks the network allows, which one has the least predictable journeys, that is, the largest **entropy rate**?

The natural guess is the *simple walk*, which picks a neighbour uniformly at random. Every single step is then as uncertain as it can be. **The guess is wrong in general.** On binary strings with no two consecutive 1s, the simple walk produces 0.4621 nats of uncertainty per symbol. Another walk produces 0.4812, and nothing does better.

## Main results

Let $A$ be the adjacency matrix of an irreducible graph, $\lambda$ its largest eigenvalue and $v > 0$ the Perron eigenvector ($Av = \lambda v$).

**1. The ceiling and the unique optimum.** Every stationary walk $(P, \pi)$ allowed by the graph satisfies

$$h(P, \pi) \le \log \lambda ,$$

and exactly one walk attains it: the **Parry walk**

$$Q_{ij} = \frac{A_{ij}\, v_j}{\lambda\, v_i}.$$

Uniqueness holds among *all* stationary processes on the graph, not only Markov chains.

**2. The gap identity.** Every walk falls short of the ceiling by exactly its average relative entropy from the Parry walk:

$$\log \lambda - h(P, \pi) = \sum_i \pi_i \, D\big(P_{i\cdot} \,\|\, Q_{i\cdot}\big).$$

The proof needs only $Av = \lambda v$ and stationarity, used once through a telescoping sum.

**3. The AM–GM formula for the simple walk.** For the simple walk, the loss at each vertex is the log-ratio of the arithmetic and geometric means of its neighbours' eigenvector entries:

$$\log \lambda - h_{\text{simple}} = \sum_i \pi_i \log \frac{\mathrm{AM}_i}{\mathrm{GM}_i}.$$

A vertex loses entropy exactly when its neighbours have unequal "prospects" $v_j$.

**4. When the simple walk is already optimal.** On a connected undirected graph, the simple walk is optimal if and only if $d_i d_j$ is the same on every edge, which holds exactly when the graph is **regular or biregular** (bipartite with constant degree on each side). So a star is optimal but the path on 4 vertices is not. For directed graphs, the criterion is that every cycle of length $k$ has probability $\lambda^{-k}$.

**5. An exact solution: a ring with one chord.** For the cycle $C_{2m}$ with one antipodal chord, $\lambda = 2\cosh\theta_m$, where $2\sinh\theta_m \tanh(m\theta_m/2) = 1$. The Perron eigenvector is an explicit cosh profile. As the ring grows:

- $\lambda \to \sqrt5$;
- the simple walk's loss $\to \log(\sqrt5/2) \approx 0.1116$;
- the optimal walk spends a fraction $1/\sqrt5 \approx 0.447$ of its time on the **two chord ends alone**, while the simple walk's share there tends to 0.

**The most random walk is not the most spread out.**

The appendices add further exact cases: a ring with one pendant vertex ($\lambda \to \varphi^{3/2}$), strings with no $k$ consecutive 1s, paths (the simple walk's loss peaks at $n = 8$), and a clique with a long tail (the loss is unbounded).

## How the report is organised

| Part | Content |
|---|---|
| Sections 1–3 | The question, the setting, and the ceiling $\log\lambda$ from path counting |
| Sections 4–5 | A puzzle (strings with no "11") and the construction of the Parry walk |
| Section 6 | The gap identity and the main theorem |
| Section 7 | The puzzle resolved |
| Section 8 | When is the fair choice already optimal? AM–GM formula, characterisation, closed-walk criterion |
| Section 9 | Most random is not most spread out: the ring with a chord, solved exactly |
| Section 10 | Conclusion |
| Appendix A | Background proofs, including the part of Perron–Frobenius that is used |
| Appendix B | Structure theorems: uniqueness among all stationary processes, the closed-walk criterion, the characterisation |
| Appendices C–E | Rings with one defect; strings with no $k$ consecutive ones; how large and how small the loss can be |
| Appendix F | Computational checks |

**Status of the statements.** Every lemma, proposition, theorem and corollary is proved in the report; no theorem is taken on trust. The main theorem is classical (Shannon 1948; Parry 1964), and the localisation of the optimal walk on diluted lattices is due to Burda et al. (2009). **No result is claimed as new.** The remaining results were derived independently and may well be known.

## Numerical verification

[`computation/computational_verification.py`](computation/computational_verification.py) reproduces every number, table and figure in the report. *Numerical agreement is evidence, not proof.*

| Check | What is tested | Result |
|---|---|---|
| T1 | Strings with no "11": both walks, entropy rates, row divergence | matches the hand computation |
| T2 | AM–GM formula on 2,000 random strongly connected digraphs | max error $4 \times 10^{-15}$ |
| T3 | Closed-walk criterion; "zero gap" vs cycle criterion on 3,000 random digraphs | no disagreement (382 zero-gap cases) |
| T4 | Ring with a chord: closed form vs direct diagonalisation, $2m = 4$ to $2000$ | agreement to $\sim10^{-15}$; limits $\sqrt5$, $\log(\sqrt5/2)$, $1/\sqrt5$ |
| T5 | Ring with a pendant vertex | limit $\varphi^{3/2}$ confirmed |
| T6 | No $k$ consecutive 1s, $k = 2..12$ | $2^k \cdot \text{gap} \to \log 2 - \tfrac12$ |
| T7 | Clique with a tail | loss grows without bound |
| T8 | Paths, $n = 3..19$ | loss maximised at $n = 8$ |
| T9 | Star | $W_n/\lambda^n$ oscillates (periodic case) |
| T10 | A non-Markov stationary process | cannot beat $\log\varphi$ |
| T11 | **All 995 connected graphs on 2–7 vertices** | the three optimality criteria agree on every graph |
| T12 | Diluted $40\times40$ periodic lattice | the Parry walk localises (participation ratio 92 vs 1,556) |
| T13 | Gap identity with forbidden moves, 2,000 random trials | max error $2.4 \times 10^{-15}$ |

### Reproduce

```bash
pip install -r requirements.txt
python computation/computational_verification.py > computation/verify_output.txt
```

This takes about a minute on a laptop. Figures are written to `paper/figures/`. Errors at the $10^{-15}$ level can differ slightly between machines, because floating-point round-off depends on the linear-algebra library. Every reported value agrees.

### Build the report

```bash
cd paper
pdflatex final_report.tex && pdflatex final_report.tex
```

## Repository structure

```
.
├── README.md
├── final_report.pdf                        compiled report (34 pages)
├── paper/
│   ├── final_report.tex                    LaTeX source
│   └── figures/                            figures generated by the script
│       ├── fig_loss.pdf                    per-vertex loss shares (AM–GM formula)
│       ├── fig_ring.pdf                    ring of 40 with a chord: simple vs Parry walk
│       └── fig_lattice.png                 diluted lattice: localisation of the Parry walk
├── computation/
│   ├── computational_verification.py       checks T1–T13 and all figures
│   └── verify_output.txt                   recorded output of the script
└── requirements.txt
```

The exact state submitted to VGS Round 2 is preserved under the git tag [`vgs-round2-submission`](../../tree/vgs-round2-submission).

## References

1. C. E. Shannon, *A mathematical theory of communication*, Bell System Tech. J. 27 (1948).
2. W. Parry, *Intrinsic Markov chains*, Trans. Amer. Math. Soc. 112 (1964), 55–66.
3. Z. Burda, J. Duda, J. M. Luck, B. Waclaw, *Localization of the maximal entropy random walk*, Phys. Rev. Lett. 102 (2009), 160602.
4. Z. Burda, J. Duda, J. M. Luck, B. Waclaw, *The various facets of random walk entropy*, Acta Phys. Polon. B 41 (2010).
5. T. M. Cover, J. A. Thomas, *Elements of Information Theory*, 2nd ed., Wiley (2006).
6. D. Lind, B. Marcus, *An Introduction to Symbolic Dynamics and Coding*, Cambridge University Press (1995).
7. R. A. Horn, C. R. Johnson, *Matrix Analysis*, 2nd ed., Cambridge University Press (2013).
8. E. Seneta, *Non-negative Matrices and Markov Chains*, 2nd ed., Springer (1981).

## Citation

```bibtex
@misc{singh2026mostrandomwalk,
  author = {Tanmay Pratap Singh},
  title  = {Which Random Walk Is the Most Random? Path counting, the Perron eigenvector, and entropy},
  year   = {2026},
  note   = {STEMvibe: Vedanta Ganita Samanwaya, Round 2},
  url    = {https://github.com/DhmalTPS/Eigenvector-Guided-Entropy-Walks}
}
```
