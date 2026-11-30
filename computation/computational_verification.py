"""
Which Random Walk Is the Most Random?  --  extended numerical checks.
Every number, table and figure quoted in the manuscript is reproduced here.
Numerical agreement is evidence, not proof.  Natural logarithms throughout.
Run from the repository root:
    pip install -r requirements.txt
    python computation/computational_verification.py > computation/verify_output.txt
Figures are written to paper/figures/.
"""
import math, itertools
import numpy as np, networkx as nx, mpmath as mp
from pathlib import Path
FIG_DIR = Path(__file__).resolve().parent.parent / "paper" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
mp.mp.dps = 40
rng = np.random.default_rng(1)
phi = (1 + 5 ** 0.5) / 2

def perron(A):
    w, V = np.linalg.eig(A); k = np.argmax(w.real); v = np.abs(V[:, k].real)
    w2, U = np.linalg.eig(A.T); k2 = np.argmax(w2.real); u = np.abs(U[:, k2].real)
    return w[k].real, v, u
def parry(A):
    lam, v, u = perron(A)
    return lam, v, A * v[None, :] / (lam * v[:, None]), u * v / (u @ v)
def stationary(P):
    w, U = np.linalg.eig(P.T); k = np.argmin(np.abs(w - 1)); p = np.abs(U[:, k].real); return p / p.sum()
def h(P, pi):
    m = P > 0; X = np.zeros_like(P); X[m] = P[m] * np.log(P[m]); return -(pi[:, None] * X).sum()
def kl(P, Q, pi):
    return sum(pi[i] * (P[i, P[i] > 0] * np.log(P[i, P[i] > 0] / Q[i, P[i] > 0])).sum() for i in range(len(P)))
srw = lambda A: A / A.sum(1, keepdims=True)
adj = lambda G: nx.to_numpy_array(G)
def gap_undirected(A):
    d = A.sum(1); return math.log(max(np.linalg.eigvalsh(A))) - (d * np.log(d)).sum() / d.sum()

print("== T1. Table 1 (strings with no 11) ==")
A = np.array([[1., 1.], [1., 0.]]); lam, v, Q, rho = parry(A); P = srw(A); pi = stationary(P)
H2 = lambda p: -sum(x * math.log(x) for x in p if x > 0)
print(" P(1|0): fair 0.5, Parry %.4f" % Q[0, 1])
print(" choice entropy: fair %.4f, Parry %.4f" % (H2(P[0]), H2(Q[0])))
print(" time in state 0: fair %.4f, Parry %.4f ; fraction of 1s: %.4f, %.4f" % (pi[0], rho[0], pi[1], rho[1]))
print(" entropy rate nats: %.6f, %.6f ; bits: %.4f, %.4f" % (h(P, pi), h(Q, rho), h(P, pi) / math.log(2), h(Q, rho) / math.log(2)))
D0 = 0.5 * math.log(phi / 2) + 0.5 * math.log(phi ** 2 / 2)
print(" row divergence D((1/2,1/2)||(1/phi,1/phi^2)) = %.6f ; times 2/3 = %.6f ; log phi - (2/3)log 2 = %.6f" % (D0, 2 * D0 / 3, math.log(phi) - 2 * math.log(2) / 3))
print(" 1000 symbols: exp(-1000*gap) = %.2e" % math.exp(-1000 * (math.log(phi) - 2 * math.log(2) / 3)))

print("\n== T2. AM-GM formula (Theorem 8.1) on 2000 random strongly connected digraphs ==")
worst = 0; t = 0
while t < 2000:
    n = rng.integers(2, 9); A = (rng.random((n, n)) < 0.45).astype(float)
    if not nx.is_strongly_connected(nx.from_numpy_array(A, create_using=nx.DiGraph)): continue
    lam, v, Q, _ = parry(A); P = srw(A); pi = stationary(P)
    amgm = sum(pi[i] * (math.log(v[A[i] > 0].mean()) - np.log(v[A[i] > 0]).mean()) for i in range(n))
    worst = max(worst, abs(amgm - (math.log(lam) - h(P, pi))), abs(amgm - kl(P, Q, pi))); t += 1
print(" max |sum pi_i log(AM_i/GM_i) - gap| =", worst)

print("\n== T3. Closed-walk criterion (Theorem 8.5) and directed examples ==")
# (a) constant out-degree 2, in-degrees 3,2,2,1
A = np.zeros((4, 4))
for i, j in [(1, 2), (1, 3), (2, 1), (2, 3), (3, 1), (3, 4), (4, 1), (4, 2)]: A[i - 1, j - 1] = 1
lam, v, Q, rho = parry(A); P = srw(A)
print(" (a) out-degrees", A.sum(1), "in-degrees", A.sum(0), "lam=%.6f" % lam, "max|P-Q|=%.1e" % abs(P - Q).max(),
      "strongly connected:", nx.is_strongly_connected(nx.from_numpy_array(A, create_using=nx.DiGraph)))
# (b) 1->4, 2->4, 3->1, 3->2, 4->3
A = np.zeros((4, 4))
for i, j in [(1, 4), (2, 4), (3, 1), (3, 2), (4, 3)]: A[i - 1, j - 1] = 1
lam, v, Q, rho = parry(A); P = srw(A)
print(" (b) out-degrees", A.sum(1), "lam=%.6f  2^(1/3)=%.6f" % (lam, 2 ** (1 / 3)), "max|P-Q|=%.1e" % abs(P - Q).max(),
      " h(SRW)=%.6f log lam=%.6f" % (h(P, stationary(P)), math.log(lam)))
# (c) closed walks under Q have probability lam^-k ; under a perturbed P they do not
G = nx.cycle_graph(5); G.add_edge(0, 5); G.add_edge(1, 3); A = adj(G); lam, v, Q, _ = parry(A); P = srw(A)
sq = sp_ = 0
for k in range(2, 7):
    for w in itertools.product(range(6), repeat=k):
        w = w + (w[0],)
        if all(A[w[a], w[a + 1]] for a in range(k)):
            sq = max(sq, abs(np.prod([Q[w[a], w[a + 1]] for a in range(k)]) * lam ** k - 1))
            sp_ = max(sp_, abs(np.prod([P[w[a], w[a + 1]] for a in range(k)]) * lam ** k - 1))
print(" (c) closed walks, k<=6: max |prob*lam^k - 1| under Q = %.1e ; under simple walk = %.3f" % (sq, sp_))
# (d) criterion vs zero gap on random digraphs: cycle products of out-degree
ok = True; t = 0; zero = 0
while t < 3000:
    n = rng.integers(2, 6); A = (rng.random((n, n)) < 0.5).astype(float)
    G = nx.from_numpy_array(A, create_using=nx.DiGraph)
    if not nx.is_strongly_connected(G): continue
    d = A.sum(1); lam, v, Q, _ = parry(A); P = srw(A); z = math.log(lam) - h(P, stationary(P)) < 1e-10
    mus = {round(np.prod([d[x] for x in c]) ** (1 / len(c)), 9) for c in nx.simple_cycles(G)}
    ok &= (z == (len(mus) == 1)); zero += z; t += 1
print(" (d) 3000 random digraphs: 'zero gap' <=> 'cycle criterion' in all cases:", ok, "(zero-gap cases: %d)" % zero)

print("\n== T4. Ring C_2m with antipodal chord (Theorem 9.1, Corollary 9.2, Table 2) ==")
def theta_chord(m):
    return mp.findroot(lambda t: 2 * mp.sinh(t) * mp.tanh(m * t / 2) - 1, (mp.mpf('0.3'), mp.mpf('2')), solver='anderson')
def chord_graph(m):
    G = nx.cycle_graph(2 * m); G.add_edge(0, m); return G
print("   n=2m   lam(theta)   lam(eig)    h simple    gap       ends mass  vec err")
prev = mp.mpf(10)
for m in (2, 3, 5, 10, 20, 25, 50, 200, 1000):
    th = theta_chord(m); lam_t = float(2 * mp.cosh(th)); G = chord_graph(m); A = adj(G)
    w, V = np.linalg.eigh(A); lam_e = w[-1]; ve = np.abs(V[:, -1])
    vt = np.array([float(mp.cosh(th * (min(k, 2 * m - k) - mp.mpf(m) / 2))) for k in range(2 * m)])
    err = abs(ve / ve[0] - vt / vt[0]).max()
    hs = (6 * math.log(3) + 4 * (m - 1) * math.log(2)) / (4 * m + 2)
    d = A.sum(1); assert abs(hs - (d * np.log(d)).sum() / d.sum()) < 1e-12
    ends = (ve[0] ** 2 + ve[m] ** 2) / (ve ** 2).sum()
    ends_formula = float(2 * mp.cosh(m * th / 2) ** 2 / ((m + 1) + mp.sinh((m + 1) * th) / mp.sinh(th) - 2 * mp.cosh(m * th / 2) ** 2))
    assert abs(ends - ends_formula) < 1e-7 and th < prev; prev = th
    print("  %5d  %.6f   %.6f   %.6f   %.6f  %.6f   %.1e" % (2 * m, lam_t, lam_e, hs, math.log(lam_t) - hs, ends, err))
print("  limits: sqrt5 = %.6f, log(sqrt5/2) = %.6f, 1/sqrt5 = %.6f" % (5 ** .5, math.log(5 ** .5 / 2), 5 ** -.5))
print("  lam decreasing in m: True (asserted); upper bound sinh(theta_m) <= 1/(2 tanh(m log(phi)/2)):",
      all(mp.sinh(theta_chord(m)) <= 1 / (2 * mp.tanh(m * mp.log(phi) / 2)) + mp.mpf(10) ** -30 for m in range(2, 60)))
m = 400; A = adj(chord_graph(m)); w, V = np.linalg.eigh(A); p = V[:, -1] ** 2
dist = np.array([min(k, 2 * m - k, abs(k - m)) for k in range(2 * m)])
print("  mass within distance r of the chord (2m=800) vs limit 1-(2/(phi sqrt5)) phi^(-2r):")
for r in range(0, 6):
    print("    r=%d: %.6f  %.6f" % (r, p[dist <= r].sum(), 1 - 2 / (phi * 5 ** .5) * phi ** (-2 * r)))
print("  simple walk, mass on the two chord ends for 2m=800: %.6f" % (6 / (4 * m + 2)))

print("\n== T5. Ring C_n with one pendant vertex (Theorem C.4) ==")
for n in (3, 5, 10, 20, 50, 200, 1000):
    th = mp.findroot(lambda t: 2 * mp.sinh(2 * t) * mp.tanh(n * t / 2) - 1, (mp.mpf('0.1'), mp.mpf('2')), solver='anderson')
    G = nx.cycle_graph(n); G.add_edge(0, n); A = adj(G); lam_e = max(np.linalg.eigvalsh(A))
    hs = (3 * math.log(3) + 2 * (n - 1) * math.log(2)) / (2 * n + 2); d = A.sum(1)
    assert abs(hs - (d * np.log(d)).sum() / d.sum()) < 1e-12
    print("  n=%5d lam(theta)=%.6f lam(eig)=%.6f gap=%.6f" % (n, float(2 * mp.cosh(th)), lam_e, math.log(lam_e) - hs))
print("  limits: phi^(3/2)=%.6f = sqrt(2+sqrt5)=%.6f ; (3/2)log phi - log 2 = %.6f" % (phi ** 1.5, (2 + 5 ** .5) ** .5, 1.5 * math.log(phi) - math.log(2)))

print("\n== T6. No k consecutive 1s (Appendix D, Table 3) ==")
print("   k   lam_k      log lam_k  h fair     gap        gap*2^k   eps*2^k")
for k in range(2, 13):
    A = np.zeros((k, k)); A[:, 0] = 1
    for j in range(k - 1): A[j, j + 1] = 1
    lam, v, Q, rho = parry(A); P = srw(A); pi = stationary(P)
    root = mp.findroot(lambda x: x ** k * (2 - x) - 1, (mp.mpf('1.5'), mp.mpf('1.99999999')), solver='anderson') if k > 2 else mp.mpf(phi)
    hf = (1 - 1 / (2 ** k - 1)) * math.log(2)
    assert abs(lam - float(root)) < 1e-9 and abs(hf - h(P, pi)) < 1e-12 and abs(pi[-1] - 1 / (2 ** k - 1)) < 1e-12
    g = math.log(lam) - hf
    print("  %2d   %.6f   %.6f   %.6f   %.6f   %.5f   %.5f" % (k, lam, math.log(lam), hf, g, g * 2 ** k, (2 - lam) * 2 ** k))
print("  limit of gap*2^k: log 2 - 1/2 = %.5f" % (math.log(2) - .5))

print("\n== T7. Clique K_m with a tail of L vertices (Proposition E.1) ==")
for m, L in ((4, 2), (4, 3), (8, 20), (5, 125), (8, 512), (12, 1728), (20, 8000)):
    G = nx.complete_graph(m); nx.add_path(G, [0] + list(range(m, m + L))); A = adj(G)
    lam = max(np.linalg.eigvalsh(A)); d = A.sum(1); hs = (d * np.log(d)).sum() / d.sum()
    assert lam >= m - 1 and hs <= math.log(2) + m * m * math.log(m) / (2 * L) and abs(d.sum() - (m * m - m + 2 * L)) < 1e-9
    print("  m=%2d L=%5d lam=%.5f h=%.5f gap=%.5f  lower bound log((m-1)/2)-m^2 log m/(2L)=%.5f  h/log lam=%.4f"
          % (m, L, lam, hs, math.log(lam) - hs, math.log((m - 1) / 2) - m * m * math.log(m) / (2 * L), hs / math.log(lam)))

print("\n== T8. Paths (Proposition E.2, Table 4) ==")
gp = lambda n: mp.log(2 * mp.cos(mp.pi / (n + 1))) - (n - 2) * mp.log(2) / (n - 1)
vals = {n: gp(n) for n in range(3, 20)}
print("  " + "  ".join("%d:%.5f" % (n, float(vals[n])) for n in range(3, 12)))
print("  " + "  ".join("%d:%.5f" % (n, float(vals[n])) for n in range(12, 20)))
print("  argmax over 3..19:", max(vals, key=vals.get), " gap(8)=%.6f  log2/19=%.6f" % (float(vals[8]), math.log(2) / 19))
for n in (4, 9, 15):
    assert abs(float(vals[n]) - gap_undirected(adj(nx.path_graph(n)))) < 1e-12

print("\n== T9. Star: W_n / lam^n oscillates (Remark A.6) ==")
m = 4; A = adj(nx.star_graph(m)); M = np.eye(m + 1)
print("  m=4:", ["%.3f" % (M.sum() / 2.0 ** k) if (M := (M if k == 0 else M @ A)) is not None else "" for k in range(6)], " expected 1+m=5 and 2 sqrt(m)=4")

print("\n== T10. Uniqueness beyond Markov chains (Theorem B.6): a non-Markov stationary process ==")
# second-order chain on the golden-mean graph: after '00' write 1 w.p. a, after '10' w.p. b
def rate(a, b):
    # states: pairs (x_{t-1},x_t) in 00,01,10
    T = np.array([[1 - a, a, 0], [0, 0, 1], [1 - b, b, 0]]); p = stationary(T); return h(T, p)
best = max(((rate(a, b), a, b) for a in np.linspace(.01, .99, 197) for b in np.linspace(.01, .99, 197)))
print("  max over second-order chains on a grid: %.6f at a=%.3f b=%.3f ; log phi=%.6f ; 1/phi^2=%.3f" % (best + (math.log(phi), 1 / phi ** 2)))

print("\n== T11. All connected graphs on 2..7 vertices: three criteria ==")
from networkx.generators.atlas import graph_atlas_g
cnt = z = bad = 0
for G in graph_atlas_g():
    if G.number_of_nodes() < 2 or not nx.is_connected(G): continue
    A = adj(G); lam, v, Q, _ = parry(A); d = A.sum(1); cnt += 1
    g0 = gap_undirected(A) < 1e-9; z += g0
    c1 = len({round(d[i] * d[j], 9) for i, j in G.edges()}) == 1
    c2 = all(np.ptp(v[A[i] > 0]) < 1e-9 * v.max() for i in range(len(A)))  # v constant on each N(i)
    bad += not (g0 == c1 == c2)
print("  graphs: %d, zero gap: %d, disagreements among {gap=0, d_i d_j const, v const on N(i)}: %d" % (cnt, z, bad))

print("\n== T12. Diluted 40x40 periodic lattice, 10% of edges removed, one sample (seed 0) ==")
r2 = np.random.default_rng(0)
L = 40; q = 0.1; G = nx.grid_2d_graph(L, L, periodic=True)
G.remove_edges_from([e for e in G.edges() if r2.random() < q]); G = G.subgraph(max(nx.connected_components(G), key=len)).copy()
A = adj(G); w, V = np.linalg.eigh(A); pm = V[:, -1] ** 2; d = A.sum(1); ps = d / d.sum()
n90 = lambda p: int(np.searchsorted(np.cumsum(np.sort(p)[::-1]), 0.9) + 1)
print("  N=%d lam=%.4f | simple: max %.2e, participation %.0f, 90%% set %d | Parry: max %.2e, participation %.0f, 90%% set %d"
      % (len(A), w[-1], ps.max(), 1 / (ps ** 2).sum(), n90(ps), pm.max(), 1 / (pm ** 2).sum(), n90(pm)))

print("\n== T13. Gap identity (Theorem 6.2): random irreducible digraphs, random P with some allowed moves forbidden ==")
worst = 0; t = 0
while t < 2000:
    n = rng.integers(3, 8); A = (rng.random((n, n)) < 0.45).astype(float)
    if not nx.is_strongly_connected(nx.from_numpy_array(A, create_using=nx.DiGraph)): continue
    P = A * rng.random((n, n)); P2 = np.where(rng.random((n, n)) < 0.2, 0, P)
    P = np.where(P2.sum(1, keepdims=True) > 0, P2, P); P = P / P.sum(1, keepdims=True)
    lam, v, Q, _ = parry(A); pi = stationary(P)
    worst = max(worst, abs((math.log(lam) - h(P, pi)) - kl(P, Q, pi))); t += 1
print("  max |gap - sum pi_i D(P_i||Q_i)| over 2000 trials: %.1e" % worst)

# ---------------- figures ----------------
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 9, "mathtext.fontset": "cm"})
# Figure 3: loss shares on a small irregular graph
G = nx.Graph([(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (3, 6)]); A = adj(G)
lam, v, Q, rho = parry(A); P = srw(A); pi = stationary(P)
share = np.array([pi[i] * (math.log(v[A[i] > 0].mean()) - np.log(v[A[i] > 0]).mean()) for i in range(len(A))])
print("\n== F3. loss shares:", np.round(share, 5), " total %.5f gap %.5f lam %.5f" % (share.sum(), math.log(lam) - h(P, pi), lam))
pos = {0: (0, 1), 1: (0, 0), 2: (1, .5), 3: (2.2, .5), 4: (3.3, 1), 5: (4.4, 1), 6: (3.3, 0)}
fig, ax = plt.subplots(figsize=(4.6, 1.9))
nx.draw_networkx_edges(G, pos, ax=ax, width=1.0)
nodes = nx.draw_networkx_nodes(G, pos, ax=ax, node_color=share, cmap="Blues", node_size=330, edgecolors="k", linewidths=.8, vmin=0)
for i, (x, y) in pos.items(): ax.text(x, y + (.3 if y > 0 else -.42), "%.4f" % share[i], ha="center", fontsize=7.5)
cb = fig.colorbar(nodes, ax=ax, fraction=.035, pad=.02); cb.set_label(r"$\pi_i\log(\mathrm{AM}_i/\mathrm{GM}_i)$", fontsize=8)
ax.set_ylim(-.6, 1.5); ax.axis("off"); fig.tight_layout(); fig.savefig(FIG_DIR / "fig_loss.pdf")
# Figure 4: ring of 40 with chord
m = 20; A = adj(chord_graph(m)); w, V = np.linalg.eigh(A); pm = V[:, -1] ** 2; d = A.sum(1); ps = d / d.sum()
fig, ax = plt.subplots(figsize=(4.8, 2.1)); k = np.arange(2 * m)
ax.bar(k - .2, ps, .4, label="simple walk", color="0.6"); ax.bar(k + .2, pm, .4, label="Parry walk", color="#1f4e9c")
ax.set_xlabel("vertex (chord joins 0 and 20)"); ax.set_ylabel("stationary probability"); ax.legend(frameon=False, fontsize=8)
ax.set_xlim(-1, 40); fig.tight_layout(); fig.savefig(FIG_DIR / "fig_ring.pdf")
print("== F4. ring 40: Parry mass on chord ends %.4f ; simple %.4f ; lam %.5f" % (pm[0] + pm[m], ps[0] + ps[m], w[-1]))
# Figure 5: diluted lattice (the sample of T12)
r2 = np.random.default_rng(0); L = 40; q = 0.1; G = nx.grid_2d_graph(L, L, periodic=True)
G.remove_edges_from([e for e in G.edges() if r2.random() < q]); G = G.subgraph(max(nx.connected_components(G), key=len)).copy()
nodes = list(G.nodes()); A = nx.to_numpy_array(G, nodelist=nodes); w, V = np.linalg.eigh(A); pm = V[:, -1] ** 2; d = A.sum(1); ps = d / d.sum()
fig, ax = plt.subplots(1, 2, figsize=(5.6, 2.9))
for a_, p_, t_ in ((ax[0], ps, "Simple walk"), (ax[1], pm, "Parry walk")):
    img = np.zeros((L, L))
    for (x, y), val in zip(nodes, p_): img[x, y] = val
    a_.imshow(img, cmap="viridis"); a_.set_title(t_, fontsize=9); a_.axis("off")
fig.tight_layout(); fig.savefig(FIG_DIR / "fig_lattice.png", dpi=220)
