# Test: How Spacetime Structure Is Created in the 1D Tension Chain

*Run on 14 December 2026. Code: `spacetime_experiment.py` (full listing in the appendix). Data: `spacetime_results.json`. Log: `spacetime_run_log.txt`.*

## 1. What was tested

The original 1D mechanism of the framework says that a seed with a small transverse perturbation quenches into a growing entanglement network, and that this is the first stage of spacetime. This experiment tests the quantitative claims of that stage on the model itself, the transverse-field Ising chain

H = −J Σ σˣ_j σˣ_{j+1} − h Σ σᶻ_j,

solved exactly through the Jordan-Wigner free-fermion mapping (periodic chain, N = 240, block of 40 sites, J = 1).

**What this can test.** Entanglement growth, the speed of the causal cone, the entanglement clock, saturation, and the emergent CFT at the critical point.
**What it cannot test.** The later stages: percolation to 2D, curvature, Lorentz invariance in 3+1 dimensions, gravity. Those are not in this model.

**An important caveat first.** The chain's connectivity is built into the Hamiltonian. Space as an adjacency graph is therefore *given*. What the quench creates is a **relational structure** on it: correlations, a causal cone, a clock and an arrow of time.

## 2. Method and validation

- **Solver.** Majorana covariance matrix Γ(t) = e^(At) Γ(0) e^(Aᵀt); block entropy from the eigenvalues of iΓ restricted to the block.
- **Seeds.** The product state with all σᶻ = +1 (h₀ = ∞), and ground states of weaker fields h₀ = 3 and 1.5.
- **Validation against exact diagonalisation** of the spin chain (N = 8, block of 3 sites, h = 0.4, 1.0, 2.0): quench entropies at four times agree to 1.3e-14 or better, and ground-state entropies to 4.2e-15. The signs of the wrap-around coupling were settled by this comparison (antiperiodic fermions in the even-parity sector).
- **Quasiparticle prediction** (Calabrese-Cardy): S(t) = ∫_{−π}^{π} dk/2π · s(n_k) · min(2|v_k| t, ℓ), with s the binary entropy of the mode occupation n_k = sin²(Δθ_k/2) and v_k = dε/dk. The group velocity has maximum 2 min(J, h).

Two coding errors were found and fixed during development: the entropy used the wrong subset of eigenvalues (it gave exactly half the correct value), and an early version of the fronts test let the pair front run past half the ring.

## 3. Results

### 3.1 Entanglement growth

Block entropy S(t) of 40 sites after the quench. Fit window: early linear regime, before the fastest quasiparticles reach the block edge.

| Seed → field | max velocity 2 min(J,h) | measured slope dS/dt | quasiparticle slope | document's claim 4J | measured / 4J | R² of linear fit | median late-time deviation from the quasiparticle curve | clock error |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ∞ → 0.2 | 0.4 | 0.2533 | 0.2546 | 4 | 0.063 | 0.99998 | 3.2% | 9.6% |
| ∞ → 0.5 | 1.0 | 0.6329 | 0.6366 | 4 | 0.158 | 0.99988 | 2.7% | 9.2% |
| ∞ → 1.0 | 2.0 | 1.2744 | 1.2732 | 4 | 0.319 | 0.99999 | 1.4% | 4.5% |
| ∞ → 2.0 | 2.0 | 0.4421 | 0.4444 | 4 | 0.111 | 0.99986 | 2.6% | 8.7% |
| 3.0 → 0.5 | 1.0 | 0.5491 | 0.5523 | 4 | 0.137 | 0.99971 | 3.4% | 11.4% |
| 1.5 → 0.5 | 1.0 | 0.4327 | 0.4392 | 4 | 0.108 | 0.99906 | 4.8% | 17.2% |

- The quasiparticle picture reproduces the exact slope to within 1.5% in all six cases.
- Entropy is monotone increasing before saturation in all six cases (fraction of non-decreasing steps 1.000).
- The largest slope is at the critical point h = J, where it equals 1.2732 ≈ 4J/π to five digits. The entropy density of the long-time state there equals 0.38629, which agrees with ln 4 − 1 to the same accuracy. These two closed forms are numerical coincidences to five digits, not proved here.
- A weaker seed (h₀ = 3 or 1.5 instead of ∞) lowers the production rate (0.549 and 0.433 against 0.633).

### 3.2 Saturation and the area law

Entropy per site at t = 50, h = J, for block lengths ℓ = 5, 10, 20, 40, 60: 0.425, 0.406, 0.396, 0.390, 0.346. The entropy density of the long-time state is 0.386. The values approach it as the block shrinks (for ℓ = 60 the slow modes have not yet saturated at t = 50).

**The saturation value grows in proportion to ℓ. That is a volume law,** the entropy density of a generalized Gibbs state. The *area law* (entropy independent of ℓ) belongs to ground states: for the ground state at h = 0.5 the block entropy is 0.69899 for ℓ = 16, 32 and 64 (growth from 32 to 64 is 7e-13), and at h = 2.0 it is 0.17769, equally constant.

### 3.3 Causal cone and correlation cone

Velocities fitted over the window before the front reaches half the ring (R² between 0.997 and 0.9999 in all cases).

| h | 2 min(J,h) | operator front (threshold 1e-6) | operator front by threshold 1e-2, 1e-4, 1e-6, 1e-8 | correlation front | mutual-information front | ratio of MI front to 2 min(J,h) |
| --- | --- | --- | --- | --- | --- | --- |
| 0.5 | 1.00 | 1.189 | 1.042, 1.125, 1.189, 1.265 | 2.192 | 2.182 | 2.18 |
| 1.0 | 2.00 | 2.221 | 2.048, 2.155, 2.221, 2.264 | 4.279 | 4.185 | 2.09 |
| 2.0 | 2.00 | 2.336 | 2.048, 2.221, 2.336, 2.427 | 4.427 | 4.333 | 2.17 |

- **The causal (operator) cone moves at the maximal quasiparticle velocity 2 min(J, h).** The measured value depends on the detection threshold: it is within about 4 percent of 2 min(J,h) at threshold 10⁻² and drifts upward for smaller thresholds, as expected for the exponentially small tail of the front.
- **Correlations and mutual information spread at twice that speed.** The two members of an entangled pair fly apart in opposite directions, so their separation grows at 2c.
- **At t = 0 the product state has exactly zero mutual information between every pair of sites** (checked for separations 1 to 29: 0.0). Afterwards the number of correlated pairs grows linearly in time, at the rate of the mutual-information front.

### 3.4 Emergent CFT at the critical point

Ground state at h = J, N = 256, block lengths 4 to 128: S(ℓ) = (c/3) ln[(N/π) sin(πℓ/N)] + const, with fitted c = 0.5001 (R² = 0.99999997). The expected value is c = 1/2, the Ising CFT.

## 4. Scorecard of the document's claims

| Claim in the 1D mechanism | Result |
| --- | --- |
| Entropy grows linearly, S ≈ 2 v_E t | **confirmed** as linear growth (R² ≥ 0.999) |
| with v_E ≈ 2J, i.e. slope 4J | **refuted**: measured slopes are 0.06 to 0.32 of 4J (0.253, 0.633, 1.274, 0.442 for h = 0.2, 0.5, 1, 2) |
| Pairs propagate ballistically at ≈ 2J | **refuted for h < J**: the maximal velocity is 2 min(J,h) (0.4 at h = 0.2) |
| Entropy saturates at a value ∝ ℓ ("area law in 1D") | **proportionality confirmed, name wrong**: this is a volume law; the area law is the ground-state statement |
| Entanglement density ρ_ent ≈ 2Jt | **refuted** by the same factor |
| Entanglement clock t = S/(4J) | **refuted as calibrated** (it runs at 0.32 of the true rate at best); **confirmed as a clock** with the measured slope: S/slope tracks t within 4.5 to 17% median error in the window, and S is monotone |
| Lieb-Robinson speed gives the emergent speed of light, c ≈ 2J | **confirmed only for h ≥ J**; for h < J it is 2h |
| An emergent CFT at the critical point | **confirmed**: c = 0.5001 |
| Percolation threshold ρ_c = J/2h and t_c = 1/(4h) | **not testable here**; note that any time computed with the rate 4J changes by the factors above |
| Emergent metric, Lorentz invariance in 3+1, gravity | **not testable here** |

## 5. How structure is created, in this model

1. **Before the quench** the product state has no correlations between sites: mutual information 0.0 for every pair. The lattice exists only as the Hamiltonian's connectivity.
2. **A relational structure appears**: entanglement and correlations grow linearly from zero, at a rate set by the post-quench dispersion and the seed (slope 0.25 to 1.27 for J = 1).
3. **A causal cone appears** at speed 2 min(J,h); the correlation cone, wider by a factor 2, defines the region over which mutual-information links exist.
4. **A clock and an arrow of time appear**: S(t) is monotone before saturation, and S divided by its measured slope reproduces t.
5. **At saturation** the block carries a volume-law entropy, a generalized Gibbs state; the memory of the product seed survives only in the conserved quantities.
6. **At the critical point** h = J the equilibrium structure is an Ising CFT with c = 1/2.

## 6. Limits

- The chain is one-dimensional and its adjacency is built into H. The experiment does not create the graph, a metric, a dimension or curvature.
- The causal-cone velocity depends on the detection threshold; the exact asymptotic value is 2 min(J,h) from the dispersion, and the measured values converge toward it only slowly.
- Only product and ground-state seeds were used. The document's "balanced tension" seed was not given a precise state, so these two families stand in for it.
- N = 240, block ℓ = 40. Finite-size and finite-time effects are visible (up to 17 percent in the clock error).
- The closed forms 4J/π and ln 4 − 1 are numerical observations at five digits.

## 7. Files

- `spacetime_experiment.py`: the full code (listed below).
- `spacetime_results.json`: all numbers.
- `spacetime_run_log.txt`: the console output of the run.

Run with `python spacetime_experiment.py --part validate quench fronts ground report` (about 15 seconds; needs numpy and scipy).

## Appendix: full code

```python
#!/usr/bin/env python3
"""
Spacetime-creation experiment on the 1D tension chain (transverse-field Ising model).

Model        H = -J sum_j sx_j sx_{j+1} - h sum_j sz_j      (periodic chain, even parity sector <-> antiperiodic free fermions)
Seed         a product state (all sz = +1, i.e. h0 = infinity) or the ground state of a weaker field h0.
Question     how do locality, a causal cone, a clock and a geometry appear when the seed is quenched?

Parts
  validate   free-fermion solver versus exact diagonalisation of the spin chain (N = 8)
  quench     block entanglement S(t): growth rate, light cone velocity, saturation, versus the quasiparticle picture
  fronts     causal cone from correlations and from mutual information; no geometry at t = 0
  ground     ground-state entanglement: central charge c = 1/2 at h = J (emergent CFT), area law away from it
  report     combine the saved results into reports/spacetime_results.json and print the tables

Usage        python spacetime_experiment.py --part validate quench fronts ground report
Needs        numpy, scipy.   Results are written to ./spacetime_results/*.json
"""
import argparse, json, math, os, time
from functools import reduce
import numpy as np
import scipy.linalg as la

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'spacetime_results')
os.makedirs(OUT, exist_ok=True)

# =============================================================== exact diagonalisation of the spin chain
SX = np.array([[0, 1], [1, 0]], complex); SZ = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2, dtype=complex)


def spin_op(o, j, N):
    return reduce(np.kron, [o if i == j else I2 for i in range(N)])


def spin_H(N, J, h):
    H = np.zeros((2 ** N, 2 ** N), complex)
    for j in range(N):
        H -= J * spin_op(SX, j, N) @ spin_op(SX, (j + 1) % N, N)
        H -= h * spin_op(SZ, j, N)
    return H


def spin_block_entropy(psi, N, l):
    s = la.svdvals(psi.reshape(2 ** l, 2 ** (N - l))) ** 2
    s = s[s > 1e-14]
    return float(-np.sum(s * np.log(s)))


# =============================================================== Majorana free-fermion solver
def build_A(N, J, h):
    """H = (i/4) sum A_ab g_a g_b, Majoranas a_j = 2j, b_j = 2j+1, antiperiodic wrap-around (even parity sector)."""
    A = np.zeros((2 * N, 2 * N))
    for j in range(N):
        a, b = 2 * j, 2 * j + 1
        A[a, b] += 2 * h; A[b, a] -= 2 * h
        j2 = (j + 1) % N
        sg = -1.0 if j == N - 1 else 1.0
        A[b, 2 * j2] += 2 * J * sg; A[2 * j2, b] -= 2 * J * sg
    return A


def gamma_product_up(N):
    G = np.zeros((2 * N, 2 * N))
    for j in range(N):
        G[2 * j, 2 * j + 1] = -1.0; G[2 * j + 1, 2 * j] = 1.0
    return G


def gamma_ground(A):
    """Ground-state covariance Gamma = i sign(iA) (minimises E = (1/4) sum A_ab Gamma_ab)."""
    w, V = np.linalg.eigh(1j * A)
    return ((V * np.sign(w)) @ V.conj().T * 1j).real


def evolver(A):
    w, V = np.linalg.eigh(1j * A)
    def at(G0, t):
        R = ((V * np.exp(-1j * w * t)) @ V.conj().T).real
        return R @ G0 @ R.T
    return at


def block_entropy(G, sites):
    idx = np.array([k for j in sites for k in (2 * j, 2 * j + 1)])
    ev = np.linalg.eigvalsh(1j * G[np.ix_(idx, idx)])
    nu = np.clip(ev[ev > 0], 0, 1 - 1e-15)
    p = (1 + nu) / 2
    return float(-np.sum(p * np.log(p) + (1 - p) * np.log(1 - p)))


def mutual_info_modes(G, i, j):
    return block_entropy(G, [i]) + block_entropy(G, [j]) - block_entropy(G, [i, j])


# =============================================================== quasiparticle picture
def s_ent(n):
    n = np.clip(n, 1e-300, 1 - 1e-16)
    return -n * np.log(n) - (1 - n) * np.log(1 - n)


def bog_angle(J, h, k):
    return np.arctan2(J * np.sin(k), h - J * np.cos(k))


def qp_data(J, h, h0, Nk=40000):
    k = np.linspace(-math.pi, math.pi, Nk, endpoint=False) + math.pi / Nk
    th0 = np.zeros_like(k) if h0 is None else bog_angle(J, h0, k)
    n = np.sin((bog_angle(J, h, k) - th0) / 2) ** 2
    v = 2 * J * h * np.sin(k) / np.sqrt(J * J + h * h - 2 * J * h * np.cos(k))
    return dict(s=s_ent(n), v=v, Nk=Nk)


def qp_entropy(q, ell, t):
    return float(np.sum(q['s'] * np.minimum(2 * np.abs(q['v']) * t, ell)) / q['Nk'])


def qp_slope(q):
    return float(np.sum(q['s'] * 2 * np.abs(q['v'])) / q['Nk'])


def qp_entropy_density(q):
    return float(np.sum(q['s']) / q['Nk'])


def fit_line(x, y):
    p = np.polyfit(x, y, 1)
    r = np.corrcoef(x, y)[0, 1] ** 2
    return float(p[0]), float(p[1]), float(r)


def save(name, obj):
    with open(os.path.join(OUT, name + '.json'), 'w') as f:
        json.dump(obj, f, indent=1)


def load(name):
    with open(os.path.join(OUT, name + '.json')) as f:
        return json.load(f)


# =============================================================== part: validate
def part_validate():
    N, l, J = 8, 3, 1.0
    rows = []
    for h in [0.4, 1.0, 2.0]:
        H = spin_H(N, J, h)
        psi0 = np.zeros(2 ** N, complex); psi0[0] = 1
        A = build_A(N, J, h); G0 = gamma_product_up(N); ev = evolver(A)
        diffs = []
        for t in [0.3, 0.9, 1.7, 3.1]:
            s_ed = spin_block_entropy(la.expm(-1j * H * t) @ psi0, N, l)
            s_ff = block_entropy(ev(G0, t), range(l))
            diffs.append(abs(s_ed - s_ff))
        # ground state: even-parity sector of the spin chain
        w, V = np.linalg.eigh(H)
        parity = reduce(np.kron, [SZ] * N)
        gs = None
        for k in range(len(w)):
            if abs(np.vdot(V[:, k], parity @ V[:, k]).real - 1) < 1e-8:
                gs = V[:, k]; break
        s_gs_ed = spin_block_entropy(gs, N, l)
        s_gs_ff = block_entropy(gamma_ground(A), range(l))
        rows.append(dict(h=h, max_quench_diff=max(diffs), ground_diff=abs(s_gs_ed - s_gs_ff)))
    save('validate', rows)
    for r in rows:
        print(f"h = {r['h']}: max |S_ED - S_FF| over 4 times = {r['max_quench_diff']:.1e}; ground state difference {r['ground_diff']:.1e}")


# =============================================================== part: quench
CASES = [(None, 0.2), (None, 0.5), (None, 1.0), (None, 2.0), (3.0, 0.5), (1.5, 0.5)]


def part_quench(N=240, ell=40, J=1.0):
    block = range(100, 100 + ell)
    results = []
    for h0, h in CASES:
        t0 = time.time()
        q = qp_data(J, h, h0)
        vmax = 2 * min(J, h)
        T = min(0.9 * N / (2 * vmax), 3.0 * ell / (2 * vmax * 0.5))
        T = float(min(T, 110.0))
        ts = np.linspace(0, T, 56)
        A = build_A(N, J, h); ev = evolver(A)
        G0 = gamma_product_up(N) if h0 is None else gamma_ground(build_A(N, J, h0))
        S = np.array([block_entropy(ev(G0, t), block) for t in ts])
        Sqp = np.array([qp_entropy(q, ell, t) for t in ts])
        t_lin = 0.5 * ell / (2 * vmax)
        win = (ts >= 0.15 * t_lin) & (ts <= 0.7 * t_lin * 2)
        win &= ts <= 0.7 * ell / (2 * vmax)
        slope_num, icpt, r2 = fit_line(ts[win], S[win])
        sl_qp = qp_slope(q)
        late = ts > 0.5 * ell / (2 * vmax)
        dev = float(np.median(np.abs(S[late] / Sqp[late] - 1)))
        sat_pred = ell * qp_entropy_density(q)
        incr = float(np.mean(np.diff(S[ts <= 1.0 * ell / (2 * vmax)]) >= -1e-9))
        # clock: tau = S / slope_qp against the true t inside the linear window
        clk = float(np.median(np.abs(S[win] / sl_qp / ts[win] - 1)))
        results.append(dict(h0=h0, h=h, vmax=vmax, T=T, window=[float(ts[win][0]), float(ts[win][-1])],
                            slope_num=slope_num, slope_qp=sl_qp, slope_doc=4.0 * J, r2=r2,
                            ratio_to_doc=slope_num / (4.0 * J), vE_eff=slope_num / 2.0,
                            median_dev_late=dev, S_final=float(S[-1]), S_sat_pred=sat_pred, monotone_fraction=incr,
                            clock_median_err=clk, ts=ts.tolist(), S=S.tolist(), S_qp=Sqp.tolist(), seconds=time.time() - t0))
        r = results[-1]
        print(f"h0={h0}, h={h}: vmax {vmax:.2f}; slope exact {slope_num:.4f} (R2 {r2:.5f}), quasiparticle {sl_qp:.4f}, document's 4J = 4; "
              f"late-time |S/S_qp - 1| {dev:.3f}; S(T)={S[-1]:.3f} vs {sat_pred:.3f}; monotone {incr:.3f}; clock error {clk:.3f}  [{time.time() - t0:.0f}s]")
    # area law: S(t = T) against block length at h = J
    area = []
    A = build_A(N, J, 1.0); ev = evolver(A); G0 = gamma_product_up(N); q = qp_data(J, 1.0, None)
    t_fix = 50.0
    G = ev(G0, t_fix)
    for l_ in [5, 10, 20, 40, 60]:
        s = block_entropy(G, range(100, 100 + l_))
        area.append(dict(ell=l_, S=s, S_qp=qp_entropy(q, l_, t_fix), S_per_site=s / l_))
    s_gge = qp_entropy_density(q)
    save('quench', dict(cases=results, area=area, s_gge=s_gge, N=N, ell=ell))
    print('area law at h = J, t = 50: ' + '; '.join(f"l={a['ell']}: S/l = {a['S_per_site']:.3f}" for a in area) + f"; GGE density {s_gge:.3f}")


# =============================================================== part: fronts
def part_fronts(N=240, J=1.0):
    """Three fronts.
    operator front      the Heisenberg propagator R(t)_{0r} = amplitude with which a Majorana operator at site 0 reaches site r.  This is the
                        causal (Lieb-Robinson) cone of the emergent geometry; its speed should be the maximal quasiparticle velocity 2 min(J, h).
    correlation front   the change of the equal-time covariance between site 0 and site r; entangled pairs fly apart in opposite directions,
                        so this front should move at twice that speed.
    mutual-information front   the same for the fermionic mutual information I(0:r)."""
    out = []
    for h in [0.5, 1.0, 2.0]:
        c_exp = 2 * min(J, h)
        A = build_A(N, J, h); w, V = np.linalg.eigh(1j * A); G0 = gamma_product_up(N)
        I0 = max(mutual_info_modes(G0, 0, r) for r in range(1, 30))
        r_max = N // 2 - 1
        t_max = 0.85 * r_max / (2 * c_exp)                   # keep the pair front inside half the ring
        ts = np.arange(6.0, t_max + 1e-9, 2.0)
        rf_op, rf_corr, rf_mi, npairs = [], [], [], []
        op_th = {th: [] for th in (1e-2, 1e-4, 1e-6, 1e-8)}
        for t in ts:
            R = ((V * np.exp(-1j * w * t)) @ V.conj().T).real
            G = R @ G0 @ R.T
            op = np.array([max(abs(R[0, 2 * r]), abs(R[0, 2 * r + 1]), abs(R[1, 2 * r]), abs(R[1, 2 * r + 1])) for r in range(1, r_max + 1)])
            D = np.abs(G - G0)
            dr = np.array([max(D[0, 2 * r], D[0, 2 * r + 1], D[1, 2 * r], D[1, 2 * r + 1]) for r in range(1, r_max + 1)])
            mi = np.array([mutual_info_modes(G, 0, r) for r in range(1, r_max + 1)])
            front = lambda a, th: int(np.max(np.nonzero(a > th)[0]) + 1) if np.any(a > th) else 0
            rf_op.append(front(op, 1e-6)); rf_corr.append(front(dr, 1e-6)); rf_mi.append(front(mi, 1e-9))
            for th in op_th:
                op_th[th].append(front(op, th))
            npairs.append(int(np.sum(mi > 1e-9)))
        c_op, _, r2o = fit_line(ts, np.array(rf_op, float))
        c_corr, _, r2c = fit_line(ts, np.array(rf_corr, float))
        c_mi, _, r2m = fit_line(ts, np.array(rf_mi, float))
        c_np, _, r2n = fit_line(ts, np.array(npairs, float))
        c_th = {str(th): fit_line(ts, np.array(v, float))[0] for th, v in op_th.items()}
        out.append(dict(h=h, c_op_by_threshold=c_th, c_expected=c_exp, c_op=c_op, r2_op=r2o, c_corr=c_corr, r2_corr=r2c, c_mi=c_mi, r2_mi=r2m, pairs_slope=c_np, r2_pairs=r2n,
                        I_at_t0=I0, ts=ts.tolist(), rf_op=rf_op, rf_corr=rf_corr, rf_mi=rf_mi, npairs=npairs))
        print(f"h = {h}: maximal quasiparticle velocity 2 min(J,h) = {c_exp:.2f}; operator front {c_op:.3f} (R2 {r2o:.4f}); "
              f"correlation front {c_corr:.3f} (R2 {r2c:.4f}); mutual-information front {c_mi:.3f} (R2 {r2m:.4f}) = {c_mi / c_exp:.2f} x the quasiparticle velocity; "
              f"mutual information at t = 0: {I0:.1e}")
        print("   operator-front velocity versus detection threshold: " + ', '.join(f"{th}: {v:.3f}" for th, v in c_th.items()))
    save('fronts', out)


# =============================================================== part: ground
def part_ground(N=256, J=1.0):
    out = dict(critical=[], offcrit=[])
    A = build_A(N, J, 1.0); G = gamma_ground(A)
    ells = [4, 8, 16, 32, 64, 128]
    S = [block_entropy(G, range(0, l_)) for l_ in ells]
    x = [math.log(N / math.pi * math.sin(math.pi * l_ / N)) for l_ in ells]
    slope, icpt, r2 = fit_line(np.array(x), np.array(S))
    out['critical'] = dict(ells=ells, S=S, slope=slope, c_fit=3 * slope, intercept=icpt, r2=r2)
    print(f"h = J: S(l) = (c/3) ln[(N/pi) sin(pi l/N)] + const, fitted c = {3 * slope:.4f} (R2 {r2:.6f}); expected c = 1/2")
    for h in [0.5, 2.0]:
        G = gamma_ground(build_A(N, J, h))
        S = {l_: block_entropy(G, range(0, l_)) for l_ in [16, 32, 64]}
        out['offcrit'].append(dict(h=h, S=S, growth_32_to_64=S[64] - S[32]))
        print(f"h = {h}: S(16), S(32), S(64) = {S[16]:.5f}, {S[32]:.5f}, {S[64]:.5f}  (area law: saturated, growth 32 to 64 = {S[64] - S[32]:.1e})")
    save('ground', out)


# =============================================================== part: report
def part_report():
    d = {k: load(k) for k in ['validate', 'quench', 'fronts', 'ground']}
    for c in d['quench']['cases']:
        for key in ['ts', 'S', 'S_qp']:
            c.pop(key, None)
    with open(os.path.join(OUT, 'spacetime_results.json'), 'w') as f:
        json.dump(d, f, indent=1)
    print('combined results written to spacetime_results/spacetime_results.json')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', nargs='+', default=['validate', 'quench', 'fronts', 'ground', 'report'])
    a = ap.parse_args()
    for p in a.part:
        t = time.time()
        print(f'=== {p} ===')
        globals()['part_' + p]()
        print(f'({time.time() - t:.0f} s)')

```
