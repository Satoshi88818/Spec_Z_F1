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
