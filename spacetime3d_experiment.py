#!/usr/bin/env python3
"""
Spacetime experiment, extended to 3D and to infinity.

Models (all free fermions, so exactly solvable in any dimension)
  hopping    H = -sum_<xy> c^dag_x c_y on the hypercubic lattice Z^d   (dispersion -2 sum_a cos k_a)
  dirac      H(k) = 2 sum_a sin(k_a) alpha_a + m beta                 (lattice Dirac fermion, relativistic near k = 0)
Seeds        the Neel (checkerboard) product state for quenches; the vacuum (filled negative band) for ground states.

Key analytical reduction (verified here against brute force in d = 1, 2, 3 and against exact diagonalisation in d = 1):
  Neel quench on Z^d, hopping H.  For a box A = prod_a [0, l_a):
      C_A(t) = (1/2) [ 1 + M_1(l_1) (x) ... (x) M_1(l_d) ],      M_1(l)_{ij} = (-1)^j i^(i-j) J_(i-j)(4t)
  so the entanglement entropy is  S_A(t) = sum over (i_1..i_d) of H2( (1 + mu_{i_1}...mu_{i_d}) / 2 ),
  mu = eigenvalues of M_1.  This is exact on the INFINITE lattice (J = Bessel function), in every dimension.

Parts
  validate   exact diagonalisation (d = 1); brute force on tori (d = 1..3); infinite lattice versus large torus
  growth     entanglement growth rate: boundary law in d = 1, 2, 3 and up to d = 8; box shapes; dimension estimator
  cones      causal cone shape: hopping (hypercube) versus Dirac (isotropic ball) in d = 2, 3
  ground     vacuum entanglement: area law versus Fermi-surface violation, dimension estimator, 1D central charge
  infinity   infinite time (relaxation exponents d/2), infinite volume (finite-size onset), infinite dimension (d -> 8)
  modular    entanglement Hamiltonian of an interval versus the Bisognano-Wichmann form
  interacting  exact diagonalisation of the spinless t-V model on small clusters (d = 1, 2, 3): V = 0 reproduces the free-fermion
               results to ~1e-12; V > 0 shows how interactions change Neel-quench entanglement growth and ground-state entropy
  dynamics   interacting quench dynamics on larger chains (Lanczos / sparse ED up to L = 20): entanglement growth rate versus V and L, Loschmidt echo and
             recurrences, mutual-information fronts (with a free-fermion calibration of the front estimator)
  walls      domain walls of the strongly interacting t-V model: on an odd ring a single '00' wall has the exact dispersion -2 t cos(Q) per two-site step, so it moves
             at 4 t (twice the free-fermion 2 t); spectrum, dynamics versus the exact one-wall problem, velocity versus V, particle-hole mirror; at finite V the
             wall is the kink of the gapped XXZ chain (Delta = V/2) with the exact Bethe-ansatz dispersion, checked against momentum-resolved ED down to V = 3
  fronts     how the mutual-information front of the Neel quench (absolute-threshold onset estimator) depends on V, compared with the vacuum excitation velocity; a truncation
             ladder in the number of nearest-neighbour pairs.  NOTE: with an absolute threshold the strong-V front reads too slow (the MI at the front decays fast with distance);
             see tba and mpsfronts for the resolution
  tba        quench-action / TBA solution of the Neel -> gapped XXZ quench (Wouters et al. 2014, Brockmann et al. 2014): validated by the closed-form rho_1h, the magnetisation and energy
             sum rules and by the dressing on the ground state (exact kink velocity); gives the dressed string velocities, the light-cone speed of the quench state and the
             asymptotic entanglement growth rate
  mpsfronts  OPTIONAL (not in the default run, ~4 min): matrix-product-state (TEBD) evolution of the Neel quench on 44 sites, validated against ED and the exact free-fermion result;
             mutual-information fronts out to r = 18 with a threshold relative to the peak MI (which removes the amplitude-decay bias), and the single-cut entanglement slope,
             both compared with the TBA prediction
  report     combine the saved results

Usage      python spacetime3d_experiment.py --part validate growth cones ground infinity modular interacting dynamics walls fronts tba report
Needs      numpy, scipy.   Results are written to ./spacetime3d_results/*.json
"""
import argparse, json, math, os, time
from functools import reduce
import numpy as np
import scipy.linalg as la
from scipy.special import jv
from scipy.optimize import least_squares, curve_fit, brentq
from scipy.ndimage import map_coordinates
from scipy.sparse.csgraph import shortest_path
from itertools import combinations
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, expm_multiply

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'spacetime3d_results')
os.makedirs(OUT, exist_ok=True)
LN2 = math.log(2.0)


def save(name, obj):
    with open(os.path.join(OUT, name + '.json'), 'w') as f:
        json.dump(obj, f, indent=1, default=float)


def load(name):
    with open(os.path.join(OUT, name + '.json')) as f:
        return json.load(f)


# ---- pass/fail registry: every quantitative claim the script makes is turned into a check.
#      FAIL = a claim that must hold (makes the run exit non-zero); WARN = a known limitation or an unexplained discrepancy that is reported but not fatal.
CHECKS = []


def check(part, name, ok, detail='', severity='fail'):
    ok = bool(ok)
    status = 'PASS' if ok else ('FAIL' if severity == 'fail' else 'WARN')
    CHECKS.append(dict(part=part, name=name, status=status, detail=detail))
    print(f'  [{status}] {name}' + (f' -- {detail}' if detail else ''))
    return ok


def save_checks(part):
    path = os.path.join(OUT, 'checks.json')
    allc = json.load(open(path)) if os.path.exists(path) else {}
    allc[part] = [c for c in CHECKS if c['part'] == part]
    with open(path, 'w') as f:
        json.dump(allc, f, indent=1)


def summary():
    allc = json.load(open(os.path.join(OUT, 'checks.json'))) if os.path.exists(os.path.join(OUT, 'checks.json')) else {}
    rows = [c for cs in allc.values() for c in cs]
    n = {s: sum(c['status'] == s for c in rows) for s in ('PASS', 'WARN', 'FAIL')}
    print('\n================ summary of checks ================')
    for part, cs in allc.items():
        print(f"{part:12s} " + '  '.join(f"{s} {sum(c['status'] == s for c in cs)}" for s in ('PASS', 'WARN', 'FAIL')))
    for c in rows:
        if c['status'] != 'PASS':
            print(f"  [{c['status']}] {c['part']}: {c['name']} -- {c['detail']}")
    print(f"TOTAL: {n['PASS']} passed, {n['WARN']} warnings, {n['FAIL']} failed")
    return n['FAIL']


def H2(lam):
    lam = np.clip(lam, 1e-300, 1 - 1e-16)
    return -(lam * np.log(lam) + (1 - lam) * np.log(1 - lam))


def deficit(x):
    """ln 2 - H2((1+x)/2), accurate for small |x|."""
    x = np.clip(x, -1 + 1e-16, 1 - 1e-16)
    return 0.5 * ((1 + x) * np.log1p(x) + (1 - x) * np.log1p(-x))


# =============================================================== the exact reduction
def M1_infinite(ell, t):
    i = np.arange(ell)[:, None]; j = np.arange(ell)[None, :]
    return ((-1.0) ** j) * (1j ** (i - j)) * jv(i - j, 4 * t)


def M1_torus(L, ell, t):
    q = 2 * np.pi * np.arange(L) / L
    x = np.arange(L)
    u = (np.exp(1j * np.outer(x, q)) * np.exp(2j * np.cos(q) * t)) @ np.exp(-1j * np.outer(q, x)) / L
    ub = u[:ell, :]
    return (ub * ((-1.0) ** np.arange(L))) @ ub.conj().T


def mus(ell, t):
    return np.linalg.eigvalsh(M1_infinite(ell, t))


def box_entropy(ells, t, mu_cache=None):
    """Exact entropy of the box prod [0, l_a) after the Neel quench on the infinite lattice Z^d."""
    prod = np.array([1.0])
    for l in ells:
        m = mu_cache[(l, t)] if mu_cache is not None and (l, t) in mu_cache else mus(l, t)
        prod = np.multiply.outer(prod, m).ravel()
    return float(np.sum(H2(0.5 * (1 + prod))))


def box_deficit(ells, t):
    prod = np.array([1.0])
    for l in ells:
        prod = np.multiply.outer(prod, mus(l, t)).ravel()
    return float(np.sum(deficit(prod)))


def qp_box_entropy(ells, t, Nk=20000):
    """Quasiparticle prediction S = ln2 [ prod l_a - prod_a f_a(t) ],  f_a(t) = int dk/2pi (l_a - 4 t |sin k|)_+ ."""
    k = np.linspace(-math.pi, math.pi, Nk, endpoint=False) + math.pi / Nk
    f = [np.mean(np.maximum(l - 4 * t * np.abs(np.sin(k)), 0.0)) for l in ells]
    return LN2 * (np.prod(ells) - np.prod(f))


# =============================================================== part: validate
def part_validate():
    res = {}
    # (1) exact diagonalisation: open chain of 10 spinless fermions, Neel state, block of first 3 sites
    N, l = 10, 3
    dim = 2 ** N

    def cdag(j):
        M = np.zeros((dim, dim))
        for s in range(dim):
            if not (s >> j) & 1:
                M[s | (1 << j), s] = 1.0     # JW strings cancel in nearest-neighbour hopping on an open chain
        return M
    H = np.zeros((dim, dim))
    for j in range(N - 1):
        T = cdag(j) @ cdag(j + 1).T
        H -= T + T.T
    neel = sum(1 << j for j in range(0, N, 2))
    psi0 = np.zeros(dim); psi0[neel] = 1
    h1 = -(np.eye(N, k=1) + np.eye(N, k=-1))
    ed_diffs = []
    for t in [0.4, 1.1, 2.3]:
        psi = la.expm(-1j * H * t) @ psi0
        M = psi.reshape(2 ** (N - l), 2 ** l)            # the first l sites are the least significant bits
        s = la.svdvals(M) ** 2; s = s[s > 1e-14]
        s_ed = float(-np.sum(s * np.log(s)))
        U = la.expm(-1j * h1 * t)
        occ = np.arange(0, N, 2)
        C = U[:l, :][:, occ] @ U[:l, :][:, occ].conj().T
        s_cm = float(np.sum(H2(np.linalg.eigvalsh(C))))
        ed_diffs.append(abs(s_ed - s_cm))
    res['ed_max_diff'] = max(ed_diffs)
    print(f'exact diagonalisation (open chain, 10 sites, block of 3): max |S_ED - S_correlation-matrix| = {max(ed_diffs):.1e}')
    # (2) brute force on tori versus the reduction (torus matrix)
    def brute(L, d, ell, t):
        q = 2 * np.pi * np.arange(L) / L; x = np.arange(L)
        u = (np.exp(1j * np.outer(x, q)) * np.exp(2j * np.cos(q) * t)) @ np.exp(-1j * np.outer(q, x)) / L
        ub = u[:ell, :]
        U = reduce(np.kron, [ub] * d)
        idx = np.indices((L,) * d).reshape(d, -1).sum(axis=0)
        occ = (idx % 2 == 0)
        return float(np.sum(H2(np.linalg.eigvalsh(U[:, occ] @ U[:, occ].conj().T))))
    rows = []
    for d, L, ell, t in [(1, 24, 5, 1.3), (2, 12, 3, 1.1), (2, 16, 4, 1.9), (3, 8, 2, 0.9), (3, 10, 3, 1.4)]:
        m = np.linalg.eigvalsh(M1_torus(L, ell, t))
        prod = reduce(np.multiply.outer, [m] * d).ravel()
        s_red = float(np.sum(H2(0.5 * (1 + prod))))
        rows.append(dict(d=d, L=L, ell=ell, t=t, brute=brute(L, d, ell, t), reduction=s_red))
        rows[-1]['diff'] = abs(rows[-1]['brute'] - s_red)
        print(f"brute force vs reduction, d = {d}, L = {L}, l = {ell}, t = {t}: {rows[-1]['brute']:.10f} vs {s_red:.10f} (diff {rows[-1]['diff']:.1e})")
    res['brute'] = rows
    # (3) infinite lattice versus a large torus
    inf_rows = []
    for d, L, ell, t in [(1, 200, 8, 6.0), (2, 100, 6, 5.0), (3, 48, 4, 3.0)]:
        m_t = np.linalg.eigvalsh(M1_torus(L, ell, t))
        s_t = float(np.sum(H2(0.5 * (1 + reduce(np.multiply.outer, [m_t] * d).ravel()))))
        s_i = box_entropy([ell] * d, t)
        inf_rows.append(dict(d=d, L=L, ell=ell, t=t, torus=s_t, infinite=s_i, diff=abs(s_t - s_i)))
        print(f"infinite lattice vs torus L = {L}, d = {d}, l = {ell}, t = {t}: diff {abs(s_t - s_i):.1e}")
    res['infinite_vs_torus'] = inf_rows
    # (4) |mu| <= 1 and hermiticity of M1
    worst = 0.0
    for l_ in [5, 20, 60]:
        for t in [0.3, 3, 30]:
            M = M1_infinite(l_, t)
            worst = max(worst, np.abs(M - M.conj().T).max(), max(0, np.abs(np.linalg.eigvalsh(M)).max() - 1))
    res['M1_violation'] = worst
    print(f'M1 hermitian and |mu| <= 1: worst violation {worst:.1e}')
    check('validate', 'exact diagonalisation equals correlation-matrix entropy', res['ed_max_diff'] < 1e-10, f"max diff {res['ed_max_diff']:.1e}")
    check('validate', 'brute force equals the reduction (d = 1, 2, 3)', max(r['diff'] for r in rows) < 1e-10, f"max diff {max(r['diff'] for r in rows):.1e}")
    check('validate', 'infinite lattice equals a large torus', max(r['diff'] for r in inf_rows) < 1e-10, f"max diff {max(r['diff'] for r in inf_rows):.1e}")
    check('validate', 'M1 is Hermitian with |mu| <= 1', worst < 1e-10, f'worst violation {worst:.1e}')
    save('validate', res)


# =============================================================== part: growth
# ---------------------------------------------------------------- helpers for the growth part
def adjacency_torus(d, L):
    """Adjacency matrix of the d-dimensional periodic cubic lattice with L^d sites (sparse). Coordinates are not used afterwards."""
    n = L ** d; idx = np.arange(n).reshape((L,) * d); rows, cols = [], []
    for a in range(d):
        nb = np.roll(idx, -1, axis=a); rows += [idx.ravel(), nb.ravel()]; cols += [nb.ravel(), idx.ravel()]
    return sp.csr_matrix((np.ones(2 * n * d), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


def graph_ball_dimension(A, radii):
    """Growth dimension of a graph from its adjacency matrix alone: |B(r)| = a r^D (1 + b/r) (the 1/r term is the leading finite-r correction of a lattice ball)."""
    dist = shortest_path(A, indices=0, unweighted=True)
    N = np.array([np.sum(dist <= r) for r in radii], float); r = np.array(radii, float)
    D0 = float(np.polyfit(np.log(r), np.log(N), 1)[0])
    popt, _ = curve_fit(lambda x, a, D, b: a * x ** D * (1 + b / x), r, N, p0=[N[-1] / r[-1] ** D0, D0, 0.5], maxfev=20000)
    return float(popt[1]), D0, N.tolist()


def scaling_function(x):
    """Limit of S / (l^d ln2) as d -> infinity at fixed l, with x = d t^2 / l.  The eigenvalues of the d-dimensional M1 are d-fold products of the l one-dimensional ones,
    mu_i = +-(1 - O(t^2)) with sum_i (1 - |mu_i|) = 4 t^2 (from Tr M1^2 = l - 8 t^2), so by the law of large numbers every product has the same magnitude exp(-4 x)."""
    return H2(0.5 * (1 + np.exp(-4 * x))) / LN2


def saturation_time(ell, d, frac=0.99):
    lo, hi = 1e-3, 4.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if box_entropy([ell] * d, mid) / (ell ** d * LN2) < frac:
            lo = mid
        else:
            hi = mid
    return hi


def part_growth():
    out = dict(fits=[], boxes=[], dims=[], estimator=[])
    a_exp = 8 / math.pi
    # (1) cubes in d = 1, 2, 3: fit the effective boundary speed a in S = ln2 [ l^d - (l - a t)^d ]
    for d, ells in [(1, [20, 40, 80]), (2, [12, 24, 48]), (3, [8, 12, 16])]:
        for ell in ells:
            ts = np.linspace(0.0, 0.5 * ell / 4.0 * 2, 40)        # up to t = ell/4 (the fastest pairs leave the block)
            ts = ts[ts <= ell / 4.0]
            S = np.array([box_entropy([ell] * d, t) for t in ts])
            Sqp = np.array([qp_box_entropy([ell] * d, t) for t in ts])
            win = (ts >= 2.0) & (ts <= 0.2 * ell)
            fit = least_squares(lambda p: (ell ** d - np.maximum(ell - p[0] * ts[win], 0) ** d) * LN2 - S[win], [2.5])
            a_fit = float(fit.x[0])
            dev = float(np.max(np.abs(S[ts >= 2.0] / Sqp[ts >= 2.0] - 1)))
            # late time: long after the pairs have left
            t_late = 4.0 * ell
            S_late = box_entropy([ell] * d, t_late)
            row = dict(d=d, ell=ell, a_fit=a_fit, a_expected=a_exp, coeff=LN2 * a_fit / 2, coeff_expected=4 * LN2 / math.pi,
                       max_dev_curve=dev, S_late_over_vol_ln2=S_late / (ell ** d * LN2), t_late=t_late)
            out['fits'].append(row)
            print(f"d = {d}, l = {ell}: boundary speed a = {a_fit:.4f} (8/pi = {a_exp:.4f}); entropy per unit boundary area per unit time = {row['coeff']:.4f} (4 ln2/pi = {row['coeff_expected']:.4f}); "
                  f"curve vs quasiparticle max deviation {dev:.3f}; S(t = 4l)/(l^d ln2) = {row['S_late_over_vol_ln2']:.4f}")
    # (2) boxes in d = 3: early growth follows the total boundary area.
    # The rate is measured INSIDE the linear window t_lo <= t <= t_hi, with t_hi = 0.6 t_sat and t_sat = l_min / 4 the time at which the
    # shortest side saturates (afterwards the rate must drop, so a comparison there tests nothing).  The prediction is the quasiparticle rate
    # on the same window; its t -> 0 limit is the area law (4 ln2 / pi) A, and the factor by which it falls short of that, because the
    # remaining volume l_a - 8t/pi shrinks, is reported as `shrink`.
    for ells in [(16, 16, 16), (12, 16, 24), (12, 12, 32), (14, 20, 24)]:
        t_sat = min(ells) / 4.0
        t_lo, t_hi = max(1.0, 0.25 * t_sat), 0.6 * t_sat
        A = 2 * (ells[0] * ells[1] + ells[1] * ells[2] + ells[0] * ells[2])
        rate = (box_entropy(list(ells), t_hi) - box_entropy(list(ells), t_lo)) / (t_hi - t_lo)
        rate_qp = (qp_box_entropy(list(ells), t_hi) - qp_box_entropy(list(ells), t_lo)) / (t_hi - t_lo)
        rate_area = 4 * LN2 / math.pi * A
        out['boxes'].append(dict(ells=list(ells), area=A, t_lo=t_lo, t_hi=t_hi, rate=rate, rate_qp=rate_qp, rate_area=rate_area,
                                 ratio_qp=rate / rate_qp, shrink=rate_qp / rate_area, ratio_area=rate / rate_area))
        print(f"box {ells}: window t = {t_lo:.2f}..{t_hi:.2f} (saturation at {t_sat:.2f}); exact rate {rate:.2f}; quasiparticle rate {rate_qp:.2f} (ratio {rate / rate_qp:.3f}); "
              f"area law (4 ln2/pi) A = {rate_area:.2f}, quasiparticle/area-law = {rate_qp / rate_area:.3f}")
    # (3) d -> infinity at FIXED l.  (i) The old quasiparticle fit S = ln2 [l^d - (l - a t)^d] gives an a(d) that keeps falling with d: reported, not trusted.
    #     (ii) What does converge is the collapse of the exact curves onto scaling_function(d t^2 / l); see its docstring.
    out['dims'], out['scaling'] = [], []
    for ell, dmax in [(4, 10), (3, 12), (2, 16)]:
        a_series = []
        for d in range(1, dmax + 1):
            ts = np.linspace(0.0, ell / 4.0, 15)
            S = np.array([box_entropy([ell] * d, t) for t in ts]); win = ts >= 0.2
            fit = least_squares(lambda p: (ell ** d - np.maximum(ell - p[0] * ts[win], 0) ** d) * LN2 - S[win], [2.5])
            S_late = box_entropy([ell] * d, 40.0)
            out['dims'].append(dict(d=d, ell=ell, a_fit=float(fit.x[0]), S_late_over_vol_ln2=S_late / (ell ** d * LN2), n_eig=ell ** d))
            a_series.append(round(float(fit.x[0]), 3))
        print(f"l = {ell}: quasiparticle-fit boundary speed a(d) for d = 1..{dmax}: {a_series}  (keeps decreasing with d: not a d-independent speed in this regime)")
    for ell, ds in [(2, [2, 4, 8, 12, 16]), (3, [2, 4, 6, 8, 10, 12]), (4, [2, 4, 6, 8, 10])]:
        devs = []
        for d in ds:
            ts = np.linspace(0.02, math.sqrt(2.0 * ell / d), 24)
            ex = np.array([box_entropy([ell] * d, t) / (ell ** d * LN2) for t in ts])
            devs.append(float(np.abs(ex - scaling_function(d * ts ** 2 / ell)).max()))
        out['scaling'].append(dict(ell=ell, ds=ds, max_dev=devs))
        print(f"l = {ell}: max |S/(l^d ln2) - F(d t^2/l)| over the whole growth curve, d = {ds}: {np.round(devs, 4).tolist()}")
    x99 = brentq(lambda x: scaling_function(x) - 0.99, 1e-4, 5.0)
    out['tsat'] = []
    for ell, d in [(2, 8), (2, 16), (3, 12), (4, 10)]:
        ts_exact = saturation_time(ell, d); ts_pred = math.sqrt(x99 * ell / d)
        out['tsat'].append(dict(ell=ell, d=d, exact=ts_exact, predicted=ts_pred, rel_err=abs(ts_pred / ts_exact - 1)))
        print(f"l = {ell}, d = {d}: time to reach 99% of the volume law: exact {ts_exact:.4f}, scaling prediction sqrt({x99:.4f} l / d) = {ts_pred:.4f} (error {abs(ts_pred / ts_exact - 1):.1%})")
    # (4) dimension.  The graph estimator sees only an adjacency matrix; the box check is NOT independent (the box side l^d already contains d).
    out['estimator'] = []
    for d, L, radii, ells in [(1, 1200, [8, 16, 32, 64, 128], [32, 64, 128, 256]), (2, 200, [8, 16, 24, 40, 60], [32, 64, 128, 256]), (3, 56, [6, 10, 14, 18, 24], [24, 48, 96])]:
        D_ball, D_plain, N = graph_ball_dimension(adjacency_torus(d, L), radii)
        S = np.array([box_entropy([l_] * d, 1.0) for l_ in ells])
        D_box = float(np.polyfit(np.log(ells), np.log(S), 1)[0]) + 1
        out['estimator'].append(dict(d=d, radii=radii, ball=N, D_ball=D_ball, D_ball_plain=D_plain, ells=ells, S=S.tolist(), D_box=D_box))
        print(f"dimension, d = {d}: graph ball growth (adjacency only) D = {D_ball:.3f} (plain log-log {D_plain:.3f}); box-entropy scaling at t = 1 (consistency check, d is an input) D = {D_box:.3f}")
    for d in (1, 2, 3):
        r = [f for f in out['fits'] if f['d'] == d][-1]
        check('growth', f"cube d = {d}, l = {r['ell']}: boundary speed within 5% of 8/pi", abs(r['a_fit'] / a_exp - 1) < 0.05, f"a = {r['a_fit']:.4f} vs {a_exp:.4f}")
    check('growth', 'cubes: late-time entropy is the volume law (> 0.98 of l^d ln2)', min(f['S_late_over_vol_ln2'] for f in out['fits']) > 0.98, f"min {min(f['S_late_over_vol_ln2'] for f in out['fits']):.4f}")
    check('growth', 'cubes: exact curve within 6% of the quasiparticle curve', max(f['max_dev_curve'] for f in out['fits']) < 0.06, f"max {max(f['max_dev_curve'] for f in out['fits']):.3f}")
    for b in out['boxes']:
        check('growth', f"box {tuple(b['ells'])}: early rate within 10% of the quasiparticle rate", abs(b['ratio_qp'] - 1) < 0.10, f"ratio {b['ratio_qp']:.3f}, window t = {b['t_lo']:.2f}..{b['t_hi']:.2f}")
    check('growth', 'boxes: rate ordering follows boundary area', [b['ells'] for b in sorted(out['boxes'], key=lambda b: b['rate'])] == [b['ells'] for b in sorted(out['boxes'], key=lambda b: b['rate_qp'])], 'ordering by exact rate equals ordering by quasiparticle rate')
    check('growth', 'fixed-l boxes (d up to 16) reach the volume law at t = 40 (> 0.98)', min(r_['S_late_over_vol_ln2'] for r_ in out['dims']) > 0.98, f"min {min(r_['S_late_over_vol_ln2'] for r_ in out['dims']):.5f}")
    for s_, tol in zip(out['scaling'], [1e-3, 0.02, 0.04]):
        mono = all(b <= a + 1e-12 for a, b in zip(s_['max_dev'], s_['max_dev'][1:]))
        check('growth', f"d -> infinity, l = {s_['ell']}: exact curves collapse onto F(d t^2 / l) (deviation falls with d and ends below {tol})", mono and s_['max_dev'][-1] < tol,
              f"max deviation {s_['max_dev'][0]:.4f} at d = {s_['ds'][0]} -> {s_['max_dev'][-1]:.4f} at d = {s_['ds'][-1]}")
    ts2 = [r_ for r_ in out['tsat'] if r_['ell'] == 2]
    check('growth', 'd -> infinity: saturation time follows sqrt(x99 l / d) (l = 2: error < 1% at d = 16 and smaller than at d = 8)', ts2[1]['rel_err'] < 0.01 and ts2[1]['rel_err'] < ts2[0]['rel_err'],
          f"error {ts2[0]['rel_err']:.2%} (d = 8) -> {ts2[1]['rel_err']:.2%} (d = 16)")
    for e in out['estimator']:
        check('growth', f"dimension from the graph alone (ball growth) returns d = {e['d']} within 0.1", abs(e['D_ball'] - e['d']) < 0.1, f"D = {e['D_ball']:.3f}")
        check('growth', f"box-entropy scaling S ~ l^(d-1) at t = 1 returns d = {e['d']} within 0.1 (consistency check, not independent)", abs(e['D_box'] - e['d']) < 0.1, f"D = {e['D_box']:.3f}")
    save('growth', out)


# =============================================================== part: cones
def dirac_alphas(d):
    sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex); tx = sx
    if d == 1:
        return [sx]
    if d == 2:
        return [sx, sy]
    return [np.kron(tx, sx), np.kron(tx, sy), np.kron(tx, sz)]


def dirac_front_amplitude(d, L, t):
    """A(r) = sqrt(|c|^2 + sum_a |s_a|^2) for U(r,t) = c(r) 1 - i sum_a s_a(r) alpha_a (massless lattice Dirac fermion)."""
    ks = (np.arange(L) + 0.5) * 2 * np.pi / L - np.pi                      # antiperiodic grid avoids the zero modes
    grids = np.meshgrid(*([ks] * d), indexing='ij')
    sins = [np.sin(g) for g in grids]
    eps = 2 * np.sqrt(sum(s ** 2 for s in sins))
    c_k = np.cos(eps * t)
    sinc = t * np.sinc(eps * t / np.pi)                                    # sin(eps t)/eps
    comps = [c_k] + [-1j * 2 * s * sinc for s in sins]
    amp2 = 0.0
    axes = tuple(range(d))
    for comp in comps:
        r = np.fft.ifftn(comp, axes=axes) * 1.0
        amp2 = amp2 + np.abs(r) ** 2
    return np.sqrt(amp2)                                                    # indexed by r mod L (FFT order); phases from the half-step shift drop out in |.|


def ray_front(amp, direction, rmax, frac=3e-3):
    """Outermost radius (lattice units, Euclidean) along the continuous ray n = direction/|direction| where the amplitude exceeds `frac` of its maximum on that ray.
    The amplitude is interpolated on the periodic lattice; the radial MAXIMUM is not used, since it sits inside the front."""
    n = np.array(direction, float); n /= np.linalg.norm(n)
    rs = np.linspace(0.5, rmax, int(8 * rmax))
    vals = map_coordinates(amp, rs[None, :] * n[:, None], order=1, mode='grid-wrap')
    return float(rs[np.nonzero(vals > frac * vals.max())[0][-1]])


def part_cones():
    out = []
    times = [8.0, 12.0, 16.0, 20.0, 24.0]
    # hopping: amplitude is a product of Bessel functions, U(r,t) = prod_a i^{r_a} J_{r_a}(2t)
    dirs = {2: {'axis (1,0)': (1, 0), '(3,1)': (3, 1), '(2,1)': (2, 1), 'diagonal (1,1)': (1, 1)},
            3: {'axis (1,0,0)': (1, 0, 0), 'face diagonal (1,1,0)': (1, 1, 0), 'body diagonal (1,1,1)': (1, 1, 1)}}
    for d in [2, 3]:
        L_dirac = 400 if d == 2 else 128
        for name, dr in dirs[d].items():
            R_hop, R_dir = [], []
            for t in times:
                smax = int(3 * t)
                amps = np.array([np.prod([abs(jv(s * c, 2 * t)) for c in dr]) for s in range(1, smax + 1)])
                R_hop.append((1 + int(np.nonzero(amps > 3e-3 * amps.max())[0][-1])) * np.linalg.norm(dr))      # same threshold front as for the Dirac cone
            out.append(dict(model='hopping', d=d, direction=name, R=R_hop, predicted=float(2 * np.linalg.norm(dr) / max(dr))))     # exact cone: L-infinity ball |x_a| <= 2 t
        for t in times:
            pass
        amps_by_t = {t: dirac_front_amplitude(d, L_dirac, t) for t in times}
        for name, dr in dirs[d].items():
            R_dir = [ray_front(amps_by_t[t], dr, 2.6 * t) for t in times]
            out.append(dict(model='dirac', d=d, direction=name, R=R_dir))
    # fit speeds
    # front position R(t) = v t + c t^(1/3): the Airy edge of a dispersive front (a plain straight-line fit over a short time range is biased by the t^(1/3) term)
    tt = np.array(times, float); X = np.stack([tt, tt ** (1.0 / 3.0)], axis=1)
    for r in out:
        r['speed'] = float(np.linalg.lstsq(X, np.array(r['R']), rcond=None)[0][0])
    save('cones', out)
    for d in [2, 3]:
        for model in ['hopping', 'dirac']:
            rows = [r for r in out if r['model'] == model and r['d'] == d]
            sp = {r['direction']: r['speed'] for r in rows}
            ratio = max(sp.values()) / min(sp.values())
            print(f"d = {d}, {model}: front speeds " + ', '.join(f"{k}: {v:.3f}" for k, v in sp.items()) + f"; anisotropy max/min = {ratio:.3f}")
            if model == 'hopping':
                dev = max(abs(r['speed'] / r['predicted'] - 1) for r in rows)
                check('cones', f'hopping d = {d}: front speed along every ray equals the L-infinity cone 2 |c| / max|c_a| (within 6%)', dev < 0.06,
                      'max deviation {:.1%}; '.format(dev) + ', '.join(f"{r['direction']}: {r['speed']:.3f} vs {r['predicted']:.3f}" for r in rows))
            else:
                mean_v = float(np.mean(list(sp.values())))
                check('cones', f'dirac d = {d}: cone is isotropic (max/min < 1.15)', ratio < 1.15, f'anisotropy {ratio:.3f}')
                check('cones', f'dirac d = {d}: front speed is the maximal group velocity 2 (within 10%)', abs(mean_v / 2 - 1) < 0.10, f'mean speed {mean_v:.3f} (fit R = v t + c t^(1/3))')


# =============================================================== part: ground
def dirac_P_minus(d, L, m, shift=True):
    ks = (np.arange(L) + (0.5 if shift else 0)) * 2 * np.pi / L - np.pi
    grids = np.meshgrid(*([ks] * d), indexing='ij')
    al = dirac_alphas(d)
    n = al[0].shape[0]
    if d == 3:
        beta = np.kron(np.diag([1, -1]).astype(complex), np.eye(2))
    else:
        beta = np.array([[1, 0], [0, -1]], complex)
    shape = grids[0].shape
    H = np.zeros(shape + (n, n), complex)
    for g, a in zip(grids, al):
        H += 2 * np.sin(g)[..., None, None] * a
    H += m * beta
    eps = np.sqrt(sum((2 * np.sin(g)) ** 2 for g in grids) + m * m)
    eps = np.where(eps < 1e-12, 1e-12, eps)
    P = 0.5 * (np.eye(n) - H / eps[..., None, None])
    return P, n


def corr_block(P, d, L, n, ell, shift=True):
    """Block correlation matrix B[(i,a),(j,b)] = C_{ab}(r_i - r_j) with C(r) = (1/L^d) sum_k e^{ik r} P(k)  (half-step phase included)."""
    axes = tuple(range(d))
    C = np.fft.ifftn(P, axes=axes)
    pos = np.indices((ell,) * d).reshape(d, -1).T
    diff = pos[:, None, :] - pos[None, :, :]
    idx = tuple(diff[..., a] % L for a in range(d))
    blocks = C[idx]                                                          # (nb, nb, n, n)
    if shift:
        phase = np.exp(1j * (-np.pi) * diff.sum(axis=-1) + 1j * (np.pi / L) * diff.sum(axis=-1))   # k = (m + 1/2) 2pi/L - pi  ->  e^{ik r} = e^{i(pi/L) r} e^{-i pi r} e^{2 pi i m r / L}
        blocks = blocks * phase[..., None, None]
    nb = pos.shape[0]
    B = blocks.transpose(0, 2, 1, 3).reshape(nb * n, nb * n)
    return (B + B.conj().T) / 2


def entropy_of(B):
    return float(np.sum(H2(np.linalg.eigvalsh(B))))


def part_ground():
    out = dict(dirac_massive=[], dirac_massless_1d=None, fermi_sea=None)
    # massive Dirac vacuum, d = 1, 2, 3: area law
    for d, L, ells in [(1, 512, [2, 4, 8, 16, 32]), (2, 96, [2, 4, 6, 8, 12, 16]), (3, 32, [2, 3, 4, 5, 6])]:
        P, n = dirac_P_minus(d, L, 1.0)
        S = [entropy_of(corr_block(P, d, L, n, l_)) for l_ in ells]
        x = np.array(ells, float) ** (d - 1)
        p = np.polyfit(x, S, 1)
        r2 = float(np.corrcoef(x, S)[0, 1] ** 2)
        ratio = [S[i + 1] / S[i] for i in range(len(S) - 1)]
        out['dirac_massive'].append(dict(d=d, L=L, ells=ells, S=S, area_slope=float(p[0]), intercept=float(p[1]), r2_area=r2, ratios=ratio))
        print(f"massive Dirac vacuum (m = 1), d = {d}: S(l) = {np.round(S, 4).tolist()}; fit S = {p[0]:.4f} l^{d - 1} + {p[1]:.4f}, R2 = {r2:.6f}")
    # massless Dirac in 1D: logarithm with c = 2 (two Dirac points)
    L = 1024
    P, n = dirac_P_minus(1, L, 0.0)
    ells = [4, 8, 16, 32, 64, 128]
    S = [entropy_of(corr_block(P, 1, L, n, l_)) for l_ in ells]
    x = [math.log(L / math.pi * math.sin(math.pi * l_ / L)) for l_ in ells]
    p = np.polyfit(x, S, 1)
    out['dirac_massless_1d'] = dict(ells=ells, S=S, slope=float(p[0]), c_fit=float(3 * p[0]))
    print(f"massless lattice Dirac chain: S = (c/3) ln[(L/pi) sin(pi l/L)] + const, fitted c = {3 * p[0]:.4f} (two Dirac points: c = 2)")
    # Fermi sea in 2D (hopping at half filling): violation of the area law
    L = 160
    ks = (np.arange(L) + 0.5) * 2 * np.pi / L - np.pi
    kx, ky = np.meshgrid(ks, ks, indexing='ij')
    eps = -2 * (np.cos(kx) + np.cos(ky))
    P = (eps < 0).astype(complex)[..., None, None]
    ells = [4, 6, 8, 12, 16, 24]
    S = [entropy_of(corr_block(P, 2, L, 1, l_)) for l_ in ells]
    per_len = [s / l_ for s, l_ in zip(S, ells)]
    p = np.polyfit(np.log(ells), per_len, 1)
    r2 = float(np.corrcoef(np.log(ells), per_len)[0, 1] ** 2)
    out['fermi_sea'] = dict(ells=ells, S=S, S_per_len=per_len, slope_vs_log=float(p[0]), r2=r2)
    print(f"2D Fermi sea (half filling): S/l = {np.round(per_len, 4).tolist()} grows like ln l with slope {p[0]:.4f} (R2 {r2:.4f}); Dirac vacuum S/l is constant")
    for r_ in out['dirac_massive']:
        if r_['d'] == 1:
            check('ground', 'massive Dirac d = 1: area law (entropy saturates)', abs(r_['S'][-1] - r_['S'][-2]) / r_['S'][-1] < 1e-3, f"last two values {r_['S'][-2]:.5f}, {r_['S'][-1]:.5f}")
        else:
            check('ground', f"massive Dirac d = {r_['d']}: S linear in l^(d-1) (R^2 > 0.999)", r_['r2_area'] > 0.999, f"R2 = {r_['r2_area']:.6f}")
    check('ground', 'massless Dirac chain: central charge c = 2 within 2%', abs(out['dirac_massless_1d']['c_fit'] / 2 - 1) < 0.02, f"c = {out['dirac_massless_1d']['c_fit']:.4f}")
    check('ground', '2D Fermi sea: S/l grows like ln l (slope > 0, R^2 > 0.99)', out['fermi_sea']['slope_vs_log'] > 0 and out['fermi_sea']['r2'] > 0.99, f"slope {out['fermi_sea']['slope_vs_log']:.4f}, R2 {out['fermi_sea']['r2']:.4f}")
    save('ground', out)


# =============================================================== part: infinity
def part_infinity():
    out = dict(relaxation=[], deficit=[], onset=[], volume=[])
    # (1) infinite time: staggered density relaxes as J_0(4t)^d; entropy deficit decays as t^(-d) (it is quadratic in the t^(-d/2) amplitude)
    ts = np.array([100.0, 200.0, 400.0, 800.0, 1600.0])
    for d in [1, 2, 3]:
        env = np.array([np.max(np.abs(jv(0, 4 * np.linspace(t, 1.2 * t, 4001))) ** d) for t in ts])
        p_env = float(np.polyfit(np.log(ts), np.log(env), 1)[0])
        dfc = np.array([box_deficit([8] * d, t) for t in ts])
        p_def = float(np.polyfit(np.log(ts), np.log(dfc), 1)[0])
        out['relaxation'].append(dict(d=d, envelope_exponent=p_env, deficit_exponent=p_def, deficit=dfc.tolist()))
        print(f"d = {d}: staggered-density envelope decays as t^{p_env:.3f} (predicted -d/2 = {-d / 2}); entropy deficit of an 8^{d} block decays as t^{p_def:.3f} (predicted -d = {-d})")
    # (2) infinite volume: when does a finite torus differ from the infinite lattice?
    for L in [40, 80, 160]:
        ell = 8
        first = None
        for t in np.arange(0.5, L / 2, 0.25):
            m_t = np.linalg.eigvalsh(M1_torus(L, ell, t)); s_t = float(np.sum(H2(0.5 * (1 + m_t))))
            if abs(s_t - box_entropy([ell], t)) > 1e-8:
                first = float(t); break
        out['onset'].append(dict(L=L, ell=ell, t_onset=first, predicted=(L - ell) / 4.0))
        print(f"1D torus L = {L}: first time the torus entropy differs from the infinite lattice by more than 1e-8: t = {first} (the fastest pairs wrap when 4t = L - l, i.e. t = {(L - ell) / 4.0})")
    # (3) infinite volume: the correlated region grows like t^d
    for d in [1, 2, 3]:
        sizes = []
        for t in [8.0, 16.0, 32.0]:
            R = int(4 * t * 1.15)
            j = np.abs(jv(np.arange(0, R + 1), 4 * t))
            full = np.concatenate([j[:0:-1], j])
            reg = reduce(np.multiply.outer, [full] * d)
            sizes.append(int(np.sum(reg > 1e-6)))
        expo = float(np.polyfit(np.log([8, 16, 32]), np.log(sizes), 1)[0])
        out['volume'].append(dict(d=d, sizes=sizes, exponent=expo))
        print(f"d = {d}: number of sites correlated with the origin at t = 8, 16, 32: {sizes}; growth exponent {expo:.3f} (predicted d = {d})")
    for r_ in out['relaxation']:
        check('infinity', f"d = {r_['d']}: density envelope decays as t^(-d/2)", abs(r_['envelope_exponent'] + r_['d'] / 2) < 0.02, f"exponent {r_['envelope_exponent']:.3f}")
        check('infinity', f"d = {r_['d']}: entropy deficit decays as t^(-d)", abs(r_['deficit_exponent'] + r_['d']) < 0.02, f"exponent {r_['deficit_exponent']:.3f}")
    for r_ in out['onset']:
        check('infinity', f"torus L = {r_['L']}: deviation from the infinite lattice starts no later than the light-cone time",
              r_['t_onset'] is not None and 0 < r_['t_onset'] <= r_['predicted'], f"onset {r_['t_onset']} vs light-cone time {r_['predicted']} (1e-8 threshold picks up the exponentially small tail, so it is earlier)")
    for r_ in out['volume']:
        check('infinity', f"d = {r_['d']}: correlated volume grows as t^d (within 0.15)", abs(r_['exponent'] - r_['d']) < 0.15, f"exponent {r_['exponent']:.3f}")
    save('infinity', out)


# =============================================================== part: modular
def entanglement_hamiltonian_interval(ell, dps=60):
    """K = log((1 - C)/C) for an interval of ell sites of the half-filled infinite chain, C_ij = sin(pi (i-j)/2) / (pi (i-j)).
    Diagonalising C in double precision clips the entanglement spectrum (its eigenvalues reach 1e-30), which corrupts K.  Instead:
    C commutes with the tridiagonal matrix T (zero diagonal, T_{i-1,i} = i (ell - i)/2; Slepian / Gruenbaum), whose eigenvectors are well conditioned;
    the eigenvalues nu_l = <v_l|C|v_l> are then evaluated in high precision (the error is second order in the eigenvector error, ~1e-32)."""
    import mpmath as mp
    mp.mp.dps = dps
    T = np.zeros((ell, ell))
    for i in range(1, ell):
        T[i - 1, i] = T[i, i - 1] = i * (ell - i) / 2.0
    _, V = np.linalg.eigh(T)
    Cm = mp.matrix(ell, ell)
    for i in range(ell):
        for j in range(ell):
            Cm[i, j] = mp.mpf('0.5') if i == j else mp.sin(mp.pi * (i - j) / 2) / (mp.pi * (i - j))
    eps = []
    for l_ in range(ell):
        v = mp.matrix([mp.mpf(float(x)) for x in V[:, l_]])
        nu = (v.T * Cm * v)[0] / (v.T * v)[0]
        eps.append(float(mp.log((1 - nu) / nu)))
    return (V * np.array(eps)) @ V.T, np.array(eps)


def part_modular():
    try:
        import mpmath  # noqa: F401
    except ImportError:
        check('modular', 'mpmath available for the high-precision entanglement spectrum', False, 'install mpmath to run this part', severity='warn')
        save('modular', dict(skipped=True)); return
    res = dict(sizes=[])
    for ell in [16, 24, 40]:
        K, eps = entanglement_hamiltonian_interval(ell)
        xs = range(ell // 4, ell - ell // 4)                                 # bond between sites x-1 and x, at distance x from the left end
        bw = {x: math.pi * x * (ell - x) / ell for x in xs}                  # Bisognano-Wichmann: 2 pi x (l-x)/(l v) times the hopping 1, v = 2
        nn = [abs(K[x - 1, x]) / bw[x] for x in xs]
        slope = [abs(sum((2 * m_ + 1) * (-1) ** m_ * K[x - 1 - m_, x + m_] for m_ in range(min(x, ell - x)))) / bw[x] for x in xs]
        c = ell // 2
        row = dict(ell=ell, nn_median=float(np.median(nn)), nn_min=min(nn), nn_max=max(nn), slope_median=float(np.median(slope)), slope_dev=float(max(abs(s - 1) for s in slope)),
                   k3_over_k1=float(K[c - 1, c + 2] / K[c - 1, c]), max_abs_eps=float(np.abs(eps).max()))
        res['sizes'].append(row)
        print(f"interval of {ell} sites (half-filled infinite chain): nearest-neighbour hop / BW: median {row['nn_median']:.4f} (range {row['nn_min']:.3f}..{row['nn_max']:.3f}); "
              f"K_3/K_1 = {row['k3_over_k1']:.4f}; local dispersion slope at k_F / BW: median {row['slope_median']:.5f}, max deviation {row['slope_dev']:.1e}")
        if ell == 40:
            res['hop'] = [float(K[j, j + 1]) for j in range(ell - 1)]
            res['bw'] = [math.pi * (j + 1) * (ell - (j + 1)) / ell for j in range(ell - 1)]
    for r_ in res['sizes']:
        check('modular', f"interval {r_['ell']}: local dispersion slope of the entanglement Hamiltonian equals the Bisognano-Wichmann value (within 2e-3)", r_['slope_dev'] < 2e-3, f"max deviation {r_['slope_dev']:.1e}")
        check('modular', f"interval {r_['ell']}: nearest-neighbour hop alone is within 10% of Bisognano-Wichmann", abs(r_['nn_median'] - 1) < 0.10,
              f"median {r_['nn_median']:.3f}; longer-range hops are small but not zero (K_3/K_1 = {r_['k3_over_k1']:.3f}), which accounts for the ~5% excess")
    save('modular', res)


# =============================================================== part: interacting (ED of the spinless t-V model)
# Generalises the "code sketch": same model  H = -t sum_<ij> (c^dag_i c_j + h.c.) + V sum_<ij> n_i n_j,
# but on any small open cluster (chain, rectangle, box), with fermionic signs handled explicitly.
#   * hopping between sites i < j (row-major order = Jordan-Wigner order) carries the sign (-1)^(number of occupied sites between i and j);
#     for a nearest-neighbour chain that sign is always +1, in d >= 2 it is not.
#   * the partial trace over B carries the sign (-1)^(sum over occupied a in A of the occupied B sites below a); it is trivial only when
#     A is a contiguous block of the ordering, which is why a 2D/3D box needs it.
def free_correlation_matrix(L, N, hoppings=None, bc='open'):
    """C_ij = <c^dag_i c_j> for the N lowest orbitals of an open/periodic 1D tight-binding chain (hoppings[d] = t_d). N lowest orbitals must be non-degenerate."""
    hoppings = hoppings or {1: 1.0}
    H = np.zeros((L, L))
    for dd, t in hoppings.items():
        for i in range(L - dd):
            H[i, i + dd] -= t; H[i + dd, i] -= t
        if bc == 'periodic':
            for i in range(L - dd, L):
                j = (i + dd) % L
                H[i, j] -= t; H[j, i] -= t
    w, V = np.linalg.eigh(H)
    return V[:, :N] @ V[:, :N].T, float(np.sum(w[:N]))


def cluster_bonds(shape):
    sites = list(np.ndindex(*shape)); idx = {s: i for i, s in enumerate(sites)}
    bonds = []
    for s in sites:
        for a in range(len(shape)):
            n = list(s); n[a] += 1
            if n[a] < shape[a]:
                bonds.append((idx[s], idx[tuple(n)]))
    return sites, bonds


def fixed_n_basis(L, N):
    return np.array(sorted(sum(1 << i for i in c) for c in combinations(range(L), N)), dtype=np.int64)


def parity(x):
    x = x.copy()
    for s in (32, 16, 8, 4, 2, 1):
        x ^= x >> s
    return x & 1


def tv_hamiltonian(basis, bonds, t=1.0, V=0.0):
    dim = len(basis)
    rows, cols, vals = [], [], []
    diag = np.zeros(dim)
    for i, j in bonds:                                   # i < j
        bi = (basis >> i) & 1; bj = (basis >> j) & 1
        diag += V * (bi & bj)
        m = np.nonzero(bi ^ bj)[0]
        src = basis[m]
        dst = src ^ ((1 << i) | (1 << j))
        between = ((1 << j) - 1) & ~((1 << (i + 1)) - 1)
        sign = 1 - 2 * parity(src & between)
        rows.append(np.searchsorted(basis, dst)); cols.append(m); vals.append(-t * sign.astype(float))
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim))
    return (H + sp.diags(diag)).tocsr()


def block_matrix(psi, basis, region, L):
    """psi reshaped as M[config_A, config_B] with the fermionic sign for putting the A operators first; rho_A = M M^dag."""
    region = list(region)
    maskA = sum(1 << s for s in region); maskB = ((1 << L) - 1) & ~maskA
    a_idx = np.zeros(len(basis), dtype=np.int64); sgn = np.zeros(len(basis), dtype=np.int64)
    for b, s in enumerate(region):
        occ = (basis >> s) & 1
        a_idx |= occ << b
        sgn ^= parity(basis & maskB & ((1 << s) - 1)) & occ
    ub, b_idx = np.unique(basis & maskB, return_inverse=True)
    M = np.zeros((1 << len(region), len(ub)), dtype=complex)
    M[a_idx, b_idx] = (1 - 2 * sgn) * psi
    return M


def entropy_from_M(M, tol=1e-14):
    s = la.svdvals(M) ** 2
    s = s[s > tol]
    return float(-np.sum(s * np.log(s / s.sum())) / s.sum()) if s.size else 0.0


def free_quench_entropy(shape, sites, bonds, occ, region, times):
    """Free-fermion reference on the same finite cluster: correlation matrix from the single-particle propagator."""
    L = len(sites); h = np.zeros((L, L))
    for i, j in bonds:
        h[i, j] = h[j, i] = -1.0
    w, V = np.linalg.eigh(h); out = []
    for t in times:
        U = (V * np.exp(-1j * w * t)) @ V.conj().T
        C = U[:, occ] @ U[:, occ].conj().T
        out.append(float(np.sum(H2(np.linalg.eigvalsh(C[np.ix_(region, region)])))))
    return np.array(out)


def part_interacting():
    out = dict(quench=[], ground=[], checks={})
    # (0) the open-chain free correlation matrix versus the infinite-chain closed form used by part_modular (differ by O(1/L) edge effects)
    C, _ = free_correlation_matrix(400, 200)
    i = np.arange(190, 210); dd = i[:, None] - i[None, :]
    with np.errstate(all='ignore'):
        Cinf = np.where(dd == 0, 0.5, np.sin(np.pi * dd / 2) / (np.pi * dd))
    out['checks']['open_vs_infinite_chain_C'] = float(np.abs(C[np.ix_(i, i)] - Cinf).max())
    print(f"open chain L = 400 (half filling), central 20 x 20 block of C versus the infinite-chain closed form: max difference {out['checks']['open_vs_infinite_chain_C']:.1e}")
    # (1) quench from the Neel state: interacting ED versus the free-fermion reference at V = 0
    times = np.linspace(0.0, 3.0, 13)
    Vs = [0.0, 0.5, 1.0, 2.0, 4.0]
    clusters = [('chain 12', (12,), [4, 5, 6, 7]),
                ('rectangle 4 x 3', (4, 3), None),
                ('box 2 x 2 x 2', (2, 2, 2), None)]
    for name, shape, region in clusters:
        sites, bonds = cluster_bonds(shape); L = len(sites)
        if region is None:                                  # a block that is NOT contiguous in the ordering
            if len(shape) == 2:
                region = [k for k, s in enumerate(sites) if s[0] in (1, 2) and s[1] in (0, 1)]
            else:
                region = [k for k, s in enumerate(sites) if s[0] == 0]
        occ = [k for k, s in enumerate(sites) if sum(s) % 2 == 0]
        N = len(occ); basis = fixed_n_basis(L, N)
        contiguous = region == list(range(region[0], region[0] + len(region)))
        psi0 = np.zeros(len(basis), dtype=complex); psi0[np.searchsorted(basis, sum(1 << k for k in occ))] = 1.0
        S_free = free_quench_entropy(shape, sites, bonds, occ, region, times)
        rows = []
        for V in Vs:
            H = tv_hamiltonian(basis, bonds, 1.0, V)
            psis = expm_multiply(-1j * H, psi0, start=0.0, stop=3.0, num=len(times), endpoint=True)
            S = np.array([entropy_from_M(block_matrix(p, basis, region, L)) for p in psis])
            rows.append(dict(V=V, S=S.tolist()))
            if V == 0.0:
                diff = float(np.abs(S - S_free).max()); out['checks'][name] = diff
                print(f"{name} (dim {len(basis)}, N = {N}, block of {len(region)} sites, {'contiguous' if contiguous else 'non-contiguous'}): V = 0 ED versus free fermions: max |dS| = {diff:.1e}")
        out['quench'].append(dict(cluster=name, shape=list(shape), region=region, times=times.tolist(), rows=rows))
        idx = [4, 8, 12]
        for r in rows:
            print(f"   V = {r['V']:.1f}:  S(t = {times[idx[0]]:.2f}, {times[idx[1]]:.2f}, {times[idx[2]]:.2f}) = " + ', '.join(f"{r['S'][k]:.4f}" for k in idx) +
                  f"   ratio to V = 0 at t = 3: {r['S'][12] / max(rows[0]['S'][12], 1e-300):.3f}")
    # (2) ground state of the chain: ED versus the free correlation matrix at V = 0; entropy of the middle block versus V
    L, N = 12, 6; region = list(range(L // 3, 2 * L // 3))
    sites, bonds = cluster_bonds((L,)); basis = fixed_n_basis(L, N)
    C, E_free = free_correlation_matrix(L, N)
    S_free = float(np.sum(H2(np.linalg.eigvalsh(C[np.ix_(region, region)]))))
    for V in [0.0, 0.5, 1.0, 2.0, 4.0]:
        H = tv_hamiltonian(basis, bonds, 1.0, V)
        E, v = eigsh(H, k=1, which='SA'); S = entropy_from_M(block_matrix(v[:, 0], basis, region, L))
        out['ground'].append(dict(V=V, E0=float(E[0]), S=S))
        extra = f"   (free reference: E0 = {E_free:.10f}, S = {S_free:.10f}; diff {abs(E[0] - E_free):.1e}, {abs(S - S_free):.1e})" if V == 0.0 else ''
        print(f"chain L = {L}, N = {N}, block {region[0]}..{region[-1]}: V = {V:.1f}  E0 = {E[0]:.6f}  S_A = {S:.6f}" + extra)
        if V == 0.0:
            out['checks']['ground_E0_diff'] = float(abs(E[0] - E_free)); out['checks']['ground_S_diff'] = float(abs(S - S_free))
    check('interacting', 'open-chain free C agrees with the infinite-chain closed form to O(1/L)', out['checks']['open_vs_infinite_chain_C'] < 5e-3, f"{out['checks']['open_vs_infinite_chain_C']:.1e}")
    for name, shape, region in clusters:
        check('interacting', f'{name}: V = 0 ED equals free fermions (quench entropy)', out['checks'][name] < 1e-10, f"max |dS| = {out['checks'][name]:.1e}")
    check('interacting', 'chain ground state: V = 0 ED equals free fermions (E0 and S)', max(out['checks']['ground_E0_diff'], out['checks']['ground_S_diff']) < 1e-10,
          f"dE0 = {out['checks']['ground_E0_diff']:.1e}, dS = {out['checks']['ground_S_diff']:.1e}")
    save('interacting', out)


# =============================================================== part: dynamics (larger interacting chains)
_BASIS_CACHE = {}


def cached_basis(L, N):
    if (L, N) not in _BASIS_CACHE:
        _BASIS_CACHE[(L, N)] = fixed_n_basis(L, N)
    return _BASIS_CACHE[(L, N)]


def quench_setup(shape, V):
    """Neel state and t-V Hamiltonian (t = 1) on an open cluster, in the fixed-N sector."""
    sites, bonds = cluster_bonds(shape); L = len(sites)
    occ = [k for k, s in enumerate(sites) if sum(s) % 2 == 0]
    basis = cached_basis(L, len(occ)); i0 = int(np.searchsorted(basis, sum(1 << k for k in occ)))
    psi0 = np.zeros(len(basis), dtype=complex); psi0[i0] = 1.0
    return dict(sites=sites, bonds=bonds, L=L, occ=occ, basis=basis, i0=i0, psi0=psi0, H=tv_hamiltonian(basis, bonds, 1.0, V))


def evolve(q, T, num):
    return expm_multiply(-1j * q['H'], q['psi0'], start=0.0, stop=T, num=num, endpoint=True)


def free_loschmidt(L, bonds, occ, times):
    h = np.zeros((L, L))
    for i, j in bonds:
        h[i, j] = h[j, i] = -1.0
    w, V = np.linalg.eigh(h)
    return np.array([abs(np.linalg.det(((V * np.exp(-1j * w * t)) @ V.conj().T)[np.ix_(occ, occ)])) ** 2 for t in times])


def onset_times(series, times, thr):
    """First time each series exceeds thr (linear interpolation between grid points); nan if never."""
    res = []
    for s in series:
        idx = np.nonzero(s > thr)[0]
        if len(idx) == 0:
            res.append(float('nan')); continue
        j = int(idx[0])
        res.append(float(times[j]) if j == 0 else float(times[j - 1] + (thr - s[j - 1]) * (times[j] - times[j - 1]) / (s[j] - s[j - 1])))
    return np.array(res)


def front_speed(rs, onsets):
    """Slope of distance versus onset time, and the R^2 of that straight line."""
    ok = ~np.isnan(onsets)
    if ok.sum() < 3:
        return float('nan'), float('nan')
    x, y = onsets[ok], np.array(rs, float)[ok]
    p = np.polyfit(x, y, 1); res = y - np.polyval(p, x)
    return float(p[0]), float(1 - np.sum(res ** 2) / np.sum((y - y.mean()) ** 2))


def free_mi_series(L, a0, rs, times):
    """Mutual information between the 2-site blocks (a0, a0+1) and (a0+r, a0+r+1) after a free Neel quench on an open chain of L sites."""
    sites, bonds = cluster_bonds((L,)); occ = [k for k in range(L) if k % 2 == 0]
    h = np.zeros((L, L))
    for i, j in bonds:
        h[i, j] = h[j, i] = -1.0
    w, V = np.linalg.eigh(h); A = [a0, a0 + 1]; out = np.zeros((len(rs), len(times)))
    ent = lambda C, reg: float(np.sum(H2(np.linalg.eigvalsh(C[np.ix_(reg, reg)]))))
    for ti, t in enumerate(times):
        U = (V * np.exp(-1j * w * t)) @ V.conj().T; C = U[:, occ] @ U[:, occ].conj().T; SA = ent(C, A)
        for a, r in enumerate(rs):
            B = [a0 + r, a0 + r + 1]; out[a, ti] = SA + ent(C, B) - ent(C, A + B)
    return out


def part_dynamics():
    out = dict(rates=[], loschmidt=[], mi=[], mi_calibration=[], checks={})
    Vs = [0.0, 0.5, 1.0, 2.0, 4.0]
    # ---------------------------------------------------------------- (A) entanglement growth versus V and L (block of 6 sites in the middle of an open chain)
    # Two quantities, because a single fixed window mixes them up: the EARLY rate (t = 0.4 ... 1.0, after the t^2 onset and before any V has saturated) and the PLATEAU
    # (the largest entropy reached for t <= 3, and when).  A window that straddles the end of growth reports a spurious "rate" at strong V.
    times = np.linspace(0.0, 3.0, 31); win = (times > 0.35) & (times < 1.05)
    S_inf = np.array([box_entropy([6], t) for t in times])
    rate_inf = float(np.polyfit(times[win], S_inf[win], 1)[0]); Smax_inf = float(S_inf.max())
    out['rate_infinite'] = rate_inf; out['Smax_infinite'] = Smax_inf
    print(f"(A) block of 6 sites. Infinite lattice: early rate (t = 0.4..1.0) {rate_inf:.4f}, plateau {Smax_inf:.4f} at t = {times[int(S_inf.argmax())]:.1f}  (long-block rate 8 ln2/pi = {8 * LN2 / math.pi:.4f})")
    worst_free = 0.0
    for L in (12, 16, 20):
        reg = list(range((L - 6) // 2, (L - 6) // 2 + 6))
        for V in Vs:
            q = quench_setup((L,), V); psis = evolve(q, 3.0, 31)
            S = np.array([entropy_from_M(block_matrix(p, q['basis'], reg, L)) for p in psis])
            if V == 0.0:
                worst_free = max(worst_free, float(np.abs(S - free_quench_entropy((L,), q['sites'], q['bonds'], q['occ'], reg, times)).max()))
            pfit = np.polyfit(times[win], S[win], 1); res = S[win] - np.polyval(pfit, times[win])
            r2 = float(1 - np.sum(res ** 2) / np.sum((S[win] - S[win].mean()) ** 2))
            out['rates'].append(dict(L=L, V=V, dim=len(q['basis']), rate=float(pfit[0]), r2=r2, S_max=float(S.max()), t_max=float(times[int(S.argmax())]), S=S.tolist()))
        rows = [r for r in out['rates'] if r['L'] == L]
        print(f"    L = {L} (dim {len(q['basis'])}), V = {Vs}:\n        early rate  " + ', '.join(f"{r['rate']:.3f}" for r in rows) + "   (R^2 " + ', '.join(f"{r['r2']:.4f}" for r in rows) +
              ")\n        plateau     " + ', '.join(f"{r['S_max']:.3f}" for r in rows) + "\n        reached at  " + ', '.join(f"t = {r['t_max']:.1f}" + ('*' if r['t_max'] > 2.95 else '') for r in rows) + "   (* still rising at t = 3: only a lower bound on the plateau)")
    rt = {(r['L'], r['V']): r for r in out['rates']}
    print("    L = 20, relative to V = 0: early rate " + ', '.join(f"{rt[(20, V)]['rate'] / rt[(20, 0.0)]['rate']:.3f}" for V in Vs) + "; plateau " + ', '.join(f"{rt[(20, V)]['S_max'] / rt[(20, 0.0)]['S_max']:.3f}" for V in Vs))
    # ---------------------------------------------------------------- (B) Loschmidt echo R(t) = |<Neel|exp(-iHt)|Neel>|^2 and its recurrences
    tl = np.linspace(0.0, 12.0, 49); lam_by = {}; rec_by = {}; worst_det = 0.0
    for L in (12, 14, 16):
        for V in (0.0, 1.0, 2.0, 4.0):
            q = quench_setup((L,), V); psis = evolve(q, 12.0, 49); R = np.abs(psis[:, q['i0']]) ** 2
            if V == 0.0:
                worst_det = max(worst_det, float(np.abs(R - free_loschmidt(L, q['bonds'], q['occ'], tl)).max()))
            imin = next(i for i in range(1, len(R) - 1) if R[i] < R[i - 1] and R[i] <= R[i + 1]); ipk = imin + int(np.argmax(R[imin:]))
            lam = float(-math.log(R[4]) / L); lam_by[(L, V)] = lam; rec_by[(L, V)] = float(R[ipk])
            out['loschmidt'].append(dict(L=L, V=V, lambda_t1=lam, t_first_min=float(tl[imin]), R_first_min=float(R[imin]), recurrence=float(R[ipk]), t_recurrence=float(tl[ipk])))
        print(f"(B) L = {L}: rate function lambda(t = 1) = -ln R / L for V = 0, 1, 2, 4: " + ', '.join(f"{lam_by[(L, V)]:.4f}" for V in (0.0, 1.0, 2.0, 4.0)) +
              "; largest recurrence of R within t <= 12: " + ', '.join(f"{rec_by[(L, V)]:.4f}" for V in (0.0, 1.0, 2.0, 4.0)))
    # ---------------------------------------------------------------- (C) mutual-information fronts
    # calibration of the estimator on a long free chain (the onset-threshold slope is biased high and only slowly approaches the quasiparticle value 4)
    tc = np.linspace(0.0, 13.0, 131); cal = []
    for rs_c in ([4, 5, 6, 7, 8], [8, 12, 16, 20, 24], [24, 36, 48]):
        sp_, _ = front_speed(rs_c, onset_times(free_mi_series(160, 60, rs_c, tc), tc, 1e-3))
        cal.append(dict(rs=rs_c, speed=sp_))
    out['mi_calibration'] = cal
    print("(C) calibration on a free chain of 160 sites (onset threshold 1e-3): front speed from r = " + '; '.join(f"{c['rs'][0]}..{c['rs'][-1]}: {c['speed']:.3f}" for c in cal) + "  (free quasiparticle value: 4)")
    L = 18; A = [3, 4]; rs = list(range(2, 9)); tm = np.linspace(0.0, 2.6, 27); speeds = {}; worst_mi = 0.0
    for V in (0.0, 1.0, 2.0, 4.0):
        q = quench_setup((L,), V); psis = evolve(q, 2.6, 27)
        SA = np.array([entropy_from_M(block_matrix(p, q['basis'], A, L)) for p in psis]); MI = np.zeros((len(rs), len(tm)))
        for a, r in enumerate(rs):
            B = [3 + r, 4 + r]
            SB = np.array([entropy_from_M(block_matrix(p, q['basis'], B, L)) for p in psis])
            SAB = np.array([entropy_from_M(block_matrix(p, q['basis'], A + B, L)) for p in psis])
            MI[a] = SA + SB - SAB
            if V == 0.0:
                f = [free_quench_entropy((L,), q['sites'], q['bonds'], q['occ'], reg, tm) for reg in (A, B, A + B)]
                worst_mi = max(worst_mi, float(np.abs(MI[a] - (f[0] + f[1] - f[2])).max()))
        row = dict(V=V, rs=rs)
        for thr in (1e-3, 1e-4):
            on = onset_times(MI, tm, thr); v, r2 = front_speed(rs[2:], on[2:])                  # r = 4..8: short distances have no clean onset
            row[f'onsets_{thr:g}'] = on.tolist(); row[f'speed_{thr:g}'] = v; row[f'r2_{thr:g}'] = r2
            row[f'monotone_{thr:g}'] = bool(np.all(np.diff(on[2:]) > 0))
        out['mi'].append(row); speeds[V] = row
    for thr in (1e-3, 1e-4):
        print(f"    interacting chain, L = {L}, 2-site blocks, r = 4..8, threshold {thr:g}: front speed for V = 0, 1, 2, 4: " + ', '.join(f"{speeds[V][f'speed_{thr:g}']:.3f}" for V in speeds) +
              "   ratio to V = 0: " + ', '.join(f"{speeds[V][f'speed_{thr:g}'] / speeds[0.0][f'speed_{thr:g}']:.3f}" for V in speeds))
    # ---------------------------------------------------------------- checks
    check('dynamics', 'growth: V = 0 ED equals free fermions on the same chain (L = 12, 16, 20, t <= 3)', worst_free < 1e-9, f'max |dS| = {worst_free:.1e}')
    check('dynamics', 'growth: V = 0, L = 20 reproduces the infinite-lattice early rate (0.5%) and plateau (1%)',
          abs(rt[(20, 0.0)]['rate'] / rate_inf - 1) < 0.005 and abs(rt[(20, 0.0)]['S_max'] / Smax_inf - 1) < 0.01,
          f"rate {rt[(20, 0.0)]['rate']:.4f} vs {rate_inf:.4f}; plateau {rt[(20, 0.0)]['S_max']:.4f} vs {Smax_inf:.4f}")
    dev_r = max(abs(rt[(20, V)]['rate'] / rt[(16, V)]['rate'] - 1) for V in Vs); dev_s = max(abs(rt[(20, V)]['S_max'] / rt[(16, V)]['S_max'] - 1) for V in Vs)
    check('dynamics', 'growth: the early rate is finite-size converged (L = 16 and L = 20 agree within 1% for every V)', dev_r < 0.01,
          f'max difference {dev_r:.2%}. The plateau is NOT converged to that level: it differs by up to {dev_s:.1%} between L = 16 and 20 (edge reflections from t ~ 2.5 at L = 16), so quote it to ~5%')
    r2min = min(rt[(20, V)]['r2'] for V in Vs)
    check('dynamics', 'growth: the early window is linear for every V (R^2 > 0.98, L = 20)', r2min > 0.98, f'min R^2 {r2min:.4f}')
    pl = [rt[(20, V)]['S_max'] for V in Vs]
    check('dynamics', 'growth: the largest entropy reached by t = 3 falls monotonically with V (L = 20; a lower bound on the plateau for V <= 1, which are still rising)', all(x >= y for x, y in zip(pl, pl[1:])), ', '.join(f'{x:.3f}' for x in pl))
    check('dynamics', 'Loschmidt: V = 0 ED equals the free determinant', worst_det < 1e-10, f'max |dR| = {worst_det:.1e}')
    lam0 = [lam_by[(L_, 0.0)] for L_ in (12, 14, 16)]
    check('dynamics', 'Loschmidt: free rate function lambda(t = 1) is extensive (spread over L = 12, 14, 16 below 8%)', (max(lam0) - min(lam0)) / np.mean(lam0) < 0.08, f"spread {(max(lam0) - min(lam0)) / np.mean(lam0):.1%}")
    check('dynamics', 'Loschmidt: interactions slow the decay (lambda(t = 1) decreases with V for every L)', all(lam_by[(L_, 0.0)] > lam_by[(L_, 1.0)] > lam_by[(L_, 2.0)] > lam_by[(L_, 4.0)] for L_ in (12, 14, 16)), 'monotone in V')
    check('dynamics', 'Loschmidt: the largest recurrence within t <= 12 shrinks with L for every V', all(rec_by[(12, V)] > rec_by[(14, V)] > rec_by[(16, V)] for V in (0.0, 1.0, 2.0, 4.0)), 'L = 12 > 14 > 16')
    check('dynamics', 'mutual information: V = 0 ED equals free fermions', worst_mi < 1e-9, f'max |dMI| = {worst_mi:.1e}')
    check('dynamics', 'mutual information: free-chain front-speed estimator converges toward 4 as r grows (decreasing, last within 6%)',
          cal[0]['speed'] > cal[1]['speed'] > cal[2]['speed'] and abs(cal[2]['speed'] / 4 - 1) < 0.06, ', '.join(f"{c['speed']:.3f}" for c in cal))
    check('dynamics', 'mutual information: a causal cone exists at every V (onset time increases with r, linear R^2 > 0.99 for r = 4..8)',
          all(speeds[V]['monotone_0.001'] and speeds[V]['r2_0.001'] > 0.99 for V in speeds), 'R^2 ' + ', '.join(f"{speeds[V]['r2_0.001']:.4f}" for V in speeds))
    save('dynamics', out)


# =============================================================== part: walls (domain walls at strong V)
# Half-filled t-V chain, V >> t: the Neel patterns 1010.. and 0101.. are the two vacua; a "00" or "11" bond is a domain wall.  The interaction energy is V times the number
# of "11" bonds, and a hop next to a wall moves it by TWO sites without changing that number, so a wall is a free particle with E(Q) = -2 t cos Q per two-site step:
# bandwidth 4 t and maximum velocity 2 * 2 t = 4 t, twice the free-fermion maximum 2 t.  An odd ring with N = (L-1)/2 particles contains exactly one "00" wall and no "11"
# wall, so the one-wall problem can be tested exactly in the full model (this is a statement about V -> infinity; the band is isolated only for V >~ 8 on these rings).
def ring_bonds(L):
    return cluster_bonds((L,))[1] + [(0, L - 1)]


def _popcount(x, nbits):
    c = np.zeros_like(x)
    for s in range(nbits):
        c += (x >> s) & 1
    return c


def _bitpos(x, nbits):
    p = np.zeros_like(x)
    for s in range(nbits):
        p = np.where((x >> s) & 1 == 1, s, p)
    return p


_BAND_CACHE = {}


def one_wall_band(L, V):
    """Lowest L levels of the t-V model on an odd ring with N = (L-1)/2 (the one-wall band for large V) and the gap to the next level."""
    if (L, V) not in _BAND_CACHE:
        basis = cached_basis(L, (L - 1) // 2); H = tv_hamiltonian(basis, ring_bonds(L), 1.0, V)
        w = np.sort(eigsh(H, k=L + 3, which='SA', ncv=min(len(basis) - 1, 3 * L + 30), return_eigenvectors=False))
        _BAND_CACHE[(L, V)] = (w[:L], float(w[L] - w[L - 1]))
    return _BAND_CACHE[(L, V)]


def wall_velocity(band):
    """Maximum wall velocity from the band: E(Q_m), Q_m = 2 pi m / L, is read from the +-Q pairs, fitted with cos(kQ), k <= 4; a wall moves 2 sites per unit of Q-translation."""
    L = len(band)
    Em = np.array([band[0]] + [0.5 * (band[2 * m - 1] + band[2 * m]) for m in range(1, (L - 1) // 2 + 1)]); Q = 2 * np.pi * np.arange(len(Em)) / L
    A = np.stack([np.cos(k_ * Q) for k_ in range(5)], 1); a = np.linalg.lstsq(A, Em, rcond=None)[0]
    qq = np.linspace(0, np.pi, 2001); dE = -sum(k_ * a[k_] * np.sin(k_ * qq) for k_ in range(1, 5))
    return float(2 * np.abs(dE).max()), float(np.abs(A @ a - Em).max())



def kink_dispersion(V, ks):
    """Exact one-kink (domain-wall) dispersion of the gapped XXZ chain J (SxSx + SySy + Delta SzSz), J = 2 t = 2, Delta = V/2 = cosh(eta) > 1:
    eps(k) = J sinh(eta) (K(kappa)/pi) sqrt(1 - kappa^2 cos^2 k), with the nome exp(-pi K'/K) = exp(-eta).  Returns eps and d eps / dk (k conjugate to the wall position in sites).
    For eta -> infinity it reduces to the strong-V wall band -2 t cos(2k); at Delta -> 1 its maximum velocity tends to the Heisenberg spinon value pi J / 2."""
    import mpmath as mp
    with mp.workdps(150):                                  # at Delta = 1.001 the complement 1 - kappa^2 is ~1e-96
        eta = mp.acosh(mp.mpf(V) / 2); mm = mp.mfrom(q=mp.exp(-eta)); Kc = mp.ellipk(mm); pref = 2 * mp.sinh(eta) * Kc / mp.pi
        eps = np.array([float(pref * mp.sqrt(1 - mm * mp.cos(k) ** 2)) for k in ks])
        deps = np.array([float(pref * (mm * mp.sin(2 * k) / 2) / mp.sqrt(1 - mm * mp.cos(k) ** 2)) for k in ks])
    return eps, deps


def kink_velocity(V):
    eps, deps = kink_dispersion(V, np.linspace(0, math.pi, 801))
    return float(np.abs(deps).max()), float(eps.min()), float(eps.max())


def wall_momentum_band(L, V, penalty=20.0):
    """Lowest state in each translation sector K = 2 pi m / L of the odd ring N = (L-1)/2 (needs N - 1 even, so that the wrap sign is +), started from the bare wall.
    This isolates the one-wall branch even where it overlaps other levels in energy.  The penalty lifts the complement of the sector above the band.
    Returns the energies E(K) and the weight of the bare-wall state in the state found."""
    from scipy.sparse.linalg import LinearOperator
    N = (L - 1) // 2; assert (N - 1) % 2 == 0
    basis = cached_basis(L, N); H = tv_hamiltonian(basis, ring_bonds(L), 1.0, V); mask = (1 << L) - 1
    perm = np.searchsorted(basis, ((basis << 1) & mask) | (basis >> (L - 1))); sign = np.where((basis >> (L - 1)) & 1 == 1, (-1) ** (N - 1), 1).astype(float)

    def T(x):
        y = np.empty_like(x); y[perm] = sign * x; return y

    def P(x, K):
        acc = np.zeros_like(x); y = x.copy()
        for j in range(L):
            acc += np.exp(1j * K * j) * y; y = T(y)
        return acc / L
    e0 = np.zeros(len(basis), dtype=complex); e0[int(np.searchsorted(basis, sum(1 << k for k in range(0, 2 * N, 2))))] = 1.0
    E, W = [], []
    for mm in range((L - 1) // 2 + 1):
        K = 2 * np.pi * mm / L; v0 = P(e0, K); v0 /= np.linalg.norm(v0)

        def mv(x, K=K):
            px = P(x, K); return P(H @ px, K) + penalty * (x - px)
        w, vec = eigsh(LinearOperator((len(basis),) * 2, matvec=mv, dtype=complex), k=1, which='SA', v0=v0, tol=1e-9, ncv=40)
        E.append(float(w[0])); W.append(float(abs(np.vdot(vec[:, 0], v0)) ** 2))
    return np.array(E), np.array(W)


def part_walls():
    out = dict(spectrum=[], velocity=[], dynamics={}, mirror={})
    # ---------------------------------------------------------------- (1) one-wall spectrum: shape converges as 1/V, uniform background shift, bandwidth
    for L in (15, 17, 19):
        rows = []
        for V in (16.0, 64.0, 256.0, 1024.0):
            band, gap = one_wall_band(L, V); shift = float(band.mean()); e = band - shift
            res = min(float(np.abs(e - np.sort(-2 * np.cos(2 * np.pi * (np.arange(L) + phi) / L))).max()) for phi in (0.0, 0.5))
            rows.append(dict(L=L, V=V, shift_times_V=shift * V, residual=res, width=float(band.max() - band.min())))
        out['spectrum'] += rows
        print(f"(1) L = {L}: residual of the band shape against -2 cos(2 pi (m + phi)/L) for V = 16, 64, 256, 1024: " + ', '.join(f"{r['residual']:.1e}" for r in rows) +
              f";  shift*V = {rows[-1]['shift_times_V']:.2f};  width = {rows[-1]['width']:.4f} (odd-ring value 2 + 2 cos(pi/L) = {2 + 2 * math.cos(math.pi / L):.4f})")
    # ---------------------------------------------------------------- (2) maximum wall velocity versus V
    L = 19
    for V in (2.5, 3.0, 4.0, 6.0, 8.0, 16.0, 64.0, 1024.0):
        band, gap = one_wall_band(L, V); v, resid = wall_velocity(band)
        out['velocity'].append(dict(V=V, v_max=v, gap=gap, fit_residual=resid, isolated=bool(gap > 1.0 and resid < 0.01)))
    print(f"(2) L = {L}: maximum wall velocity (free fermion: 2; V -> infinity: 4); '*' = band not isolated, value not trustworthy")
    print('    ' + '; '.join(f"V = {r['V']:g}: {r['v_max']:.3f}{'' if r['isolated'] else '*'} (gap {r['gap']:.2f})" for r in out['velocity']))
    # ---------------------------------------------------------------- (3) dynamics of a single wall: full model (V = 64) versus the exact one-wall problem
    L = 21; N = (L - 1) // 2; basis = cached_basis(L, N); mask = (1 << L) - 1
    rot = lambda c: ((c >> 1) | ((c & 1) << (L - 1))) & mask
    a11 = basis & rot(basis); a00 = (~basis) & (~rot(basis)) & mask
    insec = (_popcount(a11, L) == 0) & (_popcount(a00, L) == 1); x_of = np.where(insec, _bitpos(a00, L), -1)
    cfg0 = sum(1 << k for k in range(0, 2 * N, 2)); x0 = int(_bitpos(np.array([(~cfg0) & (~rot(cfg0)) & mask]), L)[0])
    nt = 25; tt = np.linspace(0.0, 2.4, nt)
    psi0 = np.zeros(len(basis), dtype=complex); psi0[int(np.searchsorted(basis, cfg0))] = 1.0
    Hs = np.zeros((L, L))
    for x in range(L):
        Hs[x, (x + 2) % L] -= 1; Hs[(x + 2) % L, x] -= 1                               # exact one-wall problem: x -> x +- 2, amplitude t
    w_, U_ = np.linalg.eigh(Hs); Ps = np.array([np.abs((U_ * np.exp(-1j * w_ * t)) @ U_[x0, :]) ** 2 for t in tt])
    psis = evolve(dict(H=tv_hamiltonian(basis, ring_bonds(L), 1.0, 64.0), psi0=psi0), 2.4, nt); P = np.abs(psis) ** 2
    dx = np.array([(x - x0 + L // 2) % L - L // 2 for x in range(L)]); worst = 0.0; leak = []; rms_f = []; rms_s = []
    for k in range(nt):
        Pf = np.array([P[k][x_of == x].sum() for x in range(L)]); leak.append(1 - Pf.sum()); Pf = Pf / Pf.sum()
        worst = max(worst, float(np.abs(Pf - Ps[k]).max())); rms_f.append(math.sqrt((Pf * dx ** 2).sum())); rms_s.append(math.sqrt((Ps[k] * dx ** 2).sum()))
    tw = (tt >= 0.4) & (tt <= 1.6); sp_full = float(np.mean(np.array(rms_f)[tw] / tt[tw])); sp_exact = float(np.mean(np.array(rms_s)[tw] / tt[tw]))
    tails = []
    for k in (10, 15, 20):                                                             # half-site tolerance: wall positions are even integers, fronts 2t and 4t are not
        t = round(float(tt[k]), 6); Pf = np.array([P[k][x_of == x].sum() for x in range(L)]); Pf /= Pf.sum()
        nb = np.arange(-15, 16); free = float(np.sum(jv(nb, 2 * t) ** 2 * (np.abs(nb) > 2 * t + 0.5)))     # a free fermion hops one site: front 2t
        tails.append(dict(t=t, beyond_2t=float(Pf[np.abs(dx) > 2 * t + 0.5].sum()), beyond_4t=float(Pf[np.abs(dx) > 4 * t + 0.5].sum()), free_beyond_2t=free))
    out['dynamics'] = dict(max_dP=worst, leak=leak[-1], speed_full=sp_full, speed_exact=sp_exact, tails=tails)
    print(f"(3) one wall on a ring of {L} sites at V = 64: max |P_full - P_wall| = {worst:.1e}; weight outside the one-wall sector {leak[-1]:.1e}; rms displacement / t = {sp_full:.3f} "
          f"(exact {sp_exact:.3f}; infinite line 2 sqrt 2 = {2 * math.sqrt(2):.3f}; free fermion sqrt 2 = {math.sqrt(2):.3f})")
    for r_ in tails:
        print(f"    t = {r_['t']:.1f}: probability beyond the free-fermion front 2t: {r_['beyond_2t']:.3f} (a free fermion: {r_['free_beyond_2t']:.3f}); beyond the wall front 4t: {r_['beyond_4t']:.3f}")
    # ---------------------------------------------------------------- (4) particle-hole mirror: the 11 wall band is the 00 band inverted and shifted by V
    Ls = 13; sp = {}
    for Nn in ((Ls - 1) // 2, (Ls + 1) // 2):
        sp[Nn] = np.linalg.eigvalsh(tv_hamiltonian(cached_basis(Ls, Nn), ring_bonds(Ls), 1.0, 64.0).toarray())[:Ls]
    b00 = sp[(Ls - 1) // 2] - sp[(Ls - 1) // 2].mean(); b11 = sp[(Ls + 1) // 2] - sp[(Ls + 1) // 2].mean()
    out['mirror'] = dict(inverted_diff=float(np.abs(b11 - np.sort(-b00)).max()), same_diff=float(np.abs(b11 - b00).max()), offset=float(sp[(Ls + 1) // 2].mean() - sp[(Ls - 1) // 2].mean()))
    print(f"(4) L = {Ls}, V = 64: 11-wall band versus the 00-wall band: inverted max diff {out['mirror']['inverted_diff']:.3f} (same orientation {out['mirror']['same_diff']:.3f}); mean energy offset {out['mirror']['offset']:.4f} (V = 64)")
    # ---------------------------------------------------------------- (5) finite V: the wall is the kink of the gapped XXZ chain (Delta = V/2); exact dispersion versus momentum-resolved ED
    try:
        import mpmath  # noqa: F401
        have_mp = True
    except ImportError:
        have_mp = False
    out['kink'] = dict(velocity=[], dispersion=[])
    if have_mp:
        for V in (2.002, 2.2, 3.0, 4.0, 6.0, 8.0, 16.0, 64.0, 1024.0):
            v, e0, e1 = kink_velocity(V); out['kink']['velocity'].append(dict(V=V, v_max=v, eps_min=e0, eps_max=e1, ratio=e1 / max(e0, 1e-300)))
        print("(5) exact kink dispersion (Bethe ansatz, Delta = V/2): maximum velocity versus V (free fermion 2; V -> infinity 4; Heisenberg point pi):\n    " +
              '; '.join(f"V = {r['V']:g}: {r['v_max']:.3f} (x{r['v_max'] / 2:.2f}; eps_max/eps_min {('%.1f' % r['ratio']) if r['ratio'] < 1e4 else '> 1e4'})" for r in out['kink']['velocity']))
        for L, Vs in ((15, (3.0, 4.0, 6.0, 8.0, 16.0, 64.0)), (19, (4.0, 8.0))):
            for V in Vs:
                E, Wt = wall_momentum_band(L, V); Kk = 2 * np.pi * np.arange(len(E)) / L; eps, _ = kink_dispersion(V, Kk)
                d = np.abs((E - E.mean()) - (eps - eps.mean())); width = float(eps.max() - eps.min())
                out['kink']['dispersion'].append(dict(L=L, V=V, max_err=float(d.max()), rel_err=float(d.max() / width), wall_weight_min=float(Wt.min())))
            print(f"    momentum-resolved ED on L = {L}: max |E(K) - eps(K)| as a fraction of the band width, V = " + ', '.join(f"{r['V']:g}: {r['rel_err']:.2%}" for r in out['kink']['dispersion'] if r['L'] == L) +
                  "  (bare-wall weight in the state found: " + ', '.join(f"{r['wall_weight_min']:.2f}" for r in out['kink']['dispersion'] if r['L'] == L) + ")")
    # ---------------------------------------------------------------- checks
    for L in (15, 17, 19):
        r = {s['V']: s for s in out['spectrum'] if s['L'] == L}
        ratio = r[64.0]['residual'] / r[256.0]['residual']
        check('walls', f'L = {L}: one-wall band shape converges as 1/V (residual 64 -> 256 falls by 3.5-4.5, and < 5e-3 at V = 1024)', 3.5 < ratio < 4.5 and r[1024.0]['residual'] < 5e-3,
              f"ratio {ratio:.2f}; residuals {r[64.0]['residual']:.1e}, {r[256.0]['residual']:.1e}, {r[1024.0]['residual']:.1e}")
        check('walls', f'L = {L}: uniform background shift is -(L-3) t^2/V (V >= 256)', abs(r[256.0]['shift_times_V'] + (L - 3)) < 0.1 and abs(r[1024.0]['shift_times_V'] + (L - 3)) < 0.1,
              f"shift*V = {r[256.0]['shift_times_V']:.3f}, {r[1024.0]['shift_times_V']:.3f} vs {-(L - 3)}")
        check('walls', f'L = {L}: bandwidth equals the odd-ring value 2 + 2 cos(pi/L) (V = 1024, within 2e-3)', abs(r[1024.0]['width'] - (2 + 2 * math.cos(math.pi / L))) < 2e-3, f"{r[1024.0]['width']:.4f} vs {2 + 2 * math.cos(math.pi / L):.4f}")
    vel = {r['V']: r for r in out['velocity']}
    check('walls', 'wall band is isolated for V >= 8 (gap to the next level > 1, fit residual < 0.01)', all(vel[V]['isolated'] for V in (8.0, 16.0, 64.0, 1024.0)),
          ', '.join(f"V = {V:g}: gap {vel[V]['gap']:.2f}, residual {vel[V]['fit_residual']:.1e}" for V in (8.0, 16.0, 64.0, 1024.0)))
    check('walls', 'maximum wall velocity is 4 (twice the free-fermion 2) for V >= 8, within 1.5%', all(abs(vel[V]['v_max'] / 4 - 1) < 0.015 for V in (8.0, 16.0, 64.0, 1024.0)),
          ', '.join(f"V = {V:g}: {vel[V]['v_max']:.3f}" for V in (8.0, 16.0, 64.0, 1024.0)))
    if not have_mp:
        check('walls', 'mpmath available for the exact kink dispersion', False, 'install mpmath to run section (5)', severity='warn')
    else:
        kv = {r['V']: r for r in out['kink']['velocity']}
        check('walls', 'kink dispersion: maximum velocity tends to 4 for V -> infinity (V = 1024 within 1e-3) and to the Heisenberg spinon value pi at Delta -> 1 (V = 2.002 within 2%)',
              abs(kv[1024.0]['v_max'] - 4) < 1e-3 and abs(kv[2.002]['v_max'] / math.pi - 1) < 0.02, f"{kv[1024.0]['v_max']:.4f}; {kv[2.002]['v_max']:.4f} vs {math.pi:.4f}")
        vs_ = [kv[V]['v_max'] for V in (2.2, 3.0, 4.0, 6.0, 8.0, 16.0, 64.0, 1024.0)]
        check('walls', 'kink dispersion: maximum velocity increases monotonically with V (2.2 ... 1024), always above the free-fermion 2', all(b_ > a_ for a_, b_ in zip(vs_, vs_[1:])) and min(vs_) > 2, ', '.join(f'{x:.3f}' for x in vs_))
        check('walls', 'kink dispersion agrees with the isolated-band ED velocity (L = 19) for V = 8, 16, 64 (within 1.5%)', all(abs(kv[V]['v_max'] / vel[V]['v_max'] - 1) < 0.015 for V in (8.0, 16.0, 64.0)),
              ', '.join(f"V = {V:g}: {kv[V]['v_max']:.4f} vs {vel[V]['v_max']:.4f}" for V in (8.0, 16.0, 64.0)))
        check('walls', 'ED isolates the one-wall band exactly where the kink band lies below the three-kink threshold (eps_max < 3 eps_min), V = 4, 6, 8, 16',
              all((kv[V]['ratio'] < 3) == vel[V]['isolated'] for V in (4.0, 6.0, 8.0, 16.0)), ', '.join(f"V = {V:g}: ratio {kv[V]['ratio']:.1f}, isolated {vel[V]['isolated']}" for V in (4.0, 6.0, 8.0, 16.0)))
        dd = {(r['L'], r['V']): r for r in out['kink']['dispersion']}
        check('walls', 'momentum-resolved ED reproduces the exact kink dispersion for V >= 6 (within 0.5% of the band width, L = 15) and V = 3, 4 (within 2%)',
              all(dd[(15, V)]['rel_err'] < 0.005 for V in (6.0, 8.0, 16.0, 64.0)) and all(dd[(15, V)]['rel_err'] < 0.02 for V in (3.0, 4.0)), ', '.join(f"V = {V:g}: {dd[(15, V)]['rel_err']:.2%}" for V in (3.0, 4.0, 6.0, 8.0, 16.0, 64.0)))
        check('walls', 'V = 4 is covered: the dispersion error is below 1% of the band width on L = 19 and smaller than on L = 15 (finite-size error shrinks), so v_max(V = 4) = exact value',
              dd[(19, 4.0)]['rel_err'] < 0.01 and dd[(19, 4.0)]['rel_err'] < dd[(15, 4.0)]['rel_err'], f"L = 15: {dd[(15, 4.0)]['rel_err']:.2%}, L = 19: {dd[(19, 4.0)]['rel_err']:.2%}; v_max(4) = {kv[4.0]['v_max']:.3f} = {kv[4.0]['v_max'] / 2:.2f} x free fermion")
    d3 = out['dynamics']
    check('walls', 'full model (V = 64) reproduces the exact one-wall dynamics (max |dP| < 2e-3)', d3['max_dP'] < 2e-3, f"max |dP| = {d3['max_dP']:.1e}")
    check('walls', 'weight outside the one-wall sector stays perturbative (< 2%)', abs(d3['leak']) < 0.02, f"{d3['leak']:.1e}")
    check('walls', 'rms wall displacement is 2 sqrt 2 t (twice the free-fermion sqrt 2 t), within 1%', abs(sp_full / (2 * math.sqrt(2)) - 1) < 0.01, f"{sp_full:.3f} vs {2 * math.sqrt(2):.3f}")
    check('walls', 'the wall passes the free-fermion front (> 25% of its weight beyond 2t) but not its own (< 5% beyond 4t), at t = 1, 1.5, 2',
          all(r_['beyond_2t'] > 0.25 and r_['beyond_4t'] < 0.05 for r_ in tails), ', '.join(f"t = {r_['t']:.1f}: {r_['beyond_2t']:.2f} / {r_['beyond_4t']:.3f}" for r_ in tails))
    check('walls', 'particle-hole mirror: the 11-wall band is the 00-wall band inverted (< 0.1) and shifted by exactly V (within 1e-3)', out['mirror']['inverted_diff'] < 0.1 and abs(out['mirror']['offset'] - 64.0) < 1e-3,
          f"inverted diff {out['mirror']['inverted_diff']:.3f}, offset {out['mirror']['offset']:.4f}")
    save('walls', out)


# =============================================================== part: fronts (what sets the mutual-information front at strong V?)
def vacuum_excitation_velocity(V):
    """Maximum group velocity of the elementary excitation of the half-filled t-V chain (XXZ with J = 2, Delta = V/2): gapless regime pi sin(g)/g with cos g = V/2
    (the spinon velocity; 2 at V = 0, pi at V = 2); gapped regime (V > 2): the kink velocity from the exact Bethe-ansatz dispersion."""
    if V < 2 - 1e-9:
        g = math.acos(V / 2.0); return math.pi * math.sin(g) / g
    if abs(V - 2) <= 1e-9:
        return math.pi
    return kink_velocity(V)[0]


def part_fronts():
    out = dict(speeds={}, ladder={})
    L = 18; N = 9; A = [3, 4]; rs = list(range(2, 9)); tm = np.linspace(0.0, 2.6, 27); thrs = (1e-2, 1e-3, 1e-4)

    def mi_table(basis, psis):
        SA = np.array([entropy_from_M(block_matrix(p, basis, A, L)) for p in psis]); MI = np.zeros((len(rs), len(tm)))
        for a, r in enumerate(rs):
            B = [3 + r, 4 + r]
            SB = np.array([entropy_from_M(block_matrix(p, basis, B, L)) for p in psis]); SAB = np.array([entropy_from_M(block_matrix(p, basis, A + B, L)) for p in psis])
            MI[a] = SA + SB - SAB
        return MI
    Vs = (0.0, 1.0, 2.0, 3.0, 4.0, 6.0); MIs = {}
    for V in Vs:
        q = quench_setup((L,), V); MIs[V] = mi_table(q['basis'], evolve(q, 2.6, 27))
    sp_ = {thr: {V: front_speed(rs[2:], onset_times(MIs[V], tm, thr)[2:])[0] for V in Vs} for thr in thrs}          # r = 4..8
    out['speeds'] = {f'{thr:g}': {f'{V:g}': sp_[thr][V] for V in Vs} for thr in thrs}
    vac = {}
    try:
        import mpmath  # noqa: F401
        for V in Vs:
            vac[V] = vacuum_excitation_velocity(V)
    except ImportError:
        vac = {}
    print("(A) front speed from the onset of the mutual information of two 2-site blocks (L = 18, r = 4..8), and its ratio to V = 0")
    for thr in thrs:
        print(f"    threshold {thr:g}: speeds " + ', '.join(f"V = {V:g}: {sp_[thr][V]:.2f}" for V in Vs) + ";  ratio " + ', '.join(f"{sp_[thr][V] / sp_[thr][0.0]:.3f}" for V in Vs))
    if vac:
        print("    vacuum excitation velocity (ratio to V = 0): " + ', '.join(f"V = {V:g}: {vac[V]:.3f} ({vac[V] / 2:.2f})" for V in Vs))
        print("    measured / vacuum ratio, thresholds 1e-2, 1e-3, 1e-4: " + '; '.join(f"V = {V:g}: " + ', '.join(f"{sp_[t][V] / sp_[t][0.0] / (vac[V] / 2):.2f}" for t in thrs) for V in Vs[1:]))
    # (B) truncation ladder: keep only configurations with at most K adjacent occupied pairs (V = 4)
    q = quench_setup((L,), 4.0); basis = q['basis']; H = tv_hamiltonian(basis, q['bonds'], 1.0, 4.0); n11 = _popcount(basis & (basis >> 1), L); lad = {}
    for K in (1, 3, 4, None):
        idx = np.arange(len(basis)) if K is None else np.nonzero(n11 <= K)[0]
        bK = basis[idx]; psi0 = np.zeros(len(idx), dtype=complex); psi0[int(np.searchsorted(bK, basis[q['i0']]))] = 1.0
        psis = expm_multiply(-1j * H[idx][:, idx], psi0, start=0.0, stop=2.6, num=27, endpoint=True); MI = mi_table(bK, psis)
        lad[K] = {thr: front_speed(rs[2:], onset_times(MI, tm, thr)[2:])[0] / sp_[thr][0.0] for thr in thrs}
    out['ladder'] = {str(K): {f'{t:g}': v for t, v in d.items()} for K, d in lad.items()}
    print("(B) V = 4, front ratio to V = 0 when only configurations with at most K adjacent pairs are kept: " +
          '; '.join(f"K = {K}: " + ', '.join(f"{lad[K][t]:.3g}" for t in thrs) for K in (1, 3, 4, None)) + "   (thresholds 1e-2, 1e-3, 1e-4)")
    # checks
    mono = all(all(sp_[t][a] <= sp_[t][b] + 1e-9 for a, b in zip(Vs, Vs[1:])) for t in thrs)
    check('fronts', 'the measured front speeds up monotonically with V (0, 1, 2, 3, 4, 6) at every threshold', mono, '; '.join(f"{t:g}: " + ', '.join(f"{sp_[t][V] / sp_[t][0.0]:.2f}" for V in Vs) for t in thrs))
    if vac:
        below = all(sp_[t][V] / sp_[t][0.0] < 0.9 * vac[V] / 2 for V in Vs[1:] for t in thrs)
        worst = max(sp_[t][V] / sp_[t][0.0] / (vac[V] / 2) for V in Vs[1:] for t in thrs)
        check('fronts', 'with ABSOLUTE thresholds the measured front ratio stays below the vacuum-excitation ratio at every V >= 1 by at least 10% (an estimator artefact at strong V: the MI at the front decays with distance, so a fixed threshold sits ever deeper in the tail; see tba and mpsfronts)', below, f'largest measured/vacuum = {worst:.2f}')
    d4 = max(abs(lad[4][t] / lad[None][t] - 1) for t in thrs)
    check('fronts', 'V = 4: keeping at most K = 4 adjacent pairs reproduces the full front ratio (within 4%): several simultaneous pairs generate it', d4 < 0.04, f'max difference {d4:.1%}; K = 3: ' + ', '.join(f"{lad[3][t]:.2f}" for t in thrs))
    check('fronts', 'a global cap of K = 1 pair is unphysical (non-local: apparent front > 20 x free), so a truncation ladder cannot give a dressing-free reference', min(lad[1][t] for t in thrs) > 20, ', '.join(f"{lad[1][t]:.0f}" for t in thrs))
    save('fronts', out)


# =============================================================== part: tba (quench action / thermodynamic Bethe ansatz for the Neel quench, Delta = V/2 > 1)
# H = J sum [S^x S^x + S^y S^y + Delta (S^z S^z - 1/4)], Delta = cosh(eta); our t-V chain has J = 2 t = 2, Delta = V/2.  String centres lambda in [-pi/2, pi/2).
#   ln eta_n = d_n + s * [ln(1 + eta_{n-1}) + ln(1 + eta_{n+1})]   (eta_0 = 0),   rho_n^t = s * (rho_{n-1,h} + rho_{n+1,h})  (rho_{0,h} = delta),   rho_{n,h} = eta_n rho_n
#   s(lambda) = (2 pi)^-1 sum_k exp(-2 i k lambda) / cosh(k eta);  d_n(lambda) = sum_k exp(-2 i k lambda) tanh(k eta)/k [(-1)^n - (-1)^k]   (Wouters et al., PRL 113, 117202)
# Dressed velocities v_n = (e_n')^dr / (p_n')^dr = sinh(eta) g_n / rho_n^t, with g_n the dressing of a_n' (source s' in the decoupled equations); physical units J = 2.
class _NeelTBA:
    def __init__(self, Delta, M=512, N=45):
        self.Delta = Delta; self.eta = math.acosh(Delta); self.M = M; self.N = N
        self.lam = -math.pi / 2 + math.pi * (np.arange(M) + 0.5) / M; self.h = math.pi / M
        eta = self.eta; k = np.arange(1, int(40 / eta) + 6)
        self.s = lambda x: (1 + 2 * np.sum(np.cos(2 * k[:, None] * np.asarray(x).ravel()[None, :]) / np.cosh(k * eta)[:, None], axis=0)).reshape(np.shape(x)) / (2 * math.pi)
        self.ds = lambda x: (-4 * np.sum(k[:, None] * np.sin(2 * k[:, None] * np.asarray(x).ravel()[None, :]) / np.cosh(k * eta)[:, None], axis=0)).reshape(np.shape(x)) / (2 * math.pi)
        self.S = self.s(self.lam[:, None] - self.lam[None, :]) * self.h; self.s0 = self.s(self.lam); self.ds0 = self.ds(self.lam)
        kk = np.arange(1, int(40 / (2 * eta)) + 40); g = 2.0 / (kk * (np.exp(2 * kk * eta) + 1)); cs = np.cos(2 * kk[:, None] * self.lam[None, :])     # the 1/k part of tanh(k eta)/k is summed in closed form

        def dn(n):
            sg = (-1) ** n; rest = -2 * np.sum(g[:, None] * cs * (sg - (-1.0) ** kk)[:, None], axis=0)
            return 2 * (-sg * np.log(2 * np.abs(np.sin(self.lam))) + np.log(2 * np.cos(self.lam))) + rest + eta * (sg - 1)
        self.d = [None] + [dn(n) for n in range(1, N + 2)]

    def solve_eta(self, tol=1e-11, warm=3000, newton_iter=60):
        """GTBA fixed point: Picard warm-up, then Newton-Krylov (the plain iteration is only marginally contracting)."""
        from scipy.optimize import newton_krylov, NoConvergence
        N, M = self.N, self.M

        def G(x):
            ln = [np.zeros(M)] + [x[(n - 1) * M:n * M] for n in range(1, N + 1)]
            L1 = [np.zeros(M)] + [np.logaddexp(0.0, ln[n]) for n in range(1, N + 1)]; L1.append(2 * L1[N] - L1[N - 1])       # closure: linear extrapolation of ln(1 + eta_n)
            return np.concatenate([self.d[n] + self.S @ (L1[n - 1] + L1[n + 1]) for n in range(1, N + 1)])
        x = np.concatenate([self.d[n] for n in range(1, N + 1)])
        for _ in range(warm):
            x = 0.5 * x + 0.5 * G(x)
        try:
            x = newton_krylov(lambda y: y - G(y), x, f_tol=tol, maxiter=newton_iter, method='lgmres', inner_maxiter=60)
        except NoConvergence as e:
            x = np.asarray(e.args[0])
        self.err = float(np.max(np.abs(x - G(x))))
        self.eta_n = [None] + [np.exp(x[(n - 1) * M:n * M]) for n in range(1, N + 1)]

    def dress(self, src, theta):
        """x_n = s * ((1 - theta_{n-1}) x_{n-1} + (1 - theta_{n+1}) x_{n+1}) + delta_{n,1} src; src = s gives rho^t, src = s' gives the dressed a_n'."""
        from scipy.sparse.linalg import LinearOperator, gmres
        N, M = self.N, self.M; w = [None] + [1 - theta[n] for n in range(1, N + 1)]

        def mv(v):
            X = v.reshape(N, M); out = X.copy()
            for n in range(1, N + 1):
                acc = np.zeros(M)
                if n > 1:
                    acc += w[n - 1] * X[n - 2]
                if n < N:
                    acc += w[n + 1] * X[n]
                out[n - 1] = X[n - 1] - self.S @ acc
            return out.ravel()
        rhs = np.zeros((N, M)); rhs[0] = src
        sol, _ = gmres(LinearOperator((N * M, N * M), matvec=mv), rhs.ravel(), rtol=1e-12, atol=0, restart=200, maxiter=2000)
        X = sol.reshape(N, M); return [None] + [X[n - 1] for n in range(1, N + 1)]


def _tba_velocities(T, theta, rt=None):
    rt = T.dress(T.s0, theta) if rt is None else rt; g = T.dress(T.ds0, theta); sh = math.sinh(T.eta)
    return [None] + [np.where(rt[n] > 1e-250, sh * g[n] / np.where(rt[n] > 1e-250, rt[n], 1.0), 0.0) for n in range(1, T.N + 1)], rt


def neel_tba(Delta, M=512, N=45):
    """Solve the Neel-quench saddle point and return the quantities needed for the light cone and the entanglement growth."""
    T = _NeelTBA(Delta, M, N); T.solve_eta()
    theta = [None] + [1 / (1 + T.eta_n[n]) for n in range(1, N + 1)]; rt = T.dress(T.s0, theta)
    rho = [None] + [theta[n] * rt[n] for n in range(1, N + 1)]; rho_h = [None] + [rt[n] - rho[n] for n in range(1, N + 1)]
    vn, _ = _tba_velocities(T, theta, rt)
    yy = lambda th: -th * np.log(np.clip(th, 1e-300, 1)) - (1 - th) * np.log(np.clip(1 - th, 1e-300, 1))
    s = [None] + [rt[n] * yy(theta[n]) for n in range(1, N + 1)]                     # Yang-Yang entropy density of string n
    a1 = math.sinh(T.eta) / (math.pi * (math.cosh(T.eta) - np.cos(2 * T.lam)))
    closed = math.pi ** 2 * a1 ** 3 * np.sin(2 * T.lam) ** 2 / (math.pi ** 2 * a1 ** 2 * np.sin(2 * T.lam) ** 2 + math.cosh(T.eta) ** 2)    # PRL Eq. (16)
    mag = sum(n * np.sum(rho[n]) * T.h for n in range(1, N + 1))
    en = sum(np.sum(-math.sinh(T.eta) * math.sinh(n * T.eta) / (math.cosh(n * T.eta) - np.cos(2 * T.lam)) * rho[n]) * T.h for n in range(1, N + 1))
    vmax_n = [float(np.abs(vn[n]).max()) for n in range(1, N + 1)]
    rate = sum(np.sum(2 * np.abs(vn[n]) * np.nan_to_num(s[n])) * T.h for n in range(1, N + 1))        # entanglement growth of a block with two boundaries; a single cut grows at half of this
    return dict(T=T, theta=theta, rt=rt, rho=rho, vn=vn, s=s, residual=T.err, closed_err=float(np.abs(rho_h[1] - closed).max()), magnetisation=float(mag), energy=float(en),
                vmax=max(vmax_n), vmax_n=vmax_n, rate_block=float(rate), cut_rate=float(rate / 2), yy_per_site=float(sum(np.sum(np.nan_to_num(s[n])) * T.h for n in range(1, N + 1))))


def _tba_edge(S):
    """Velocity-resolved entropy weight of the quench state: where the fastest modes sit (lambda*), the van Hove edge coefficient c (weight within delta of v_max is c sqrt(delta / v_max);
    c = (2/pi) sqrt 2 = 0.900 for free fermions) and the shares of the entropy above given velocities."""
    T = S['T']; N = T.N; lam, h = T.lam, T.h; v1 = np.abs(S['vn'][1]); s1 = np.nan_to_num(S['s'][1])
    vv = np.concatenate([np.abs(S['vn'][n]) for n in range(1, N + 1)]); ww = np.concatenate([np.nan_to_num(S['s'][n]) for n in range(1, N + 1)]) * h; tot = ww.sum()
    i = int(np.argmax(np.where(lam > 0, v1, 0.0))); sl = slice(i - 6, i + 7); p = np.polyfit(lam[sl], v1[sl], 2); lstar = -p[1] / (2 * p[0]); vm = np.polyval(p, lstar); curv = -2 * p[0]
    c = 4 * float(np.interp(lstar, lam, s1)) * math.sqrt(2 * vm / curv) / tot
    return dict(lam_star=float(lstar), curvature=float(curv), c=float(c), w_1pct=float(ww[vv > 0.99 * S['vmax']].sum() / tot), pred_1pct=float(c * math.sqrt(0.01)),
                frac_90=float(ww[vv > 0.9 * S['vmax']].sum() / tot), frac_gt2=float(ww[vv > 2].sum() / tot), frac_gt3=float(ww[vv > 3].sum() / tot))


def _qp_mi(weights, vels, dlam, r, ell, ts):
    """Quasiparticle-picture mutual information of two blocks of ell sites whose left ends are r apart: sum_n int d lambda s_n(lambda) max(0, ell - |r - 2 |v_n| t|)."""
    return np.array([sum(np.sum(w * np.maximum(0.0, ell - np.abs(r - 2 * np.abs(v) * t))) * dlam for w, v in zip(weights, vels)) for t in ts])


def part_tba():
    out = dict(solutions=[])
    try:
        import mpmath  # noqa: F401
        have_mp = True
    except ImportError:
        have_mp = False
    sols = {}
    for Delta, N in ((2.0, 45), (1.5, 60), (3.0, 30), (4.0, 30)):
        t0 = time.time(); S_ = neel_tba(Delta, 512, N); sols[Delta] = S_
        vac = kink_velocity(2 * Delta)[0] if have_mp else float('nan')
        out['solutions'].append(dict(Delta=Delta, V=2 * Delta, N=N, residual=S_['residual'], closed_err=S_['closed_err'], magnetisation=S_['magnetisation'], energy=S_['energy'], vmax=S_['vmax'], vacuum=vac,
                                     front=2 * S_['vmax'], front_over_free=S_['vmax'] / 2, cut_rate=S_['cut_rate'], yy_per_site=S_['yy_per_site'], vmax_n=S_['vmax_n'][:6]))
        print(f"Delta = {Delta:g} (V = {2 * Delta:g}), N = {N}: GTBA residual {S_['residual']:.0e}; closed-form rho_1h error {S_['closed_err']:.1e}; magnetisation {S_['magnetisation']:.6f}; energy/L {S_['energy']:.5f} (exact {-Delta / 2:.5f}) [{time.time() - t0:.0f} s]")
    print("    maximum dressed velocity of the quench state (all strings), light-cone speed of a pair (2 v_max), and the vacuum kink velocity (Bethe ansatz):")
    for r_ in out['solutions']:
        print(f"      V = {r_['V']:g}: v_max = {r_['vmax']:.4f} (string 1; strings 2..4: " + ', '.join(f'{x:.2f}' for x in r_['vmax_n'][1:4]) + f"); pair front {r_['front']:.3f} = {r_['front_over_free']:.3f} x free; vacuum {r_['vacuum']:.4f}; ratio {r_['vmax'] / r_['vacuum']:.4f};"
              f" Yang-Yang entropy/site {r_['yy_per_site']:.4f}; single-cut entanglement rate {r_['cut_rate']:.4f}")
    # N-independence and the dressing on the ground state (exact kink velocity), at Delta = 2
    S30 = neel_tba(2.0, 512, 30); dN = abs(S30['vmax'] - sols[2.0]['vmax'])
    out['n_independence'] = dN
    if have_mp:
        T = sols[2.0]['T']; vac_theta = [None, np.ones(T.M)] + [np.zeros(T.M) for _ in range(2, T.N + 1)]; vv, _ = _tba_velocities(T, vac_theta)
        dv = abs(float(np.abs(vv[1]).max()) - kink_velocity(4.0)[0]); out['vacuum_dressing_error'] = dv
        print(f"    ground-state dressing (1-strings filled): max |v_1| = {np.abs(vv[1]).max():.4f} vs exact kink velocity {kink_velocity(4.0)[0]:.4f}; N = 30 versus 45: dv_max = {dN:.1e}")
    # velocity-resolved entropy weight near the maximum velocity
    out['edge'] = []
    for r_ in sorted(out['solutions'], key=lambda r_: r_['V']):
        e_ = _tba_edge(sols[r_['Delta']]); e_['V'] = r_['V']; out['edge'].append(e_)
    print("    entropy weight near the front (free fermions: edge coefficient 0.900; share above 0.9 v_max 0.287; no weight above 2):")
    for e_ in out['edge']:
        print(f"      V = {e_['V']:g}: fastest modes at lambda* = +-{e_['lam_star']:.3f}; edge coefficient c = {e_['c']:.3f}; weight within 1% of v_max {e_['w_1pct']:.4f} (van Hove c sqrt(0.01) = {e_['pred_1pct']:.4f});"
              f" share above 0.9 v_max {e_['frac_90']:.3f}; above 2: {e_['frac_gt2']:.3f}; above 3: {e_['frac_gt3']:.3f}")
    # checks
    s2 = out['solutions'][0]
    check('tba', 'Delta = 2: the GTBA fixed point is converged (residual < 1e-10, N = 45 strings)', s2['residual'] < 1e-10, f"{s2['residual']:.1e}")
    check('tba', 'Delta = 2: rho_1h reproduces the closed form of Wouters et al. (Eq. 16) within 3e-4 (midpoint-rule error, shrinking as 1/M)', s2['closed_err'] < 3e-4, f"{s2['closed_err']:.1e}")
    check('tba', 'sum rules at Delta = 1.5, 2, 3, 4: magnetisation 1/2 (within 1e-6) and energy -Delta/2 per site (within 1e-3)', all(abs(r_['magnetisation'] - 0.5) < 1e-6 and abs(r_['energy'] + r_['Delta'] / 2) < 1e-3 for r_ in out['solutions']),
          ', '.join(f"Delta = {r_['Delta']:g}: {r_['magnetisation']:.6f}, {r_['energy']:.5f}" for r_ in out['solutions']))
    check('tba', 'the light-cone speed does not depend on the number of strings kept (N = 30 versus 45, within 1e-3)', dN < 1e-3, f'{dN:.1e}')
    if have_mp:
        check('tba', 'dressing on the ground state reproduces the exact Bethe-ansatz kink velocity (within 1e-3): validates the velocity machinery independently of the Neel state', out['vacuum_dressing_error'] < 1e-3, f"{out['vacuum_dressing_error']:.1e}")
        rat = [r_['vmax'] / r_['vacuum'] for r_ in sorted(out['solutions'], key=lambda r_: r_['V'])]
        check('tba', 'the quench-state light cone is below the vacuum kink velocity by a dressing correction that shrinks with V (V = 3, 4, 6, 8: ratios increase and stay above 0.9)', all(b_ > a_ for a_, b_ in zip(rat, rat[1:])) and min(rat) > 0.9 and max(rat) < 1.0,
              ', '.join(f'{x:.3f}' for x in rat))
    ff = [r_['front_over_free'] for r_ in sorted(out['solutions'], key=lambda r_: r_['V'])]
    check('tba', 'the pair front is 1.6 to 2 times the free-fermion front for V = 3 ... 8 and increases with V', all(b_ > a_ for a_, b_ in zip(ff, ff[1:])) and 1.6 < min(ff) and max(ff) < 2.0, ', '.join(f'{x:.3f}' for x in ff))
    ed = out['edge']
    check('tba', 'the entropy weight near v_max is a van Hove inverse-square-root edge: the analytic edge coefficient predicts the weight within 1% of v_max to within 5% (V = 3, 4, 6, 8)',
          all(abs(e_['pred_1pct'] / e_['w_1pct'] - 1) < 0.05 for e_ in ed), ', '.join(f"V = {e_['V']:g}: {e_['w_1pct']:.4f} vs {e_['pred_1pct']:.4f}" for e_ in ed))
    check('tba', 'the front is not depleted: the edge coefficient exceeds the free-fermion 0.900 and grows with V (modes near v_max carry more weight than for free fermions)', all(e_['c'] > 0.9 for e_ in ed) and all(b_['c'] > a_['c'] for a_, b_ in zip(ed, ed[1:])),
          ', '.join(f"V = {e_['V']:g}: {e_['c']:.3f}" for e_ in ed))
    check('tba', 'the share of the entropy above 0.9 v_max exceeds the free-fermion 0.287, and more than 65% of the entropy moves faster than the free-fermion maximum 2 (V = 3 ... 8)',
          all(e_['frac_90'] > 0.287 and e_['frac_gt2'] > 0.65 for e_ in ed), ', '.join(f"V = {e_['V']:g}: {e_['frac_90']:.3f}, {e_['frac_gt2']:.3f}" for e_ in ed))
    save('tba', out)


# =============================================================== part: mpsfronts (optional) -- TEBD / matrix product states
class _MPS:
    """Open-chain MPS, tensors (left bond, spin, right bond), spin index 1 = occupied; Neel start (even sites occupied); mixed canonical form with a movable centre."""
    def __init__(self, L):
        self.L = L; self.c = 0; self.discarded = 0.0; self.chimax_seen = 1; self.A = []
        for j in range(L):
            a = np.zeros((1, 2, 1), dtype=complex); a[0, int(j % 2 == 0), 0] = 1.0; self.A.append(a)

    def shift_right(self):
        j = self.c; a = self.A[j]; l, d, r = a.shape; Q, R = np.linalg.qr(a.reshape(l * d, r))
        self.A[j] = Q.reshape(l, d, Q.shape[1]); self.A[j + 1] = np.tensordot(R, self.A[j + 1], axes=(1, 0)); self.c = j + 1

    def shift_left(self):
        j = self.c; a = self.A[j]; l, d, r = a.shape; Q, R = np.linalg.qr(a.reshape(l, d * r).conj().T)
        self.A[j] = Q.conj().T.reshape(Q.shape[1], d, r); self.A[j - 1] = np.tensordot(self.A[j - 1], R.conj().T, axes=(2, 0)); self.c = j - 1

    def move_to(self, j):
        while self.c < j:
            self.shift_right()
        while self.c > j:
            self.shift_left()

    def apply(self, j, U, direction, eps, chimax):
        """two-site gate on (j, j+1) followed by a truncated SVD (discarded weight <= eps); the centre ends on j+1 ('r') or j ('l')"""
        if self.c not in (j, j + 1):
            self.move_to(j)
        a, b = self.A[j], self.A[j + 1]; l = a.shape[0]; r = b.shape[2]
        th = np.einsum('xy,lyr->lxr', U, np.tensordot(a, b, axes=(2, 0)).reshape(l, 4, r)).reshape(l * 2, 2 * r)
        u, s, vh = la.svd(th, full_matrices=False, lapack_driver='gesdd')
        w = s ** 2; tot = w.sum(); tail = np.append(np.cumsum(w[::-1])[::-1], 0.0)
        k = min(max(1, int(np.argmax(tail <= eps * tot))), chimax, len(s))
        self.discarded = max(self.discarded, float(tail[k] / tot)); self.chimax_seen = max(self.chimax_seen, k)
        s = s[:k] / math.sqrt(w[:k].sum()); u = u[:, :k]; vh = vh[:k]
        if direction == 'r':
            self.A[j] = u.reshape(l, 2, k); self.A[j + 1] = (s[:, None] * vh).reshape(k, 2, r); self.c = j + 1
        else:
            self.A[j] = (u * s[None, :]).reshape(l, 2, k); self.A[j + 1] = vh.reshape(k, 2, r); self.c = j

    def layer_even(self, U, eps, chimax):
        self.move_to(0)
        for j in range(0, self.L - 1, 2):
            self.apply(j, U, 'r', eps, chimax)

    def layer_odd(self, U, eps, chimax):
        last = max(j for j in range(1, self.L - 1, 2)); self.move_to(last + 1)
        for j in range(last, 0, -2):
            self.apply(j, U, 'l', eps, chimax)

    def copy(self):
        o = _MPS.__new__(_MPS); o.L = self.L; o.A = [a.copy() for a in self.A]; o.c = self.c; o.discarded = self.discarded; o.chimax_seen = self.chimax_seen
        return o


def _mps_gate(V, dt):
    """exp(-i dt h), h = -(sigma+ sigma- + h.c.) + V n n  (t = 1), basis |s1 s2> with index 2 s1 + s2"""
    U = np.zeros((4, 4), dtype=complex); c, s = math.cos(dt), math.sin(dt)
    U[0, 0] = 1; U[3, 3] = np.exp(-1j * V * dt); U[1, 1] = U[2, 2] = c; U[1, 2] = U[2, 1] = 1j * s
    return U


def _mps_environments(A):
    L = len(A); Lenv = [np.ones((1, 1), dtype=complex)]
    for j in range(L):
        Lenv.append(sum(A[j][:, s, :].T @ Lenv[j] @ A[j][:, s, :].conj() for s in (0, 1)))
    Renv = [None] * (L + 1); Renv[L] = np.ones((1, 1), dtype=complex)
    for j in range(L - 1, -1, -1):
        Renv[j] = sum(A[j][:, s, :] @ Renv[j + 1] @ A[j][:, s, :].conj().T for s in (0, 1))
    return Lenv, Renv


def _mps_two_site(A, j, Mleft):
    Y = {}
    for s1 in (0, 1):
        for t1 in (0, 1):
            Z = A[j][:, s1, :].T @ Mleft @ A[j][:, t1, :].conj()
            for s2 in (0, 1):
                for t2 in (0, 1):
                    Y[(2 * s1 + s2, 2 * t1 + t2)] = A[j + 1][:, s2, :].T @ Z @ A[j + 1][:, t2, :].conj()
    return Y


def _mps_entropy(rho):
    w = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T)); w = w[w > 1e-14]
    return float(-np.sum(w * np.log(w)))


def _mps_block_entropy(A, Lenv, Renv, j):
    rho = np.zeros((4, 4), dtype=complex)
    for (a, b), M in _mps_two_site(A, j, Lenv[j]).items():
        rho[a, b] = np.sum(M * Renv[j + 2])
    return _mps_entropy(rho)


def mps_mutual_information(A, jA, rs):
    """Fermionic mutual information of the 2-site blocks (jA, jA+1) and (jA+r, jA+r+1).  The fermionic reduced density matrix of the two separated blocks differs from the spin one
    by the factor (-1)^{(n_a - n_a') n_gap} (n_gap = particles between the blocks), i.e. a parity string through the gap for matrix elements between blocks of different parity;
    two sets of matrices are therefore propagated through the gap, with and without the weight (-1)^s."""
    Lenv, Renv = _mps_environments(A); SA = _mps_block_entropy(A, Lenv, Renv, jA); par = lambda x: (x >> 1 & 1) ^ (x & 1)
    Y = _mps_two_site(A, jA, Lenv[jA]); M0 = {k: v for k, v in Y.items() if par(k[0]) == par(k[1])}; M1 = {k: v for k, v in Y.items() if par(k[0]) != par(k[1])}
    out = {}; pos = jA + 2
    for r in range(2, max(rs) + 1):
        if r > 2:
            M0 = {k: sum(A[pos][:, s, :].T @ v @ A[pos][:, s, :].conj() for s in (0, 1)) for k, v in M0.items()}
            M1 = {k: sum(((-1) ** s) * (A[pos][:, s, :].T @ v @ A[pos][:, s, :].conj()) for s in (0, 1)) for k, v in M1.items()}
            pos += 1
        if r in rs:
            jB = jA + r; SB = _mps_block_entropy(A, Lenv, Renv, jB)
            V2 = {(s2, t2): A[jB + 1][:, s2, :] @ Renv[jB + 2] @ A[jB + 1][:, t2, :].conj().T for s2 in (0, 1) for t2 in (0, 1)}
            W = {(2 * s1 + s2, 2 * t1 + t2): A[jB][:, s1, :] @ V2[(s2, t2)] @ A[jB][:, t1, :].conj().T for s1 in (0, 1) for t1 in (0, 1) for s2 in (0, 1) for t2 in (0, 1)}
            rho = np.zeros((16, 16), dtype=complex)
            for (a, ap), M in list(M0.items()) + list(M1.items()):
                for (b, bp), Wm in W.items():
                    rho[4 * a + b, 4 * ap + bp] = np.sum(M * Wm)
            out[r] = SA + SB - _mps_entropy(rho)
    return out


def mps_quench_mi(L, V, jA, rs, T, dt=0.05, snap=0.1, eps=1e-9, chimax=700, cut=None):
    """Neel quench of the t-V chain by TEBD (second order, merged half steps); returns MI[r, snapshot k] at t = k * snap, the final state and, if cut is a bond index, the entanglement
    entropy across the bond (cut | cut + 1) at every snapshot."""
    st = _MPS(L); U = _mps_gate(V, dt); Uh = _mps_gate(V, dt / 2); Uhi = _mps_gate(V, -dt / 2); nper = int(round(snap / dt)); nsnap = int(round(T / snap))
    MI = np.zeros((len(rs), nsnap + 1)); Scut = np.zeros(nsnap + 1); st.layer_even(Uh, eps, chimax)
    for k in range(1, nsnap + 1):
        for _ in range(nper):
            st.layer_odd(U, eps, chimax); st.layer_even(U, eps, chimax)
        cp = st.copy(); cp.layer_even(Uhi, eps, chimax); mi = mps_mutual_information(cp.A, jA, rs)
        for a_, r in enumerate(rs):
            MI[a_, k] = mi[r]
        if cut is not None:
            cp.move_to(cut); a_ = cp.A[cut]; sv = np.linalg.svd(a_.reshape(-1, a_.shape[2]), compute_uv=False); w = sv ** 2; w = w[w > 1e-16]
            Scut[k] = float(-np.sum(w * np.log(w)))
    return (MI, st, Scut) if cut is not None else (MI, st)


def onset_times_log(series, times, thr):
    """First threshold crossing, interpolated linearly in log(MI): the MI grows by orders of magnitude across the front, so linear interpolation biases the onset early."""
    out = []
    for s in series:
        idx = np.nonzero(s > thr)[0]
        if len(idx) == 0 or idx[0] == 0:
            out.append(float('nan')); continue
        j = int(idx[0]); a, c = max(s[j - 1], 1e-300), s[j]
        out.append(float(times[j - 1] + (math.log(thr) - math.log(a)) * (times[j] - times[j - 1]) / (math.log(c) - math.log(a))))
    return np.array(out)


def _relative_front_speeds(MI, times, rs, f, W, t_end):
    """Front speed from the onset of MI at a threshold f x (peak MI at that distance).  A distance is used only if its peak lies at least 0.2 before the end of the simulated window
    (otherwise the 'peak' is truncated and the threshold too low).  Speeds are slopes of distance against onset time over the windows W."""
    pk_t = times[MI.argmax(axis=1)]; on = np.full(len(rs), np.nan)
    for a_, r in enumerate(rs):
        if pk_t[a_] <= t_end - 0.2 + 1e-9:
            on[a_] = onset_times_log(MI[a_][None, :], times, f * MI[a_].max())[0]
    out = []
    for lo, hi in W:
        o = on[[r - 2 for r in range(lo, hi + 1)]]
        out.append(front_speed(np.arange(lo, hi + 1), o)[0] if not np.isnan(o).any() else float('nan'))
    return out


def _slope_windows(S, snap, wins):
    tt = np.arange(len(S)) * snap; return [float(np.polyfit(tt[(tt >= lo - 1e-9) & (tt <= hi + 1e-9)], S[(tt >= lo - 1e-9) & (tt <= hi + 1e-9)], 1)[0]) for lo, hi in wins]


def part_mpsfronts():
    out = dict(validation={}, windows={})
    # ---------------------------------------------------------------- (1) MPS versus ED, L = 18, V = 4 (blocks (3,4) and (3+r, 4+r), r = 2..8)
    L = 18; rs = list(range(2, 9)); tt = np.linspace(0.0, 2.6, 27); q = quench_setup((L,), 4.0); psis = evolve(q, 2.6, 27); b = q['basis']; A_ = [3, 4]
    SA = np.array([entropy_from_M(block_matrix(p, b, A_, L)) for p in psis]); MI_ed = np.zeros((len(rs), len(tt)))
    for a, r in enumerate(rs):
        B = [3 + r, 4 + r]
        SB = np.array([entropy_from_M(block_matrix(p, b, B, L)) for p in psis]); SAB = np.array([entropy_from_M(block_matrix(p, b, A_ + B, L)) for p in psis]); MI_ed[a] = SA + SB - SAB
    MI_mps, _ = mps_quench_mi(L, 4.0, 3, rs, 2.6)
    err = float(np.abs(MI_mps - MI_ed).max())
    v_ed = front_speed(rs[2:], onset_times_log(MI_ed, tt, 1e-3)[2:])[0]; v_mps = front_speed(rs[2:], onset_times_log(MI_mps, tt, 1e-3)[2:])[0]
    out['validation']['ed'] = dict(max_err=err, speed_ed=v_ed, speed_mps=v_mps)
    print(f"(1) L = 18, V = 4, MPS (dt = 0.05) versus ED: max |dMI| = {err:.1e}; onset speed (threshold 1e-3, r = 4..8) {v_mps:.3f} versus {v_ed:.3f}")
    # ---------------------------------------------------------------- (2) V = 0 in the production geometry (L = 44, blocks (15,16) and (15+r, 16+r), r up to 18) versus the exact free-fermion result
    rs = list(range(2, 19)); jA = 15; t2 = np.arange(0, 21) * 0.1; cutb = 21
    MI0, _, S0 = mps_quench_mi(44, 0.0, jA, rs, 2.0, cut=cutb); fr2 = free_mi_series(44, jA, rs, t2); d0 = float(np.abs(MI0 - fr2).max())
    cut0 = _slope_windows(S0, 0.1, [(1.0, 2.0)])[0]; out['validation']['free'] = dict(max_err=d0, cut_slope=cut0)
    print(f"(2) L = 44, V = 0, r = 2..18, t <= 2.0: MPS versus exact free fermions: max |dMI| = {d0:.1e}; single-cut entropy slope over t = 1..2: {cut0:.4f} (exact 4 ln2 / pi = {4 * LN2 / math.pi:.4f})")
    # ---------------------------------------------------------------- (3) V = 4 and V = 3 production runs
    t0 = time.time(); MI4, st4, S4 = mps_quench_mi(44, 4.0, jA, rs, 2.8, cut=cutb); tm4 = np.arange(0, 29) * 0.1
    MI3, st3, _ = mps_quench_mi(44, 3.0, jA, rs, 2.6, cut=cutb); tm3 = np.arange(0, 27) * 0.1
    MI25, st25, _ = mps_quench_mi(44, 2.5, jA, rs, 2.6, cut=cutb); tm25 = np.arange(0, 27) * 0.1
    out['production'] = dict(chi4=st4.chimax_seen, chi3=st3.chimax_seen, discarded=max(st4.discarded, st3.discarded), seconds=time.time() - t0)
    print(f"(3) L = 44: V = 4 to t = 2.8 (max bond dimension {st4.chimax_seen}) and V = 3 to t = 2.6 (max bond dimension {st3.chimax_seen}); largest discarded weight {max(st4.discarded, st3.discarded):.0e} per truncation; {time.time() - t0:.0f} s")
    # ---------------------------------------------------------------- (4) TBA prediction for the same quenches
    tba4 = neel_tba(2.0, 512, 45); tba3 = neel_tba(1.5, 512, 60); tba25 = neel_tba(1.25, 512, 90)
    ratio_tba = {4: tba4['vmax'] / 2, 3: tba3['vmax'] / 2, 2.5: tba25['vmax'] / 2}; vac_ratio = {4: kink_velocity(4.0)[0] / 2, 3: kink_velocity(3.0)[0] / 2, 2.5: kink_velocity(2.5)[0] / 2}
    print(f"(4) TBA light-cone speed of the pair relative to free fermions: V = 4: {ratio_tba[4]:.3f} (vacuum kink pair {vac_ratio[4]:.3f}); V = 3: {ratio_tba[3]:.3f} (vacuum {vac_ratio[3]:.3f}); TBA single-cut entanglement rate at V = 4: {tba4['cut_rate']:.4f}")
    # ---------------------------------------------------------------- (5) absolute-threshold onset (the estimator used before): biased low at strong V because the MI at the front decays with distance
    tf = np.arange(0, 8.01, 0.05); fr = free_mi_series(44, jA, rs, tf); pk4 = MI4.max(axis=1); pk0 = fr.max(axis=1)
    out['amplitude_decay'] = dict(v4=float(pk4[8 - 2] / pk4[18 - 2]), v0=float(pk0[8 - 2] / pk0[18 - 2]))
    print(f"(5) peak MI at r = 8 divided by the peak at r = 18: V = 4: {out['amplitude_decay']['v4']:.1f}, exact V = 0: {out['amplitude_decay']['v0']:.1f}  -> a fixed threshold sits ever deeper in the tail at V = 4")
    # ---------------------------------------------------------------- (6) threshold relative to the peak MI at each distance
    W = [(4, 8), (6, 10), (8, 12), (10, 14), (12, 16)]
    print("(6) front speed from onset at f x (peak MI at that r), windows " + str(W) + "  [windows whose distances have the peak inside the simulated time only]")
    rel = {}
    for f in (0.1, 0.3):
        s0 = _relative_front_speeds(fr, tf, rs, f, W, 8.0); s4 = _relative_front_speeds(MI4, tm4, rs, f, W, 2.8); s3 = _relative_front_speeds(MI3, tm3, rs, f, W, 2.6); s25 = _relative_front_speeds(MI25, tm25, rs, f, W, 2.6)
        r4 = [b_ / a_ for a_, b_ in zip(s0, s4) if not np.isnan(b_)]; r3 = [b_ / a_ for a_, b_ in zip(s0, s3) if not np.isnan(b_)]; r25 = [b_ / a_ for a_, b_ in zip(s0, s25) if not np.isnan(b_)]
        rel[f] = dict(s0=s0, s4=s4, s3=s3, s25=s25, ratio4=float(np.mean(r4)), ratio3=float(np.mean(r3)), ratio25=float(np.mean(r25)), n4=len(r4), n3=len(r3), n25=len(r25))
        print(f"    f = {f}: V = 0 exact {np.round(s0, 2).tolist()}; V = 4 {np.round(s4, 2).tolist()} -> mean ratio {np.mean(r4):.3f} (TBA {ratio_tba[4]:.3f}, vacuum {vac_ratio[4]:.3f}); "
              f"V = 3 {np.round(s3, 2).tolist()} -> mean ratio {np.mean(r3):.3f} (TBA {ratio_tba[3]:.3f}, vacuum {vac_ratio[3]:.3f}); "
              f"V = 2.5 {np.round(s25, 2).tolist()} -> mean ratio {np.mean(r25):.3f} (TBA {ratio_tba[2.5]:.3f}, vacuum {vac_ratio[2.5]:.3f})")
    out['relative'] = {str(k): v for k, v in rel.items()}
    # ---------------------------------------------------------------- (7) single-cut entanglement slope at V = 4: asymptote from the geometric decay of the window slopes
    sl = _slope_windows(S4, 0.1, [(0.4, 1.0), (1.0, 1.6), (1.6, 2.2), (2.2, 2.8)]); rho_ = (sl[3] - sl[2]) / (sl[2] - sl[1]); ext = sl[3] + (sl[3] - sl[2]) * rho_ / (1 - rho_)
    out['cut_slope'] = dict(windows=sl, extrapolated=float(ext), tba=tba4['cut_rate'])
    print(f"(7) V = 4 single-cut entropy slope over t = 0.4..1.0, 1.0..1.6, 1.6..2.2, 2.2..2.8: {', '.join(f'{x:.3f}' for x in sl)}; geometric extrapolation {ext:.3f}; TBA asymptotic rate {tba4['cut_rate']:.3f}")
    # ---------------------------------------------------------------- (8) quasiparticle (TBA) mutual information versus the exact one: distance and block-length dependence
    Wt = [np.nan_to_num(tba4['s'][n]) for n in range(1, tba4['T'].N + 1)]; Vv = [tba4['vn'][n] for n in range(1, tba4['T'].N + 1)]; hh = tba4['T'].h; tq = np.arange(0, 3.0001, 0.02)
    rq = (4, 6, 8, 10, 12, 14, 16, 17); ratio_r = []
    for r in rq:
        ratio_r.append(float(_qp_mi(Wt, Vv, hh, r, 2, tq).max() / MI4[r - 2].max()))
    pfit = np.polyfit(rq, np.log(ratio_r), 1); lr = np.log(ratio_r); r2_ = float(1 - np.sum((lr - np.polyval(pfit, rq)) ** 2) / np.sum((lr - lr.mean()) ** 2)); xi = 1 / pfit[0]
    out['qp_vs_exact'] = dict(r=list(rq), ratio=ratio_r, xi=float(xi), r2=r2_)
    print(f"(8) V = 4, 2-site blocks: QP peak MI / MPS peak MI at r = {rq}: " + ', '.join(f'{x:.1f}' for x in ratio_r) + f"; ln(ratio) is linear in r (R^2 = {r2_:.3f}): the exact MI carries an extra factor exp(-r/xi), xi = {xi:.2f} sites")
    tq2 = np.arange(0, 3.0001, 0.01); dev = []
    for r in (8, 12, 16):
        cq = _qp_mi(Wt, Vv, hh, r, 2, tq2); o_q = onset_times_log(cq[None, :], tq2, 0.1 * cq.max())[0]; o_m = onset_times_log(MI4[r - 2][None, :], tm4, 0.1 * MI4[r - 2].max())[0]; dev.append(abs(o_q - o_m))
    print(f"    onset time at 0.1 x peak, QP versus MPS, r = 8, 12, 16: differences {', '.join(f'{x:.3f}' for x in dev)} (time units)")
    L20 = 20; q20 = quench_setup((L20,), 4.0); ps20 = evolve(q20, 2.4, 25); b20 = q20['basis']; t20 = np.linspace(0, 2.4, 25); tq3 = np.linspace(0, 2.4, 121); ell_ratio = {}
    for ell in (2, 3, 4):
        A20 = list(range(5, 5 + ell)); r = ell + 3; B20 = list(range(5 + r, 5 + r + ell))
        mi20 = np.array([entropy_from_M(block_matrix(p, b20, A20, L20)) + entropy_from_M(block_matrix(p, b20, B20, L20)) - entropy_from_M(block_matrix(p, b20, A20 + B20, L20)) for p in ps20])
        ell_ratio[ell] = float(_qp_mi(Wt, Vv, hh, r, ell, tq3).max() / mi20.max())
    out['qp_vs_exact']['block_length_ratio'] = ell_ratio
    print(f"    ED (L = 20), gap 3: QP peak MI / exact peak MI for blocks of 2, 3, 4 sites: " + ', '.join(f'{ell_ratio[e]:.2f}' for e in (2, 3, 4)) + "  (free fermions: 1.0)")
    # ---------------------------------------------------------------- (9) how the exact MI falls below the quasiparticle value with distance: ln(QP peak / exact pulse), its local slope and a matched-window fit
    # The pulse is the FIRST local maximum of MI(r, t) (at strong V the MI also grows slowly afterwards, so the global maximum is the wrong quantity).
    def _pulse(s, times, tmax):
        kmax = int(round(tmax / 0.1)); top = s[:kmax + 1].max()
        for k in range(1, kmax):
            if s[k] > s[k - 1] and s[k] >= s[k + 1] and s[k] > 0.5 * top:
                return s[k]
        return float('nan')

    def _ln_ratio(MI_, times, t_end, tb):
        W_ = [np.nan_to_num(tb['s'][n]) for n in range(1, tb['T'].N + 1)]; V_ = [tb['vn'][n] for n in range(1, tb['T'].N + 1)]; lg = {}
        for r in range(4, 17):
            pk = _pulse(MI_[r - 2], times, t_end - 0.2)
            if not np.isnan(pk):
                lg[r] = math.log(_qp_mi(W_, V_, tb['T'].h, r, 2, tq).max() / pk)
        return lg
    xloc = {}
    for V_, MI_, tm_, te_, tb in ((2.5, MI25, tm25, 2.6, tba25), (3.0, MI3, tm3, 2.6, tba3), (4.0, MI4, tm4, 2.8, tba4)):
        lg = _ln_ratio(MI_, tm_, te_, tb); loc = {}
        for a_ in (4, 6, 8, 10):
            loc[a_] = 2.0 / (lg[a_ + 2] - lg[a_]) if (a_ in lg and a_ + 2 in lg) else float('nan')
        rr_ = [r for r in lg if r <= 12]; pf = np.polyfit(rr_, [lg[r] for r in rr_], 1) if len(rr_) >= 5 else [float('nan'), 0.0]
        xloc[V_] = dict(local=loc, fit_4_12=float(1 / pf[0]), n_fit=len(rr_), D1=0.5 - float(np.sum(tb['rho'][1]) * tb['T'].h), max_r=max(lg))
    out['xi_local'] = {str(k): v for k, v in xloc.items()}
    print("(9) ln(QP peak / exact pulse) for 2-site blocks: local decay length 2 / (slope) between r and r + 2, and the fitted length over r = 4..12; " +
          '; '.join(f"V = {k:g}: r4-6 {v['local'][4]:.2f}, r6-8 {v['local'][6]:.2f}, r8-10 {v['local'][8]:.2f}, r10-12 {v['local'][10]:.2f}; fit {v['fit_4_12']:.2f} (n = {v['n_fit']})" for k, v in xloc.items()))
    # ---------------------------------------------------------------- checks
    check('mpsfronts', 'MPS reproduces ED mutual information (L = 18, V = 4): max |dMI| < 5e-3 and the onset speed within 1%', err < 5e-3 and abs(v_mps / v_ed - 1) < 0.01, f"max |dMI| {err:.1e}; speed {v_mps:.3f} vs {v_ed:.3f}")
    check('mpsfronts', 'MPS reproduces the exact free-fermion mutual information in the production geometry (L = 44, r up to 18, t <= 2): max |dMI| < 1e-3', d0 < 1e-3, f'{d0:.1e}')
    check('mpsfronts', 'V = 0: the single-cut entropy slope (t = 1..2) equals the exact 4 ln2/pi within 6%', abs(cut0 / (4 * LN2 / math.pi) - 1) < 0.06, f'{cut0:.4f} vs {4 * LN2 / math.pi:.4f}')
    check('mpsfronts', 'the MI at the front decays strongly with distance at V = 4 (peak r = 8 / peak r = 18 > 10) but not for free fermions (< 3): the cause of the low reading of an absolute threshold',
          out['amplitude_decay']['v4'] > 10 and out['amplitude_decay']['v0'] < 3, f"{out['amplitude_decay']['v4']:.1f} versus {out['amplitude_decay']['v0']:.1f}")
    check('mpsfronts', 'peak-relative threshold: the exact V = 0 front is 4 within 6% in every window (f = 0.1, 0.3)', all(abs(x / 4 - 1) < 0.06 for f in rel for x in rel[f]['s0']), '; '.join(f"f = {f}: {np.round(rel[f]['s0'], 2).tolist()}" for f in rel))
    check('mpsfronts', 'V = 4: the peak-relative front is 1.81 x free (the TBA light cone) within 5%, at f = 0.1 and 0.3', all(abs(rel[f]['ratio4'] / ratio_tba[4] - 1) < 0.05 for f in rel), ', '.join(f"f = {f}: {rel[f]['ratio4']:.3f} (n = {rel[f]['n4']} windows)" for f in rel) + f"; TBA {ratio_tba[4]:.3f}")
    check('mpsfronts', 'V = 3: the peak-relative front equals the TBA value (within 4%) and is closer to it than to the vacuum kink pair (which is 6.9% higher)',
          all(abs(rel[f]['ratio3'] / ratio_tba[3] - 1) < 0.04 and abs(rel[f]['ratio3'] - ratio_tba[3]) < abs(rel[f]['ratio3'] - vac_ratio[3]) for f in rel),
          ', '.join(f"f = {f}: {rel[f]['ratio3']:.3f}" for f in rel) + f"; TBA {ratio_tba[3]:.3f}, vacuum {vac_ratio[3]:.3f}")
    check('mpsfronts', 'V = 4: the single-cut entanglement slope, extrapolated from the decaying window slopes, equals the TBA asymptotic rate within 10%', abs(ext / tba4['cut_rate'] - 1) < 0.10 and sl[0] > sl[1] > sl[2] > sl[3] > tba4['cut_rate'],
          f"slopes {', '.join(f'{x:.3f}' for x in sl)}; extrapolated {ext:.3f}; TBA {tba4['cut_rate']:.3f}")
    q_ = out['qp_vs_exact']
    check('mpsfronts', 'V = 4, 2-site blocks: the exact MI falls ever further below the quasiparticle (TBA) value with distance: the ratio rises monotonically from under 3 at r = 4 to over 50 at r = 17 (it is not a single exponential, see (9))',
          all(b_ > a_ for a_, b_ in zip(q_['ratio'], q_['ratio'][1:])) and q_['ratio'][0] < 3 and q_['ratio'][-1] > 50, f"ratio {q_['ratio'][0]:.1f} at r = 4 to {q_['ratio'][-1]:.0f} at r = 17")
    check('mpsfronts', 'the TBA time profile is right: the onset at 0.1 x peak agrees with the exact (MPS) one to within 0.08 time units at r = 8, 12, 16 (so the distance-dependent amplitude does not change the timing)', max(dev) < 0.08, ', '.join(f'{x:.3f}' for x in dev))
    lr_ = q_['block_length_ratio']
    check('mpsfronts', 'larger blocks approach the quasiparticle value: QP / exact peak MI (V = 4, gap 3, ED L = 20) falls with block length, 2 > 3 > 4 sites, and is below 2 for 4 sites', lr_[2] > lr_[3] > lr_[4] and lr_[4] < 2.0, ', '.join(f'{e}: {lr_[e]:.2f}' for e in (2, 3, 4)))
    check('mpsfronts', 'V = 2.5 (a third interaction strength): the peak-relative front equals the TBA value within 4% and is closer to it than to the vacuum kink pair (11% higher)',
          all(abs(rel[f]['ratio25'] / ratio_tba[2.5] - 1) < 0.04 and abs(rel[f]['ratio25'] - ratio_tba[2.5]) < abs(rel[f]['ratio25'] - vac_ratio[2.5]) for f in rel),
          ', '.join(f"f = {f}: {rel[f]['ratio25']:.3f}" for f in rel) + f"; TBA {ratio_tba[2.5]:.3f}, vacuum {vac_ratio[2.5]:.3f}")
    xl = out['xi_local']
    check('mpsfronts', 'at short distance the exact MI falls below the QP value with the same local decay length for V = 2.5, 3, 4: 1.6 to 2.4 sites between r = 4 and 6', all(1.6 < xl[k]['local'][4] < 2.4 for k in xl),
          ', '.join(f"V = {k}: {xl[k]['local'][4]:.2f}" for k in xl))
    x4 = xl['4.0']['local']
    check('mpsfronts', 'the decay slows with distance (ln of the ratio is concave in r): at V = 4 the local decay length at r = 8..12 is more than 1.5 x that at r = 4..6', 0.5 * (x4[8] + x4[10]) > 1.5 * x4[4], f"r4-6 {x4[4]:.2f}; r8-10 {x4[8]:.2f}, r10-12 {x4[10]:.2f}")
    fits = [xl[k]['fit_4_12'] for k in ('2.5', '3.0', '4.0')]
    check('mpsfronts', 'over the matched window r = 4..12 the fitted decay length increases with V (2.5 < 3 < 4); a relation xi ~ 1/(kink density) is NOT supported: xi x D1 changes by more than 20% over this range',
          fits[0] < fits[1] < fits[2] and max(xl[k]['fit_4_12'] * xl[k]['D1'] for k in xl) > 1.2 * min(xl[k]['fit_4_12'] * xl[k]['D1'] for k in xl), ', '.join(f"V = {k}: xi {xl[k]['fit_4_12']:.2f}, xi x D1 {xl[k]['fit_4_12'] * xl[k]['D1']:.3f}" for k in xl))
    save('mpsfronts', out)


def part_report():
    d = {k: load(k) for k in ['validate', 'growth', 'cones', 'ground', 'infinity', 'modular', 'interacting', 'dynamics', 'walls', 'fronts', 'tba', 'mpsfronts'] if os.path.exists(os.path.join(OUT, k + '.json'))}
    d.get('modular', {}).pop('hop', None); d.get('modular', {}).pop('bw', None)
    if os.path.exists(os.path.join(OUT, 'checks.json')):
        d['checks'] = load('checks')
    with open(os.path.join(OUT, 'spacetime3d_results.json'), 'w') as f:
        json.dump(d, f, indent=1, default=float)
    print('combined results written')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', nargs='+', default=['validate', 'growth', 'cones', 'ground', 'infinity', 'modular', 'interacting', 'dynamics', 'walls', 'fronts', 'tba', 'report'])
    a = ap.parse_args()
    if os.path.exists(os.path.join(OUT, 'checks.json')) and a.part == ap.get_default('part'):
        os.remove(os.path.join(OUT, 'checks.json'))     # a full run starts a fresh record
    for p in a.part:
        t = time.time(); print(f'=== {p} ==='); globals()['part_' + p](); save_checks(p); print(f'({time.time() - t:.0f} s)')
    import sys
    sys.exit(1 if summary() else 0)
