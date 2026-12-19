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
  report     combine the saved results

Usage      python spacetime3d_experiment.py --part validate growth cones ground infinity modular interacting report
Needs      numpy, scipy.   Results are written to ./spacetime3d_results/*.json
"""
import argparse, json, math, os, time
from functools import reduce
import numpy as np
import scipy.linalg as la
from scipy.special import jv
from scipy.optimize import least_squares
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
    save('validate', res)


# =============================================================== part: growth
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
    # (2) boxes in d = 3: growth follows the total boundary area
    for ells in [(8, 12, 16), (6, 6, 24), (4, 16, 20), (10, 10, 10)]:
        A = 2 * (ells[0] * ells[1] + ells[1] * ells[2] + ells[0] * ells[2])
        t = 2.0
        S = box_entropy(list(ells), t)
        Sqp = qp_box_entropy(list(ells), t)
        # early rate from the exact curve: slope between t = 1.5 and 2.5
        rate = (box_entropy(list(ells), 2.5) - box_entropy(list(ells), 1.5)) / 1.0
        rate_pred = 4 * LN2 / math.pi * A
        out['boxes'].append(dict(ells=list(ells), area=A, S_t2=S, S_qp_t2=Sqp, rate=rate, rate_pred=rate_pred, rate_over_pred=rate / rate_pred))
        print(f"box {ells}: boundary area {A}; exact rate dS/dt at t = 2: {rate:.3f}; (4 ln2/pi) x area = {rate_pred:.3f}; ratio {rate / rate_pred:.3f}")
    # (3) infinite dimension: d up to 8 with small boxes
    for d in [1, 2, 3, 4, 5, 6, 7, 8]:
        ell = 4 if d <= 6 else 3
        ts = np.linspace(0.0, ell / 4.0, 15)
        S = np.array([box_entropy([ell] * d, t) for t in ts])
        win = ts >= 0.2
        fit = least_squares(lambda p: (ell ** d - np.maximum(ell - p[0] * ts[win], 0) ** d) * LN2 - S[win], [2.5])
        S_late = box_entropy([ell] * d, 40.0)
        out['dims'].append(dict(d=d, ell=ell, a_fit=float(fit.x[0]), S_late_over_vol_ln2=S_late / (ell ** d * LN2), n_eig=ell ** d))
        print(f"d = {d}, l = {ell} ({ell ** d} eigenvalue products): boundary speed a = {fit.x[0]:.4f}; S(t = 40)/(l^d ln2) = {S_late / (ell ** d * LN2):.5f}")
    # (4) dimension estimator from the growth: at fixed t, S ~ l^(d-1)
    for d, ells in [(1, [16, 32, 64, 128]), (2, [16, 32, 64, 128]), (3, [16, 32, 64, 96])]:
        t = 3.0
        S = np.array([box_entropy([l] * d, t) for l in ells])
        if d == 1:
            expo = float(np.polyfit(np.log(ells), np.log(S), 1)[0])
        else:
            expo = float(np.polyfit(np.log(ells), np.log(S), 1)[0])
        out['estimator'].append(dict(d=d, ells=ells, S=S.tolist(), exponent=expo, d_estimate=expo + 1))
        print(f"dimension estimator from growth (t = 3): d = {d}: S(l) = {np.round(S, 3).tolist()}; exponent {expo:.3f}, so d = 1 + exponent = {expo + 1:.3f}")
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


def ray_peak(amp, direction, L, smax):
    """Position (in lattice-spacing units, Euclidean) of the amplitude maximum along the lattice ray s * direction."""
    best = (0.0, 0.0)
    for s in range(1, smax + 1):
        idx = tuple((s * np.array(direction)) % L)
        if amp[idx] > best[1]:
            best = (s * np.linalg.norm(direction), amp[idx])
    return best[0]


def part_cones():
    out = []
    times = [8.0, 12.0, 16.0, 20.0, 24.0]
    # hopping: amplitude is a product of Bessel functions, U(r,t) = prod_a i^{r_a} J_{r_a}(2t)
    dirs = {2: {'axis (1,0)': (1, 0), '(3,1)': (3, 1), '(2,1)': (2, 1), 'diagonal (1,1)': (1, 1)},
            3: {'axis (1,0,0)': (1, 0, 0), 'face diagonal (1,1,0)': (1, 1, 0), 'body diagonal (1,1,1)': (1, 1, 1)}}
    for d in [2, 3]:
        L_dirac = 400 if d == 2 else 96
        for name, dr in dirs[d].items():
            R_hop, R_dir = [], []
            for t in times:
                smax = int(3 * t)
                amps = [np.prod([abs(jv(s * c, 2 * t)) for c in dr]) for s in range(1, smax + 1)]
                R_hop.append((1 + int(np.argmax(amps))) * np.linalg.norm(dr))
            out.append(dict(model='hopping', d=d, direction=name, R=R_hop))
        for t in times:
            pass
        amps_by_t = {t: dirac_front_amplitude(d, L_dirac, t) for t in times}
        for name, dr in dirs[d].items():
            R_dir = [ray_peak(amps_by_t[t], dr, L_dirac, int(1.2 * t)) for t in times]
            out.append(dict(model='dirac', d=d, direction=name, R=R_dir))
    # fit speeds
    for r in out:
        r['speed'] = float(np.polyfit(times, r['R'], 1)[0])
    save('cones', out)
    for d in [2, 3]:
        for model in ['hopping', 'dirac']:
            rows = [r for r in out if r['model'] == model and r['d'] == d]
            sp = {r['direction']: r['speed'] for r in rows}
            ratio = max(sp.values()) / min(sp.values())
            print(f"d = {d}, {model}: front speeds " + ', '.join(f"{k}: {v:.3f}" for k, v in sp.items()) + f"; anisotropy max/min = {ratio:.3f}")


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
    save('ground', out)


# =============================================================== part: infinity
def part_infinity():
    out = dict(relaxation=[], deficit=[], onset=[], volume=[])
    # (1) infinite time: staggered density relaxes as J_0(4t)^d; entropy deficit decays as t^(-d/2)
    ts = np.array([100.0, 200.0, 400.0, 800.0, 1600.0])
    for d in [1, 2, 3]:
        env = np.array([np.max(np.abs(jv(0, 4 * np.linspace(t, 1.2 * t, 4001))) ** d) for t in ts])
        p_env = float(np.polyfit(np.log(ts), np.log(env), 1)[0])
        dfc = np.array([box_deficit([8] * d, t) for t in ts])
        p_def = float(np.polyfit(np.log(ts), np.log(dfc), 1)[0])
        out['relaxation'].append(dict(d=d, envelope_exponent=p_env, deficit_exponent=p_def, deficit=dfc.tolist()))
        print(f"d = {d}: staggered-density envelope decays as t^{p_env:.3f} (predicted -d/2 = {-d / 2}); entropy deficit of an 8^{d} block decays as t^{p_def:.3f} (predicted {-d / 2})")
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
    save('infinity', out)


# =============================================================== part: modular
def part_modular():
    ell = 40
    i = np.arange(ell)
    d = i[:, None] - i[None, :]
    with np.errstate(all='ignore'):
        C = np.where(d == 0, 0.5, np.sin(np.pi * d / 2) / (np.pi * d))
    w, V = np.linalg.eigh(C)
    w = np.clip(w, 1e-13, 1 - 1e-13)
    K = (V * np.log((1 - w) / w)) @ V.T
    hop = np.array([K[j, j + 1] for j in range(ell - 1)])
    bw = np.array([math.pi * (j + 1) * (ell - (j + 1)) / ell for j in range(ell - 1)])
    mid = slice(8, ell - 9)
    ratio = np.abs(hop[mid]) / bw[mid]
    res = dict(ell=ell, ratio_median=float(np.median(ratio)), ratio_min=float(ratio.min()), ratio_max=float(ratio.max()),
               hop=hop.tolist(), bw=bw.tolist())
    print(f"entanglement Hamiltonian of an interval of {ell} sites in the half-filled chain: |K_(i,i+1)| / [pi i (l-i)/l] in the middle: median {res['ratio_median']:.4f}, range {res['ratio_min']:.4f} to {res['ratio_max']:.4f}")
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
    save('interacting', out)


def part_report():
    d = {k: load(k) for k in ['validate', 'growth', 'cones', 'ground', 'infinity', 'modular', 'interacting'] if os.path.exists(os.path.join(OUT, k + '.json'))}
    for r in d['modular'].values() if False else []:
        pass
    d['modular'].pop('hop', None); d['modular'].pop('bw', None)
    with open(os.path.join(OUT, 'spacetime3d_results.json'), 'w') as f:
        json.dump(d, f, indent=1, default=float)
    print('combined results written')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', nargs='+', default=['validate', 'growth', 'cones', 'ground', 'infinity', 'modular', 'interacting', 'report'])
    a = ap.parse_args()
    for p in a.part:
        t = time.time(); print(f'=== {p} ==='); globals()['part_' + p](); print(f'({time.time() - t:.0f} s)')
