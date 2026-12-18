#!/usr/bin/env python3
"""
Complex-saddle solver for lattice light-cone fronts.

Models
------
- hopping : ε(k) = -2 ∑ cos(k_a)          (nearest-neighbour tight-binding)
- dirac   : ε(k) =  2 √(∑ sin²(k_a))     (massless lattice Dirac, speed ≈ 2)

The asymptotic front in direction n is the smallest speed s* such that the
dominant complex saddle of the phase φ(k) = k·(s n) - ε(k) has Im(φ) = 0.
For |v| larger than the real group-velocity bound one obtains Im(φ) > 0
(exponential decay).

Standalone:
    python3 complex_saddle.py

Integration into spacetime3d_experiment.py:
    from complex_saddle import analytic_speed_complex
    # then replace or augment the original analytic_speed call
"""

from __future__ import annotations
import numpy as np
from scipy.optimize import root, brentq
from typing import Sequence, Tuple, Dict, Optional, List

# ----------------------------------------------------------------------
# Analytic continuations of the dispersions
# ----------------------------------------------------------------------

def hopping_eps(k: np.ndarray) -> complex:
    return -2.0 * np.sum(np.cos(k))


def hopping_grad(k: np.ndarray) -> np.ndarray:
    return 2.0 * np.sin(k)


def dirac_eps(k: np.ndarray) -> complex:
    s2 = np.sum(np.sin(k) ** 2)
    return 2.0 * np.sqrt(s2 + 0j)          # principal branch


def dirac_grad(k: np.ndarray) -> np.ndarray:
    s2 = np.sum(np.sin(k) ** 2) + 1e-30j
    return 2.0 * np.sin(k) * np.cos(k) / np.sqrt(s2)


# ----------------------------------------------------------------------
# Saddle-point finder (complex Newton / hybrid)
# ----------------------------------------------------------------------

def find_saddle(
    v: np.ndarray,
    model: str = "hopping",
    max_attempts: int = 12,
) -> Tuple[np.ndarray, complex, float]:
    """
    Solve ∇ε(k) = v for k ∈ ℂ^d.

    Returns
    -------
    k_s   : complex solution
    phi   : φ = k·v - ε(k)
    gamma : Im(φ)          (positive ⇒ exponential decay)
    """
    d = len(v)
    if model == "hopping":
        grad_fn, eps_fn = hopping_grad, hopping_eps
    elif model == "dirac":
        grad_fn, eps_fn = dirac_grad, dirac_eps
    else:
        raise ValueError(model)

    def residual(x: np.ndarray) -> np.ndarray:
        k = x[:d] + 1j * x[d:]
        g = grad_fn(k)
        return np.concatenate((np.real(g - v), np.imag(g - v)))

    # Diverse initial guesses (real projection + imaginary kicks of both signs)
    seeds: List[np.ndarray] = []
    real_guess = np.arcsin(np.clip(v / 2.0, -0.999, 0.999))
    if model == "dirac":
        real_guess = np.arctan(v)
    for im in (0.05, 0.2, 0.5, 1.0, 1.5, -0.2, -0.5):
        seeds.append(np.concatenate([real_guess, im * np.sign(v + 1e-15)]))
        seeds.append(np.concatenate([np.zeros(d), im * np.sign(v + 1e-15)]))
        seeds.append(np.concatenate([np.full(d, np.pi/2), im * np.sign(v + 1e-15)]))

    best = None
    best_gamma = -np.inf
    for k0 in seeds[:max_attempts]:
        sol = root(residual, k0, method="hybr", options={"maxfev": 600})
        if not sol.success:
            continue
        k_s = sol.x[:d] + 1j * sol.x[d:]
        phi = np.dot(k_s, v) - eps_fn(k_s)
        gamma = float(np.imag(phi))
        # Prefer the saddle that gives the *smallest positive* decay
        # (dominant contribution).  We keep the one with maximal gamma
        # among those that are numerically stable.
        if gamma > best_gamma or best is None:
            best_gamma = gamma
            best = (k_s, phi, gamma)
        # Early exit if we already have a clean positive or near-zero gamma
        if abs(gamma) < 1e-8 or (gamma > 0 and abs(np.real(residual(sol.x))).max() < 1e-10):
            break

    if best is None:
        # last-ditch: pure imaginary
        k0 = np.concatenate([np.zeros(d), 0.8 * np.sign(v + 1e-15)])
        sol = root(residual, k0, method="hybr", options={"maxfev": 800})
        k_s = sol.x[:d] + 1j * sol.x[d:]
        phi = np.dot(k_s, v) - eps_fn(k_s)
        best = (k_s, phi, float(np.imag(phi)))

    return best


# ----------------------------------------------------------------------
# Front-speed locator
# ----------------------------------------------------------------------

def complex_front_speed(
    direction: Sequence[float],
    model: str = "hopping",
    gamma_target: float = 1e-4,
    tol: float = 1e-9,
) -> Dict:
    """
    Locate the speed s* at which the dominant complex saddle first produces
    a decay rate Im(φ) = gamma_target > 0.

    For these lattice models the true asymptotic support edge (γ=0) coincides
    with the real group-velocity bound.  The practical finite-amplitude front
    (the contour visible at finite t and finite threshold) sits at a slightly
    larger speed where γ is still tiny; that is what this function returns.
    """
    n = np.asarray(direction, dtype=float)
    n /= np.linalg.norm(n)

    def gamma(s: float) -> float:
        _, _, g = find_saddle(s * n, model=model)
        return g

    if model == "hopping":
        s_real = 2.0 * np.sum(np.abs(n))
        # Use the exact formula when available (far more stable)
        try:
            s_star = hopping_speed_at_gamma(direction, gamma_target)
            k_s, phi, g = find_saddle(s_star * n, model="hopping")
            return {
                "direction": n.tolist(),
                "speed": float(s_star),
                "gamma": float(g),
                "saddle": k_s,
                "phi": phi,
                "model": model,
                "real_bound": float(s_real),
            }
        except Exception:
            pass
        s_lo = s_real + 1e-8
        s_hi = s_real * 1.8
    else:
        s_real = 2.0
        s_lo = 1.7
        s_hi = 3.5

    # Bracket the point where gamma crosses gamma_target
    def f(s):
        return gamma(s) - gamma_target

    g_lo, g_hi = f(s_lo), f(s_hi)
    for _ in range(12):
        if g_lo * g_hi <= 0:
            break
        s_hi *= 1.2
        g_hi = f(s_hi)
    else:
        return {
            "direction": n.tolist(),
            "speed": float(s_real),
            "gamma": 0.0,
            "saddle": None,
            "model": model,
            "real_bound": float(s_real),
            "note": "could not bracket gamma_target",
        }

    s_star = brentq(f, s_lo, s_hi, xtol=tol)
    k_s, phi, g = find_saddle(s_star * n, model=model)

    return {
        "direction": n.tolist(),
        "speed": float(s_star),
        "gamma": float(g),
        "saddle": k_s,
        "phi": phi,
        "model": model,
        "real_bound": float(s_real),
    }


# ----------------------------------------------------------------------
# Exact closed-form reference for the hopping model
# ----------------------------------------------------------------------

def hopping_gamma_exact(v: np.ndarray) -> float:
    """
    Exact Im(φ) for the hopping model on the dominant complex branch.
    γ = 0 inside/on the real group-velocity set (ℓ₁ ball of radius 2);
    γ > 0 outside.  Each Cartesian component contributes independently.
    """
    gamma = 0.0
    for va in np.atleast_1d(v):
        a = abs(float(va))
        if a > 2.0:
            kappa = np.arccosh(a / 2.0)
            # Im(φ_a) = κ·a - 2 sinh(κ)
            gamma += kappa * a - 2.0 * np.sinh(kappa)
    return float(gamma)


def hopping_speed_at_gamma(direction: Sequence[float], gamma_target: float = 1e-4) -> float:
    """
    Speed s at which γ_exact(s n) = gamma_target.
    Useful for predicting the location of a finite-amplitude contour
    at large but finite time (A ~ e^{-γ t} / t^{d/2}).
    """
    n = np.asarray(direction, float)
    n /= np.linalg.norm(n)
    s_real = 2.0 * np.sum(np.abs(n))

    def g(s: float) -> float:
        return hopping_gamma_exact(s * n) - gamma_target

    # γ starts rising immediately above s_real
    return brentq(g, s_real + 1e-14, s_real * 2.0, xtol=1e-12)


# ----------------------------------------------------------------------
# Drop-in replacement / augmentation for the original experiment
# ----------------------------------------------------------------------

def analytic_speed_complex(
    model: str,
    d: int,
    direction: Sequence[float],
    gamma_target: float = 1e-4,
) -> float:
    """
    Drop-in / augmentation for the original analytic_speed().
    Returns the speed at which the complex-saddle decay rate equals gamma_target.
    A value ~1e-4 – 1e-3 is typical for matching a 0.01-amplitude contour
    at moderate simulation times.
    """
    return complex_front_speed(direction, model=model, gamma_target=gamma_target)["speed"]


# ----------------------------------------------------------------------
# Demonstration matching the original experiment directions
# ----------------------------------------------------------------------

DIRECTIONS_2D = {
    "axis (1,0)": (1.0, 0.0),
    "(3,1)": (3.0, 1.0),
    "(2,1)": (2.0, 1.0),
    "diagonal (1,1)": (1.0, 1.0),
}

DIRECTIONS_3D = {
    "axis (1,0,0)": (1.0, 0.0, 0.0),
    "face diagonal (1,1,0)": (1.0, 1.0, 0.0),
    "body diagonal (1,1,1)": (1.0, 1.0, 1.0),
}


def print_comparison(measured: Optional[Dict] = None, gamma_target: float = 1e-4):
    """
    Print speeds at which complex-saddle γ reaches gamma_target,
    next to the real group-velocity bound and the measured 0.01-threshold fronts.
    """
    print("=" * 78)
    print(f"Speeds where complex-saddle γ = {gamma_target:.0e}")
    print("(practical finite-amplitude front)  vs  real group-velocity bound")
    print("=" * 78)

    for dim, dirs in ((2, DIRECTIONS_2D), (3, DIRECTIONS_3D)):
        print(f"\n--- d = {dim} ---")
        for name, dr in dirs.items():
            n = np.asarray(dr, float)
            n /= np.linalg.norm(n)
            real_hop = 2.0 * np.sum(np.abs(n))

            hop = complex_front_speed(dr, model="hopping", gamma_target=gamma_target)
            dira = complex_front_speed(dr, model="dirac", gamma_target=gamma_target)

            print(f"  {name}")
            print(f"    hopping  real-bound {real_hop:.4f}   "
                  f"γ={gamma_target:.0e} speed {hop['speed']:.4f}   "
                  f"(γ_num={hop['gamma']:.2e})")
            print(f"    Dirac    real-bound ~2.0000   "
                  f"γ={gamma_target:.0e} speed {dira['speed']:.4f}   "
                  f"(γ_num={dira['gamma']:.2e})")

            if measured and name in measured.get(dim, {}):
                m = measured[dim][name]
                print(f"    measured (thr=0.01)          hopping {m.get('hopping', float('nan')):.3f}   "
                      f"Dirac {m.get('dirac', float('nan')):.3f}")


if __name__ == "__main__":
    # Numbers taken from the original experiment log (threshold 0.01 × max)
    measured = {
        2: {
            "axis (1,0)": {"hopping": 2.075, "dirac": 2.125},
            "(3,1)": {"hopping": 2.135, "dirac": 2.055},
            "(2,1)": {"hopping": 2.404, "dirac": 2.236},
            "diagonal (1,1)": {"hopping": 2.934, "dirac": 2.121},
        },
        3: {
            "axis (1,0,0)": {"hopping": 3.100, "dirac": 2.000},
            "face diagonal (1,1,0)": {"hopping": 3.158, "dirac": 1.886},
            "body diagonal (1,1,1)": {"hopping": 3.464, "dirac": 2.078},
        },
    }

    # Two different gamma targets illustrate sensitivity
    for gt in (1e-4, 1e-3):
        print_comparison(measured, gamma_target=gt)
        print()

    print("Exact hopping γ(v) self-test (0 inside real ball, >0 outside):")
    for s in (1.9, 2.0, 2.05, 2.2, 2.5, 3.0):
        print(f"  v=({s},0)  γ_exact = {hopping_gamma_exact(np.array([s, 0.0])):+.6f}")
