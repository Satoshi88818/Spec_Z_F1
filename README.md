
# Spec_Z_F1

**Arithmetic Qubit formalism on Spec ℤ and F₁, together with numerical spacetime entanglement experiments.**

This repository develops a number-theoretic transcription of a one-dimensional quantum mechanism into the language of schemes, monoids and Fock spaces, carried as far as Spec ℤ (and its archimedean completion). Parallel numerical work studies free-fermion and interacting (t-V / XXZ) entanglement dynamics, light cones, mutual-information fronts and thermodynamic Bethe-ansatz solutions of the Néel quench.

The formal side stops deliberately at Spec ℤ / Arakelov geometry. It does **not** construct a Hilbert–Pólya operator whose eigenvalues are the non-trivial zeros of the Riemann zeta function, nor does it claim a proof of the Riemann Hypothesis.

---

## Overview

Two poles organise the integers: multiplication (completely captured by unique factorisation) and addition (which survives only as an ultrametric inequality at each prime). The project treats this irreducible tension as the starting point for a quantum-mechanical model.

- Multiplicative structure → free modes indexed by primes → fermionic Fock space (one qubit per prime on the square-free sector).
- The multiplicative Hamiltonian \(H_{\mathrm{mult}}\) is diagonal with eigenvalues \(\log n\).
- Its partition function is the Hasse–Weil zeta function of Spec ℤ:
  \[
  \operatorname{Tr}\,e^{-\beta H_{\mathrm{mult}}} = \zeta(\beta).
  \]
- An additive “tension” term produces a family of Hamiltonians \(H_\lambda\) whose critical inverse temperature remains exactly \(\beta_c = 1\), independent of coupling strength.
- Reduction to the field with one element \(\mathbb{F}_1\) (monoid schemes or Borger’s \(\Lambda\)-rings) preserves the free-mode structure and the threshold while discarding or externalising the additive interaction and the intrinsic scale.
- The archimedean place is adjoined later; zeros of \(\xi\) appear as absorption lines of a dilation generator rather than as eigenvalues of an arithmetic operator.

Simultaneously, a large body of numerical experiments explores the same conceptual tension — discrete versus continuum, multiplicative modes versus additive dynamics — in the concrete setting of lattice fermions:

- exact reductions for Néel-quench entanglement on the infinite hypercubic lattice,
- causal cones (hopping versus Dirac),
- entanglement growth rates and dimension estimators,
- domain walls of the strongly interacting t-V model,
- quench-action / TBA solution of the Néel → gapped XXZ quench,
- matrix-product-state fronts with relative-peak thresholds that remove amplitude-decay bias.

These two strands (arithmetic formalisation and many-body numerics) are intended to illuminate each other.

---

## Core Concepts

### Arithmetic Qubit Hierarchy

| Level | Object | Key statement |
|-------|--------|---------------|
| 0 | Two poles | Multiplication = monoid homomorphism via `div`; addition = ultrametric inequality only |
| 1 | Qubit chain / Fock space | \(\ell^2(\mathbb{N}^*)\simeq\bigotimes'_p\ell^2(\mathbb{N})\); square-free sector \(\simeq\bigotimes'_p\mathbb{C}^2\) |
| 2 | Dictionary with Spec ℤ | Closed points \(\leftrightarrow\) prime modes; effective Cartier divisors \(\leftrightarrow\) basis vectors \(e_n\) |
| 3 | Tension Hamiltonian | \(H_\lambda=H_{\mathrm{mult}}-\lambda(S+S^\dagger)\); \(\beta_c=1\) exact and stable |
| 4 | Partition function | \(\operatorname{Tr}\,e^{-\beta H_{\mathrm{mult}}}=\zeta(\beta)\) (Hasse–Weil of Spec ℤ) |
| F₁ | Reduction | Free modes and threshold survive; additive coupling and intrinsic scale are lost or supplied externally |
| ∞ | Archimedean place | Gamma factor, dilation generators, controlled-dilation operator linking F₁ / Spec ℤ / ∞ |

### Numerical Laboratory

The same repository contains extensive validation and production runs for:

- free-fermion entanglement after the Néel quench (exact infinite-lattice reduction via Bessel functions),
- growth rates, box shapes and \(d\to\infty\) scaling collapse,
- hopping versus Dirac light cones in \(d=2,3\),
- massive Dirac area law versus Fermi-surface violation,
- modular / entanglement Hamiltonian versus Bisognano–Wichmann,
- interacting t-V model (ED up to \(L=20\), domain walls, Loschmidt echo),
- TBA for the Néel quench (dressed velocities, light-cone speed, asymptotic entanglement rate),
- optional MPS/TEBD fronts on 44 sites with relative-to-peak thresholds.

Every quantitative claim is turned into an automatic PASS/WARN/FAIL check.

---

## Repository Layout

```
Spec_Z_F1/
├── README.md                          # this file
├── LICENSE
│
├── Arithmetic_Qubit*.md / .txt        # evolving formalisation (v2 → v6)
├── Arithmetic_Qubit_SpecZ_F1.md       # shorter self-contained version
├── Arithmetic_Qubit_SpecZ_F1_Theorem.md
├── Unified_Operator.txt
├── Explicit_SpecZ_Zeta_Connection.txt
├── Origin_Primes_Zeros.txt
│
├── Experiment_*.md / .txt             # arithmetic experiments
│   (Backward_Loop, Infinity_Loop, Encoders_Decoders, …)
│
├── *Spacetime*.txt / .md              # entanglement-dynamics experiments
├── *Fronts*.txt / *TBA*.txt / *MPS*.txt
├── *Cones*.txt / *Growth*.txt / *Walls*.txt
│
├── Code sketches and prototypes
│   (spacetime experiment drivers, TBA solvers, MPS, decoders, …)
│
└── Supporting notes
    (Fix_*, Compare_*, Add_*, Debug_*, Proto_*, …)
```

The formal documents are written as sequences of Definitions and Propositions with proof sketches. Modelling choices are explicitly marked. The numerical side follows a self-validating style: free-fermion limits must recover analytic results to machine precision; interacting limits must recover the free case at \(V=0\); TBA must satisfy sum rules and reproduce the known kink velocity; MPS must match ED and the free case.

---

## Key Results (with scope)

**Formal**

- Unique factorisation realises a free commutative monoid on the primes; the associated Fock space carries a self-adjoint multiplicative Hamiltonian whose spectrum is \(\{\log n\}\).
- The partition function of this Hamiltonian is precisely the zeta function of Spec ℤ.
- A bounded additive perturbation preserves the critical temperature \(\beta_c=1\).
- Reduction to \(\mathbb{F}_1\) (two inequivalent routes) isolates which structures are intrinsic to the multiplicative monoid and which require the ring or an external weight.
- A connecting operator built from controlled dilations links the F₁ monoid, Spec ℤ and the archimedean place; zeros appear as absorption lines of a global vector, not as eigenvalues of an arithmetic operator.

**Numerical**

- Exact infinite-lattice reduction for Néel-quench entanglement in every dimension.
- Boundary-law growth rates, quasiparticle predictions, and \(d\to\infty\) scaling collapse onto a universal function of \(d t^2/\ell\).
- Hopping cones are \(L^\infty\) balls; massless Dirac cones are isotropic.
- Domain walls of the strong-\(V\) t-V model move at twice the free-fermion speed; at finite \(V\) they are the kinks of the gapped XXZ chain (exact Bethe-ansatz dispersion recovered by momentum-resolved ED).
- Quench-action TBA supplies the dressed light-cone speed of the Néel state and the asymptotic entanglement growth rate; relative-peak MPS fronts agree with the TBA prediction once amplitude decay is removed.

Nothing in the repository proves the Riemann Hypothesis or constructs a Hilbert–Pólya operator from the arithmetic of Spec \(\overline{\mathbb{Z}}\).

---

## Dependencies & Running Experiments

**Formal documents** — pure Markdown; no dependencies.

**Numerical experiments** (Python)

```bash
numpy
scipy
# optional high-precision spectrum of the entanglement Hamiltonian
mpmath
```

Typical entry points follow the pattern of the large spacetime driver:

```bash
python spacetime3d_experiment.py --part validate growth cones ground infinity modular interacting dynamics walls fronts tba report
```

Individual experiment notes contain their own drivers and check registries. Results are written as JSON under a local `*_results/` directory; a final report part aggregates them.

---

## Documentation Versions

The formalisation exists in successive revisions:

- `Arithmetic_Qubit.md` / `.txt` — early drafts
- `Arithmetic_Qubit_Full_Documentation_v2.md` … `v6.md` — progressive expansion (archimedean place, connecting operator, cascade from F₁ primes to zeros, functions of the zeros)
- `Arithmetic_Qubit_SpecZ_F1.md` — compact self-contained statement that stops cleanly at Spec ℤ
- `Arithmetic_Qubit_SpecZ_F1_Theorem.md` — theorem-style summary

Readers new to the project should begin with the compact SpecZ_F1 document, then consult the latest full version for the archimedean and operator material.

---

## Limitations & Explicit Non-Claims

- The formalisation reaches Spec ℤ and its archimedean completion. It does not produce an operator built from the arithmetic of Spec \(\overline{\mathbb{Z}}\) whose spectrum is the set of imaginary parts of the non-trivial zeros.
- Entanglement entropy across prime-mode tensor factors is not defined.
- No extension beyond \(\mathbb{Q}\) is claimed.
- Numerical experiments are performed on finite clusters or with controlled truncations; continuum and infinite-volume limits are extrapolated, not taken exactly except where closed-form free-fermion formulae exist.
- The repository is a research notebook. File naming is functional rather than polished; some notes are incremental debugging logs.

---

## License

See `LICENSE`.

---

## Citation

If you use ideas or numerical results from this repository, please cite it as a software / research notebook:

```
Satoshi88818, Spec_Z_F1: Arithmetic Qubit formalism on Spec Z and F1
with spacetime entanglement experiments, GitHub repository,
https://github.com/Satoshi88818/Spec_Z_F1 (2026).
```

---

## Status

Active research notebook. Formal documents and numerical checks continue to evolve. 

