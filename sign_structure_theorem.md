# Sign structure of the spinless t-V model

*A short theorem with proof and numerical check. Companion to `spacetime3d_experiment.py` (part `interacting`).*

## Status

This is a **standard result**, written out carefully for the code in this repo. It is not a new method and it is **not a bypass of the sign problem**. It says exactly when the Fock-basis signs of the spinless t-V model are trivial, and when a naive partial trace is correct. Nothing here gives an efficient algorithm for a generic sign-problematic model.

## Setup

Sites are ordered `0, 1, ..., L-1` (the Jordan-Wigner order; for a lattice use row-major order). The model, with `t > 0`, is

```
H = -t * sum_{<ij>} (c†_i c_j + h.c.)  +  V * sum_{<ij>} n_i n_j
```

on an open graph whose edges are pairs `i < j`. Work in the sector with `N` particles. Fock states are

```
|n> = prod_{i ascending} (c†_i)^{n_i} |0>
```

For a bond `(i, j)` with `i < j`, let `m_ij(n)` be the number of occupied sites strictly between `i` and `j`.

**Sign rule (Jordan-Wigner).** Hopping a particle across `(i, j)` maps a Fock state `n` to a Fock state `n'`, with matrix element

```
<n'| H |n> = -t * (-1)^{m_ij(n)}
```

The interaction term is diagonal.

For a region `A` with complement `B`, write `n = (a, b)`. Let `beta(i)` be the number of occupied `B` sites below site `i`.

## Theorem

**(1) Path graphs are stoquastic.** Suppose every edge joins consecutive sites (`j = i + 1`). Then every off-diagonal element of `H` in the Fock basis is `-t <= 0`. In the fixed-`N` sector the ground state is unique and has strictly positive amplitudes in the Fock basis.

**(2) Longer bonds break stoquasticity of the Fock basis.** Suppose some edge `(i, j)` has `j > i + 1`, and the sector contains a configuration with `i` occupied, `j` empty, and an odd number of occupied sites between them. (For `j = i + 2` this holds whenever `2 <= N <= L - 1`.) Then `H` has a **positive** off-diagonal element in the Fock basis.

**(3) The partial trace.** Let `|psi>` have definite particle-number parity. Define

```
M[a, b] = eps(a, b) * psi(a, b),     eps(a, b) = (-1)^{ sum_{i in a} beta_b(i) }
```

Then the fermionic reduced density matrix is `rho_A = M M†`.

- If `A` is an **interval** of the ordering, `eps` depends only on `b`, so `rho_A` equals the naive occupation-basis partial trace (no signs needed).
- If `A` is **not an interval**, `eps` generally depends on the positions of the particles in `a`, and omitting it gives a wrong `rho_A`.

## Proof

**(1)** There are no sites strictly between neighbours, so `m = 0` and every hop has element `-t`. The sector is connected under nearest-neighbour hops: any `N`-particle configuration on a path can be sorted into the leftmost `N` sites by moving particles one step at a time, so any two configurations are joined. Hence `cI - H` (for large `c`) is a non-negative, irreducible matrix, and by Perron-Frobenius its top eigenvector, i.e. the ground state of `H`, is unique and strictly positive.

**(2)** Take the configuration `n` from the hypothesis. Hopping from `i` to `j` has `m` odd, so the matrix element is `-t * (-1) = +t > 0`.

For the sufficient case `j = i + 2`, let `k = i + 1`. Put particles on `i` and `k`, leave `j` empty, and place the remaining `N - 2` particles on the other `L - 3` sites (possible when `N <= L - 1`). Then `m = 1`.

**(3)** Reordering the creation operators so that all `A` operators come before all `B` operators moves each occupied `A` operator past the occupied `B` operators below it. This gives `|a, b> = eps(a, b) |a>_A (x) |b>_B`, with `eps` as above. Tracing out `B` gives `rho_A = M M†`.

If `A = [p, q]` is an interval, no `B` site lies inside `A`, so `beta(i) = beta_p(b)` for every `i in A`, and `eps = (-1)^{|a| beta_p(b)}`. With definite total parity, the parity of `|a|` is fixed once `b` is fixed. So `eps` depends only on `b`, and for fixed `b` it is the same for ket and bra. It cancels in `sum_b eps(b)^2 psi(a, b) psi*(a', b)`.

For a non-interval, `beta(i)` varies across `A`, `eps` depends on where the `A` particles sit, and the cancellation fails in general. A counterexample is given below. `QED`

## Remark: the periodic chain

For a periodic chain the wrap bond `(0, L-1)` has all other `N - 1` particles between its endpoints, so `m = N - 1` and its element is `-t * (-1)^{N-1}`. The Fock basis is therefore stoquastic for odd `N` and not for even `N`. This is the usual even/odd sector rule for the boundary condition. It follows from the same sign rule but was **not** checked numerically here.

## Numerical check

Computed with `tv_hamiltonian` and `block_matrix` from `spacetime3d_experiment.py`. Ground state in the fixed-`N` sector, global sign fixed so the largest amplitude is positive.

| Cluster | N | V | largest off-diagonal | fraction of negative amplitudes |
| --- | --- | --- | --- | --- |
| chain, 12 sites | 6 | 0, 1, 4 | -1 | 0 |
| chain, 10 sites | 3 | 0, 1, 4 | -1 | 0 |
| rectangle 4 x 3 | 6 | 0, 1, 4 | +1 | 0.42, 0.48, 0.48 |
| box 2 x 2 x 2 | 4 | 0, 1, 4 | +1 | 0.41, 0.41, 0.41 |

This matches parts (1) and (2). Row-major ordering on the 4 x 3 rectangle gives vertical bonds of length 3, and the box has bonds of length 2 and 4.

**Partial-trace counterexample for part (3).** Néel quench with `V = 0` on the 4 x 3 rectangle, block = the 2 x 2 sub-box (sites 3, 4, 6, 7), times 0 to 3:

| Partial trace | max difference from the free-fermion entropy |
| --- | --- |
| with `eps` (this note) | 1.3e-13 |
| naive, no sign | 0.43 |

For an interval block in the chain both agree.

## What this does not show

- **No general bypass.** The Fock basis failing to be stoquastic does not mean no basis works. Other bases or orderings can sometimes remove the signs. Generic cases remain hard.
- **Real time is a separate problem.** The Néel quench `exp(-iHt)|Neel>` has complex amplitudes even for the sign-free chain. This theorem concerns ground states and imaginary-time sampling, not dynamics.
- **Exact diagonalization sidesteps the issue.** It has no sign problem but its cost is exponential in `L`. The clusters here (8 to 12 sites) say nothing about large systems.
- **Free fermions are solved differently.** For `V = 0` the entropies come from single-particle correlation matrices at polynomial cost. That is Gaussianity, not a sign-problem workaround.

## Reproducing the check

```python
import numpy as np, spacetime3d_experiment as m
from scipy.sparse.linalg import eigsh

sites, bonds = m.cluster_bonds((4, 3)); L, N = 12, 6
basis = m.fixed_n_basis(L, N)
H = m.tv_hamiltonian(basis, bonds, 1.0, 1.0)
E, v = eigsh(H, k=2, which='SA')
g = v[:, np.argmin(E)]; g = g * np.sign(g[np.argmax(abs(g))])
print('fraction negative:', np.mean(g < -1e-10))
```

## References (from memory; please verify)

- Perron-Frobenius theorem for non-negative irreducible matrices.
- Bravyi, DiVincenzo, Oliveira, Terhal (2008): complexity of stoquastic Hamiltonians.
- Troyer and Wiese (2005): computational complexity of the fermion sign problem.
