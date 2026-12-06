# Formalising the Arithmetic Qubit up to Spec Z

*The number-theoretic transcription of the 1D mechanism, stated as definitions and propositions and carried exactly as far as the scheme Spec Z. Proof sketches are given where the argument is short; the base object is Spec Z, Section 7 reduces the structure downward to F₁, Section 8 states the whole as one theorem, and Section 9 adds the archimedean place.*

## Contents

0. Scope and Conventions
1. Level 0: The Two Poles
2. Level 1: The Qubit Chain
3. Level 2: The Dictionary with Spec Z
4. Level 3: The Tension Hamiltonian
5. Level 4: The Partition Function as the Zeta Function of Spec Z
6. Status of the Three Resolutions at the Spec Z Level
7. Reduction to F₁ (with 7.1, the Zech logarithm)
8. Main Theorem (Sketch)
9. Extension to the Archimedean Place
10. Where the Formalisation Stops
- Appendix A. Index of Results
- Appendix B. Glossary

## 0. Scope and Conventions

- **Established mathematics** is stated as a Proposition with a proof sketch.
- **Modeling choices** are stated as a Definition and marked as such.
- **Stopping point.** The last object is the scheme Spec Z with its closed points and generic point. The archimedean place is added in Section 9. The Hilbert-Pólya problem lies beyond and is not claimed.

Notation: N* = {1, 2, 3, …}; P is the set of primes; v_p is the p-adic valuation; ℓ²(X) is the Hilbert space with orthonormal basis indexed by X.

## 1. Level 0: The Two Poles

The two poles are the two operations of the ring Z. Multiplication is organised by primes, addition is not. Make this exact with the divisor map

div : Z \ {0} → ⊕_{p ∈ P} N, div(n) = (v_p(n))_p.

**Proposition 1 (tension).**

1. div(nm) = div(n) + div(m), so div is a monoid homomorphism from (Z \ {0}, ×).
2. For addition, only the ultrametric inequality holds: v_p(n + m) ≥ min(v_p(n), v_p(m)) for every p, with equality when v_p(n) ≠ v_p(m).
3. div(n + m) is not a function of div(n) and div(m): div(1 + 1) = [2], while div(1) = 0 and div(1) + div(1) = 0; likewise div(2 + 3) = [5] although div(2) = [2] and div(3) = [3].

*Proof sketch.* (1) and (2) are properties of valuations. (3) is the example given. ∎

So the multiplicative pole is captured completely by the divisor, while the additive pole survives only as an inequality at each prime. This is the formal content of "irreducible tension".

**Definition 1 (conservation law).** The conservation law is unique factorization: the multiset of primes of a product is the sum of the multisets of its factors. This is Proposition 1(1) together with injectivity of div on positive integers.

## 2. Level 1: The Qubit Chain

**Proposition 2 (Fundamental Theorem of Arithmetic as a monoid isomorphism).** The map n ↦ (v_p(n))_p is an isomorphism of monoids (N*, ×) ≅ ⊕_{p ∈ P} (N, +), the free commutative monoid on P.

**Definition 2 (Fock space and multiplicative Hamiltonian).** Let H = ℓ²(N*). By Proposition 2, H ≅ ⊗'_p ℓ²(N), the restricted tensor product over primes with reference vector e₁ (the vacuum). Let N_p be the number operator of mode p and set

H_mult e_n = (log n) e_n = Σ_p (log p) N_p e_n,

with domain {a ∈ ℓ² : Σ (log n)² |a_n|² < ∞}.

**Proposition 3.** H_mult is self-adjoint and non-negative with pure point spectrum {log n : n ∈ N*}, every eigenvalue simple, and compact resolvent.

*Proof sketch.* H_mult is diagonal in the basis (e_n). The values log n are distinct and tend to infinity, giving simplicity and compact resolvent. ∎

**The qubit chain.** On the subspace spanned by square-free n, N_p ∈ {0, 1}, and

ℓ²({square-free n}) ≅ ⊗'_p C² ≅ Λ(ℓ²(P)),

the fermionic Fock space over the set of primes. One qubit per prime; the Jordan-Wigner map is the identification of the tensor product with the exterior algebra.

## 3. Level 2: The Dictionary with Spec Z

Spec Z is the set of prime ideals of Z: one closed point (p) for each prime p, with residue field F_p, and one generic point (0), with residue field Q. Closed sets are the finite sets of closed points and the whole space.

| Arithmetic-qubit object | Object on Spec Z |
| --- | --- |
| Prime p, mode p | Closed point x_p = (p) |
| Chain of qubits | Set of closed points |
| Occupation number N_p of n | Multiplicity v_p(n) of x_p in div(n) |
| Basis vector e_n | Effective Cartier divisor D_n cut out by the ideal nZ |
| Vacuum e₁ (seed) | Empty divisor, ideal (1), support ∅ |
| Energy log n | log N(D_n), where N(D) = size of Γ(D, O_D) = n |
| Square-free n | Reduced closed subscheme, a finite set of closed points |
| Energy of one qubit, log p | log of the size of the residue field F_p |

**Proposition 4 (divisors and Fock space).**

1. Effective Cartier divisors on Spec Z correspond bijectively to n ∈ N*, via D ↦ the positive generator of its ideal.
2. There is an exact sequence 1 → {±1} → Q^× → Div(Spec Z) → 0, where Div(Spec Z) is free abelian on the closed points.
3. H = ℓ²(Div₊(Spec Z)) and H_mult is the operator log N of the norm of the divisor, i.e. the arithmetic degree.

*Proof sketch.* Z is a principal ideal domain, so every nonzero ideal is nZ for a unique n ≥ 1 and is invertible, hence an effective Cartier divisor. The sequence (2) is unique factorization in Q with units {±1}; Pic(Spec Z) = 0 gives surjectivity. (3) combines (1) with Definition 2. ∎

This is the exact sense in which the multiplicative pole lives on the points of Spec Z, while the additive pole lives in the global sections, Γ(Spec Z, O) = Z.

**Proposition 5 (the shift is nonlocal on Spec Z).** For every n ≥ 1, the supports of div(n) and div(n + 1) are disjoint sets of closed points.

*Proof.* gcd(n, n + 1) = 1, so no prime divides both. ∎

The additive shift therefore moves every divisor to one with no closed point in common. In the physical model this is the statement that the coupling is not nearest-neighbor.

## 4. Level 3: The Tension Hamiltonian

**Definition 3.** Let S e_n = e_{n+1} on H, and for λ ≥ 0

H_λ = H_mult − λ (S + S†).

S is an isometry, so B = S + S† is bounded and self-adjoint with ‖B‖ ≤ 2.

**Proposition 6 (self-adjointness).** H_λ is self-adjoint on the domain of H_mult, bounded below by −2λ, and has compact resolvent.

*Proof sketch.* A bounded symmetric perturbation of a self-adjoint operator is self-adjoint on the same domain (Kato-Rellich with relative bound 0). Compact resolvent is preserved under bounded perturbation. ∎

This closes the first item of the earlier checklist.

**Proposition 7 (spectral stability).** Order the eigenvalues of H_λ increasingly as μ₁ ≤ μ₂ ≤ …. Then

|μ_k − log k| ≤ 2λ for all k.

*Proof sketch.* Min-max principle and ‖λB‖ ≤ 2λ. ∎

**Proposition 8 (the threshold is exact and stable).** Let Z_λ(β) = Σ_k e^(−β μ_k). Then

e^(−2λβ) ζ(β) ≤ Z_λ(β) ≤ e^(2λβ) ζ(β),

so Z_λ(β) < ∞ if and only if β > 1, for every λ.

*Proof.* Apply Proposition 7 and Z₀(β) = Σ_k k^(−β) = ζ(β), which converges exactly for β > 1. ∎

The critical inverse temperature β_c = 1 does not depend on the strength of the additive coupling. This is the formal counterpart of the percolation threshold, and it is exact.

## 5. Level 4: The Partition Function as the Zeta Function of Spec Z

**Proposition 9.** For Re β > 1,

Tr e^(−β H_mult) = Σ_{D ∈ Div₊} N(D)^(−β) = Π_{x closed} (1 − #κ(x)^(−β))^(−1) = ζ(β),

where κ(x) is the residue field of the closed point x. This is the Hasse-Weil zeta function of the scheme Spec Z. For the square-free sector the trace is Π_x (1 + #κ(x)^(−β)) = ζ(β) / ζ(2β).

*Proof sketch.* The first equality is Proposition 4. The Euler product is Proposition 2: the sum over N* factorizes over the free generators. Since #κ(x_p) = p, the product is the Euler product of ζ. ∎

**Entropy.** The number of divisors of norm at most x is ⌊x⌋, so the microcanonical entropy is S(E) = log ⌊e^E⌋ = E + O(e^(−E)). The slope dS/dE = 1 gives the Hagedorn value β_H = 1, matching Proposition 8.

## 6. Status of the Three Resolutions at the Spec Z Level

| Question | Formal statement on Spec Z | Status |
| --- | --- | --- |
| Scale (Resolution A) | Spec Z is the terminal object of the category of schemes, so every scheme maps to it uniquely and no external scale exists. The only scale-like datum is the norm N(x) = #κ(x) of a closed point. | Established |
| Time (Resolution B) | The flow σ_t generated by H_mult acts by n^(it) on e_n: time is log of the norm of the divisor. | Definition, intrinsic |
| Threshold | β_c = 1, exact and independent of λ (Proposition 8). | Established |
| Continuum limit (Resolution C) | Not reached at this level. | Outside scope |

## 7. Reduction to F₁

F₁ has no single agreed definition (Deitmar, Borger, Toën-Vaquié and Connes-Consani each give one). This section uses two: Deitmar's monoid schemes, where the reduction forgets addition, and Borger's Λ-rings, where it is a descent that keeps addition under a compatibility condition.

**Definition 4 (forgetful reduction).** For a ring R let |R| = (R, ×) be its multiplicative pointed monoid, with 0 absorbing. For a pointed monoid M let Z[M] be its monoid ring modulo the relation identifying 0_M with 0.

**Proposition 10 (adjunction).** Hom_Ring(Z[M], R) ≅ Hom_Mon(M, |R|), naturally in M and R. The counit Z[|R|] → R is the evaluation map, sending a formal sum of elements to their actual sum, so its kernel records exactly the additive information that |R| discards.

*Proof sketch.* A ring map out of Z[M] is determined by its restriction to M, which must be multiplicative and send 0_M to 0; conversely every such monoid map extends linearly. ∎

**Proposition 11 (what survives at λ = 0).** The monoid |Z| has units {±1}, and |Z| / {±1} ≅ {0} ∪ N^(P), the free commutative monoid on the primes with an absorbing zero.

1. Propositions 1(1) and 2 survive unchanged: div is the monoid isomorphism of unique factorization.
2. H_mult and the qubit chain survive: H = ℓ²(N^(P)), Proposition 3 holds, and the square-free sector is still ⊗'_p C².
3. The partition function is still Σ over the monoid of weight^(−β), equal to ζ(β) once the weight below is supplied, with β_c = 1 (Proposition 8 at λ = 0).

**Proposition 12 (what is lost).**

1. **The additive sector.** The shift S, the unitaries e(r), Propositions 1(2), 1(3), 5, 6 and 7, and the whole λ-dependence disappear. The Hamiltonian is free and there is no tension.
2. **The intrinsic energy.** On Spec Z the norm N(x) = #κ(x) = p comes from the residue field. F₁ has no residue field of size p, so the weight must be supplied as a monoid homomorphism w : N^(P) → (R_{>0}, ×) with w(p) = p. The choice w(p) = p is what produces ζ. The claim in Section 6 that no external scale exists therefore holds on Spec Z but not at the F₁ level: there the scale is an added datum.
3. **The shape of the spectrum.** An ideal I of |Z| is prime when its complement is a submonoid. Since an ideal has a complement closed under taking divisors, the complement of a proper prime ideal is {±1}·⟨T⟩ for a subset T ⊆ P. Hence Spec |Z| is in bijection with the power set of P: the generic point is T = P (the zero ideal), each prime p gives the atom with T = P \ {p}, and there is a single closed point, the ideal of non-units. This differs from Spec Z, which has one closed point per prime; there the primes become atoms directly above the generic point.

**Proposition 13 (Borger's Λ-ring route).** A Λ-ring structure on a torsion-free ring R is a family of commuting ring endomorphisms ψ_p, one per prime, with ψ_p(x) ≡ x^p mod pR. Z carries a unique such structure, ψ_p = id, by Fermat's little theorem. In Borger's approach this is descent data to F₁.

*Reading.* The commutation of the ψ_p is the arithmetic form of independent prime modes. Unlike the monoid route, addition is retained: the congruence ψ_p(x) ≡ x^p mod p is where the additive structure interacts with the multiplicative one, so the tension survives as a compatibility condition and not as a perturbation. ∎

| Component | Spec Z (ring) | F₁, monoid route | F₁, Λ-ring route |
| --- | --- | --- | --- |
| Poles | + and × both present | × only | + kept, tied to × by ψ_p(x) ≡ x^p mod p |
| Modes | Closed points (p) | Free monoid N^(P); atoms of Spec | Commuting Frobenius lifts ψ_p |
| Energy log p | Intrinsic, log #κ(x) | Supplied weight w(p) = p | Supplied (norm of the lift) |
| Tension, λ(S + S†) | Present | Absent | Encoded as a congruence |
| Partition function | ζ(β), Hasse-Weil | ζ(β) given w | ζ(β) given the weight |
| Threshold | β_c = 1, stable in λ | β_c = 1 | β_c = 1 |

The reduction therefore preserves the free-mode structure and the exact threshold, and it discards the interaction between the poles and the intrinsic scale.

### 7.1 Recovering a field from a monoid: the Zech logarithm

A monoid alone never yields a field; addition must be supplied. For finite fields the supplied datum is a single function.

**Definition 5 (F_{1^n}).** For n ≥ 1 let F_{1^n} = {0} ∪ μ_n, the cyclic group of order n with an absorbing zero adjoined, as a pointed monoid.

**Proposition 14 (Zech logarithm).** Let q be a prime power and g a generator of F_q^×. Then |F_q| ≅ F_{1^{q−1}} as pointed monoids, and the addition of F_q is recovered from the Zech logarithm Z_g : Z/(q−1) ∪ {−∞} → Z/(q−1) ∪ {−∞}, defined by 1 + g^i = g^{Z_g(i)}, through

g^i + g^j = g^(i + Z_g(j − i)), and x + 0 = x.

The function Z_g satisfies Z_g(i) = i + Z_g(−i), Z_g(p i) = p Z_g(i) for p the characteristic, and Z_g(i) = −∞ exactly when g^i = −1. Conversely, a function on Z/(q−1) ∪ {−∞} satisfying the identities that express commutativity, associativity and existence of additive inverses defines a field structure on F_{1^{q−1}}.

*Proof sketch.* F_q^× is cyclic, so |F_q| is F_{1^{q−1}}. The addition formula follows by factoring g^i out of g^i + g^j. The first identity is commutativity, the second is additivity of Frobenius, and the third is the condition 1 + g^i = 0. Conversely, the operation defined by the formula has identity 0 and is distributive over the multiplication by construction, since shifting exponents commutes with it; the remaining axioms are the stated identities. ∎

**Proposition 14′ (the Zech axioms).** Let C = Z/(q−1) ∪ {−∞}, with −∞ absorbing for addition, and let Z be a function from Z/(q−1) to C. Define g^i ⊕ g^j = g^(i + Z(j − i)) and x ⊕ 0 = x. Then ⊕ makes {0} ∪ ⟨g⟩ a field with the given multiplication if and only if:

1. **(Z1) Commutativity.** Z(k) = k + Z(−k) for all k.
2. **(Z2) Inverses.** There is a unique h with Z(h) = −∞ (h = (q−1)/2 for q odd, h = 0 for q even); it is the exponent of −1.
3. **(Z3) Associativity.** For all x, y with Z(x) and Z(y − x) finite:

   Z(x) + Z(y − Z(x)) = Z(x + Z(y − x)),

   where an argument or value equal to −∞ is absorbing.
4. **(Z3′) Boundary cases.** If x = h, then Z(h + Z(y − h)) = y for y ≠ 0. If y = x + h and x ≠ h, then Z(x) + Z(y − Z(x)) = 0.

*Proof sketch.* Distributivity holds by construction, since multiplying by g^k shifts every exponent by k. Multiplying by g^(−a) therefore reduces associativity of a, b, c to the triple (1, g^x, g^y) with x = b − a and y = c − a. The left side is (1 ⊕ g^x) ⊕ g^y = g^(Z(x)) ⊕ g^y = g^(Z(x) + Z(y − Z(x))). The right side is 1 ⊕ (g^x ⊕ g^y) = 1 ⊕ g^(x + Z(y − x)) = g^(Z(x + Z(y − x))). Equating exponents gives (Z3). The boundary cases are the ones in which an intermediate sum is 0, where the formula is not defined: (1 ⊕ g^h) ⊕ g^y = g^y for the first, and 1 ⊕ (g^x ⊕ g^(x+h)) = 1 for the second. Commutativity of ⊕ is exactly i + Z(j − i) = j + Z(i − j), which is (Z1). With 0 neutral, ⊕ associative and commutative, every element having a negative by (Z2), and multiplication distributing, the structure is a commutative ring in which every nonzero element is a unit, that is, a field. ∎

*Check in F₇, g = 3.* The powers are 3⁰ = 1, 3¹ = 3, 3² = 2, 3³ = 6, 3⁴ = 4, 3⁵ = 5, and the Zech values are Z(0) = 2, Z(1) = 4, Z(2) = 1, Z(3) = −∞, Z(4) = 5, Z(5) = 3. For x = 1, y = 2: the left side is Z(1) + Z(2 − 4) = 4 + Z(4) = 9 ≡ 3 (mod 6), and the right side is Z(1 + Z(1)) = Z(5) = 3. For x = 3 (the exponent of −1) and y = 1, the first boundary case gives Z(3 + Z(4)) = Z(8) = Z(2) = 1 = y. For x = 1, y = 4 (so g^y = −g^x), the second gives Z(1) + Z(4 − 4) = 4 + 2 ≡ 0.

**Proposition 15 (the additive pole at the closed points).** For each prime p, reduction mod p is a monoid homomorphism ρ_p : |Z| → |F_p| = F_{1^{p−1}} whose zero set is pZ. For integers n and m, ρ_p(n + m) is determined by ρ_p(n), ρ_p(m) and the Zech logarithm of F_p. Consequently:

1. The additive structure of Z is carried by the family (Z_{g_p})_p of Zech functions, one per closed point of Spec Z. A sum n + m is determined by its residues at any finite set of primes whose product exceeds 2|n + m|, and each residue is computed by the corresponding Zech function.
2. The weight supplied in Proposition 12(2) is the cardinality of the pointed monoid at x_p: w(p) = #F_{1^{p−1}} = p. It is therefore fixed by a discrete datum, the extension degree p − 1 at each closed point.
3. The equality case of the ultrametric inequality (Proposition 1(2)) is the Zech condition. If v_p(n) = v_p(m) = k, then v_p(n + m) > k exactly when the residues of n / p^k and m / p^k sum to zero, that is, when Z_{g_p} of their exponent difference is −∞.

*Proof sketch.* The reduction map is a ring homomorphism restricted to multiplication. The determination of the sum is Proposition 14 applied to F_p. Part (1) follows from the Chinese remainder theorem; part (2) from the definition of F_{1^{p−1}}; part (3) from the characterization Z(i) = −∞ if and only if g^i = −1. ∎

**Remark (the generic point).** The same construction does not apply to Q. The residue field at the generic point is Q, whose multiplicative group is not cyclic and whose addition is not encoded by a function on a finite group. There the field is obtained by group completion and a fraction field, not by a Zech function.

## 8. Main Theorem (Sketch)

**Theorem.** Let H = ℓ²(N*) with H_λ = H_mult − λ(S + S†) and λ ≥ 0. Then:

1. **Structure.** The basis of H is the monoid of effective divisors on Spec Z, (N*, ×) ≅ ⊕_p N. Thus H ≅ ⊗'_p ℓ²(N), and the square-free sector is the qubit chain ⊗'_p C² with one qubit per closed point.
2. **Tension.** The divisor map is multiplicative and not additive. The additive information is carried, one closed point at a time, by the Zech logarithm of the residue field F_p, and the additive shift S carries every divisor to one with disjoint support.
3. **Hamiltonian.** H_λ is self-adjoint with compact resolvent, and its ordered eigenvalues satisfy |μ_k − log k| ≤ 2λ.
4. **Threshold.** Z_λ(β) = Σ_k e^(−β μ_k) is finite if and only if β > 1, for every λ. At λ = 0 it equals the Hasse-Weil zeta function of Spec Z, the Euler product over closed points.
5. **Reduction to F₁.** Forgetting addition (the right adjoint of base change) keeps parts 1, 3 and 4 at λ = 0, and loses the tension and the intrinsic scale. The scale is restored by the weight w(p) = #F_{1^{p−1}} = p, and the addition by the Zech logarithms.

*Proof sketch.* The parts follow from the propositions already established, in this order:

1. Part 1 is Proposition 2 (unique factorization as a monoid isomorphism) together with Proposition 4 (effective Cartier divisors of Spec Z are the positive integers) and Definition 2.
2. Part 2 is Proposition 1 (div is a monoid map, only the ultrametric inequality for sums), Proposition 5 (gcd(n, n + 1) = 1) and Propositions 14 and 15 (Zech data at each closed point).
3. Part 3 is Proposition 6 (Kato-Rellich for the bounded perturbation S + S†) and Proposition 7 (min-max with ‖S + S†‖ ≤ 2).
4. Part 4 is Proposition 8 (the two-sided bound by e^(±2λβ) ζ(β)) and Proposition 9 (the sum over divisors is the Euler product over closed points).
5. Part 5 is Propositions 10 to 15: the adjunction, what survives and what is lost at λ = 0, Borger's Λ-ring version, and the Zech recovery of fields.

The threshold β_c = 1 is the one quantity that does not move: it is independent of the additive coupling (part 4) and survives the reduction to F₁ (part 5). ∎

**Scope.** The theorem is a statement about the Fock space, its Hamiltonian and its partition function. It makes no claim about the zeros of ζ or the Riemann hypothesis.

## 9. Extension to the Archimedean Place

The finite modes are the closed points of Spec Z. The archimedean place of Q adds one more point, ∞, giving the Arakelov compactification Spec Z̄ = Spec Z ∪ {∞}. It is not a scheme, but it is the object on which the product formula and the completed zeta function live.

**Definition 6 (places and local energies).** For each place v ∈ P ∪ {∞} define ε_v : Q^× → R by

ε_p(x) = v_p(x) log p, ε_∞(x) = −log |x|.

On integers, ε_p(n) = N_p log p is the energy of mode p, so H_mult = Σ_p ε_p.

**Proposition 16 (Ostrowski).** Every nontrivial absolute value on Q is equivalent to exactly one of |·|_p for p prime, or the usual absolute value |·|_∞. Hence P ∪ {∞} is the complete set of places of Q, and Spec Z̄ has no further points. ∎

**Proposition 17 (energy neutrality).** For every x ∈ Q^×,

Σ_{v ∈ P ∪ {∞}} ε_v(x) = 0.

*Proof.* Write x = ±Π_p p^(n_p). Then Σ_p ε_p(x) = Σ n_p log p = log |x|, and ε_∞(x) = −log |x|. This is the product formula Π_v |x|_v = 1 in additive form. ∎

The finite energy log n of an integer is therefore exactly balanced by the archimedean energy −log n. The archimedean place is the compensating reservoir that makes every global element energy-neutral.

**Definition 7 (Arakelov divisors).** An Arakelov divisor is D = Σ_p n_p [p] + x_∞ [∞] with n_p ∈ Z, almost all zero, and x_∞ ∈ R. Its degree is

deg D = Σ_p n_p log p + x_∞.

The principal divisor of f ∈ Q^× is div̄(f) = Σ_p v_p(f) [p] + ε_∞(f) [∞].

**Proposition 18 (degree and the Arakelov Picard group).**

1. deg div̄(f) = 0 for every f ∈ Q^×.
2. The degree map induces an isomorphism Pic̄(Spec Z) = Div̄ / {principal divisors} ≅ R.

*Proof sketch.* (1) is Proposition 17. For (2), the degree is a surjection onto R. Its kernel consists of divisors with x_∞ = −Σ n_p log p, and each of these equals div̄(f) for f = ±Π p^(n_p). ∎

On Spec Z the Picard group is trivial (Proposition 4), so divisors carry no invariant beyond the integer n. On Spec Z̄ the Picard group is R, so the energy of a class is a real number. This is where continuous energies enter the model.

**Proposition 19 (where the additive defect lives).** For x, y ∈ Q with x + y ≠ 0:

1. ε_p(x + y) ≥ min(ε_p(x), ε_p(y)) for every prime p (ultrametric inequality, exact).
2. ε_∞(x + y) ≥ min(ε_∞(x), ε_∞(y)) − log 2, with equality at x = y.

*Proof.* (1) is Proposition 1(2). For (2), |x + y| ≤ 2 max(|x|, |y|), and |2x| = 2|x|. ∎

The finite places are exactly ultrametric, and the whole failure of the ultrametric inequality is a defect of size log 2 at ∞. Addition can only change the energy beyond the minimum by a bounded amount at the archimedean place; by energy neutrality that amount is balanced by the finite places.

**Definition 8 (the archimedean mode).** Let H_∞ = L²(R_{>0}, d^×x) with d^×x = dx / x, and let the energy operator be multiplication by ε(x) = −log x. The reference vector is the Gaussian φ_∞(x) = e^(−πx²).

For comparison, the finite mode at p is ℓ²(Z) ≅ L²(Q_p^× / Z_p^×) with energy v_p(x) log p. The Fock mode ℓ²(N) is its part supported on v_p ≥ 0, which is the support of the test function 1_{Z_p}, and the vacuum is the class of Z_p^×.

| | Finite mode, place p | Archimedean mode, place ∞ |
| --- | --- | --- |
| Group | Q_p^× / Z_p^× ≅ Z | R^× / {±1} ≅ R_{>0} |
| Energy | v_p(x) log p, discrete | −log of the absolute value, continuous |
| Reference function | 1_{Z_p}: hard cutoff at energy ≥ 0 | e^(−πx²): soft cutoff at low energy |
| Local factor | (1 − p^(−β))^(−1) | π^(−β/2) Γ(β/2) |
| Inequality for sums | Ultrametric, exact | Triangle, defect log 2 |

The Gaussian is the smooth version of the condition ε ≥ 0: it tends to 1 as ε → +∞ and vanishes superexponentially as ε → −∞.

**Proposition 20 (local zeta integrals).** For Re β > 0, with Haar measure d^×x normalised so that vol(Z_p^×) = 1,

Z_p(β) = ∫_{Q_p^×} 1_{Z_p}(x) |x|_p^β d^×x = Σ_{k ≥ 0} p^(−kβ) = (1 − p^(−β))^(−1),

Z_∞(β) = ∫_{R^×} e^(−πx²) |x|^β d^×x = π^(−β/2) Γ(β/2).

*Proof sketch.* The finite integral is a geometric series over the shells v_p(x) = k. For the real integral, 2 ∫_0^∞ e^(−πx²) x^(β−1) dx = π^(−β/2) Γ(β/2) after the substitution u = πx². ∎

**Proposition 21 (completed partition function).** The function

Λ(β) = Z_∞(β) ζ(β) = π^(−β/2) Γ(β/2) ζ(β)

extends meromorphically to C, with simple poles exactly at β = 1 (residue 1) and β = 0 (residue −1), and satisfies Λ(β) = Λ(1 − β). The function ξ(β) = ½ β(β − 1) Λ(β) is entire, and its zeros are the nontrivial zeros of ζ.

*Proof.* This is Riemann's functional equation in Tate's formulation. ∎

The finite part has its pole at β = 1, the Hagedorn point. The archimedean factor contributes the mirror pole at β = 0, and the functional equation reflects one onto the other about Re β = 1/2.

**Proposition 22 (the threshold is unchanged).** For real β > 0, Z_∞(β) is finite and positive. Hence Z_λ(β) Z_∞(β) is finite if and only if β > 1, for every λ ≥ 0.

*Proof.* Γ(β/2) is finite and positive for β > 0; apply Proposition 8. ∎

**Theorem A (archimedean completion, sketch).**

1. **Places.** The places of Q are P ∪ {∞}, with no others (Proposition 16).
2. **Conservation.** Every global element is energy-neutral, Σ_v ε_v = 0, so principal divisors have degree 0 and Pic̄(Spec Z) ≅ R (Propositions 17 and 18).
3. **Tension.** The finite places are exactly ultrametric, and the archimedean place carries the whole additive defect log 2 (Proposition 19).
4. **Completion.** The archimedean mode is the Gaussian-weighted continuum mode of Definition 8; the completed partition function Λ = Z_∞ ζ is meromorphic with simple poles at β = 0, 1 and satisfies Λ(β) = Λ(1 − β) (Propositions 20 and 21).
5. **Threshold.** The exact threshold β_c = 1 is unchanged by the additive coupling and by the archimedean completion (Propositions 8 and 22).

*Proof sketch.* Each part is the cited proposition. ∎

**Scope.** This section adds the archimedean mode and its local factor. It does not define a single operator whose spectrum is the set of zeros of ξ, and it makes no claim about those zeros.

## 10. Where the Formalisation Stops

The object reached is Spec Z: its closed points carry the qubit chain, its effective divisors carry the Fock space, its norm carries the energy, and its Hasse-Weil zeta function is the partition function. Three things lie beyond it:

1. **The adele class space.** Section 9 adds the place at infinity as a separate mode. What lies beyond it is Connes's trace formula on the adele class space, which ties the finite and archimedean modes into a single spectral problem; it is not addressed here.
2. **The spectral operator.** Whether a self-adjoint operator exists whose spectrum is the set of zeta zeros (Hilbert-Pólya) is not addressed here.
3. **Entanglement.** An entanglement entropy across the prime-mode tensor factors for a specified initial state has not been defined; Section 5 uses microcanonical entropy only.

Nothing in this document proves the Riemann hypothesis or any other open conjecture.

## Appendix A. Index of Results

Type: **Standard** is a known theorem cited or proved in a line; **Elementary** is proved directly in the text; **Model** is a definition or identification that is part of the framework and not a theorem.

| Item | Content | Type |
| --- | --- | --- |
| Prop 1 | div is multiplicative; only the ultrametric inequality for sums | Elementary |
| Def 1 | Conservation law = unique factorization | Model |
| Prop 2 | (N*, ×) ≅ ⊕_p N | Standard |
| Def 2, Prop 3 | Fock space ℓ²(N*), H_mult, its spectrum | Model, Elementary |
| Prop 4 | Effective divisors on Spec Z ↔ N*; Q^× → Div exact | Standard |
| Prop 5 | supp div(n) ∩ supp div(n+1) = ∅ | Elementary |
| Def 3, Prop 6–8 | H_λ, self-adjointness, spectral stability, exact threshold | Standard (Kato-Rellich, min-max) |
| Prop 9 | Partition function = Hasse-Weil zeta of Spec Z | Standard |
| Prop 10–13 | F₁ reduction: adjunction, survivors, losses, Λ-rings | Standard, Model |
| Prop 14, 14′, 15 | Zech logarithm, Zech axioms, additive pole at closed points | Elementary (sketch) |
| Theorem (Section 8) | Structure, tension, Hamiltonian, threshold, F₁ reduction | Sketch |
| Prop 16–18 | Places, energy neutrality, Arakelov degree and Pic̄ ≅ R | Standard |
| Prop 19 | Additive defect log 2 at ∞ | Elementary |
| Def 8, Prop 20–22 | Archimedean mode, local integrals, completed Λ, unchanged threshold | Model, Standard |
| Theorem A (Section 9) | Archimedean completion | Sketch |

## Appendix B. Glossary

- **Closed point x_p:** the prime ideal (p) of Z, with residue field F_p; the mode of prime p.
- **Effective divisor D_n:** the closed subscheme cut out by nZ; the basis vector e_n.
- **Energy ε_v:** the local energy at place v; ε_p(x) = v_p(x) log p and ε_∞(x) = −log |x|.
- **F_{1^n}:** the pointed cyclic monoid {0} ∪ μ_n.
- **Tension:** the failure of the divisor map to be additive; formally the ultrametric inequality (finite places) and the log 2 defect (archimedean place).
- **Threshold β_c = 1:** the pole of ζ, where the partition function diverges.
- **Zech logarithm:** the function Z with 1 + g^i = g^(Z(i)), which encodes addition in a finite field.
