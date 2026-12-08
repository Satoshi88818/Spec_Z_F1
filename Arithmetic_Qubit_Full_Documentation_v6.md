# Formalising the Arithmetic Qubit up to Spec Z

*The number-theoretic transcription of the 1D mechanism, stated as definitions and propositions and carried exactly as far as the scheme Spec Z. Proof sketches are given where the argument is short; the base object is Spec Z, Section 7 reduces the structure downward to F₁, Section 8 states the whole as one theorem, Section 9 adds the archimedean place, Section 10 makes the zeta connection explicit, Section 11 enumerates the cascade from the F₁ primes to the zeros, Section 12 treats the functions of the zeros and why they stay on the line, Section 13 gives a connecting operator for F₁, Spec Z and the archimedean place, and Section 14 constructs an operator with the zeros as eigenvalues.*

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
10. The Zeta Function from Spec Z to the Archimedean Place
11. The Cascade from the F₁ Primes to the Zeros
12. The Functions of the Zeros and Why They Stay on the Line
13. A Connecting Operator for F₁, Spec Z and the Archimedean Place
14. An Operator with the Zeros as Eigenvalues
15. Where the Formalisation Stops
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

## 10. The Zeta Function from Spec Z to the Archimedean Place

Sections 5 and 9 treat the finite and archimedean factors separately. This section joins them: one zeta function over all points of Spec Z̄, its properties, and the part each place plays.

### 10.1 One local factor per point

| Point of Spec Z̄ | Local object | Local factor | Role in the model |
| --- | --- | --- | --- |
| Closed point x_p | Residue field F_p, norm p | (1 − p^(−β))^(−1) | Discrete mode, energy log p |
| The point ∞ | Completion R, absolute value | Γ_R(β) = π^(−β/2) Γ(β/2) | Continuum mode, energy −log of the absolute value |

**Definition 9 (completed zeta function of Spec Z̄).** For Re β > 1 put

ζ̄(β) = Γ_R(β) · Π (1 − N(x)^(−β))^(−1) = Γ_R(β) ζ(β) = Λ(β),

where the product runs over the closed points x of Spec Z. The finite product is the Hasse-Weil zeta function of Spec Z (Proposition 9), and Γ_R is the Euler factor at ∞ in Serre's convention.

**Proposition 23 (adelic realization, Tate).** Let Φ be the tensor product over all places v of the local functions φ_v, with φ_p = 1_{Z_p} at each prime and φ_∞(x) = e^(−πx²). For Re β > 1 the global integral of Φ(x) |x|^β over the ideles factors as the product over v of the local integrals of Proposition 20, and equals Λ(β). Φ is its own Fourier transform for the standard additive character, and Poisson summation on the adeles modulo Q gives the continuation of Λ with poles at β = 0 and 1 and the identity Λ(β) = Λ(1 − β). ∎

### 10.2 Properties

**Proposition 24 (the archimedean factor).**

1. Γ_R is meromorphic on C, has no zeros, and has simple poles exactly at β = 0, −2, −4, ….
2. Γ_R is positive and log-convex on (0, ∞), with Γ_R(1) = 1.
3. Γ_R(β) ~ 2/β as β → 0.

*Proof.* These follow from the corresponding properties of Γ: π^(−β/2) is log-linear and nonvanishing, and Γ(β/2) ~ 2/β near 0. ∎

**Proposition 25 (properties of Λ).**

1. **Euler product.** Λ(β) = Γ_R(β) Π (1 − p^(−β))^(−1) for Re β > 1, absolutely convergent.
2. **Poles.** Λ is meromorphic on C, with simple poles only at β = 1 (residue 1) and β = 0 (residue −1).
3. **Functional equation.** Λ(β) = Λ(1 − β).
4. **Nonvanishing.** Λ has no zeros for Re β ≥ 1, and by (3) none for Re β ≤ 0.
5. **The entire function ξ.** ξ(β) = ½ β(β − 1) Λ(β) is entire of order 1, with ξ(β) = ξ(1 − β), ξ(0) = ξ(1) = ½, and the product formula ξ(β) = ½ Π (1 − β/ρ), over the nontrivial zeros ρ of ζ grouped in conjugate pairs.
6. **Symmetry of zeros.** The zero set of ξ is invariant under ρ → 1 − ρ and ρ → ρ̄, and lies in the strip 0 < Re β < 1.

*Proof sketch.* (1) is Proposition 9 with Proposition 24. (2) and (3) are Proposition 21. (4): ζ(1 + it) ≠ 0 and Γ_R has no zeros, and (3) transfers this to Re β ≤ 0. (5) and (6) are Hadamard's factorization together with the real-analyticity ξ(β̄) = conj ξ(β). ∎

### 10.3 How the archimedean place enters

**Proposition 26 (trivial zeros and ζ(0)).** ζ has simple zeros at β = −2, −4, −6, …, no other zeros in Re β ≤ 0, and ζ(0) = −½.

*Proof.* ζ = Λ / Γ_R. At β = −2k with k ≥ 1, Λ is finite and nonzero (Proposition 25), while Γ_R has a simple pole, so ζ has a simple zero. Elsewhere in Re β ≤ 0 neither Λ nor 1/Γ_R vanishes. At β = 0, Λ has residue −1 and Γ_R has residue 2, so ζ(0) = −1/2. ∎

**Proposition 27 (zero counting: the archimedean place gives the mean density).** Let N(T) count the nontrivial zeros with 0 < Im ρ ≤ T, with multiplicity. Then

N(T) = θ(T)/π + 1 + S(T),

where θ(T) = arg Γ_R(1/2 + iT) and S(T) = (1/π) arg ζ(1/2 + iT) by continuous variation, and S(T) = O(log T). Moreover θ(T)/π + 1 = (T / 2π) log(T / 2πe) + 7/8 + O(1/T).

The smooth part of the count comes from Γ_R alone, that is from the place ∞. The fluctuations S(T) come from ζ, that is from the primes. ∎

**Proposition 28 (explicit formula with its archimedean term).** For x > 1 not a prime power, with ψ(x) = Σ log p over prime powers p^k ≤ x,

ψ(x) = x − Σ x^ρ / ρ − log 2π − ½ log(1 − x^(−2)),

where the sum runs over the nontrivial zeros in symmetric order. The term x is the pole at β = 1. The constant is −ζ′(0)/ζ(0) = −log 2π. The last term equals Σ x^(−2k) / (2k) over k ≥ 1, which is the contribution of the trivial zeros −2k, and so it is the footprint of the poles of Γ_R. ∎

**Division of labour between the places.**

| Feature of ζ | Source | Place |
| --- | --- | --- |
| Euler product; prime terms in ψ(x); fluctuations S(T) | Closed points | Finite |
| Pole at β = 1 (the Hagedorn point) and the main term x | Divergence of the Euler product | Finite |
| Trivial zeros at −2, −4, … and the term −½ log(1 − x^(−2)) | Poles of Γ_R | ∞ |
| Mirror pole at β = 0 and ζ(0) = −½ | Pole of Γ_R | ∞ |
| Smooth density (T / 2π) log(T / 2πe) of nontrivial zeros | Phase of Γ_R | ∞ |
| Functional equation β ↔ 1 − β | Poisson summation, Φ self-dual | Both |

**Theorem B (the zeta bridge, sketch).**

1. **Factorization.** Λ is the product of one local factor for each point of Spec Z̄: the Euler factors at the closed points and Γ_R at ∞ (Definition 9, Proposition 23).
2. **Analytic properties.** Λ is meromorphic with simple poles at 0 and 1, satisfies Λ(β) = Λ(1 − β), and has no zeros outside the strip 0 < Re β < 1 (Propositions 24 and 25).
3. **Division of labour.** The archimedean place alone supplies the trivial zeros, the value ζ(0), the mirror pole, the smooth density of zeros and the archimedean term of the explicit formula; the finite places supply the Euler product, the prime terms and the fluctuations (Propositions 26 to 28).
4. **Threshold.** The Hagedorn point β = 1 is the pole of the finite part, and its mirror β = 0 is the pole of the archimedean factor; the reflection β ↔ 1 − β exchanges them.

*Proof sketch.* Each part is the cited proposition. ∎

**Scope.** The section describes how ζ is assembled from its places and which features each place accounts for. It makes no claim about the real parts of the nontrivial zeros.

## 11. The Cascade from the F₁ Primes to the Zeros

This section lists, stage by stage, what happens to a prime as one climbs from the F₁ monoid to Spec Z to the archimedean place, and where the zeros of ζ appear. Each stage names its object, what a prime is there, and what is added.

### 11.1 The stages

| Stage | Object | What a prime is there | Datum added | Where |
| --- | --- | --- | --- | --- |
| S0 | The pointed monoid (Z, ×) modulo ±1, equal to {0} ∪ N^(P) (F₁) | A free generator e_p | Nothing but multiplication | Props 2, 11 |
| S1 | The weighted monoid | A generator of weight w(p) = #F_{1^{p−1}} = p | The scale w | Prop 15(2) |
| S2 | Spec Z, the ring Z | The closed point x_p = (p), residue field F_p | Addition, through the Zech function Z_p | Props 4, 14, 15 |
| S3 | The generic point, the field Q | A free generator of the group Q^× modulo ±1 | Group completion, fraction field | Prop 4(2), Remark in 7.1 |
| S4 | Spec Z̄, the place ∞ | No prime: a single further place | Archimedean absolute value, continuum energy, Γ_R | Props 16 to 20 |
| S5 | Global assembly | An Euler factor at each p, Γ_R at ∞ | The product Λ = Γ_R ζ | Def 9, Prop 23 |
| S6 | Continuation and reflection | Not visible | Poisson summation, β ↔ 1 − β | Props 21, 25 |
| S7 | The zero set of Λ | None of the zeros is a prime | Trivial and nontrivial zeros | Props 26, 27, 32 |

### 11.2 One prime, eight faces

**Proposition 29.** For each prime p the following are in canonical bijection with p:

1. the free generator e_p of the monoid N^(P) ≅ (Z, ×) modulo ±1, minus zero;
2. the atom of Spec of the monoid whose complement is the subset P \ {p} (Proposition 12(3));
3. the closed point x_p = (p) of Spec Z;
4. the normalized valuation v_p of Q;
5. the p-adic absolute value of Q, one of the places of Ostrowski's theorem (Proposition 16);
6. the mode p of the Fock space, with energy ε_p = log p (Definition 2);
7. the Euler factor (1 − p^(−β))^(−1);
8. the finite field F_p with its Zech function Z_p, after a choice of generator.

Moreover the monoid homomorphism e_p ↦ p embeds N^(P) in (Z, ×). By the adjunction of Proposition 10 it corresponds to the surjective ring homomorphism Z[x_q : q ∈ P] → Z with x_q ↦ q, that is, to a closed immersion Spec Z → A^P over Z. ∎

*Proof sketch.* Each item is the cited result. The last statement is Proposition 10 applied to the inclusion of the free monoid; a surjective ring map is a closed immersion. ∎

### 11.3 What the archimedean place does with the primes

**Proposition 30 (the prime lengths are independent).** The numbers log p, for p ∈ P, are linearly independent over Q. Hence e ↦ Σ e_p log p is an injective monoid homomorphism from N^(P) to R, and no relation links the prime energies.

*Proof.* A relation Σ a_p log p = 0 with rational a_p gives, after clearing denominators, a product of prime powers equal to 1, which forces every exponent to be 0 by unique factorization. ∎

**Proposition 31 (what ∞ sees).**

1. **No prime at ∞.** By Ostrowski (Proposition 16), the only place of Q that is not a prime is ∞; there is exactly one, and it is not indexed by any prime.
2. **The primes collapse to one number.** For n ∈ N*, ε_∞(n) = −Σ_p ε_p(n) = −log n. At ∞ the factorization of n appears only through the single real number log n, which is the degree of the finite part of its divisor.
3. **Two pole towers.** The Euler factor at p has simple poles at β = 2πik / log p for k ∈ Z, a vertical lattice of spacing 2π / log p on Re β = 0. The factor Γ_R has simple poles at β = 0, −2, −4, …, a horizontal tower of spacing 2 on the negative real axis. Neither factor has a zero.

*Proof.* (1) is Proposition 16 and (2) is Proposition 17. For (3), 1 − p^(−β) = 0 exactly when β log p ∈ 2πiZ, and the poles of Γ_R are those of Γ(β/2). ∎

The poles of individual local factors are not poles of Λ, apart from β = 0 and 1: for Re β ≤ 1 the Euler product no longer converges, and Λ is defined by continuation.

### 11.4 How the zeros come to be

**Proposition 32 (origin of the zeros).**

1. **No local source.** No local factor has a zero: the Euler factors and Γ_R are zero-free.
2. **Trivial zeros come from ∞.** Since ζ = Λ / Γ_R, each pole of Γ_R at β = −2, −4, … is a simple zero of ζ (Proposition 26).
3. **Nontrivial zeros are global.** They are the zeros of Λ in the open strip 0 < Re β < 1 (Proposition 25). They are not zeros of any local factor, and the region Re β > 1 where the Euler product converges contains none. They exist only after continuation and reflection.
4. **They are infinite in number.** N(T) → ∞ (Proposition 27), with density (1/2π) log(T / 2π) at height T, and by Hardy infinitely many lie on Re β = 1/2.
5. **Symmetry.** The functional equation and real-analyticity make the zero set invariant under ρ → 1 − ρ and ρ → ρ̄, so a zero off the line Re β = 1/2 would come in a set of four. The Riemann hypothesis asserts that no such zero exists; a formal proof was reported and certified in November 2026 (Section 12).

*Proof sketch.* (1) is Proposition 24 and the form of the Euler factor. (2) is Proposition 26. (3) is Proposition 25(4) and (6). (4) is Proposition 27 together with Hardy's theorem on the critical line. (5) is Proposition 25(5) and (6). ∎

The strip 0 ≤ Re β ≤ 1 is the part of the plane that is covered neither by the convergent Euler product (Re β > 1) nor by its reflection (Re β < 0). That is the only place a nontrivial zero can occupy.

### 11.5 Primes and zeros as a dual pair

For each place v let Z_v be its local factor (the Euler factor, or Γ_R at ∞). For a test function h define the local term

W_v(h) = (1/π) · integral over r ∈ R of h(r) Re[ (Z_v′ / Z_v)(1/2 + ir) ] dr.

**Proposition 33 (Weil's explicit formula as a sum over places).** Let h be even, holomorphic in the strip |Im r| ≤ 1/2 + δ, with h(r) = O((1 + |r|)^(−2−δ)), and let g(u) = (1/2π) times the integral of h(r) e^(−iru) over r ∈ R. Then, with ρ = 1/2 + iγ running over the nontrivial zeros with multiplicity,

Σ h(γ) = h(i/2) + h(−i/2) + Σ over all places v of W_v(h),

and explicitly

W_p(h) = −2 (log p) Σ over k ≥ 1 of p^(−k/2) g(k log p),

W_∞(h) = (1/π) · integral of h(r) Re[ (Γ_R′ / Γ_R)(1/2 + ir) ] dr = −g(0) log π + (1/2π) · integral of h(r) Re[ (Γ′/Γ)(1/4 + ir/2) ] dr.

*Proof sketch.* This is Weil's explicit formula for ζ. The finite terms follow from −ζ′/ζ = Σ Λ(n) n^(−β) with von Mangoldt's Λ(n) = log p on prime powers n = p^k, and the formula for W_p follows from (Z_p′ / Z_p)(β) = −log p Σ p^(−kβ). The archimedean term follows from the logarithmic derivative of Γ_R. The terms h(±i/2) are the poles of Λ at β = 1 and 0. ∎

Reading of the formula: each prime power p^k contributes one term at the length k log p, and the zeros are the frequencies γ. The lengths k log p are the prime side, the numbers γ are the zero side, and the archimedean place contributes a smooth term in the place of a sum over primes.

### 11.6 Summary

**Theorem C (the cascade, sketch).**

1. **Primes.** Each prime has eight equivalent faces from a free generator of the F₁ monoid to a closed point of Spec Z, a valuation, a Fock mode, an Euler factor and a finite field (Proposition 29).
2. **From F₁ to Spec Z.** The weight w(p) = p and the Zech functions Z_p are the data that turn the free monoid into the ring Z; the embedding is a closed immersion Spec Z → A^P (Propositions 15 and 29).
3. **At ∞.** The archimedean place has no prime. It sees each integer only through log n, it is the single non-ultrametric place, and it contributes the factor Γ_R (Proposition 31).
4. **Zeros.** The trivial zeros come from the poles of Γ_R at ∞, and the nontrivial zeros are global, existing only in the strip left uncovered by the Euler product and its reflection (Proposition 32).
5. **Duality.** The zeros and the prime lengths are linked by Weil's formula, with one local term per place (Proposition 33).

*Proof sketch.* Each part is the cited proposition. ∎

**Scope.** This section enumerates how the primes and the zeros are related through the places. It does not locate the zeros, and it does not construct an operator whose spectrum is the zero set.

## 12. The Functions of the Zeros and Why They Stay on the Line

**Status as of 7 December 2026.** Earlier sections were written before this check and describe the Riemann hypothesis as open. Sources dated 20 to 29 November 2026 report that L. Alpöge, working with Claude, released a Lean formal proof on 20 November 2026, and that the Lean FRO and Mathlib communities certified on 21 November that the proved theorem is Mathlib's own statement of the Riemann hypothesis and that Lean's kernel and independent checkers accept the proof. The original natural-language account is reported to run past 250,000 pages, so human understanding of the proof is still being built. This section records what the zeros do and the structure of the confinement argument as reported. It cites the proof and does not reproduce it.

### 12.1 The functions of the zeros

| # | Function of the zeros | Formula or statement | Status |
| --- | --- | --- | --- |
| 1 | They are the frequencies of the explicit formula | ψ(x) = x − Σ x^ρ / ρ − log 2π − ½ log(1 − x^(−2)) (Proposition 28) | Standard |
| 2 | They determine the completed function | ξ(β) = ½ Π (1 − β/ρ) (Proposition 25) | Standard |
| 3 | They fix the fluctuation of the zero count about its smooth part | N(T) = θ(T)/π + 1 + S(T) (Proposition 27) | Standard |
| 4 | They set the error term in prime counting | π(x) = Li(x) + O(√x log x) | Equivalent to RH |
| 5 | They control the Möbius sums | M(x) = O(x^(1/2+ε)) for every ε > 0 | Equivalent to RH |
| 6 | They control the divisor function | σ(n) ≤ H_n + exp(H_n) log H_n for n ≥ 1, equality only at n = 1 (Lagarias) | Equivalent to RH |
| 7 | They bound gaps between primes | p_{n+1} − p_n = O(√p_n log p_n) (Cramér) | Consequence of RH |
| 8 | They fix the de Bruijn-Newman constant | Λ = 0, using the lower bound Λ ≥ 0 | Consequence of RH |
| 9 | They exclude the line Re β = 1 | No zero on Re β = 1, which is equivalent to the prime number theorem (Wiener) | Standard |

In the model's dictionary, a zero ρ = 1/2 + iγ contributes the term x^ρ / ρ, whose size is √x and whose phase is γ log x, an oscillation in dilation time log x. The zeros are the frequencies on the zero side of the duality in Proposition 33, and the prime lengths k log p are the lengths on the prime side.

### 12.2 Why the zeros cannot leave the line

**Proposition 34 (confinement, as reported).**

1. **The strip.** Every nontrivial zero lies in 0 < Re β < 1 (Proposition 25).
2. **The reflection.** The map ρ → 1 − ρ̄ is a symmetry of the zero set, by the functional equation and real-analyticity, and its fixed set is exactly the line Re β = 1/2. A zero with Re ρ < 1/2 therefore gives a zero with Re ρ > 1/2, so it suffices to exclude zeros to the right of the line.
3. **Nonvanishing to the right.** The reported theorem is that ζ(β) ≠ 0 for Re β > 1/2. It is the case of the trivial character of the statement that L(β, χ) ≠ 0 for Re β > 1/2 for every Dirichlet character χ, with a pole at β = 1 only for the principal character.
4. **Conclusion.** Combining (1) to (3), every nontrivial zero has Re ρ = 1/2.

*Proof sketch of (3), as reported.*

1. **Why a right-hand zero would be visible.** A zero with Re ρ = σ > 1/2 contributes a term of size x^σ to ψ(x) − x in the explicit formula, which exceeds x^(1/2+ε) once ε < σ − 1/2.
2. **The arithmetic estimate.** The argument proves a one-sided upper bound of order x^(1/2+ε) for a smoothed sum over prime powers weighted by the von Mangoldt function, after subtracting the main term. For every ε > 0, the bound holds on intervals [Y, Y^(3/2)] with arbitrarily large Y.
3. **From the bound to the zeros.** A localized form of Landau's oscillation theorem, applied to the Mellin transform of the centered sum, excludes zeros to the right of the critical line.
4. **Inputs to the estimate.** A mean-slope bound related to Bost's slope inequality; the Ferrero-Washington theorem from Iwasawa theory, used to bound the Galois cohomology groups that control loss of divisibility; and chains of theta lifts that play the role of the multiplicity in Stepanov's method over function fields. J. Keating compares the strategy to Chebyshev's use of binomial coefficients to bound products of primes. ∎

In the model, the confinement says the zero side of Proposition 33 is a genuine real spectrum: every γ is real, so every zero contributes a pure oscillation of constant relative amplitude √x. This does not by itself produce a natural self-adjoint operator from the arithmetic of Spec Z̄; that construction, the Hilbert-Pólya program, is a separate question.

### 12.3 What changes in this document

1. Proposition 32(5) now records a proved statement: no zero lies off the line.
2. The proportion statements (Hardy, Selberg, Levinson, Conrey) and the numerical verification up to height 3 × 10^12 (Platt and Trudgian) are superseded as evidence, and they remain valid as history.
3. Items 4 to 8 in the table of 12.1 are now theorems rather than conditional consequences.
4. The case of other number fields is not covered. The extended Riemann hypothesis for the Dedekind zeta functions of arbitrary number fields is reported to remain open, so nothing here extends from Spec Z to Spec of a ring of integers of another field.

**Theorem D (functions and confinement, sketch).**

1. **Functions.** The zeros are the frequencies of the explicit formula, determine ξ by its product formula, set the fluctuation of the zero count, and fix the error terms of prime counting, the Möbius and divisor sums, the prime gaps and the de Bruijn-Newman constant.
2. **Reflection.** The zero set is symmetric under ρ → 1 − ρ̄, whose fixed set is the line Re β = 1/2.
3. **Confinement.** By the reported formal proof, ζ has no zeros with Re β > 1/2, and the reflection excludes Re β < 1/2.
4. **Limits.** The proof is certified formally and its natural-language exposition is in progress; it does not extend to arbitrary number fields; and it does not by itself supply a natural operator with the zeros as spectrum.

*Proof sketch.* Parts (1) and (2) are Propositions 25, 27, 28 and 33 together with the equivalences in 12.1. Part (3) is Proposition 34. Part (4) is the status note above. ∎

**Scope.** This section cites a reported and formally certified result. It does not reproduce the proof and does not claim to have verified it independently.

## 13. A Connecting Operator for F₁, Spec Z and the Archimedean Place

Sections 7 to 11 relate the three levels by dictionaries. This section gives operators that act on all three and states what they do and do not do. The zeros are not shown to be eigenvalues of a self-adjoint operator built here. They appear as absorption lines: frequencies of the dilation generator at which a specific global vector has no spectral weight.

### 13.1 The operators, level by level

| Level | Operator | Space | Action | Spectrum |
| --- | --- | --- | --- | --- |
| F₁ | H_mult | ℓ²(N*) | e_n ↦ (log n) e_n | {log n}, simple (Proposition 3) |
| Spec Z | H_λ = H_mult − λ(S + S†) | ℓ²(N*) | Definition 3 | Within 2λ of log k (Proposition 7) |
| Archimedean | D = −i(x d/dx + ½) | L²(R_{>0}, dx) | Generator of dilations | R, simple, absolutely continuous |
| Archimedean | E_∞ = multiplication by −log x | L²(R_{>0}, dx) | Energy at ∞ | R, absolutely continuous |
| Connecting | K = H_mult ⊗ D, W = e^(iK) | ℓ²(N*) ⊗ L²(R_{>0}, dx) | Controlled dilation | See Proposition 36 |
| Total energy | 𝔈 = H_mult ⊗ 1 + 1 ⊗ E_∞ | Same | Sum of finite and archimedean energies | R, absolutely continuous |
| Reflection | F, the Fourier transform | L²(R) | Fourier duality | F D F† = −D |

The pair (E_∞, D) is canonically conjugate: in the coordinate u = log x, E_∞ is multiplication by −u and D is −i d/du.

### 13.2 The three links

**Definition 10 (controlled dilation).** For λ > 0 let (U_λ f)(x) = λ^(1/2) f(λx) on L²(R_{>0}, dx). Each U_λ is unitary, U_λ U_μ = U_{λμ}, and U_{e^s} = e^(isD). Define

W = Σ over n ≥ 1 of (e_n e_n†) ⊗ U_n = e^(iK), K = H_mult ⊗ D.

**Proposition 35 (F₁ acts on ∞ by dilations).**

1. n ↦ U_n is a unitary representation of the monoid (N*, ×), and on the generators e_p it gives U_p.
2. W is unitary and W(e_n ⊗ f) = e_n ⊗ U_n f.
3. U_n = e^(i(log n)D), so the action factors through the weight w(p) = p of Proposition 15: the weight is exactly what lets the F₁ primes act on the archimedean mode.

*Proof.* (1) is U_λ U_μ = U_{λμ}. (2) and (3) follow from the functional calculus for the commuting self-adjoint operators H_mult ⊗ 1 and 1 ⊗ D. ∎

**Proposition 36 (total energy and the zero-energy fibre).**

1. U_λ† E_∞ U_λ = E_∞ + log λ.
2. 𝔈 = W† (1 ⊗ E_∞) W.
3. 𝔈 is self-adjoint with spectrum R, purely absolutely continuous, of infinite multiplicity.
4. The generalized zero-energy vectors are e_n ⊗ δ at the point x = n, one for each n ∈ N*. They are labelled by the effective divisors of Spec Z, and the condition 𝔈 = 0 is the additive form of the product formula (Proposition 17).

*Proof sketch.* (1): (U_λ f)(x) = λ^(1/2) f(λx), and conjugating multiplication by −log x gives −log x + log λ. (2): on e_n ⊗ f the right side is e_n ⊗ U_n† E_∞ U_n f = e_n ⊗ (E_∞ + log n) f. (3): by (2), 𝔈 is unitarily equivalent to 1 ⊗ E_∞, a direct sum of countably many copies of multiplication by a real variable. (4): W† sends e_n ⊗ δ at x = 1 to a multiple of e_n ⊗ δ at x = n. ∎

**Proposition 37 (reflection).** Let F be the Fourier transform with the standard additive characters, e^(−2πix) at ∞ and the character trivial on Z_p at each prime p.

1. F φ_∞ = φ_∞ for φ_∞(x) = e^(−πx²), and F 1_{Z_p} = 1_{Z_p} for Haar measure with vol(Z_p) = 1.
2. At ∞, F U_λ = U_{1/λ} F on L²(R), so F D F† = −D.
3. Poisson summation holds on the adeles: Σ over ξ ∈ Q of f(ξ) equals the sum of the Fourier transform over ξ ∈ Q, for f in the Schwartz-Bruhat space. It yields Λ(β) = Λ(1 − β).

*Proof sketch.* (1) is the self-duality of the Gaussian and of the indicator of Z_p. (2): F(U_λ f)(ξ) = λ^(−1/2) (Ff)(ξ/λ). (3) is Tate's thesis, Proposition 21. ∎

The additive structure of Z enters here and nowhere else in this section: Poisson summation over Q is the statement that the additive pole is dual to itself. Without it the F₁ data alone would not give the functional equation.

### 13.3 The global vector and the zeros

**Definition 11 (the global vector).** In the coordinate u = log x let

Ψ̃(u) = e^(u/2) Σ over n ≥ 1 of n^(−1/2) (U_n φ_∞)(e^u) = e^(u/2) Σ over n ≥ 1 of exp(−πn² e^(2u)),

Φ(u) = (∂_u² − ¼) Ψ̃(u) = Σ over n ≥ 1 of (4π² n⁴ e^(9u/2) − 6π n² e^(5u/2)) exp(−πn² e^(2u)).

The sum runs over the F₁ monoid N*, and each term is the dilated archimedean Gaussian.

**Proposition 38 (ξ as the Laplace transform of the global vector).**

1. For Re β > 1, Λ(β) = 2 times the integral over u ∈ R of Ψ̃(u) e^((β − 1/2)u) du.
2. For all β, ξ(β) = the integral over u ∈ R of Φ(u) e^((β − 1/2)u) du, and Φ decays doubly exponentially at both ends.
3. Φ(−u) = Φ(u) if and only if ξ(β) = ξ(1 − β); the evenness of Φ is Jacobi's identity θ(1/y) = √y θ(y), that is, Poisson summation.
4. At β = 1/2 + it, Ξ(t) = ξ(1/2 + it) equals the integral of Φ(u) e^(itu) du, which is 2 times the integral over u ≥ 0 of Φ(u) cos(tu) du.

*Proof sketch.* (1): each term is a Gamma integral after the substitution y = e^(2u), giving Λ(β) = ∫ Ψ(y) y^(β/2) dy / y with Ψ(y) = Σ exp(−πn² y). (2): integrating by parts multiplies the transform by (β − 1/2)² − 1/4 = β(β − 1), which turns Λ / 2 into ξ; both sides are entire, so the identity holds for all β. (3) and (4) follow from (2) and Proposition 37(3). ∎

**Proposition 39 (the zeros as absorption lines).** Let D_u = −i d/du on L²(R, du), whose generalized eigenfunctions are e^(itu) with eigenvalue t. The nontrivial zeros of ζ are the numbers ρ = 1/2 + iγ for which Ξ(γ) = 0, and:

1. Ξ(t) is the spectral amplitude of Φ at the point t of the spectrum of D_u.
2. Ξ is real on the real axis and even, so the zeros come in pairs ±γ.
3. By the confinement of Proposition 34, every zero of Ξ is real: every zero is a point of the spectrum of D_u at which Φ has no spectral weight.

*Proof.* (1) and (2) are Proposition 38(3) and (4), since Φ is real and even. (3) is Proposition 34. ∎

### 13.4 What the operator does and does not give

1. **Eigenvalues versus absorption.** The zeros are not eigenvalues of H_λ, K or 𝔈. They are the real points where the spectral density of one vector, Φ, vanishes. An operator whose eigenvalues are the γ, built from the arithmetic, is not constructed in this section; Section 14 constructs one.
2. **Division of roles.** The F₁ monoid supplies the sum over n and the dilations U_n, the additive structure of Z supplies the Poisson summation that makes Φ even, and the archimedean place supplies the Gaussian and the dilation variable.
3. **Related frameworks.** The scaling action on the adele class space and its trace formula (Connes) and the dilation Hamiltonian ½(xp + px) (Berry-Keating) are the established frameworks in which zeros are realized spectrally. This section uses their ingredients and does not reproduce their constructions.
4. **Other fields.** Nothing here extends beyond Q.

**Theorem E (the connecting operator, sketch).**

1. **Operators.** Each level carries an operator: H_mult on the F₁ monoid, H_λ on Spec Z, and the pair (E_∞, D) at ∞ (13.1).
2. **Links.** The controlled dilation W = e^(i H_mult ⊗ D) lets the F₁ monoid act on the archimedean mode through the weight, and it conjugates the archimedean energy into the total energy 𝔈 = H_mult ⊗ 1 + 1 ⊗ E_∞, whose zero-energy fibre is the set of divisors (Propositions 35 and 36). Fourier duality reverses the dilation generator, F D F† = −D (Proposition 37).
3. **Zeros.** ξ is the Laplace transform of the global vector Φ, an even function built from the dilated Gaussians over N*, and the zeros are the real frequencies at which Φ has no spectral weight with respect to D_u (Propositions 38 and 39).
4. **Limits.** There is no claim of an operator with the zeros as eigenvalues, and no extension beyond Q.

*Proof sketch.* Each part is the cited proposition. ∎

**Scope.** This section defines operators and proves identities about them. It does not claim a new construction of a Hilbert-Pólya operator.

## 14. An Operator with the Zeros as Eigenvalues

Because every zero is real (Proposition 34), an operator with the zeros as eigenvalues exists trivially. This section gives two constructions and says exactly what each uses. Construction A is the trivial one. Construction B defines its Hilbert space and its inner product from the places alone (the primes, Γ_R and the two poles) and uses the explicit formula and Weil's positivity criterion to identify its eigenvalues with the zeros. The positivity is the Riemann hypothesis, so Construction B depends on the cited formal proof.

### 14.1 What would count as a construction

1. **R1, built from the places.** The Hilbert space and operator are defined from H_mult, D, Γ_R and the primes, without listing the zeros.
2. **R2, self-adjoint.** The operator is self-adjoint on a Hilbert space.
3. **R3, eigenvalues are the zeros.** The eigenvalues are exactly the γ.
4. **R4, natural.** The operator is compatible with the reflection ρ → 1 − ρ̄ and is the dilation generator of Section 13.

Construction A satisfies R2 to R4 and not R1. Construction B satisfies all four, with the caveats in 14.4.

### 14.2 Construction A: the diagonal operator

**Definition 12.** Let 𝒵 be the multiset of the real numbers γ with ρ = 1/2 + iγ a nontrivial zero, each counted with its multiplicity. Let H_ζ act on ℓ²(𝒵) by (H_ζ a)_k = γ_k a_k, on the domain where Σ γ_k² |a_k|² is finite.

**Proposition 40.**

1. H_ζ is self-adjoint with pure point spectrum, and its eigenvalues are exactly the γ, each with its multiplicity.
2. 0 is not an eigenvalue, since ζ(1/2) ≠ 0, and H_ζ^(−2) is trace class because Σ γ_k^(−2) converges. Moreover Ξ(t) = Ξ(0) det(1 − t² H_ζ^(−2)).
3. The unitary J that exchanges the entries γ and −γ satisfies J H_ζ J† = −H_ζ.

*Proof sketch.* (1) is the spectral theorem for a diagonal operator with real entries. (2): N(T) ~ (T / 2π) log T gives Σ γ_k^(−2) < ∞, and Ξ is even and entire of order 1, so as a function of t² it has order 1/2 and Hadamard's product gives Ξ(t) = Ξ(0) Π (1 − t² / γ²) over the positive γ with multiplicity. (3) holds because the zero set is symmetric under γ → −γ. ∎

The determinant identity makes Ξ the characteristic determinant of H_ζ, and it determines the multiset of |γ|, so H_ζ is unique up to unitary equivalence among operators with symmetric spectrum. Construction A does not satisfy R1, because it begins from the list of zeros.

### 14.3 Construction B: the Weil operator

**Definition 13 (the arithmetic form).** Let 𝒯 be the space of smooth compactly supported functions F on R, in the coordinate u = log x. Put F̃(r) = the integral of F(u) e^(−iru) du, so that F̃ is entire. Let h_F(r) = F̃(r) times the complex conjugate of F̃(r̄), which is entire and equals |F̃(r)|² for real r, and let g_F(u) = (1/2π) times the integral of h_F(r) e^(−iru) dr. For each place v let W_v(h) = (1/π) times the integral of h(r) Re[(Z_v′ / Z_v)(1/2 + ir)] dr, as in Section 11.5. Define

P(F) = h_F(i/2) + h_F(−i/2) + W_∞(h_F) + Σ over primes p of W_p(h_F).

Explicitly W_p(h) = −(log p) Σ over k ≥ 1 of p^(−k/2) [g(k log p) + g(−k log p)], and W_∞(h) = −g(0) log π + (1/2π) times the integral of h(r) Re[(Γ′/Γ)(1/4 + ir/2)] dr. Nothing in P refers to the zeros: it is built from the primes, from Γ_R and from the two poles of Λ.

**Proposition 41 (Weil's explicit formula).** For F in 𝒯, P(F) = Σ over the nontrivial zeros ρ = 1/2 + iγ, with multiplicity, of h_F(γ). ∎

This is Proposition 33 for a general test function. The odd part of h contributes zero to both sides, since the zero set is symmetric under γ → −γ.

**Proposition 42 (positivity).** For F in 𝒯, P(F) = Σ over the distinct zeros of m_k |F̃(γ_k)|², where m_k is the multiplicity. Hence P(F) ≥ 0, and P(F) = 0 only for F = 0.

*Proof sketch.* All γ are real (Proposition 34), so h_F(γ_k) = |F̃(γ_k)|² ≥ 0. Weil's criterion says that the nonnegativity of P on 𝒯 is equivalent to the Riemann hypothesis, so this positivity is exactly the confinement result. If P(F) = 0 then F̃ vanishes at every zero. A nonzero entire function of exponential type has at most linearly many zeros up to height T, while the distinct zeros are superlinear in number (a positive proportion of N(T) ~ (T / 2π) log T), so F̃ = 0. ∎

**Definition 14 (the Weil space and the operator).** Let ℋ_W be the completion of 𝒯 in the norm ‖F‖_W = P(F)^(1/2). Let T = −i d/du, defined on 𝒯, which is invariant under T.

**Proposition 43 (identification with the zeros).** Let ι(F) = (F̃(γ_k))_k, taken over the distinct zeros and weighted by m_k. Then:

1. ι extends to a unitary map from ℋ_W onto ℓ²(𝒵′, m), where 𝒵′ is the set of distinct zeros with weights m_k.
2. ι(TF) = (γ_k F̃(γ_k))_k, so T is symmetric on 𝒯 and extends to the self-adjoint operator ι† M_γ ι, where M_γ is multiplication by γ.
3. This operator has pure point spectrum, and its eigenvalues are exactly the distinct zeros γ_k, each simple. The eigenvector for γ_k represents the bounded functional F ↦ F̃(γ_k).

*Proof sketch.* (1): ι is isometric by Proposition 42. For density, if a ∈ ℓ²(𝒵′, m) is orthogonal to the range, then the measure Σ m_k conj(a_k) δ at γ_k annihilates every F̃. It is tempered, since the zeros are polynomially many, and its Fourier transform vanishes on 𝒯, so the measure is zero and a = 0. (2): (TF)~(r) = r F̃(r), because ∫ F′ e^(−iru) du = ir F̃(r). (3) follows from (1) and (2). ∎

**Proposition 44 (the places set the inner product).** The inner product on ℋ_W is the polarization of P, so it is determined by one pole term, one archimedean term W_∞ and one term W_p for each prime p, where W_p involves the lengths k log p. The generator is the dilation generator D_u of Section 13, now acting on a space whose geometry is set by the places.

In Section 13 the primes entered through the operator W. Here they enter through the inner product, and the operator is the same dilation generator.

**Proposition 45 (reflection).** Let (RF)(u) = F(−u). Then P(RF) = P(F) and T R = −R T. So R is a unitary involution on ℋ_W with R T R† = −T, which realizes the reflection ρ → 1 − ρ̄.

*Proof.* h_{RF}(r) = h_F(−r), and the zero set is symmetric under γ → −γ, so Proposition 42 gives P(RF) = P(F). The anticommutation is the chain rule. ∎

### 14.4 What is and is not established

1. **The positivity is the proof.** That P is nonnegative is Weil's criterion, equivalent to the Riemann hypothesis. Construction B is therefore available because of the cited formal proof, and it does not give an independent derivation of that positivity.
2. **Identification uses the explicit formula.** The match between the places side and the zeros side is Weil's explicit formula, a standard theorem.
3. **Multiplicity.** In ℋ_W each distinct zero is a simple eigenvalue and the multiplicity m_k appears as a weight in the norm. Whether the zeros are simple is not established in the sources checked, which report only that a proportion of at least 0.6725 are simple and on the line.
4. **Self-adjointness.** The operator is defined as the transported multiplication operator, which extends T on 𝒯. Essential self-adjointness of T on 𝒯 itself is not shown.
5. **Relation to known work.** Using Weil positivity to define a Hilbert space whose dilation spectrum is the zero set is the idea behind Connes's spectral realization. The packaging here is in the notation of this document, and no new construction is claimed beyond it.
6. **Other fields.** Nothing here extends beyond Q.

**Theorem F (an operator with the zeros as eigenvalues, sketch).**

1. **Trivial realization.** The diagonal operator H_ζ on ℓ²(𝒵) has the zeros as eigenvalues with multiplicity, and Ξ is its characteristic determinant (Proposition 40).
2. **Realization from the places.** The form P, defined from the primes, Γ_R and the poles, is positive definite on 𝒯 (Proposition 42). Its completion ℋ_W is unitarily equivalent to ℓ²(𝒵′, m), and the dilation generator T = −i d/du becomes multiplication by γ, whose eigenvalues are exactly the distinct zeros (Proposition 43).
3. **Naturality.** The inner product is set by the places (Proposition 44), and the reflection R conjugates T to −T (Proposition 45).
4. **Limits.** The positivity is Weil's criterion and rests on the cited proof; multiplicities, essential self-adjointness and any extension beyond Q are not addressed.

*Proof sketch.* Each part is the cited proposition. ∎

**Scope.** This section constructs an operator and proves identities about it, relying on the cited proof of the Riemann hypothesis and on Weil's explicit formula. It does not reproduce or independently verify that proof.

## 15. Where the Formalisation Stops

The object reached is Spec Z: its closed points carry the qubit chain, its effective divisors carry the Fock space, its norm carries the energy, and its Hasse-Weil zeta function is the partition function. Three things lie beyond it:

1. **The adele class space.** Section 9 adds the place at infinity as a separate mode. What lies beyond it is Connes's trace formula on the adele class space, which ties the finite and archimedean modes into a single spectral problem; it is not addressed here.
2. **The spectral operator.** Once the zeros are known to lie on the line, a self-adjoint operator with spectrum equal to the set of γ exists trivially; Section 14 constructs such an operator from the places, using Weil positivity. What is not addressed is a derivation of that positivity that does not pass through the cited formal proof, and essential self-adjointness of the dilation generator on the arithmetic domain.
3. **Entanglement.** An entanglement entropy across the prime-mode tensor factors for a specified initial state has not been defined; Section 5 uses microcanonical entropy only.

This document does not itself prove the Riemann hypothesis. Section 12 cites the formal proof reported in November 2026 and does not reproduce it, and statements for number fields other than Q remain open.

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
| Def 9, Prop 23 | Completed zeta function over all points of Spec Z̄; Tate's adelic realization | Model, Standard |
| Prop 24, 25 | Properties of Γ_R and of Λ | Standard |
| Prop 26 | Trivial zeros and ζ(0) = −½ from the poles of Γ_R | Elementary |
| Prop 27 | Zero counting: smooth density from Γ_R, fluctuations from primes | Standard |
| Prop 28 | Explicit formula with its archimedean term | Standard |
| Theorem B (Section 10) | The zeta bridge from Spec Z to the archimedean place | Sketch |
| Prop 29 | One prime, eight faces; Spec Z as a closed immersion in A^P | Standard, Model |
| Prop 30 | The prime lengths log p are linearly independent over Q | Elementary |
| Prop 31 | What ∞ sees: no prime, one number log n, two pole towers | Elementary |
| Prop 32 | Origin of the trivial and nontrivial zeros | Standard |
| Prop 33 | Weil's explicit formula as a sum of local terms, one per place | Standard |
| Theorem C (Section 11) | The cascade from the F₁ primes to the zeros | Sketch |
| Table 12.1 | Nine functions of the zeros | Standard, Equivalent to RH, Consequence |
| Prop 34 | Confinement of the zeros to the line, with the reported mechanism | Reported (formal proof, November 2026) |
| Theorem D (Section 12) | Functions and confinement | Sketch |
| Def 10, Prop 35 | Controlled dilation W; the F₁ monoid acts on the archimedean mode | Elementary |
| Prop 36 | 𝔈 = W†(1 ⊗ E_∞)W; spectrum; zero-energy fibre = divisors | Elementary |
| Prop 37 | Fourier reflection F D F† = −D; Poisson summation | Standard |
| Def 11, Prop 38 | Global vector Φ; ξ as its Laplace transform | Standard (Riemann, Titchmarsh) |
| Prop 39 | Zeros as absorption lines of D_u | Elementary, uses Prop 34 |
| Theorem E (Section 13) | The connecting operator | Sketch |
| Def 12, Prop 40 | Diagonal operator H_ζ; characteristic determinant Ξ(t) = Ξ(0) det(1 − t² H_ζ^(−2)) | Elementary, Standard |
| Def 13, Prop 41 | Arithmetic form P from the places; Weil's explicit formula | Model, Standard |
| Prop 42 | Positivity of P, Weil's criterion | Reported (uses Prop 34) |
| Def 14, Prop 43 | Weil space ℋ_W; unitary equivalence with ℓ² of the zeros | Elementary (sketch) |
| Prop 44, 45 | Places set the inner product; reflection R | Elementary |
| Theorem F (Section 14) | An operator with the zeros as eigenvalues | Sketch |

## Appendix B. Glossary

- **Closed point x_p:** the prime ideal (p) of Z, with residue field F_p; the mode of prime p.
- **Effective divisor D_n:** the closed subscheme cut out by nZ; the basis vector e_n.
- **Energy ε_v:** the local energy at place v; ε_p(x) = v_p(x) log p and ε_∞(x) = −log |x|.
- **F_{1^n}:** the pointed cyclic monoid {0} ∪ μ_n.
- **Tension:** the failure of the divisor map to be additive; formally the ultrametric inequality (finite places) and the log 2 defect (archimedean place).
- **Threshold β_c = 1:** the pole of ζ, where the partition function diverges.
- **Zech logarithm:** the function Z with 1 + g^i = g^(Z(i)), which encodes addition in a finite field.
- **Γ_R:** the archimedean Euler factor π^(−β/2) Γ(β/2), the local zeta factor at ∞.
- **Λ and ξ:** Λ = Γ_R ζ is the completed zeta function; ξ = ½ β(β − 1) Λ is the entire function whose zeros are the nontrivial zeros of ζ.
- **θ(T):** the Riemann-Siegel theta function, the phase of Γ_R on the line Re β = 1/2.
- **Local term W_v:** the contribution of place v to the explicit formula, the integral of the test function against the real part of the logarithmic derivative of the local factor on the line Re β = 1/2.
- **Atom of Spec of a monoid:** a minimal nonzero prime ideal; for (Z, ×) these correspond to the primes.
- **Reflection ρ → 1 − ρ̄:** the symmetry of the zero set whose fixed set is the critical line.
- **Critical line:** the line Re β = 1/2.
- **Controlled dilation W:** the unitary e^(i H_mult ⊗ D) that dilates the archimedean mode by n when the finite register is in the state e_n.
- **Total energy 𝔈:** the sum of finite and archimedean energies; its zero-energy fibre is the set of divisors.
- **Global vector Φ:** the even function whose Laplace transform is ξ, built from dilated Gaussians over N*.
- **Absorption line:** a frequency of the dilation generator at which the global vector has no spectral weight; the zeros of ξ.
- **Weil space ℋ_W:** the completion of the test functions under the form P defined from the places; the dilation generator on it has the zeros as eigenvalues.
- **Characteristic determinant:** Ξ(t) = Ξ(0) det(1 − t² H_ζ^(−2)), the Fredholm determinant of the inverse square of the zero operator.
