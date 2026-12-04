import Mathlib

namespace GoldbachP3




/-- `Ω_z(m)` = number of prime divisors of `m` that exceed `z`, counted with multiplicity.

For `m = 0` this is declared to be `0`; the paper never applies it to `0`. -/
noncomputable def OmegaZ (z m : ℕ) : ℕ :=
  ∑ p ∈ m.primeFactors, if z < p then m.factorization p else 0

/-- `P⁻(m) > z`: every prime factor of `m` exceeds `z`. -/
def IsRough (z m : ℕ) : Prop :=
  ∀ p ∈ m.primeFactors, z < p

/-! ### A list inequality -/

/-- If every entry of a list of naturals is at least `c`, the product is at least
`c ^ (length)`. -/
theorem pow_length_le_prod {c : ℕ} :
    ∀ l : List ℕ, (∀ p ∈ l, c ≤ p) → c ^ l.length ≤ l.prod
  | [], _ => by simp
  | a :: t, h => by
    have ha : c ≤ a := h a List.mem_cons_self
    have ht : ∀ p ∈ t, c ≤ p := fun p hp => h p (List.mem_cons_of_mem a hp)
    have ih : c ^ t.length ≤ t.prod := pow_length_le_prod t ht
    rw [List.length_cons, List.prod_cons, pow_succ]
    calc c ^ t.length * c ≤ t.prod * c := Nat.mul_le_mul_right c ih
      _ = c * t.prod := Nat.mul_comm _ _
      _ ≤ a * t.prod := Nat.mul_le_mul_right t.prod ha

/-! ### F1: `Ω ≤ 4` -/

/-- Every factor in the factorization of `m` exceeds `z`, when `P⁻(m) > z`. -/
theorem le_of_mem_primeFactorsList {z m p : ℕ} (h : IsRough z m) (hm : m ≠ 0)
    (hp : p ∈ m.primeFactorsList) : z + 1 ≤ p := by
  obtain ⟨hprime, hdvd⟩ := (Nat.mem_primeFactorsList hm).mp hp
  have hmem : p ∈ m.primeFactors :=
    (Nat.mem_primeFactors).mpr ⟨hprime, hdvd, hm⟩
  have := h p hmem
  omega

/-- If every prime factor of `m` exceeds `z` and `m ≠ 0`, then
`m ≥ (z+1)^{Ω(m)}`, where `Ω(m)` is the number of prime factors with multiplicity. -/
theorem pow_cardFactors_le_of_rough {z m : ℕ} (h : IsRough z m) (hm : m ≠ 0) :
    (z + 1) ^ m.primeFactorsList.length ≤ m := by
  have hprod : m.primeFactorsList.prod = m := Nat.prod_primeFactorsList hm
  have := pow_length_le_prod m.primeFactorsList
    (fun p hp => le_of_mem_primeFactorsList h hm hp)
  omega

/-- **F1.** If `P⁻(m) > z` and `m < (z+1)^5`, then `Ω(m) ≤ 4`. -/
theorem cardFactors_le_four_of_rough {z m : ℕ} (h : IsRough z m) (hm : m ≠ 0)
    (hlt : m < (z + 1) ^ 5) : m.primeFactorsList.length ≤ 4 := by
  by_contra hcon
  push Not at hcon
  have h5 : (z + 1) ^ 5 ≤ (z + 1) ^ m.primeFactorsList.length :=
    Nat.pow_le_pow_right (by omega) hcon
  have := pow_cardFactors_le_of_rough h hm
  omega






open Finset

/-- The graph map `a ↦ (a, a⁻¹ c)` is injective. -/
theorem unitPairs_inj (p : ℕ) [Fact p.Prime] (c : ZMod p) :
    Function.Injective (fun a : ZMod p => (a, a⁻¹ * c)) := by
  intro a b hab
  simpa using congrArg Prod.fst hab

/-- Every unit pair `(a, b)` with `a·b = c` is of the form `(a, a⁻¹c)`. -/
theorem unitPairs_eq_image (p : ℕ) [Fact p.Prime] {c : ZMod p} (hc : c ≠ 0) :
    (univ.filter (fun x : ZMod p × ZMod p =>
        x.1 ≠ 0 ∧ x.2 ≠ 0 ∧ x.1 * x.2 = c))
      = (univ.filter (fun a : ZMod p => a ≠ 0)).image (fun a => (a, a⁻¹ * c)) := by
  classical
  ext x
  simp only [mem_filter, mem_univ, true_and, mem_image]
  constructor
  · rintro ⟨h1, h2, h3⟩
    have hx2 : x.2 = x.1⁻¹ * c := by
      rw [← h3, inv_mul_cancel_left₀ h1]
    exact ⟨x.1, h1, by rw [← hx2]⟩
  · rintro ⟨a, ha, rfl⟩
    have hainv : a⁻¹ ≠ 0 := inv_ne_zero ha
    refine ⟨ha, mul_ne_zero hainv hc, ?_⟩
    show a * (a⁻¹ * c) = c
    calc a * (a⁻¹ * c) = (a * a⁻¹) * c := (mul_assoc _ _ _).symm
      _ = 1 * c := by rw [mul_inv_cancel₀ ha]
      _ = c := one_mul c

/-- The units of `ℤ/p` number `p − 1`. -/
theorem card_units_zmod (p : ℕ) [Fact p.Prime] :
    (univ.filter (fun a : ZMod p => a ≠ 0)).card = p - 1 := by
  classical
  have h : (univ.filter (fun a : ZMod p => a ≠ 0)) = univ.erase 0 := by
    ext a
    simp
  rw [h, Finset.card_erase_of_mem (Finset.mem_univ 0), Finset.card_univ, ZMod.card]

/-- For a prime `p`, the number of pairs `(a, b)` of units of `ℤ/p` with `a·b = c`
is `p − 1`, for every `c ≠ 0`.

This is `g(p) = 1/(p − 1)` in the paper, and the reason the sieve dimension is 1. -/
theorem card_unitPairs (p : ℕ) [hp : Fact p.Prime] {c : ZMod p} (hc : c ≠ 0) :
    (univ.filter (fun x : ZMod p × ZMod p =>
        x.1 ≠ 0 ∧ x.2 ≠ 0 ∧ x.1 * x.2 = c)).card = p - 1 := by
  classical
  rw [unitPairs_eq_image p hc, card_image_of_injective _ (unitPairs_inj p c),
    card_units_zmod p]

/-- **Density `g(p) = 1/(p−1)`.** Each nonzero class captures exactly `1/(p−1)` of
the `(p−1)²` unit pairs.

This is the sentence "the sifting density is `1/(p−1)` for `p ≤ z`, `1/p` for
`p > z`, hence `κ = 1`" of the paper, made exact. -/
theorem density_unitPairs (p : ℕ) [hp : Fact p.Prime] {c : ZMod p} (hc : c ≠ 0) :
    ((univ.filter (fun x : ZMod p × ZMod p =>
        x.1 ≠ 0 ∧ x.2 ≠ 0 ∧ x.1 * x.2 = c)).card : ℚ)
      = ((univ.filter (fun a : ZMod p => a ≠ 0)).card : ℚ) ^ 2 /
        ((univ.filter (fun a : ZMod p => a ≠ 0)).card : ℚ) := by
  rw [card_unitPairs p hc, card_units_zmod p]
  have hp2 : 2 ≤ p := hp.out.two_le
  have hne : ((p - 1 : ℕ) : ℚ) ≠ 0 := by
    have hpos : 0 < p - 1 := by omega
    exact_mod_cast Nat.pos_iff_ne_zero.mp hpos
  field_simp


open Finset

/-! ### The abstract arithmetic core -/

/-- **Density bound.** If

* `Am = 3 T` (each product occurs three times, §2),
* `Am ≤ 3 (N₃ V₁ F)` (the sieve, §6),
* `C ≥ Iz V₁ (1 − ε)` (the fundamental lemma with relative error `ε`, §9),
* `N₃ ≤ P₃ Iz` (the volume asymptotic, §3),
* `F ≤ F₅₂` (the sieve function evaluated at `5/2`, §6),
* `P₃ F₅₂ ≤ 0.206248` (the strict enclosure of appendix C,
    `0.206115827491 × 1/(1−2η₀)` rounded up),
* `ε ≤ 0.312` (the `o(1)` is small),

and all quantities are non-negative with `V₁, Iz > 0`, then

  `T ≤ (3/10) C`.

The slack is what makes the statement robust: `0.206248 / 0.688 = 0.29978 < 0.30`.
-/
theorem density_bound
    {T Am N3 V1 F C Iz P3 F52 eps : ℚ}
    (hAm : Am = 3 * T)
    (hsieve : Am ≤ 3 * (N3 * V1 * F))
    (hC : C ≥ Iz * V1 * (1 - eps))
    (hP3 : N3 ≤ P3 * Iz)
    (hF : F ≤ F52)
    (hscale : P3 * F52 ≤ 206248 / 1000000)
    (hV1 : 0 < V1) (hIz : 0 < Iz)
    (hF0 : 0 ≤ F) (hP30 : 0 ≤ P3)
    (heps : eps ≤ 312 / 1000)
    : T ≤ 3 / 10 * C := by
  have hV10 : (0:ℚ) ≤ V1 := le_of_lt hV1
  have hIz0 : (0:ℚ) ≤ Iz := le_of_lt hIz
  -- (i) + (ii): `T ≤ N₃ V₁ F`
  have hT : T ≤ N3 * V1 * F := by linarith
  -- monotonicity in `N₃`
  have hVF : (0:ℚ) ≤ V1 * F := mul_nonneg hV10 hF0
  have h1 : N3 * V1 * F ≤ P3 * Iz * V1 * F := by
    have := mul_le_mul_of_nonneg_right hP3 hVF
    linarith
  -- monotonicity in `F`
  have hP3Iz : (0:ℚ) ≤ P3 * Iz := mul_nonneg hP30 hIz0
  have hIzV1 : (0:ℚ) ≤ Iz * V1 := mul_nonneg hIz0 hV10
  have h2 : P3 * Iz * V1 * F ≤ P3 * Iz * V1 * F52 := by
    have := mul_le_mul_of_nonneg_left hF (mul_nonneg hP3Iz hV10)
    linarith
  -- the numerical enclosure from appendix C
  have h3 : P3 * Iz * V1 * F52 ≤ (206248 / 1000000) * Iz * V1 := by
    have := mul_le_mul_of_nonneg_right hscale hIzV1
    linarith
  -- the `o(1)` is absorbed by the 31.3 % slack
  have h4 : (206248 / 1000000) * Iz * V1 ≤ 3 / 10 * (Iz * V1 * (1 - eps)) := by
    have hge : (688 / 1000 : ℚ) ≤ 1 - eps := by linarith
    nlinarith [mul_nonneg hIzV1 (show (0:ℚ) ≤ (1:ℚ) - eps by linarith)]
  -- and finally the fundamental lemma
  have h5 : 3 / 10 * (Iz * V1 * (1 - eps)) ≤ 3 / 10 * C := by linarith
  linarith

/-! ### Sanity check of the numerical constants

These are the only two numbers that have to be *computed*; both are replaced by
enclosures from appendix C (`P3F52_le`) and from evaluating `F` at `5/2`
(`F52_closed_form`). -/

/-- The closed form `F(5/2) = (4/5) e^γ`, used in appendix C. We only need it as a
numerical upper bound, so we record the enclosure actually used. -/
def F52_upper : ℚ := 1424858 / 1000000

/-- The strict upper end of the `P₃·F(5/2)` enclosure from appendix C. -/
def P3F52_upper : ℚ := 206248 / 1000000

/-- `P₃ F(5/2) < 0.30` with room to spare: the gap is `0.093752` absolute,
`31.25 %` relative. -/
theorem slack_positive : P3F52_upper < 3 / 10 := by
  unfold P3F52_upper
  norm_num

/-! ### `Ω_z` via the factorisation list -/

/-- `Ω_z(m)` = the number of prime factors of `m` exceeding `z`, counted with
multiplicity. This is `OmegaZ` of `P3.Basic` written on the factorisation list
(rather than on `Nat.factorization`), because the fibre argument is about lists of
prime factors. -/
def OmegaZList (z m : ℕ) : ℕ :=
  (m.primeFactorsList.filter (fun p => z < p)).length

/-- `P⁻(m) > z`: every prime factor of `m` exceeds `z`. (`L` for "list"; `P3.Basic` has the
same predicate as `IsRough`, and the two files are concatenated in `Combined.lean`.) -/
def IsRoughL (z m : ℕ) : Prop :=
  ∀ p ∈ m.primeFactors, z < p

/-! ### The fibre of `(m, n) ↦ mn` -/

/-- The admissible pairs over a fixed `W`: `m·n = W`, `n` a prime exceeding `z`, and
`m` a `z`-rough number — which is exactly `P⁻(m) > z`. -/
noncomputable def fibre (z W : ℕ) : Finset (ℕ × ℕ) := by
  classical
  exact (W.divisors.product W.divisors).filter
    (fun p => p.1 * p.2 = W ∧ p.2.Prime ∧ z < p.2 ∧ IsRoughL z p.1)

/-- The prime factors of `W` exceeding `z`, as a set (no multiplicity). -/
def admissibleN (z W : ℕ) : Finset ℕ :=
  W.primeFactors.filter (fun q => z < q)

/-- **Lemma 3.1 (fibre bound).** For `W ≠ 0` the fibre of `(m, n) ↦ mn` over `W` has
at most `Ω_z(W)` elements. -/
theorem card_fibre_le (z W : ℕ) (hW : W ≠ 0) :
    (fibre z W).card ≤ OmegaZList z W := by
  classical
  -- `(m, n) ↦ n` is injective on the fibre and maps it into `admissibleN z W`
  have hmap : Set.MapsTo (fun p : ℕ × ℕ => p.2) ↑(fibre z W) ↑(admissibleN z W) := by
    intro p hp
    simp only [fibre, Finset.coe_filter] at hp
    obtain ⟨-, hprod, hprime, hz, -⟩ := hp
    simp only [admissibleN, Finset.coe_filter]
    exact ⟨Nat.mem_primeFactors.mpr
      ⟨hprime, ⟨p.1, by rw [mul_comm]; exact hprod.symm⟩, hW⟩, hz⟩
  have hinj : Set.InjOn (fun p : ℕ × ℕ => p.2) ↑(fibre z W) := by
    intro p hp q hq hpq
    have hpq' : p.2 = q.2 := hpq
    simp only [fibre, Finset.coe_filter] at hp hq
    obtain ⟨-, hp_prod, hp_prime, -, -⟩ := hp
    obtain ⟨-, hq_prod, hq_prime, -, -⟩ := hq
    have hne : 0 < q.2 := hq_prime.pos
    have hsame : p.1 * q.2 = q.1 * q.2 := by
      calc p.1 * q.2 = p.1 * p.2 := by rw [hpq']
        _ = W := hp_prod
        _ = q.1 * q.2 := hq_prod.symm
    have hfirst : p.1 = q.1 := Nat.mul_right_cancel hne hsame
    exact Prod.ext hfirst hpq'
  have h1 : (fibre z W).card ≤ (admissibleN z W).card :=
    Finset.card_le_card_of_injOn (fun p : ℕ × ℕ => p.2) hmap hinj
  -- the *set* of prime factors is no larger than the *list*, with multiplicity
  have h2 : (admissibleN z W).card ≤ OmegaZList z W := by
    have hset : admissibleN z W
        = (W.primeFactorsList.filter (fun p => z < p)).toFinset := by
      simp only [admissibleN, ← Nat.toFinset_factors, List.toFinset_filter]
      ext q
      simp
    rw [hset, OmegaZList]
    exact List.toFinset_card_le _
  exact le_trans h1 h2

/-- **Lemma 3.1, the form the paper uses.** If `Ω_z(W) = 3`, the fibre has at most
three elements. -/
theorem card_fibre_le_three (z W : ℕ) (hW : W ≠ 0) (h3 : OmegaZList z W = 3) :
    (fibre z W).card ≤ 3 := by
  have h := card_fibre_le z W hW
  omega

/-- **Lemma 3.1, summed form — this is the `|𝒜_N| ≤ 3N₃` of the main theorem.**

Take `S` to be the set of `W ∈ (N/3, 2N/3]` with `Ω_z(W) = 3`; then `S.card = N₃` and
the union `⋃_{W ∈ S} fibre z W` is exactly the set `𝒜_N` of admissible pairs. So this
says `|𝒜_N| ≤ 3N₃`.

Note what is *not* claimed: the union need not be disjoint, and the fibre need not be
of size exactly `3`, so `|𝒜_N| = 3N₃` is false in general. The deficit is
`e(N) = 3N₃ - |𝒜_N|`, and it is the inequality above, not the equality, that the
argument uses. -/
theorem card_biUnion_fibre_le (z : ℕ) (S : Finset ℕ) (hS : ∀ W ∈ S, W ≠ 0)
    (h3 : ∀ W ∈ S, OmegaZList z W = 3) :
    (S.biUnion (fun W => fibre z W)).card ≤ 3 * S.card := by
  classical
  calc (S.biUnion (fun W => fibre z W)).card
      ≤ ∑ W ∈ S, (fibre z W).card := Finset.card_biUnion_le
    _ ≤ ∑ _W ∈ S, 3 :=
        Finset.sum_le_sum (fun W hW => card_fibre_le_three z W (hS W hW) (h3 W hW))
    _ = 3 * S.card := by rw [Finset.sum_const, smul_eq_mul, mul_comm]
#print axioms GoldbachP3.card_fibre_le
#print axioms GoldbachP3.card_fibre_le_three
#print axioms GoldbachP3.card_biUnion_fibre_le

#print axioms GoldbachP3.cardFactors_le_four_of_rough
#print axioms GoldbachP3.pow_cardFactors_le_of_rough
#print axioms GoldbachP3.card_unitPairs
#print axioms GoldbachP3.density_unitPairs
#print axioms GoldbachP3.unitPairs_eq_image
#print axioms GoldbachP3.card_units_zmod

#print axioms GoldbachP3.density_bound
#print axioms GoldbachP3.slack_positive

end GoldbachP3
