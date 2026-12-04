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


#print axioms GoldbachP3.cardFactors_le_four_of_rough
#print axioms GoldbachP3.pow_cardFactors_le_of_rough
#print axioms GoldbachP3.card_unitPairs
#print axioms GoldbachP3.density_unitPairs
#print axioms GoldbachP3.unitPairs_eq_image
#print axioms GoldbachP3.card_units_zmod

end GoldbachP3
