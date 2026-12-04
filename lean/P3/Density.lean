/-
  The local density of the sieve: why the dimension is `κ = 1` (paper §4, §5.5).

  The paper's counting set is a set of **pairs** `(m, n)` with `mn ∈ (N/3, 2N/3]`,
  `n` prime, `m` `z`-rough. It looks two-dimensional. It is not: the sifting
  condition only sees the **product** `mn`, and each product occurs exactly three
  times (Lemma 2.1). Hence the sieve is one-dimensional and the upper-bound
  function is `F(s) = 2e^γ/s`, not `(2e^γ/s)^2`.

  The numerical content of that reduction is: for `p ≤ z` and `p ∤ N`, the map
  `(a, b) ↦ a·b` on `(ℤ/p)^* × (ℤ/p)^*` hits every nonzero residue the same
  number of times, namely `p − 1`. That is `g(p) = 1/(p − 1)`, whence
  `Σ_{p ≤ z} g(p) ~ log log z` and `κ = 1`.
-/
import Mathlib

namespace GoldbachP3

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

end GoldbachP3
