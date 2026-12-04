/-
  `Ω_z`: the number of prime factors of `m` exceeding `z`, counted with multiplicity.

  Everything here is elementary; the point of writing it in Lean is that §2, §4, §5.5
  of the paper are "obviously true" claims that a referee should not have to check.
-/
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

end GoldbachP3
