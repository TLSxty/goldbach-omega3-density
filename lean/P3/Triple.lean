/-
  The tripling count, Lemma 3.1 of `PAPER.md` (§2 of `docs/24`).

  For a fixed `W` the map `(m, n) ↦ n` is injective on the admissible pairs, because
  `m = W / n` is determined by `n`. Hence the fibre over `W` has at most as many
  elements as `W` has prime factors exceeding `z`, counted with multiplicity — that
  is, at most `Ω_z(W)`. So when `Ω_z(W) = 3` the fibre has at most `3` elements, and
  summing over `W` gives `|𝒜_N| ≤ 3·N₃`, which is the only inequality the main
  theorem uses.

  This file records the fibre bound and its corollary. The set-level equality
  `|𝒜_N| = 3N₃ − e(N)` with `e(N) = O(N^{4/5})` is an *estimate* and is not
  formalised here (see `FORMALIZATION.md`); the inequality above is all that
  Theorem 1.1 consumes.
-/
import Mathlib

namespace GoldbachP3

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

end GoldbachP3

#print axioms GoldbachP3.card_fibre_le
#print axioms GoldbachP3.card_fibre_le_three
#print axioms GoldbachP3.card_biUnion_fibre_le
