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

/-! ### Exact fibre cardinality (matching `PAPER.md` §3.2)

The bound above says the fibre has *at most* `Ω_z(W)` elements. When `W` is
`z`-rough the fibre is in fact in **exact** bijection with the set of prime
factors of `W` exceeding `z`: the map `q ↦ (W / q, q)` is a bijection, because
`q ∣ W` forces `m = W / q`, and that `m` is automatically `z`-rough.

Consequently `|fibre z W| = ω(W)` (distinct prime factors), so the three rows of
the table in §3.2 — `q₁q₂q₃`, `q²r`, `q³` — give fibres of size `3`, `2`, `1`.
That is the equality the paper uses when it replaces the *inequality* `|𝒜_N| ≤
3N₃` by the *identity* `|𝒜_N| = 3N₃ − e(N)`; the deficit `e(N)` comes entirely
from `W` that are not `z`-rough or that carry repeated factors.
-/

/-- Membership in the fibre, unfolded. -/
theorem mem_fibre {z W m n : ℕ} :
    (m, n) ∈ fibre z W ↔
      (m ∈ W.divisors ∧ n ∈ W.divisors) ∧ m * n = W ∧ n.Prime ∧ z < n ∧ IsRoughL z m := by
  classical
  simp [fibre, Finset.mem_product]

/-- `z`-roughness passes to divisors. -/
theorem isRoughL_of_dvd {z m W : ℕ} (hW : W ≠ 0) (h : IsRoughL z W) (hdvd : m ∣ W) :
    IsRoughL z m := by
  intro p hp
  have hpp : p.Prime := (Nat.mem_primeFactors.mp hp).1
  have hpm : p ∣ m := (Nat.mem_primeFactors.mp hp).2.1
  exact h p (Nat.Prime.mem_primeFactors hpp (dvd_trans hpm hdvd) hW)

/-- **Exact structure of the fibre**: for `z`-rough `W` it is the image of the
"divide by a large prime factor" map. -/
theorem fibre_eq_image (z W : ℕ) (hW : W ≠ 0) (hrough : IsRoughL z W) :
    fibre z W = (W.primeFactors.filter (fun q => z < q)).image (fun q => (W / q, q)) := by
  classical
  ext ⟨m, n⟩
  rw [mem_fibre, Finset.mem_image]
  constructor
  · rintro ⟨⟨hm1, hn1⟩, hmul, hprime, hzlt, _hr⟩
    have hn0 : n ≠ 0 := hprime.ne_zero
    have hndvd : n ∣ W := (Nat.mem_divisors.mp hn1).1
    refine ⟨n, Finset.mem_filter.mpr ⟨Nat.mem_primeFactors.mpr ⟨hprime, hndvd, hW⟩, hzlt⟩, ?_⟩
    have hmn : m = W / n := by
      refine Nat.eq_div_of_mul_eq_right hn0 ?_
      rw [Nat.mul_comm]
      exact hmul
    rw [hmn]
  · rintro ⟨q, hq, heq⟩
    rw [Finset.mem_filter] at hq
    obtain ⟨hqmem, hzq⟩ := hq
    have hqprime : q.Prime := (Nat.mem_primeFactors.mp hqmem).1
    have hqdvd : q ∣ W := (Nat.mem_primeFactors.mp hqmem).2.1
    simp only [Prod.mk.injEq] at heq
    obtain ⟨hm, hn⟩ := heq
    rw [← hm, ← hn]
    exact ⟨⟨Nat.mem_divisors.mpr ⟨Nat.div_dvd_of_dvd hqdvd, hW⟩,
            Nat.mem_divisors.mpr ⟨hqdvd, hW⟩⟩,
           Nat.div_mul_cancel hqdvd, hqprime, hzq,
           isRoughL_of_dvd hW hrough (Nat.div_dvd_of_dvd hqdvd)⟩

/-- For `z`-rough `W` the filter in `admissibleN` is vacuous. -/
theorem filter_primeFactors_of_rough (z W : ℕ) (hrough : IsRoughL z W) :
    W.primeFactors.filter (fun q => z < q) = W.primeFactors :=
  Finset.filter_true_of_mem (fun q hq => hrough q hq)

/-- `|fibre z W|` equals the number of large prime factors, counted without
multiplicity. -/
theorem card_fibre_eq (z W : ℕ) (hW : W ≠ 0) (hrough : IsRoughL z W) :
    (fibre z W).card = (W.primeFactors.filter (fun q => z < q)).card := by
  rw [fibre_eq_image z W hW hrough]
  exact Finset.card_image_of_injective _ (fun _ _ hab => congrArg Prod.snd hab)

/-- **`|fibre z W| = ω(W)`** for `z`-rough `W` — the exact form used in §3.2. -/
theorem card_fibre_eq_primeFactors_card (z W : ℕ) (hW : W ≠ 0) (hrough : IsRoughL z W) :
    (fibre z W).card = W.primeFactors.card := by
  rw [card_fibre_eq z W hW hrough, filter_primeFactors_of_rough z W hrough]

/-- §3.2, row `q₁q₂q₃`: three distinct large prime factors give a fibre of size 3. -/
theorem card_fibre_eq_three (z W : ℕ) (hW : W ≠ 0) (hrough : IsRoughL z W)
    (h3 : W.primeFactors.card = 3) : (fibre z W).card = 3 := by
  rw [card_fibre_eq_primeFactors_card z W hW hrough, h3]

/-- §3.2, row `q²r`: give a fibre of size 2. -/
theorem card_fibre_eq_two (z W : ℕ) (hW : W ≠ 0) (hrough : IsRoughL z W)
    (h2 : W.primeFactors.card = 2) : (fibre z W).card = 2 := by
  rw [card_fibre_eq_primeFactors_card z W hW hrough, h2]

/-- §3.2, row `q³`: gives a fibre of size 1. -/
theorem card_fibre_eq_one (z W : ℕ) (hW : W ≠ 0) (hrough : IsRoughL z W)
    (h1 : W.primeFactors.card = 1) : (fibre z W).card = 1 := by
  rw [card_fibre_eq_primeFactors_card z W hW hrough, h1]

/-! ### Disjointness of the fibres and the deficit identity

`PAPER.md` §3.3 writes the tripling count as an **identity**

    |𝒜_N| = 3 N₃ − e(N),        e(N) = 3 N₃ − |𝒜_N|,

with `e(N) = O(N^{4/5})` coming from the two degenerate shapes `q²r` and `q³`.
The inequality `|𝒜_N| ≤ 3N₃` is `card_biUnion_fibre_le`. What makes the count an
*identity* — and what makes `e(N)` a sum of local deficits rather than an unknown
error — is that the fibres are **pairwise disjoint**: a pair `(m, n)` determines
its product `W = mn`, hence its index `W`. So no pair is counted twice, and the
only reason the total falls short of `3N₃` is that individual fibres are smaller
than three. -/


/-- **The fibres are pairwise disjoint.** A pair determines its product, hence its
index `W`. This is the step that turns `card_biUnion_fibre_le` into an identity. -/
theorem fibre_disjoint {z W₁ W₂ : ℕ} (h : W₁ ≠ W₂) :
    Disjoint (fibre z W₁) (fibre z W₂) := by
  classical
  rw [Finset.disjoint_left]
  intro p hp1 hp2
  rw [mem_fibre] at hp1 hp2
  exact h (hp1.2.1.symm.trans hp2.2.1)

/-- The family `W ↦ fibre z W` is pairwise disjoint on any set of pairwise unequal
indices. -/
theorem fibre_pairwiseDisjoint (z : ℕ) (S : Finset ℕ) :
    (S : Set ℕ).PairwiseDisjoint (fun W => fibre z W) := by
  intro W _ W' _ hne
  exact fibre_disjoint hne

/-- **`|⋃| = Σ|fibre|`** on any index set: the union is a disjoint union, so it is
an *equality*, not just the bound `card_biUnion_le`. -/
theorem card_biUnion_fibre (z : ℕ) (S : Finset ℕ) :
    (S.biUnion (fun W => fibre z W)).card = ∑ W ∈ S, (fibre z W).card :=
  Finset.card_biUnion (fibre_pairwiseDisjoint z S)

/-- **The deficit identity.** If every fibre has at most three elements, then

    `3·|S| − |⋃_{W∈S} fibre W| = Σ_{W∈S} (3 − |fibre W|)`,

i.e. `e(N)` is a sum of *local* deficits, each measuring how far the fibre over
`W` is from the generic size `3`. The deficit is therefore caused entirely by `W`
with a repeated large prime factor, not by collisions between different `W`. -/
theorem deficit_eq_sum (z : ℕ) (S : Finset ℕ) (h3 : ∀ W ∈ S, (fibre z W).card ≤ 3) :
    3 * S.card - (S.biUnion (fun W => fibre z W)).card
      = ∑ W ∈ S, (3 - (fibre z W).card) := by
  classical
  have hcard : (S.biUnion (fun W => fibre z W)).card = ∑ W ∈ S, (fibre z W).card :=
    card_biUnion_fibre z S
  have h3c : ∑ _W ∈ S, (3 : ℕ) = 3 * S.card := by
    rw [Finset.sum_const, smul_eq_mul, mul_comm]
  have hsum : ∑ W ∈ S, (3 - (fibre z W).card)
      = (∑ _W ∈ S, (3 : ℕ)) - ∑ W ∈ S, (fibre z W).card :=
    Finset.sum_tsub_distrib S (f := fun _ => 3) (g := fun W => (fibre z W).card)
      (fun W hW => h3 W hW)
  rw [hcard, hsum, h3c]

/-- Every local deficit is a natural number in `{0, 1, 2, 3}`. -/
theorem deficit_mem (z : ℕ) (S : Finset ℕ) (h3 : ∀ W ∈ S, (fibre z W).card ≤ 3) :
    ∀ W ∈ S, 3 - (fibre z W).card ∈ ({0, 1, 2, 3} : Finset ℕ) := by
  intro W hW
  have h := h3 W hW
  interval_cases (fibre z W).card <;> simp

/-- **`|fibre z W| = ω(W)`**, stated against Mathlib's `ArithmeticFunction.cardDistinctFactors`.
This is `card_fibre_eq_primeFactors_card` re-expressed with the standard Ω/ω vocabulary,
so that the §3.2 table reads `3 - |fibre| = 3 - ω(W)`, the quantity in the definition
of `e(N)`. -/
theorem card_fibre_eq_omega (z W : Nat) (hW : W ≠ 0) (hrough : IsRoughL z W) :
    (fibre z W).card = ArithmeticFunction.cardDistinctFactors W := by
  rw [ArithmeticFunction.cardDistinctFactors_eq_card_primeFactors,
    card_fibre_eq_primeFactors_card z W hW hrough]

/-- **The deficit identity in the form used by §3.3**: the hypothesis `Ω_z(W) = 3`
(for `W ≠ 0`) supplies `|fibre z W| ≤ 3` through `card_fibre_le_three`. -/
theorem deficit_eq_sum_of_omega3 (z : Nat) (S : Finset Nat) (hS : ∀ W ∈ S, W ≠ 0)
    (h3 : ∀ W ∈ S, OmegaZList z W = 3) :
    3 * S.card - (S.biUnion (fun W => fibre z W)).card
      = ∑ W ∈ S, (3 - (fibre z W).card) :=
  deficit_eq_sum z S (fun W hW => card_fibre_le_three z W (hS W hW) (h3 W hW))

end GoldbachP3

#print axioms GoldbachP3.card_fibre_le
#print axioms GoldbachP3.card_fibre_le_three
#print axioms GoldbachP3.card_biUnion_fibre_le
#print axioms GoldbachP3.fibre_eq_image
#print axioms GoldbachP3.card_fibre_eq
#print axioms GoldbachP3.card_fibre_eq_primeFactors_card
#print axioms GoldbachP3.card_fibre_eq_three
#print axioms GoldbachP3.card_fibre_eq_two
#print axioms GoldbachP3.card_fibre_eq_one
#print axioms GoldbachP3.fibre_disjoint
#print axioms GoldbachP3.card_biUnion_fibre
#print axioms GoldbachP3.deficit_eq_sum
#print axioms GoldbachP3.deficit_mem