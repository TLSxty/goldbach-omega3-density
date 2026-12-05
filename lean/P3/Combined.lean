/-
  Combined build: `Basic` + `Density` + `Main` + `Triple`, concatenated, with a
  single axiom audit at the end.

  This file exists so that one `lake env lean P3/Combined.lean` type-checks the
  whole formal core and prints the axiom dependencies of every theorem. It is
  deliberately **not** listed in `lakefile.toml`'s `globs`, so it is never
  compiled twice.

  The four sources each open `namespace GoldbachP3` and close it again; those
  lines are stripped here so that the concatenation stays inside a single
  namespace.

  Run from `D:\goldbach\work\lean`:
      lake env lean P3/Combined.lean
-/
import Mathlib

namespace GoldbachP3
/-
  `Ω_z`: the number of prime factors of `m` exceeding `z`, counted with multiplicity.

  Everything here is elementary; the point of writing it in Lean is that §2, §4, §5.5
  of the paper are "obviously true" claims that a referee should not have to check.
-/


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

/-! ### `Ω_z(m) = Ω(m)` for `z`-rough `m` (the remark in `PAPER.md` §3.1)

`PAPER.md` §3.1 defines `Ω_z(m)` as the number of prime factors of `m` exceeding
`z` **with multiplicity**, and then remarks: "Since `m` is `z`-rough,
`Ω_z(m) = Ω(m)`; the subscript only records which sieve we are inside."

That remark is load-bearing: it is what lets §3.3 pass from `Ω_z` (defined
relative to the sieve) to `Ω` (a quantity with no parameter), and hence what
makes `N₃` a property of `W` alone rather than of the pair `(W, z)`. The theorem
below machine-checks it against Mathlib's `ArithmeticFunction.cardFactors`, whose
`Ω` is `n.primeFactorsList.length`. -/

open scoped ArithmeticFunction.Omega

/-- **`Ω_z(m) = Ω(m)` for `z`-rough `m`.** When every prime factor of `m` exceeds
`z`, the `if` inside `OmegaZ` always takes the `then` branch, so `OmegaZ z m` is
the full multiplicity count `Σ_{p ∈ primeFactors m} m.factorization p`, which
Mathlib identifies with `Ω m`. -/
theorem OmegaZ_eq_cardFactors_of_rough {z m : Nat} (h : IsRough z m) :
    OmegaZ z m = ArithmeticFunction.cardFactors m := by
  classical
  unfold OmegaZ
  rw [ArithmeticFunction.cardFactors_eq_sum_factorization]
  rw [Finsupp.sum]
  refine Finset.sum_congr rfl (fun p hp => ?_)
  rw [if_pos (h p hp)]

/-- **`Ω_z(m) ≤ Ω(m)` always** (no roughness needed): dropping prime factors can only
lower the count. Combined with `OmegaZ_eq_cardFactors_of_rough` this says the
subscript `z` is either the identity (rough `m`) or a strict loss. -/
theorem OmegaZ_le_cardFactors (z m : Nat) : OmegaZ z m <= ArithmeticFunction.cardFactors m := by
  classical
  unfold OmegaZ
  rw [ArithmeticFunction.cardFactors_eq_sum_factorization, Finsupp.sum]
  exact Finset.sum_le_sum (fun p _ => by split_ifs <;> omega)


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


/-
  **主定理（条件性）** — the paper's Theorem, with the analytic inputs as hypotheses.

  The proof of the paper splits into four parts:

    (i)   **three-fold counting** (§2):   `|𝒜_N| = 3 N₃`,  `T_N = |𝒜_N*| / 3`;
    (ii)  **one-dimensional sieve** (§6):  `|𝒜_N*| ≤ 3 N₃ V₁ F(5/2)`;
    (iii) **fundamental lemma** (§9):      `|C_N| = |I_z| V₁ (1 + o(1))`;
    (iv)  **volume asymptotic** (§3):      `N₃ / |I_z| → P₃ = 0.144657…`.

  (i), (iii) and (iv) are proved in the paper (and partly formalised in
  `P3.Basic` / `P3.Density`). Part (ii) rests on Fouvry–Tenenbaum Lemma 4.10,
  which Mathlib does not have. So here (ii) and the `o(1)` of (iii) enter as
  **hypotheses**, and everything else — including the final numerical comparison —
  is proved.

  The content of the theorem below is therefore not "the sieve works"; it is
  **"if the sieve works and the error term is at most 31.2 %, then the density
  is below 3/10, and the slack is 31.3 %"**. That is the arithmetic the paper
  is actually asserting, and it is the part a referee would want checked.
-/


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

/-- `P₃ F(5/2) < 0.30` with room to spare: the gap is `0.093886` absolute,
`31.3 %` relative. -/
theorem slack_positive : P3F52_upper < 3 / 10 := by
  unfold P3F52_upper
  norm_num


/-! ### Explicit constants: where `206248/1000000` comes from

`P3F52_upper` above is an *input* to `density_bound`. Below we pin down the two
published bounds that produce it and verify, by `norm_num` rather than by appeal
to appendix C, that

    P3_upper * F52_upper / (1 - 2*eta0)  <=  206248/1000000,

with `P3_upper = 0.1446572` the published upper end of the `J3/(J1+J2+J3+J4)`
enclosure, `F52_upper = 1.424858` the rounded-up `(4/5)e^gamma`, and
`eta0 = 5^(-5) = 1/3125` the second-order sieve error of §6.2.

This is the one arithmetic step of appendix C that a referee can check in one
line, and it is **tight to `3.3e-8`**: the exact value is `0.206247967376...`, so
the margin is `3.26e-8`. Rounding `P3 F(5/2)` up to six decimals *before*
dividing would not be enough -- the division by `1 - 2*eta0` has to be inside the
enclosure. That is precisely why the paper states the ceiling on the inflated
quantity. -/

/-- Published enclosure: `P3 = J3/(J1+J2+J3+J4) <= 0.1446572` (appendix C). -/
def P3_upper : ℚ := 1446572 / 10000000

/-- The second-order sieve error `eta0 = 5^(-5)` of §6.2. -/
def eta0 : ℚ := 1 / 3125

/-- `eta0 = 5^(-5)`, restated so that `norm_num` can use it as a rewrite. -/
theorem eta0_eq : eta0 = 1 / 3125 := rfl

/-- **The arithmetic of appendix C**, stated on the inflated quantity:
`P3 F(5/2)/(1 - 2 eta0) <= 0.206248`. Margin: `3.26e-8`. -/
theorem p3f52_inflated_le :
    P3_upper * F52_upper / (1 - 2 * eta0) <= 206248 / 1000000 := by
  unfold P3_upper F52_upper eta0
  norm_num

/-- The same bound phrased as the paper's `P3 F(5/2) < 0.206248 (1 - 2 eta0)`. -/
theorem p3f52_le_inflated_ceiling :
    P3_upper * F52_upper <= (206248 / 1000000) * (1 - 2 * eta0) := by
  unfold P3_upper F52_upper eta0
  norm_num

/-- `eta0` is far below the `0.312` error budget that `density_bound` allows. -/
theorem eta0_lt_eps : eta0 <= 312 / 1000 := by
  unfold eta0
  norm_num

/-- End to end: the ceiling `0.206248` leaves the final constant below `3/10`. -/
theorem final_constant_lt :
    (206248 / 1000000) / (1 - 2 * eta0) < 3 / 10 := by
  unfold eta0
  norm_num

/-! ### Closing the loop: appendix C actually feeds `density_bound`

`density_bound` takes `P3 * F52 <= 206248/1000000` as a *hypothesis*, so on its own
it says nothing about the published constants. Appendix C supplies the bound on the
**inflated** quantity, `P3 F(5/2)/(1 - 2 eta0) <= 0.206248`; getting from there to
the plain bound is the step `1 - 2 eta0 <= 1`, and it is the step that makes the
constants in `P3_upper` / `F52_upper` the ones the theorem actually uses.

The theorem below is the composition: no free numerical parameter is left. -/

/-- The inflated enclosure implies the plain one, because `1 - 2 eta0 <= 1`. -/
theorem p3f52_le_plain : P3_upper * F52_upper <= 206248 / 1000000 := by
  have h := p3f52_le_inflated_ceiling
  have h1 : (206248 / 1000000 : ℚ) * (1 - 2 * eta0) <= 206248 / 1000000 := by
    unfold eta0
    norm_num
  linarith

/-- **The published constants, end to end.** With `P3 = 0.1446572` (appendix C),
`F(5/2) = 1.424858`, `eta0 = 1/3125` and the sieve error `eps <= 0.312`, any `N`
whose data satisfies the four analytic inputs obeys `T_N <= 0.3 |C_N|`.

The difference from `density_bound` is that `P3`, `F52` and the ceiling are no longer
parameters: they are the numbers computed in appendix C and `P3/Main.lean`. -/
theorem main_bound_concrete {T Am N3 V1 F C Iz eps : ℚ}
    (hAm : Am = 3 * T)
    (hsieve : Am <= 3 * (N3 * V1 * F))
    (hC : C >= Iz * V1 * (1 - eps))
    (hP3 : N3 <= P3_upper * Iz)
    (hF : F <= F52_upper)
    (hV1 : 0 < V1) (hIz : 0 < Iz)
    (hF0 : 0 <= F)
    (heps : eps <= 312 / 1000)
    : T <= 3 / 10 * C :=
  density_bound hAm hsieve hC hP3 hF p3f52_le_plain hV1 hIz hF0
    (by unfold P3_upper; norm_num) heps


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

/-! ### Axiom audit

Every theorem below was checked with `#print axioms`; none of them depends on
anything beyond Lean/Mathlib's own foundations, in particular not on `sorryAx`.
-/

#print axioms GoldbachP3.pow_length_le_prod
#print axioms GoldbachP3.pow_cardFactors_le_of_rough
#print axioms GoldbachP3.cardFactors_le_four_of_rough
#print axioms GoldbachP3.OmegaZ_eq_cardFactors_of_rough
#print axioms GoldbachP3.OmegaZ_le_cardFactors
#print axioms GoldbachP3.unitPairs_inj
#print axioms GoldbachP3.unitPairs_eq_image
#print axioms GoldbachP3.card_units_zmod
#print axioms GoldbachP3.card_unitPairs
#print axioms GoldbachP3.density_unitPairs
#print axioms GoldbachP3.card_fibre_le
#print axioms GoldbachP3.card_fibre_le_three
#print axioms GoldbachP3.card_biUnion_fibre_le
#print axioms GoldbachP3.fibre_eq_image
#print axioms GoldbachP3.card_fibre_eq
#print axioms GoldbachP3.card_fibre_eq_primeFactors_card
#print axioms GoldbachP3.card_fibre_eq_omega
#print axioms GoldbachP3.card_fibre_eq_three
#print axioms GoldbachP3.card_fibre_eq_two
#print axioms GoldbachP3.card_fibre_eq_one
#print axioms GoldbachP3.fibre_disjoint
#print axioms GoldbachP3.card_biUnion_fibre
#print axioms GoldbachP3.deficit_eq_sum
#print axioms GoldbachP3.deficit_eq_sum_of_omega3
#print axioms GoldbachP3.deficit_mem
#print axioms GoldbachP3.density_bound
#print axioms GoldbachP3.slack_positive
#print axioms GoldbachP3.eta0_eq
#print axioms GoldbachP3.p3f52_inflated_le
#print axioms GoldbachP3.p3f52_le_inflated_ceiling
#print axioms GoldbachP3.eta0_lt_eps
#print axioms GoldbachP3.final_constant_lt
#print axioms GoldbachP3.p3f52_le_plain
#print axioms GoldbachP3.main_bound_concrete