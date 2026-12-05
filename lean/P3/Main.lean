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
import Mathlib

namespace GoldbachP3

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

end GoldbachP3
