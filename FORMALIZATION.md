# What is machine-checked and what is not

This file exists because the distinction matters more than the theorem does. Read it
before believing anything in `final/24-PROOF-定理与证明.md`.

**Short version.** A small arithmetic core — the part a referee would not want to
re-derive — is verified in Lean 4 by machine. The analytic inputs on which the paper
rests are *not* formalised; two of them are not formalisable by anyone in less than
years of work, and one (Fouvry–Tenenbaum Lemma 4.10) does not exist in Mathlib at all.

---

## 1. Verified by machine

Directory `lean/`. Files: `P3/Basic.lean`, `P3/Density.lean`, `P3/Main.lean`,
`P3/Triple.lean` (plus `P3/Combined.lean`, which is those four concatenated, ending in
thirty-four `#print axioms` lines — this is the single entry point, and the one we actually
run).

| Theorem | File | Statement |
|---|---|---|
| `GoldbachP3.cardFactors_le_four_of_rough` | `P3/Basic.lean` | If `P⁻(m) > z` and `m < (z+1)^5` then `Ω(m) ≤ 4`. |
| `GoldbachP3.pow_cardFactors_le_of_rough` | `P3/Basic.lean` | `P⁻(m) > z`, `m ≠ 0` ⟹ `(z+1)^{Ω(m)} ≤ m`. |
| `GoldbachP3.pow_length_le_prod` | `P3/Basic.lean` | `(∀ p ∈ l, c ≤ p) ⟹ c^{len l} ≤ l.prod`. |
| `GoldbachP3.OmegaZ_eq_cardFactors_of_rough` | `P3/Basic.lean` | **`Ω_z(m) = Ω(m)` for `z`-rough `m`** — the remark of §3.1, checked against `ArithmeticFunction.cardFactors`. |
| `GoldbachP3.OmegaZ_le_cardFactors` | `P3/Basic.lean` | `Ω_z(m) ≤ Ω(m)` for all `m`, `z` (dropping factors can only lower the count). |
| `GoldbachP3.density_unitPairs` | `P3/Density.lean` | For `p` prime, `c ≠ 0`: the number of unit pairs `(a,b)` with `ab = c` in `ZMod p` is `p−1`, i.e. density `1/(p−1)`. |
| `GoldbachP3.card_unitPairs`, `card_units_zmod`, `unitPairs_eq_image`, `unitPairs_inj` | `P3/Density.lean` | The counting lemmas behind the above. |
| `GoldbachP3.card_fibre_le` | `P3/Triple.lean` | For `W ≠ 0`, the fibre of `(m,n) ↦ mn` over `W` has at most `Ω_z(W)` elements. |
| `GoldbachP3.card_fibre_le_three` | `P3/Triple.lean` | If in addition `Ω_z(W) = 3`, the fibre has at most `3` elements. |
| `GoldbachP3.card_biUnion_fibre_le` | `P3/Triple.lean` | **The tripling count.** For a finite set `S` of nonzero `W` with `Ω_z(W) = 3`, the union of the fibres has at most `3·\|S\|` elements, i.e. `\|𝒜_N\| ≤ 3N₃`. |
| `GoldbachP3.mem_fibre`, `isRoughL_of_dvd` | `P3/Triple.lean` | Unfolding lemmas: membership in the fibre, and `z`-roughness passing to divisors. |
| `GoldbachP3.fibre_eq_image` | `P3/Triple.lean` | **Exact structure of the fibre.** For `z`-rough `W`, `fibre z W = (W.primeFactors.filter (z < ·)).image (fun q => (W / q, q))`. |
| `GoldbachP3.card_fibre_eq` | `P3/Triple.lean` | The cardinality of that image. |
| `GoldbachP3.card_fibre_eq_primeFactors_card` | `P3/Triple.lean` | **`card (fibre z W) = ω(W)`** for `z`-rough `W` — the equality behind the table of §3.2. |
| `GoldbachP3.card_fibre_eq_omega` | `P3/Triple.lean` | `card (fibre z W) = ω(W)` against Mathlib's `ArithmeticFunction.cardDistinctFactors`, i.e. `3 − \|fibre\| = 3 − ω(W)` in the vocabulary of `e(N)`. |
| `GoldbachP3.card_fibre_eq_three`, `_two`, `_one` | `P3/Triple.lean` | The three rows of the §3.2 table: `q₁q₂q₃` ↦ `3`, `q²r` ↦ `2`, `q³` ↦ `1`. |
| `GoldbachP3.fibre_disjoint` | `P3/Triple.lean` | **The fibres are pairwise disjoint**: `W₁ ≠ W₂` ⟹ `Disjoint (fibre z W₁) (fibre z W₂)`. A pair determines its product `W`, hence its index. |
| `GoldbachP3.card_biUnion_fibre` | `P3/Triple.lean` | **`\|⋃\| = Σ\|fibre\|`**: on any index set the union of the fibres is a *disjoint* union, so `card_biUnion_le` becomes an equality. |
| `GoldbachP3.deficit_eq_sum` | `P3/Triple.lean` | **The deficit identity.** If every fibre has at most three elements then `3·\|S\| − \|⋃_{W∈S} fibre W\| = Σ_{W∈S} (3 − \|fibre W\|)`, i.e. `e(N)` of (3.1) is a sum of *local* deficits. |
| `GoldbachP3.deficit_eq_sum_of_omega3` | `P3/Triple.lean` | The same identity under the hypothesis actually available in §3.3, `Ω_z(W) = 3` for `W ≠ 0`. |
| `GoldbachP3.deficit_mem` | `P3/Triple.lean` | Each local deficit lies in `{0,1,2,3}`. |
| `GoldbachP3.density_bound` | `P3/Main.lean` | **The arithmetic core of the main theorem.** Given `Am = 3T`, `Am ≤ 3·N₃·V₁·F`, `C ≥ Iz·V₁·(1−ε)`, `N₃ ≤ P₃·Iz`, `F ≤ F₅₂`, `P₃F₅₂ ≤ 0.206248`, `ε ≤ 0.312` ⟹ `T ≤ (3/10)·C`. |
| `GoldbachP3.slack_positive` | `P3/Main.lean` | `0.206248 < 3/10`. |
| `GoldbachP3.eta0_eq` | `P3/Main.lean` | `η₀ = 5⁻⁵ = 1/3125`. |
| `GoldbachP3.p3f52_inflated_le` | `P3/Main.lean` | **`P₃F(5/2)/(1−2η₀) ≤ 0.206248`** — the appendix-C arithmetic of `hscale`, checked by `norm_num`, with margin `3.26·10⁻⁸`. |
| `GoldbachP3.p3f52_le_inflated_ceiling` | `P3/Main.lean` | The same bound in the form `P₃F(5/2) ≤ 0.206248·(1−2η₀)`. |
| `GoldbachP3.eta0_lt_eps` | `P3/Main.lean` | `η₀ ≤ 0.312`, i.e. the `o(1)` of §6.2 is inside the error budget of `density_bound`. |
| `GoldbachP3.p3f52_le_plain` | `P3/Main.lean` | **The bridge the paper performs in one line**: the enclosure is on the *inflated* quantity, and `1 − 2η₀ ≤ 1` gives the plain `P₃F(5/2) ≤ 0.206248` that `density_bound` consumes. |
| `GoldbachP3.main_bound_concrete` | `P3/Main.lean` | **`density_bound` with no free numerical parameter**: `P₃ = 0.1446572`, `F(5/2) = 1.424858`, `η₀ = 1/3125` all plugged in, so the statement is about the published constants rather than about a symbol. |
| `GoldbachP3.final_constant_lt` | `P3/Main.lean` | End to end: `0.206248/(1−2η₀) < 3/10`. |

**Verification.** Compiled with Lean `v4.36.0` + Mathlib (pinned commit in
`lean/lakefile.toml`). `#print axioms` on each named theorem reports exactly
`[propext, Classical.choice, Quot.sound]` — the three standard Mathlib axioms. There is
no `sorry`, no `axiom` declaration, no `native_decide`, and no `partial` in `P3/Basic`,
`P3/Density`, `P3/Main`, `P3/Triple`.

Reproduce with:

```
cd lean
lake exe cache get          # ~2 GB of prebuilt Mathlib oleans
lake env lean P3/Combined.lean
```

The last command prints exactly **thirty-four** `#print axioms` lines —
`pow_length_le_prod`, `pow_cardFactors_le_of_rough`,
`cardFactors_le_four_of_rough`, `OmegaZ_eq_cardFactors_of_rough`,
`OmegaZ_le_cardFactors`, `unitPairs_inj`, `unitPairs_eq_image`,
`card_units_zmod`, `card_unitPairs`, `density_unitPairs`, `card_fibre_le`,
`card_fibre_le_three`, `card_biUnion_fibre_le`, `fibre_eq_image`,
`card_fibre_eq`, `card_fibre_eq_primeFactors_card`, `card_fibre_eq_omega`,
`card_fibre_eq_three`, `card_fibre_eq_two`, `card_fibre_eq_one`,
`fibre_disjoint`, `card_biUnion_fibre`, `deficit_eq_sum`,
`deficit_eq_sum_of_omega3`, `deficit_mem`, `density_bound`, `slack_positive`,
`eta0_eq`, `p3f52_inflated_le`, `p3f52_le_inflated_ceiling`, `eta0_lt_eps`,
`final_constant_lt`, `p3f52_le_plain`, `main_bound_concrete` —
and nothing else means success.

### Two caveats on `density_bound`

1. **It is conditional.** `density_bound` does not prove `T ≤ (3/10)C` for the actual
   Goldbach sets. It proves that *if* the sieve bound, the fundamental lemma with
   relative error `ε`, and the volume asymptotics all hold with the stated constants,
   *then* the density is below `3/10`. The hypotheses are exactly the un-formalised
   inputs of §2 below. What is gained is that the arithmetic connecting them — the
   place where a factor of 3 or a mis-multiplied `1/(1−2η₀)` would hide — is checked.
2. **It uses `0.206248`, not `0.206116`.** Two numbers are easy to confuse here, and the
   paper states both. The **sharp** one comes from the upper ends of the `J₃`, `J₄`
   intervals of §5.3: `0.206115827491/(1−2η₀) = 0.2062478261`, which the theorem's
   `0.206248` ceiling clears by `1.7·10⁻⁷`. The one **Lean verifies** is deliberately
   looser: `P₃_upper = 0.1446572` and `F52_upper = 1.424858` are each rounded up
   *before* multiplying, giving `0.2061159686776`, hence `0.2062479674` — still under
   the ceiling, but only by `3.26·10⁻⁸`. Both are correct; the Lean path is stated on
   rounded rationals because `norm_num` has to close the goal, and that is precisely
   why the paper's ceiling is on the *inflated* quantity rather than on `P₃F(5/2)`
   itself. Rounding `P₃F(5/2)` up to six decimals first and dividing afterwards would
   make the bound false (`0.206116/0.99936 = 0.206248...`, i.e. exactly at the
   ceiling). The hypothesis `ε ≤ 0.312` then absorbs the inflation via
   `0.30 × (1 − 0.312) = 0.2064 > 0.206248`; that margin is thin (`1.52·10⁻⁴`) but the
   implication is valid.

---

## 2. NOT verified by machine

| Input | Where used | Why not formalised |
|---|---|---|
| **Fouvry–Tenenbaum, Lemma 4.10** (convolution principle; level `Q ≤ X^{1/2}/(log X)^A`) | §5, hypothesis of `density_bound` | Not in Mathlib. Formalising a 2022 Trans. AMS paper on multiplicative functions in APs is a multi-year project on its own. |
| **Siegel–Walfisz** (`ψ(x;q,a) = x/φ(q) + O(x exp(−c√log x))`, uniform `q ≤ (log x)^A`) | §5 | Not in Mathlib. The standard proof needs the Landau–Page theorem and a zero-free region; Mathlib has neither as of v4.36.0. |
| **Brun–Titchmarsh** | §6 | Not in Mathlib. |
| **Volume asymptotics** `N_k = (N/3L)J_k(1+θ_k)`, `\|θ_k\| ≤ C₁/L = 16/L` | §3, `hP3` | Elementary but long: four-dimensional lattice-point/volume estimates with six tracked error terms (`final/25-补篇A-体积渐近.md` §A.8). Not attempted. |
| **`Σ_k J_k = 5ω(5)`** as an identity | §3 | The numerical check (`final/27-补篇C-数值包围.md`) is a script, not a proof. The closed form is proved in prose in `final/25-补篇A-体积渐近.md` Lemma A.8 only. (`J₅ = 0` because `𝒟₅` is a null set — this is the analytic shadow of the machine-checked `cardFactors_le_four_of_rough`.) |
| **The numerical enclosures** `J₃, J₄ ∈ [·,·]`, `P₃F(5/2) ≤ 0.206115827491` | §3, `hscale` | The *interval arithmetic* is Python (`scripts/h20rigor3.py`, `h20rigor4.py`, `h20rigor5_iv.py`, `final/27-补篇C-数值包围.md`), not Lean. What Lean *does* check is the arithmetic **on** the enclosure: `p3f52_inflated_le`, `p3f52_le_inflated_ceiling`, `p3f52_le_plain`, `eta0_lt_eps` and `main_bound_concrete` take `P₃_upper = 0.1446572` and `F52_upper = 1.424858` and derive `≤ 0.206248` inside the proof assistant. The step from the Python interval to those two rationals is human. |
| **The linear sieve with weights** (Rosser–Iwaniec, `F(5/2) = (4/5)e^γ`) | §6 | Not in Mathlib. `final/26-补篇B-带权线性筛.md` fills the gap in prose. |
| **Selberg upper-bound strengthening** (§8) | §8 | Not formalised, and depends on a numerical `G(N^{1/4})` that is not enclosed. |

So: **the paper's Theorem is not machine-checked.** What is machine-checked is the
arithmetic inequality at its centre, plus the elementary counting lemmas that are
usually waved through with "obviously":

- `Ω(m) ≤ 4` for `z`-rough `m < (z+1)^5` (`P3/Basic.lean`), which is why `J₅ = 0`;
- `g(p) = 1/(p−1)` for the sieve density, i.e. `κ = 1` and not `2` (`P3/Density.lean`);
- `|𝒜_N| ≤ 3N₃`, the fibre bound behind the tripling count (`P3/Triple.lean`);
- `|fibre W| = ω(W)` exactly, and `3|S| − |⋃_W fibre W| = Σ_W (3 − |fibre W|)`, i.e. the
  deficit `e(N)` of (3.1) is a sum of local deficits (`P3/Triple.lean`).

None of them is deep. They are formalised because each is a place where an
off-by-one would silently change a constant in the final bound. (There are 39 named
theorems in all: **6** in `P3/Basic.lean` — four roughness lemmas and two bridging
`Ω_z` to Mathlib's `Ω`; **5** in `P3/Density.lean` — the mod-`p` unit-pair count and its
density; **19** in `P3/Triple.lean` — three forms of the fibre *bound*, four
exact-structure statements, three row restatements, five disjointness/deficit results
and four supporting lemmas; and **9** in `P3/Main.lean` — the constant arithmetic. Five
of the 39 are helpers used only inside other proofs (`le_of_mem_primeFactorsList`,
`mem_fibre`, `isRoughL_of_dvd`, `filter_primeFactors_of_rough`,
`fibre_pairwiseDisjoint`) and are not audited, so the command above prints 34
`#print axioms` lines for the remaining 34. None of them is
deep — the point is that each is a place where an off-by-one would silently change a
constant.)

---

## 3. What would it take to formalise the whole thing

Ordered by decreasing tractability.

1. **The volume asymptotics** (`C₁ = 16`). Weeks of work. Elementary but fiddly; needs
   a four-dimensional box/region volume computation and careful error bookkeeping. This
   is the largest piece that is *merely* laborious.
2. **The weighted linear sieve.** Months. Rosser–Iwaniec is not in Mathlib in any form;
   `final/26-补篇B-带权线性筛.md` would have to be turned into a development from scratch.
3. **Siegel–Walfisz.** Many months to years. Requires Landau–Page; Mathlib has no
   zero-free region machinery.
4. **Fouvry–Tenenbaum Lemma 4.10.** Years. A 2022 research paper; nothing close exists
   in any proof assistant.

Consequently the honest statement is: `T ≤ 0.30|C_N|` is **proved on paper**, with the
arithmetic core **machine-checked**, and the analytic inputs **cited**. That is the
usual standard for an analytic number theory paper. It is *not* the standard of a
formal verification claim, and `README.md` does not make one.

---

## 4. Reproducing the numerics

The Python scripts in `scripts/` recompute every number quoted in `final/24-PROOF-定理与证明.md` §10 and
`final/27-补篇C-数值包围.md`. They need `numpy`/`scipy`/`sympy`; `final/09-复现指南.md` has the commands and the
expected output. None of them is needed to read the proof.
