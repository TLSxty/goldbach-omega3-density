# NOTICE

## Status

**A paper draft containing a complete, unconditional analytic proof.** It has *not* been
peer reviewed, *not* submitted anywhere, and *not* formalised in Lean
(a **conditional** core — the arithmetic inequality plus the `Ω_z ≤ 4` and local-density
lemmas — *is* machine-checked in Lean 4.36.0 + Mathlib: `P3/Basic.lean`,
`P3/Density.lean`, `P3/Main.lean`, no `sorry`, axioms only `propext / Classical.choice /
Quot.sound`). The volume-asymptotic constant `C₁ = 16` and the Fundamental-Lemma error
`η₀ = e^{−s log s + O(s)} → 3.2·10⁻⁴` are explicit; the implicit constant of the
Fouvry–Tenenbaum convolution principle is not, so the theorem is "for all sufficiently
large even `N`", not numerically quantified. "Unconditional" here means: the only
external inputs are published theorems, and no unproven hypothesis (GRH,
Elliott–Halberstam, Bombieri–Vinogradov, BFI, Selberg's eigenvalue conjecture, the
`21/41` level of `τ₃`, …) is assumed.

Compiled `2026-12-04` from a private working session. **The author is an AI agent**
(DeepSeek-V4.1-Flash, build 1017, reasoning level max, running in DeepSeek Harness),
working under human direction. See the "Authorship" section of `README.md` for the
exact division of labour. The human contributor is not a professional number theorist.
The material is offered because the *reduction* turned out to close: the target
reduces to one published theorem plus the elementary lemmas that a referee would
otherwise have to re-derive — the fibre bound behind the tripling count, `Ω ≤ 4` for
`z`-rough integers, and the sieve density `g(p) = 1/(p−1)`. Three of those are
machine-checked (`lean/P3/`), as is the arithmetic core of the main inequality.

> **Nobody qualified has checked this.** The corrections below are the kind a referee
> catches and a lone agent does not. Assume there are more. §2, §5 and Lemma 9.1 of
> `final/24-PROOF-定理与证明.md` are where the argument is load-bearing.

> **One correction to flag.** Early versions wrote `|C_N| = |I_z|·V₁·(1+O(1/L))`. That is
> wrong: the fundamental lemma at sifting depth `s = log X/log z → 5` has error
> `e^{−s log s + O(s)} → 3.2·10⁻⁴`, not `O(1/L) ≈ 10⁻⁷`. The correction costs the factor
> `1/(1−2η₀) = 1.00064` and the theorem survives (`0.206248` instead of `0.206116`), but it
> also **rules out the lower-bound-sieve alternative**: `|C_N| ≥ |I_z|V₁f(5/2)` gives
> `0.3568 > 0.30`, a hard failure. See `final/24-PROOF-定理与证明.md` Lemma 9.1.

> **The one number that is not explicit.** The Fouvry–Tenenbaum convolution principle
> supplies its error with a constant `C(A, K, ε)` that we neither extract nor bound. So
> the theorem reads "for all sufficiently large even `N`", not "for all `N ≥ N₀`" with an
> `N₀` you could write down. This is not a gap in the logic — the lemma holds for each
> fixed choice of the parameters — but a reader who wants a numerical threshold will find
> this unsatisfying. `final/24-PROOF-定理与证明.md` §14 lists it as the first open item.

## Licensing

* **Code** — `scripts/`, `lean/` — is under the **MIT** licence (`LICENSE`).
* **Prose** — `final/`, `archive/`, `PAPER.md`, `README.md`, `NOTICE.md`, `FORMALIZATION.md` — is under
  **CC BY 4.0** (`LICENSE-CC-BY-4.0`).

`LICENSING.md` is the per-path map. Attribution in both cases may be satisfied by the
citation given in `README.md` and `CITATION.cff`. When reusing the argument, please carry
its unrefereed status with it.

## What is original here (in the search that was performed — not a claim of priority)

* **The exact cancellation of the sieve factor.** The target quantity is
  `#{m ∈ C_N : Ω(N−m) = 3}` where `C_N` is the *doubly* rough set. Because numerator and
  denominator are sifted by the *same* condition `P⁻(N−m) > z`, the factor
  `V₁(z) = ∏_{3≤p≤z, p∤N}(1 − 1/(p−1))` cancels identically, and the problem becomes a
  purely multiplicative question about `Ω_z` alone. Measured agreement:
  `|C_N|/(|I_z|V₁) = 0.999979 / 1.000011` and `Num/(N₃V₁) = 0.996313 / 1.000420`
  at `N = 10⁷ / 10⁸`.
* **The tripling count** `T_N ≤ ⅓|𝒜_N*|`. Each `W` with `Ω_z(W) = 3` has exactly
  three prime factors counted *with multiplicity*, hence three *slots* `(W/qᵢ, qᵢ)` with
  `mn = W`. Two honest qualifications: the slots are not always distinct pairs (for
  `W = q²r` two coincide, for `W = q³` all three do), so as a **set**
  `|𝒜_N| = 3N₃ − e(N)` with `e(N) = O(N^{4/5})`, measured `e/(3N₃) = 2.05%` at `10⁷` and
  `1.11%` at `10⁸`; and the multiplicity is `3/2/1/0` per `W`, not the constant `3`, which
  the sieve absorbs because its bound is monotone in the total weight. What survives is the
  inequality needed. This removes a non-multiplicative constraint (`m ≤ n²`) that an
  earlier draft imposed to sharpen the count, and thereby *loosens* the sieve input while
  *tightening* the final constant from `0.245172` to `0.206248`.
* **The volume asymptotics** `N_k = (N/3L)J_k(1+θ_k)` with `|θ_k| ≤ C₁/L = 16/L` and
  `J_k = (1/k!)∫_{𝒟_k} ∏_{i<k} du_i/(u_i(1−Σu))`, `J₂ = ln 4` **exact**, and the
  identification `Σ_k J_k = 5ω(5)` — **exact** as an identity (`final/25-补篇A-体积渐近.md` Lemma A.8),
  checked numerically to `6.4×10⁻²¹` (three independent quadrature routes for `J₃, J₄`, and `5ω(5)` against their sum). The explicit constant `C₁ = 16` is assembled in
  `final/25-补篇A-体积渐近.md` §A.8 from six tracked error terms, each with a stated bound; the measured
  values are `|c_k| ≤ 9.14` at `N = 10⁷` and `≤ 6.15` at `N = 10⁸`, all below 16, and
  `c₄` is still decreasing toward its limit — consistent with `θ_k = O(1/L)`.
* **The dimension count `κ = 1`.** The pair `(m, n)` looks two-dimensional, but the
  sifting condition acts only on the product `mn`, and each product occurs at most three
  times, so this is a one-dimensional sieve with multiplicity bounded by 3. Getting the
  dimension wrong doubles the constant (`(2e^γ/s)²` instead of `2e^γ/s`) and the bound
  fails; getting the multiplicity slightly wrong costs at most a factor `3/1` on a count
  that is then compared against `3N₃` itself, which is why the defect `e(N)` is harmless.
* **The quantitative record of ~30 routes that were tried and refuted**
  (`archive/06-已否决路线清单.md`, `archive/07-瓶颈与可行方案.md`, `archive/14-PROOF-main.md`–`archive/23-PROOF-final-v3-superseded.md`), each with a script name and a number.

## What is standard

Double counting; `Ω_z(m) ≤ 4` from `(z+1)⁵ > 2N/3`; the Buchstab identity and Mertens;
Rosser–Iwaniec's linear sieve (upper-bound function `F(s) = 2e^γ/s` on `1 ≤ s ≤ 3`);
Selberg's upper-bound sieve; the fundamental lemma; the prime number theorem in
arithmetic progressions (Siegel–Walfisz) and Brun–Titchmarsh.

## References (statements and constants only — no proof of theirs is reproduced)

* É. Fouvry, G. Tenenbaum — *Multiplicative functions in large arithmetic progressions
  and applications*, **Trans. Amer. Math. Soc. 375 (2022), no. 1, 245–299**,
  DOI [10.1090/tran/8442](https://doi.org/10.1090/tran/8442) (arXiv:2004.04766).
  **Formally published**, so it may be cited by journal. **Lemma 4.10 (the convolution
  principle)** is the one external analytic input: it gives level of distribution `1/2`
  for convolutions `α ∗ β` with `β` of Siegel–Walfisz type, `Q ≤ X^{1/2}/(log X)^A`.
  The lemma numbering was checked against arXiv **v4** and is identical to v2; the
  paper's own `x^{2/7}` threshold appears **only** in Lemmas 4.7/4.8/4.9 (which
  additionally require the sifting condition (4.9) `P⁻(n) > e^{(log₂ n)²}`) and does
  **not** constrain Lemma 4.10.
  **Caution:** the `𝒬` in their `1_𝒬 ∉ SW(1,K)` is the set of **sums of two squares**,
  not the primes; the prime indicator satisfies `SW(1,K)` unconditionally
  (`‖β‖_N = π(N)^{1/2}`, so the allowed error is `N/(log N)^{A+1/2}`, far above the main
  term `π(N) = N/log N`).
* H. Iwaniec — *On the error term in the linear sieve*; and *Sieve Methods* (with
  J. Friedlander, *Opera de Cribro*, AMS Colloq. Publ. **57** (2010), §6) — the linear
  sieve and the fundamental lemma.
* H. L. Montgomery, R. C. Vaughan — *Multiplicative Number Theory I*, CUP (2007),
  Thm 6.9 (PNT with error) and §7.1 (Buchstab / `Φ(x, z)`).
* H. Halberstam, H.-E. Richert — *Sieve Methods*.
* J. Friedlander, H. Iwaniec — *Asymptotic sieve for primes* (the parity barrier) — cited
  to delimit what is *not* claimed.
* E. Bombieri, J. B. Friedlander, H. Iwaniec; J. Maynard (`arXiv:2006.07088`);
  A. Pascadi (`arXiv:2304.11696`); J. Lichtman, A. Pascadi (`arXiv:2505.00653`);
  S. Baier (`arXiv:math/0602116`) — cited because they were checked and found **not** to
  apply; none of their estimates is used.
* K. Matomäki, J. Zuniga Alterman — *Weighted sieves with switching*,
  `arXiv:2405.19063` — the tool that would be needed if the multiplicity were not
  constant; it is constant here, so this is not used.

## Reproducibility

Every number in `README.md` was produced by a script in `scripts/` on a single 16 GB
Windows machine; the recorded stdout is in `data/`. No random seeds are involved except
in sampling runs, which use `numpy.random.default_rng(20261203)` (or `20261204`).
The strict enclosures of Appendix C are pure interval arithmetic — no randomness at all.

The machine-checked core in `lean/` is reproducible from a clean machine with
`lake exe cache get` followed by `lake env lean P3/Combined.lean`; see
`FORMALIZATION.md` §1 for the expected output. Lean `v4.36.0`, Mathlib commit
`fc4f59e577feb1a4956671bc04ac18aaaf8cd842` — pinned in `lean/lean-toolchain` and
`lean/lakefile.toml`. Do not run `lake update`.

## A note on how this document was produced

This NOTICE, `README.md` and `FORMALIZATION.md` were written by the same AI agent that
produced the proof, in the same session. That means the "what is original" and "what is
standard" sections above are **self-assessments by the author**, not independent
evaluations. They are included because a reader is better served by a specific,
checkable claim than by silence — but treat every "new (in the search performed)"
above as exactly that: a search that this agent performed, over the sources it could
reach, in about two days.
