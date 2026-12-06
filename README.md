# Central rough candidates: at most 20.63 % have a complement with exactly three prime factors

> **Status.** A complete, **unconditional** analytic proof, written as a paper draft.
>
> * **Not peer reviewed**, not submitted, not on arXiv. No qualified human has read it.
> * **Not fully formalised in Lean.** The arithmetic core *is* machine-checked
>   (`lean/P3/`: zero `sorry`, axioms `propext / Classical.choice / Quot.sound`); the
>   analytic inputs are cited, not verified. The split is spelled out — per theorem, with
>   its script and its expected value — in [`VERIFICATION.md`](VERIFICATION.md) and at
>   length in [`FORMALIZATION.md`](FORMALIZATION.md). **Please read one of those before
>   quoting the word "verified".**
> * The volume-asymptotic constant is explicit (`C₁ = 16`, Appendix A §A.8) and so is
>   the Fundamental-Lemma error (`η₀ = 3.2·10⁻⁴`, Lemma 9.1), but the implicit constant
>   of the Fouvry–Tenenbaum convolution principle is not, so the statement is "for all
>   sufficiently large even `N`", not numerically quantified. **Why, and what would be
>   needed to change it, is worked out in [`final/29-N0-路线图.md`](final/29-N0-路线图.md) and
>   [`final/30-有效化的可行性.md`](final/30-有效化的可行性.md)** — the short version is that the constant
>   cannot be extracted, because the chain passes through Siegel–Walfisz and therefore
>   through Siegel zeros, whose existence is undecidable in principle. It is not a
>   computation that is merely laborious.
>
>   Two conditional numbers *have* been computed: assuming GRH one gets
>   `N₀ ≈ 10^70`, and assuming no Siegel zero `N₀ ≈ 10^{37770}` (`scripts/h22n0.py`).
>   Unconditionally the gap is one specific missing lemma — an effective form of
>   Fouvry–Tenenbaum Lemma 4.10 — and [`final/30-有效化的可行性.md`](final/30-有效化的可行性.md) shows that
>   each of the six existing substitutes fails on our parameters for a precise,
>   checkable reason.
>
>   [`final/31-有效化-链条闭合.md`](final/31-有效化-链条闭合.md) takes that lemma apart into four pieces and
>   settles three of them: the small-modulus range goes through Khale's explicit
>   Vinogradov–Korobov zero-free region, the large-modulus range was already explicit
>   via Brun–Titchmarsh, and the one possible Siegel-zero modulus is subtracted by
>   Johnston's alternating sum at a cost of `R ≤ 1.707` against an allowance of `2.075`.
>   **What is left is exactly one thing: an effective version of the BFI dispersion
>   argument.** If that is supplied, the theorem becomes explicit with
>   `N₀ = exp(5.09·10^5) ≈ 10^{2.21·10^5}` (the threshold is dominated by the
>   Vinogradov–Korobov input, not by the sieve: the sieve side is already fine from
>   `log N ≥ 167`). Note that Khale's region still permits one real zero, so even that
>   number carries the "no Siegel zero for a finite set of moduli" hypothesis.
>
>   That last item is **not** blocked on access: BFI published their own correction
>   ([arXiv:1903.01371](https://arxiv.org/abs/1903.01371), 2019), which states that
>   *"the corrections do not affect the statements of any of the theorems in the
>   paper"*, and both of its provisions are harmless here (the weakened Kloosterman
>   bound reverts to its old form when `S = 1`, which is our case, and the other costs
>   only `x^ε`). BFI II is downloadable as a scan (GDZ) and needs OCR; BFI III, which
>   is the one that pushes the level to `4/7`, is not needed at all. What remains is
>   constant-chasing in a published argument — months of work, not a missing paper.
> * **Authorship:** written by an AI agent under human direction; see
>   [Authorship](#authorship-a-humanai-collaboration-stated-plainly) below.
>
> Theorem and proof: `final/24-PROOF-定理与证明.md`. Appendices: `final/25-补篇A-体积渐近.md`, `final/26-补篇B-带权线性筛.md`, `final/27-补篇C-数值包围.md`.
> `N₀` discussion: `final/29-N0-路线图.md`, `final/30-有效化的可行性.md`, `final/31-有效化-链条闭合.md`.

---

## The theorem

Fix a large even `N`, put `z = ⌊N^{1/5}⌋`, and let

```
C_N = { m ∈ (N/3, 2N/3] : P⁻(m) > z  and  P⁻(N − m) > z }
```

be the **central rough candidates** (both `m` and its complement are free of prime
factors `≤ z`). Write `Ω(·)` for the number of prime factors counted with
multiplicity. Then

```
#{ m ∈ C_N : Ω(N − m) = 3 }  ≤  0.206248 · |C_N| · (1 + o(1))  <  0.30 · |C_N| .
```

Sharper, and rigorous: `P₃·F(5/2) ≤ 0.206115827491` and the Fundamental-Lemma
error factor is `1/(1−2η₀) = 1.00064`, giving `≤ 0.206248`, i.e. **headroom 1.454560×**,
absolute gap `≥ 0.093752` (31.2507 % of the threshold).

Replacing the linear sieve by a Selberg upper-bound sieve improves the constant to
`0.163581` (headroom 1.834×), at the cost of an unquantified `G(N^{1/4})`.

## The one-page logic

```
T_N ≤ ⅓·|𝒜_N*| + e*(N)/3               tripling count      (§2)
    ≤ ⅓·3N₃·V₁(z)·F(5/2)              linear sieve        (§6)
⟹  T_N/|C_N| ≤ (N₃/|I_z|)·F(5/2)·(1+η)/(1−η)
                                      V₁ cancels exactly  (Fund. Lemma, §9, |η| ≤ η₀)
             = P₃·F(5/2)/(1−2η₀)
             ≤ 0.144657108 × 1.424857934 / (1 − 6.4·10⁻⁴)
             = 0.206248  <  0.30 .
```

The technical core is the **exact cancellation of the sieve factor `V₁`** between
numerator and denominator: both are sifted by the *same* condition `P⁻(N−m) > z`,
so the two `V₁`'s are literally the same number.

> **A correction worth flagging.** Earlier versions wrote `|C_N| = |I_z|·V₁·(1+O(1/L))`.
> That is wrong: the Fundamental Lemma at this sifting depth (`s = log X/log z → 5`)
> has error `e^{−s log s + O(s)} → 3.2·10⁻⁴`, not `O(1/L) ≈ 10⁻⁷` — three orders of
> magnitude larger. Fixing it costs only the factor `1.00064` and the theorem survives,
> but it also **rules out the "safer" alternative of using a lower-bound sieve**:
> `|C_N| ≥ |I_z|V₁ f(5/2)` gives `0.1446571 × 1.424858 / 0.577730 = 0.3568 > 0.30`,
> a hard failure. The asymptotic form is indispensable; see Lemma 9.1.

| ingredient | what it is | status |
|---|---|---|
| §2 tripling count | each `W` with `Ω_z = 3` gives 3 *slots*; distinct pairs are `μ(W) ∈ {1,2,3}`, so `\|𝒜_N\| = 3N₃ − e(N)` and `\|𝒜_N*\| = 3T_N − e*(N)` with `e(N) = O(N^{4/5})`. The defect points the *wrong* way for `T_N ≤ ⅓\|𝒜_N*\|` (a repeated prime factor shrinks the fibre), so the proof uses `T_N ≤ ⅓\|𝒜_N*\| + e(N)/3`; the extra term is `o(N₃)` and is absorbed by `(1+o(1))` | elementary |
| §3 `N_k = (N/3L)·J_k·(1+θ_k)`, `\|θ_k\| ≤ 16/L` | Buchstab volume asymptotics; `J₁ = 1`, `J₂ = ln 4` **exact** | Appendix A §A.8 |
| §4 local density `1/φ(d)` | `p ≤ z` ⟹ `p ∤ m`, `p ∤ n`; one residue class out of `p−1` | elementary |
| §5 distribution level `θ = 1/2` | Fouvry–Tenenbaum convolution principle (Lemma 4.10), `Q ≤ X^{1/2}/(log X)^A`; `β = 1_{n>z prime} ∈ SW(1,K)` unconditionally | published theorem (Trans. AMS **375** (2022) 245–299, DOI 10.1090/tran/8442) + §5.4 |
| §6 `F(5/2) = (4/5)e^γ` | Rosser–Iwaniec linear sieve, `s = log D/log z = (1/2)/(1/5) = 5/2` | Appendix B |
| §9 Fundamental Lemma | `\|C_N\| = \|I_z\|V₁(1+η)`, `\|η\| ≤ η₀ = e^{−s log s + O(s)} → 3.2·10⁻⁴` | Iwaniec Thm 2.2 / Opera de Cribro Thm 6.9 |
| appendix C | `J₃, J₄` enclosed by **strict** intervals: partial-fraction reduction to 1-D + piecewise monotonicity (+ `fsum` float accounting, + `mpmath.iv`) | `scripts/h20rigor3.py`, `h20rigor4.py`, `h20rigor5_iv.py` |

**Not used anywhere:** GRH, Elliott–Halberstam, Bombieri–Vinogradov, BFI,
well-factorable weights, the Selberg eigenvalue conjecture, the `21/41`
distribution level of `τ₃`, or the `x^{2/7}` threshold of Fouvry–Tenenbaum §5.

## What was ruled out along the way

`archive/06-已否决路线清单.md`, `archive/07-瓶颈与可行方案.md`, `archive/14-PROOF-main.md`–`archive/23-PROOF-final-v3-superseded.md` record the dead ends, so they need not be
re-derived:

* a `d̃_S`-weight combinatorial ledger (unconditional, but only reaches `0.159`–`0.177`
  and cannot be pushed below the threshold by sieving — the merged weight loses a factor
  `F(5/2)` that the `Ω_z = 3` weight does not);
* Selberg's quadratic form on the merged weight: `R_min → 1.3346 > 1`, structurally dead;
* `θ`-allocation schemes (`θ = u₃`, `θ = (2/3)(1−u₁)`, …): the uniform `θ = 1/2` already
  wins, because `s = log D/log z = 5θ` and `F` is *decreasing* in `s` on `[1,3]`;
* the circle method: `g(α) = Σ_{q₁q₂q₃} e(nα)` has minor-arc decay `0.381`, the same as
  the primes, so the obstruction is not decay but the major-arc singular series;
* a custom "`x^{1/5}` distribution theorem": unnecessary — the Fouvry–Tenenbaum
  convolution principle already covers `θ = 1/2` once one notices that `1_𝒬 ∉ SW(1,K)`
  in their paper refers to the **sum of two squares** set, not to the primes.

## Reproduction

```bash
python scripts/chk_norm2.py        # Σ_{k≤n} J_k(n) = n·ω(n) for n = 3,4,5   (< 1 min, start here)
python scripts/h20rigor3.py        # J3, J4, P3, P3*F(5/2) by monotonicity   (~5 min)
python scripts/h20rigor4.py        # same, with fsum + explicit float bound
python scripts/h20rigor5_iv.py     # same, in true mpmath.iv interval arithmetic (dps=60)
python scripts/h16v4.py 7          # N = 10^7: |I_z|, N3, |C_N|, T_N, slots vs. de-duplicated counts, e(N)
python scripts/h16v4.py 8          # N = 10^8, ~11 min
python scripts/h17dyadic.py        # dyadic block count B(N) = O(L)
python scripts/h8ledger.py 7       # Möbius identity Σ_d μ(d)A_d = T_N
python scripts/h21C1.py            # the explicit C1 = 16 bound, checked against measured θ_k
```

Python 3 + NumPy (+ SciPy for the reference quadrature). Every script takes the
**exponent** (`7` means `N = 10⁷`).

Measured values (full enumeration):

| `N` | `\|I_z\|` | `N₃` | `N₃/\|I_z\|` | `\|C_N\|` | `T_N` | `T_N/\|C_N\|` | `\|𝒜_N\|` vs `3N₃` | `\|𝒜_N*\|` vs `3T_N` |
|---|---|---|---|---|---|---|---|---|
| `10⁷` | 545,289 | 60,510 | 0.110969 | 158,418 | 17,515 | **0.110562** | 181,530 ✓ (set: 177,816) | 52,545 ✓ (set: 51,471) |
| `10⁸` | 4,957,370 | 618,183 | 0.124700 | 1,305,242 | 162,830 | **0.124751** | 1,854,549 ✓ (set: 1,833,930) | 488,490 ✓ |

> The "set" figures are the de-duplicated counts: `|𝒜_N| = 3N₃ − e(N)` with `e(N) = 3,714` at `10⁷` (2.05 %) and `20,619` at `10⁸` (1.11 %), i.e. the defect decays like `N^{−1/5}`. Only `|𝒜_N*| ≤ 3N₃` is ever used, so the defect cannot weaken the bound; see `final/24-PROOF-定理与证明.md` Lemma 2.1.

Both converge from below to `P₃ = 0.1446571`, and the bound-to-truth ratio converges to
`F(5/2) = 1.424858` — i.e. the only waste in the argument is the sieve loss itself.

The explicit constants, checked numerically (`h21C1.py` solves for `c_k = θ_k·L`):

| `N` | `c₁` | `c₂` | `c₃` | `c₄` |
|---|---|---|---|---|
| `10⁷` | +0.737 | −1.097 | −4.505 | −9.144 |
| `10⁸` | +0.741 | −0.512 | −2.924 | −6.153 |

All satisfy `|c_k| < 16 = C₁`, and `c₄` is still moving toward `−6.15` — consistent with
`θ_k = O(1/L)` rather than a numerical accident.

## Layout

The repository has exactly three kinds of material, and nothing else: **the paper**,
**the verification**, and **the record**.

```
── read these ──────────────────────────────────────────────────────────────
README.md           this file
VERIFICATION.md     ⭐ one page: what is machine-checked, what is numerically
                       checked, what is only argued, what is only cited
PAPER.md            self-contained paper draft (English; ⟦HERE⟧ / ⟦EXT⟧ marks)
final/              the final documents, Chinese, 10 files
  ├ 00-STATUS.md                     current state, key constants, honest gaps
  ├ 01-问题与归约链.md                the six-step reduction chain
  ├ 09-复现指南.md                    how to reproduce every number, and the
  │                                  GitHub-rendering post-mortem (§7)
  ├ 24-PROOF-定理与证明.md            the main theorem (14 sections) ← the paper
  ├ 25-补篇A-体积渐近.md               appendix A: volume asymptotics (C₁ = 16)
  ├ 26-补篇B-带权线性筛.md             appendix B: weighted linear sieve
  ├ 27-补篇C-数值包围.md               appendix C: enclosures for J₃, J₄
  └ 29/30/31                         N₀: roadmap, feasibility, gap closure
── verification ────────────────────────────────────────────────────────────
FORMALIZATION.md    what Lean checks and what it does not ← read before
                       quoting the word "verified"
lean/               Lake package, Lean 4.36.0 + Mathlib; P3/{Basic,Density,
                       Main,Triple}.lean; Combined.lean prints 34 axiom lines
scripts/            13 live scripts — these produce every number in the paper
  ├ chk_norm2.py        ΣJ_k = n·ω(n), the normalisation identity
  ├ h20rigor3/4/5_iv.py J₃, J₄ enclosures (three independent methods)
  ├ h16v4.py, h17dyadic.py, h8ledger.py, h21C1.py, h15verify.py, h22n0.py,
  │ h23nstar.py         the remaining numeric assertions
  └ lint_md_math.py     check/fix the math constructs CommonMark escapes
data/               recorded stdout of the above
── the record ──────────────────────────────────────────────────────────────
CHANGELOG.md        every correction, every refuted claim, newest first
NOTICE.md           attribution, references, "not peer reviewed"
archive/            21 files: superseded drafts, dead ends, methodology
scripts/archive/    168 one-off exploratory scripts
LICENSE, LICENSE-CC-BY-4.0, LICENSING.md, CITATION.cff
```

**The rule that keeps this navigable:** `final/` and `PAPER.md` contain only the
conclusions. Anything of the form "we used to think X" goes into `CHANGELOG.md`
instead. If a reader has to know about a past error to avoid repeating it, the error
gets a short block in `final/` **and** a full entry in `CHANGELOG.md`.

> **Reading the formulas.** The mathematics is written for the *English* rendering of
> this page and is verified to render correctly there. Every displayed formula sits in
> a ```` ```math ```` fence, which GitHub passes to MathJax byte for byte -- so the
> source is ordinary LaTeX and can be copied straight into a `.tex` file. All 3,435
> math snippets in the repository are checked offline against MathJax, both as written
> and as delivered, and the two renderings are identical. **If you use a browser
> translation extension, switch it on only after the page has finished loading in
> English.** A translator rewrites ASCII punctuation inside the math regions, and no
> repository-side fix can defend against every extension. This is a limitation of the
> translator, not of the source; `final/09-复现指南.md` §7 has the full post-mortem.

## Citation and licence

If you want to cite or build on this, the repository is citable as-is. A `CITATION.cff`
is included, so GitHub's "Cite this repository" button works.

```
TLSxty (dir.), written by an AI agent (DeepSeek-V4.1-Flash, build 1017, reasoning max,
DeepSeek Harness) under human direction. Central rough candidates: at most 20.63 % have a
complement with exactly three prime factors. Unrefereed paper draft, 2026.
https://github.com/TLSxty/goldbach-omega3-density
```

**Please cite it as an unrefereed preprint draft and say so when you do.** If the
mathematics turns out to be wrong, the citation should be retractable, and the easiest way
to keep that possible is to be explicit about its status from the start.

Licensing is split by material type:

| Material | Licence | Why |
|---|---|---|
| `scripts/`, `lean/` (code) | **MIT** | Permissive, so the code can be dropped into a proof assistant project or a paper's companion repository without friction |
| `final/`, `archive/`, `PAPER.md`, `README.md`, `NOTICE.md`, `FORMALIZATION.md` (prose) | **CC BY 4.0** | Attribution is the point: if this argument is reused, its provenance and its unrefereed status should travel with it |

Attribution in both cases can be satisfied by the citation above. [`LICENSING.md`](LICENSING.md)
is the per-path map, [`LICENSE`](LICENSE) is the MIT text (this is what GitHub's badge
detects, and it covers only the code), and [`LICENSE-CC-BY-4.0`](LICENSE-CC-BY-4.0) is the
unmodified Creative Commons legal code.

## Status

Draft, unpublished, not peer reviewed. Compiled `2026-12-04`.

### Machine-checked vs. paper-only

| | |
|---|---|
| **Machine-checked (Lean 4.36.0 + Mathlib)** | `Ω ≤ 4`; sieve density `g(p) = 1/(p−1)`; the tripling-count fibre bound `\|𝒜_N\| ≤ 3N₃`; `density_bound` — the 40-line arithmetic implication that turns the sieve bound + Fundamental Lemma + volume asymptotics into `T ≤ (3/10)C` |
| **Paper only** | Fouvry–Tenenbaum Lemma 4.10; Siegel–Walfisz; Brun–Titchmarsh; the volume asymptotics `C₁ = 16`; the weighted linear sieve; the Selberg strengthening; every numerical enclosure |

So: **the theorem is proved on paper, not verified by machine.** What the machine
checks is the place where a stray factor of 3 or a missed `1/(1−2η₀)` would hide.
Full detail, including what formalising the rest would cost, is in
[`FORMALIZATION.md`](FORMALIZATION.md).

**Reference verification (2026-12-04).** Fouvry–Tenenbaum, the only published
ingredient, is *Trans. Amer. Math. Soc.* **375** (2022), no. 1, 245–299,
DOI [10.1090/tran/8442](https://doi.org/10.1090/tran/8442) — **formally published**,
so it can be cited by journal rather than as a preprint. Lemma numbering was checked
against arXiv v4 (the current version) and is identical to v2: Lemma 4.10 is the
convolution principle, and its statement contains **no `x^{2/7}` restriction** —
that threshold appears only in Lemmas 4.7/4.8/4.9, which additionally require the
sifting condition (4.9) `P⁻(n) > e^{(log₂ n)²}`.

## Authorship: a human–AI collaboration, stated plainly

**This paper was written by an AI agent, working under human direction, in a single
extended session.** We are stating this prominently and specifically, because the
usual vague acknowledgement ("the authors thank an AI assistant for helpful
discussions") would misrepresent what happened here.

### Who did what

| | Human | AI agent |
|---|---|---|
| **Role** | Direction, budget, source scepticism | All mathematics, all writing, all code |
| **Model** | — | **DeepSeek-V4.1-Flash (build 1017)**, reasoning level **max** |
| **Harness** | — | DeepSeek Harness (DSH), agentic coding environment |
| **Time** | Continuous supervision over ~2 days | One session, ~10⁸ input tokens |

**The AI did the load-bearing work.** Specifically, the agent:

* found the reduction to a one-dimensional sieve and the **tripling count**
  `T_N ≤ ⅓|𝒜_N^*| + e(N)/3` (as a set, `|𝒜_N| = 3N₃ − e(N)` with `e(N) = O(N^{4/5})`;
  the `e(N)/3` term is needed because the defect points the wrong way) that makes
  the sieve one-dimensional (§3 of `PAPER.md`, §2 of `final/24-PROOF-定理与证明.md`);
* discovered that the sieve factor `V₁` **cancels exactly** between numerator and
  denominator, which is the entire reason the bound reaches `0.206` instead of `0.35`;
* located **Fouvry–Tenenbaum Lemma 4.10** as the distribution-level input, and verified
  it against the published version line by line;
* computed the volume asymptotics, the constant `C₁ = 16`, the strict enclosures
  `J₃, J₄`, and every number in §10;
* wrote the Lean formalisation, found and fixed its own errors, and produced the
  numerical scripts;
* **found and corrected its own serious mistakes** — the `O(1/L)` error order
  (three orders of magnitude wrong), the `𝒟_k` ordering constraint (which had
  corrupted `J₃` and `J₄`), the `1_𝒬 ∉ SW(1,K)` misreading, the normalisation
  `Σₖ Jₖ = 5e^{−γ}` (wrong; it is `5ω(5)`, where `ω` is Buchstab), and the claim
  `|𝒜_N| = 3N₃` as an identity between sets (wrong; the equality holds only for
  counted slots, with defect `e(N) = O(N^{4/5})`).

The human's contribution was two conceptual observations — both decisive at the moment
they were made — plus one persistent line of questioning:

1. **The tripling count** (§3 of `PAPER.md`) — replacing the earlier `c(W) ∈ {1,2}` case
   analysis by counting each product three times. (Suggested from a non-specialist's
   intuition about "why not count the factorisations directly"; it took the agent several
   hours to see that it worked. The multiplicity defect `e(N)` came later, and the human's
   original suggestion was in the *slot* form, which is the form that is correct.)
2. **The `1_𝒬` correction** — the observation that in Fouvry–Tenenbaum the set `𝒬` is
   the **sums of two squares**, not the primes, so `1_𝒬 ∉ SW(1,K)` says nothing about
   the prime indicator. This unblocked a bottleneck the agent had declared closed. It
   is the single most important step in the whole project.
3. **Asking *why*, twice, instead of accepting a verdict.** On being told "the `SW`
   step is ineffective, `N₀` cannot be given", the human pushed back rather than
   accepting it; on being told the only route was BFI's dispersion argument, the human
   again said "let us try anyway". That is what produced `final/30-有效化的可行性.md`–`final/31-有效化-链条闭合.md` and the
   split of the gap into `(S1)`–`(S4)`. Whether the tokens were worth it is still open;
   the honest answer is that it changed the *description* of the result — from "a gap"
   to "one identifiable gap with three of its four parts closed" — without closing it.

Plus: deciding to abandon the original platform framing, insisting on honest
bookkeeping of what had been refuted, and paying for the tokens.

> **A note on the platform framing.** This work started life as an attempt at a
> competitive "lemma-claiming" platform, where the deliverable is a single Lean file
> and the reward is a leaderboard. That framing was abandoned early, for two reasons:
> the deliverable here is a paper, not a Lean module; and the platform's incentive
> structure (claim fast, submit often) is directly opposed to the one that makes an
> analytic proof work (slow down, write down what you refuted, and check the constants).
> Nothing in this repository was submitted to, or derived from, that platform's
> infrastructure; all the numbers come from scripts included in `scripts/`.

### Why we are saying this

Three reasons, in order of importance.

1. **Honesty about provenance.** A reader is entitled to know that no human number
   theorist checked this. The corrections listed in `NOTICE.md` are exactly the kind of
   error a referee catches and a lone agent does not; there may well be more.
2. **Calibration.** Claims about what large language models can and cannot do in
   mathematics are usually made without a concrete artefact. This is one: a complete
   unconditional proof draft, with its mistakes documented, its formalised core
   machine-checked, and its unformalised inputs named. Judge it on its merits.
3. **It is a data point about a Chinese model.** DeepSeek-V4.1-Flash is a domestic
   (Chinese) model. That a model of this class produced a publishable-shaped proof
   draft in analytic number theory — with the human supplying direction and two key
   insights, and the model supplying everything else — is, we think, worth recording
   regardless of whether the theorem survives review.

### What this does **not** claim

* It is **not** a claim that the theorem is correct. No referee has seen it.
* It is **not** a claim that AI "solved Goldbach". It proves a bound on
  `Ω(N−m) = 3` inside a sifted set; the actual conjecture is about `Ω(N−m) = 1`.
* It is **not** a claim that the human contribution was small. Insight (2) above is
  the reason this paper exists at all; without it the project was dead.

If you are a number theorist and you find an error, please open an issue. The
repository's purpose is to be checked.
