# Central rough candidates: at most 20.63 % have a complement with exactly three prime factors

> **Status.** A complete, **unconditional** analytic proof, written as a paper draft.
> Not peer reviewed, not formalised in Lean. The volume-asymptotic constant is explicit
> (`C₁ = 16`, Appendix A §A.8) and so is the Fundamental-Lemma error (`η₀ = 3.2·10⁻⁴`,
> Lemma 9.1), but the implicit constant of the Fouvry–Tenenbaum convolution principle
> is not, so the statement is "for all sufficiently large even `N`", not numerically quantified.
> See `docs/24-PROOF-final-v4.md` for the theorem and `docs/25`, `docs/26`, `docs/27`
> for the three appendices that close it.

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
#{ m ∈ C_N : Ω(N − m) = 3 }  ≤  0.206247 · |C_N| · (1 + o(1))  <  0.30 · |C_N| .
```

Sharper, and rigorous: `P₃·F(5/2) ≤ 0.206113968729` and the Fundamental-Lemma
error factor is `1/(1−2η₀) = 1.00064`, giving `≤ 0.206247`, i.e. **headroom 1.4546×**,
absolute gap `≥ 0.093753` (31.25 % of the threshold).

Replacing the linear sieve by a Selberg upper-bound sieve improves the constant to
`0.163581` (headroom 1.834×), at the cost of an unquantified `G(N^{1/4})`.

## The one-page logic

```
T_N = ⅓·|𝒜_N*|                       threefold counting  (§2)
    ≤ ⅓·3N₃·V₁(z)·F(5/2)              linear sieve        (§6)
⟹  T_N/|C_N| ≤ (N₃/|I_z|)·F(5/2)·(1+η)/(1−η)
                                      V₁ cancels exactly  (Fund. Lemma, §9, |η| ≤ η₀)
             = P₃·F(5/2)/(1−2η₀)
             ≤ 0.144655803 × 1.424857934 / (1 − 6.4·10⁻⁴)
             = 0.206247  <  0.30 .
```

The technical core is the **exact cancellation of the sieve factor `V₁`** between
numerator and denominator: both are sifted by the *same* condition `P⁻(N−m) > z`,
so the two `V₁`'s are literally the same number.

> **A correction worth flagging.** Earlier versions wrote `|C_N| = |I_z|·V₁·(1+O(1/L))`.
> That is wrong: the Fundamental Lemma at this sifting depth (`s = log X/log z → 5`)
> has error `e^{−s log s + O(s)} → 3.2·10⁻⁴`, not `O(1/L) ≈ 10⁻⁷` — three orders of
> magnitude larger. Fixing it costs only the factor `1.00064` and the theorem survives,
> but it also **rules out the "safer" alternative of using a lower-bound sieve**:
> `|C_N| ≥ |I_z|V₁ f(5/2)` gives `0.1446558 × 1.424858 / 0.577730 = 0.3568 > 0.30`,
> a hard failure. The asymptotic form is indispensable; see Lemma 9.1.

| ingredient | what it is | status |
|---|---|---|
| §2 threefold counting | each `W` with `Ω_z = 3` has exactly 3 prime factors, hence exactly 3 pairs `(m,n)` with `mn = W` | elementary |
| §3 `N_k = (N/3L)·J_k·(1+θ_k)`, `\|θ_k\| ≤ 16/L` | Buchstab volume asymptotics; `J₁ = 1`, `J₂ = ln 4` **exact** | Appendix A §A.8 |
| §4 local density `1/φ(d)` | `p ≤ z` ⟹ `p ∤ m`, `p ∤ n`; one residue class out of `p−1` | elementary |
| §5 distribution level `θ = 1/2` | Fouvry–Tenenbaum convolution principle (Lemma 4.10), `Q ≤ X^{1/2}/(log X)^A`; `β = 1_{n>z prime} ∈ SW(1,K)` unconditionally | published theorem (Trans. AMS **375** (2022) 245–299, DOI 10.1090/tran/8442) + §5.4 |
| §6 `F(5/2) = (4/5)e^γ` | Rosser–Iwaniec linear sieve, `s = log D/log z = (1/2)/(1/5) = 5/2` | Appendix B |
| §9 Fundamental Lemma | `\|C_N\| = \|I_z\|V₁(1+η)`, `\|η\| ≤ η₀ = e^{−s log s + O(s)} → 3.2·10⁻⁴` | Iwaniec Thm 2.2 / Opera de Cribro Thm 6.9 |
| appendix C | `J₃, J₄` enclosed by **strict** intervals via partial-fraction reduction to 1-D + piecewise monotonicity | `scripts/h20rigor3.py` |

**Not used anywhere:** GRH, Elliott–Halberstam, Bombieri–Vinogradov, BFI,
well-factorable weights, the Selberg eigenvalue conjecture, the `21/41`
distribution level of `τ₃`, or the `x^{2/7}` threshold of Fouvry–Tenenbaum §5.

## What was ruled out along the way

`docs/07`, `docs/19`–`docs/23`, `docs/28` record the dead ends, so they need not be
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
python scripts/h16v4.py 7          # N = 10^7: |I_z|, N3, |C_N|, T_N, |𝒜_N| = 3N3, |𝒜_N*| = 3T_N
python scripts/h16v4.py 8          # N = 10^8, ~11 min
python scripts/h17dyadic.py        # dyadic block count B(N) = O(L)
python scripts/h20rigor3.py        # strict enclosures for J3, J4, P3, P3*F(5/2)   (~5 min)
python scripts/h8ledger.py 7       # Möbius identity Σ_d μ(d)A_d = T_N
python scripts/h21C1.py            # the explicit C1 = 16 bound, checked against measured θ_k
```

Python 3 + NumPy (+ SciPy for the reference quadrature). Every script takes the
**exponent** (`7` means `N = 10⁷`).

Measured values (full enumeration):

| `N` | `\|I_z\|` | `N₃` | `N₃/\|I_z\|` | `\|C_N\|` | `T_N` | `T_N/\|C_N\|` | `\|𝒜_N\|` vs `3N₃` | `\|𝒜_N*\|` vs `3T_N` |
|---|---|---|---|---|---|---|---|---|
| `10⁷` | 545,289 | 60,510 | 0.110969 | 158,418 | 17,515 | **0.110562** | 181,530 ✓ | 52,545 ✓ |
| `10⁸` | 4,957,370 | 618,183 | 0.124700 | 1,305,242 | 162,830 | **0.124751** | 1,854,549 ✓ | 488,490 ✓ |

Both converge from below to `P₃ = 0.1446558`, and the bound-to-truth ratio converges to
`F(5/2) = 1.424858` — i.e. the only waste in the argument is the sieve loss itself.

The explicit constants, checked numerically (`h21C1.py` solves for `c_k = θ_k·L`):

| `N` | `c₁` | `c₂` | `c₃` | `c₄` |
|---|---|---|---|---|
| `10⁷` | +0.737 | −1.097 | −4.505 | −9.144 |
| `10⁸` | +0.741 | −0.512 | −2.924 | −6.153 |

All satisfy `|c_k| < 16 = C₁`, and `c₄` is still moving toward `−6.15` — consistent with
`θ_k = O(1/L)` rather than a numerical accident.

## Layout

```
README.md          this file
NOTICE.md          attribution, references, "not peer reviewed"
docs/24            the main theorem (14 sections, Chinese; mathematics is language-independent)
docs/25, 26, 27    appendices A (volume asymptotics), B (weighted linear sieve), C (numeric enclosure)
docs/00 .. 21, 23  the research trail, including every refuted route
scripts/           171 reproducible scripts; h* are final, g* are exploratory
data/              recorded stdout
```

## Status

Draft, unpublished, not peer reviewed. Compiled `2026-12-04`.

**Reference verification (2026-12-04).** Fouvry–Tenenbaum, the only published
ingredient, is *Trans. Amer. Math. Soc.* **375** (2022), no. 1, 245–299,
DOI [10.1090/tran/8442](https://doi.org/10.1090/tran/8442) — **formally published**,
so it can be cited by journal rather than as a preprint. Lemma numbering was checked
against arXiv v4 (the current version) and is identical to v2: Lemma 4.10 is the
convolution principle, and its statement contains **no `x^{2/7}` restriction** —
that threshold appears only in Lemmas 4.7/4.8/4.9, which additionally require the
sifting condition (4.9) `P⁻(n) > e^{(log₂ n)²}`.
