# Central rough candidates: at most 20.62 % have a complement with exactly three prime factors

> **Status.** A complete, **unconditional** analytic proof, written as a paper draft.
> Not peer reviewed, not formalised in Lean. Two `o(1)` constants are not made explicit,
> so the argument is "for all sufficiently large even `N`", not numerically quantified.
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
#{ m ∈ C_N : Ω(N − m) = 3 }  ≤  0.206114 · |C_N| · (1 + o(1))  <  0.30 · |C_N| .
```

Sharper, and rigorous: `P₃·F(5/2) ≤ 0.206113968729`, i.e. **headroom 1.4555×**,
absolute gap `≥ 0.093886` (31.3 % of the threshold).

Replacing the linear sieve by a Selberg upper-bound sieve improves the constant to
`0.163581` (headroom 1.834×), at the cost of an unquantified `G(N^{1/4})`.

## The one-page logic

```
T_N = ⅓·|𝒜_N*|                       threefold counting  (§2)
    ≤ ⅓·3N₃·V₁(z)·F(5/2)              linear sieve        (§6)
⟹  T_N/|C_N| ≤ (N₃/|I_z|)·F(5/2)      V₁ cancels exactly  (Fund. Lemma, §9)
             = P₃·F(5/2)
             ≤ 0.144655803 × 1.424857934
             = 0.206114  <  0.30 .
```

The technical core is the **exact cancellation of the sieve factor `V₁`** between
numerator and denominator: both are sifted by the *same* condition `P⁻(N−m) > z`,
so the two `V₁`'s are literally the same number.

| ingredient | what it is | status |
|---|---|---|
| §2 threefold counting | each `W` with `Ω_z = 3` has exactly 3 prime factors, hence exactly 3 pairs `(m,n)` with `mn = W` | elementary |
| §3 `N_k = (N/3L)·J_k·(1+O(1/L))` | Buchstab volume asymptotics; `J₁ = 1`, `J₂ = ln 4` **exact** | Appendix A |
| §4 local density `1/φ(d)` | `p ≤ z` ⟹ `p ∤ m`, `p ∤ n`; one residue class out of `p−1` | elementary |
| §5 distribution level `θ = 1/2` | Fouvry–Tenenbaum convolution principle (Lemma 4.10), `Q ≤ X^{1/2}/(log X)^A`; `β = 1_{n>z prime} ∈ SW(1,K)` unconditionally | published theorem + §5.4 |
| §6 `F(5/2) = (4/5)e^γ` | Rosser–Iwaniec linear sieve, `s = log D/log z = (1/2)/(1/5) = 5/2` | Appendix B |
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

## Reproducing

```bash
python scripts/h16v4.py 7          # N = 10^7: |I_z|, N3, |C_N|, T_N, |𝒜_N| = 3N3, |𝒜_N*| = 3T_N
python scripts/h16v4.py 8          # N = 10^8, ~11 min
python scripts/h17dyadic.py        # dyadic block count B(N) = O(L)
python scripts/h20rigor3.py        # strict enclosures for J3, J4, P3, P3*F(5/2)   (~5 min)
python scripts/h8ledger.py 7       # Möbius identity Σ_d μ(d)A_d = T_N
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

## Layout

```
README.md          this file
NOTICE.md          attribution, references, "not peer reviewed"
docs/24            the main theorem (14 sections, Chinese; mathematics is language-independent)
docs/25, 26, 27    appendices A (volume asymptotics), B (weighted linear sieve), C (numeric enclosure)
docs/00 .. 23      the research trail, including every refuted route
scripts/           170 reproducible scripts; h* are final, g* are exploratory
data/              recorded stdout
```

## Status

Draft, unpublished, not peer reviewed. Compiled `2026-12-04`.
