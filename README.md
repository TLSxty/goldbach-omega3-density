# Goldbach r5 — a purely combinatorial ledger for a three-almost-prime bound

> **This repository contains research notes, not a proof.**
> Everything that *is* proved here is elementary and was checked pointwise by brute
> force. The one step that would turn the reduction into a theorem is **not** proved.

> **Update (2026-12-03): the reduction has been closed to a single statement.**
> The target `T_N/|C_N| ≤ 0.30` now reduces to `P₃ = 0.144657` plus **one** unproven
> lemma (H) on the distribution of `Ω_z = 3` integers in arithmetic progressions to
> `z`-smooth moduli `d ≤ √N`. Everything else — the exact Möbius main term `N₃V₁`,
> the `d > √N` tail (Dickman, elementary), the Buchstab volume asymptotics `J_k`
> (with `J₂ = ln 4` exact), and the fundamental lemma for `|C_N|` — is unconditional.
> Numerically (H) holds with **324× headroom**. See `docs/13-归约主链-*.md`.
>
> The earlier `d̃_S`-ledger result (L) below is **still valid and still unconditional**;
> it is simply weaker (`0.1589 / 0.1754 / 0.1767` versus the threshold `0.30`) and has
> been superseded as the main line of attack.

---

## 1. What is claimed

Fix an even `N`, put `z = ⌊N^{1/5}⌋`, and define the sifted set

```
C_N = { m ∈ [N/3 + 1, 2N/3] : m has no prime factor ≤ z,  N − m is prime }.
```

Write `Ω_z(m)` for the number of prime factors of `m` counted **with multiplicity**
that exceed `z`, and let

```
S_N = { Q = a·b : a, b prime, z < a ≤ b,  a·b² < 2N/3 },
A_Q = #{ m ∈ C_N : Q | m }.
```

The target (a platform task denoted `P3 ≤ 3/10`) is

```
Σ_{Q ∈ S_N} A_Q  ≤  0.30 · |C_N|.                                     (T)
```

**Main result of this repository (unconditional):**

```
Σ_{Q ∈ S_N} A_Q  =  Σ_{m ∈ C_N} d_S(m)
                 ≤  Σ_{m ∈ C_N} d̃_S(m)
                 ≤  N₃ + A₂ + A₁ + 6·N₄ ,                             (L)

where  d_S(m)  = #{ distinct products Q ∈ S_N with Q | m }
       d̃_S(m) = #{ index pairs (i,j), i<j, with q_i·q_j ∈ S_N }
                 (q_1 ≤ … ≤ q_r the prime factors of m above z, with multiplicity)

       N₃ = #{ m ∈ C_N : Ω_z(m) = 3 }
       A₂ = #{ m ∈ C_N : Ω_z(m) = 3 and q₃ < 2q₂ }
       A₁ = #{ m ∈ C_N : Ω_z(m) = 3 and q₃ < 2q₁ }
       N₄ = #{ m ∈ C_N : Ω_z(m) = 4 }.
```

Numerically the right-hand side of (L) equals

| `N` | `|C_N|` | `N₃` | `A₂` | `A₁` | `6N₄` | **RHS / `|C_N|`** | slack vs `0.30` |
|---|---|---|---|---|---|---|---|
| `10⁷` (full enumeration) | 62,748 | 0.113597 | 0.025515 | 0.003442 | 0.016351 | **0.158905** | +0.141095 |
| `10⁸` (full enumeration) | 495,835 | 0.126270 | 0.023147 | 0.002408 | 0.023560 | **0.175385** | +0.124615 |
| `10⁹` (1.5·10⁶ samples) | — | 0.128004 | 0.021145 | 0.002092 | 0.025442 | **0.176683 ± 0.001329** | +0.123317 |

so (L) leaves **41 %–47 % headroom** below the threshold `0.30` — even though
**no theorem about the distribution of primes in arithmetic progressions is used anywhere.**

## 2. What is *not* claimed

* `(T)` is **not** proved. `(L)` reduces `(T)` to four counting statements about
  `C_N`, and those four counts are still not estimated.
* The four counts are **not** replaced by their expected multiplicative
  asymptotics. Doing so is exactly the missing step (§5).
* Nothing here improves on Bombieri–Vinogradov, BFI, Maynard, Pascadi or
  Lichtman–Pascadi. Those control *primes in arithmetic progressions*; this note
  controls *nothing analytic at all* — it is a counting identity plus three
  elementary inequalities.
* `Ω_z(m) ≤ 4` is a theorem **only** for `z = ⌊N^{1/5}⌋`. It follows from
  `(z+1)⁵ > 2N/3 > m`. If `z` is lowered, it becomes an empirical fact
  (see §6 and `docs/12` §6.5).

## 3. Why the reduction is worth writing down

The naive combinatorial bound only uses `Ω_z`:

```
Σ_Q A_Q ≤ C(Ω_z,2) summed  ⟹  3·N₃ + 6·N₄  =  0.357 (10⁷) / 0.402 (10⁸),
```

which **fails** `0.30`. The gain in (L) comes entirely from the geometric
constraint `a·b² < 2N/3`, which for `Ω_z = 3` collapses to two readable
inequalities and for `Ω_z = 4` collapses to "all six pairs qualify". That is the
whole content of the three pillars in §4.

## 4. The three pillars (all elementary, all brute-force checked)

Let `m ∈ C_N` with `Ω_z(m) = r` and prime factors `q₁ ≤ … ≤ q_r` above `z`.

**F1 — `r ≤ 4`.** `m < 2N/3 < (z+1)⁵`, and five factors each exceeding `z`
already exceed `z⁵`.

**Lemma 1 (exact, `r = 3`).** Put `t = (2N/3)/m ∈ (1, 2)`. Then

```
d̃_S(m) = 1 + [q₃ < t·q₂] + [q₃ < t·q₁].
```

*Proof.* The three index pairs give `q₁q₂`, `q₁q₃`, `q₂q₃`; `a ≤ b` is automatic.
`q₁q₂² = m·(q₂/q₃) ≤ m < 2N/3` always holds; `q₁q₃² = m·(q₃/q₂) < 2N/3 ⟺ q₃ < t q₂`;
`q₂q₃² = m·(q₃/q₁) < 2N/3 ⟺ q₃ < t q₁`. ∎

**Lemma 2 (provable upper bound, `r = 3`).** Since `t < 2`,

```
d̃_S(m) ≤ 1 + [q₃ < 2q₂] + [q₃ < 2q₁] ≤ 3.
```

**Lemma 3 (`r = 4`).** `d̃_S(m) = 6`.

*Proof.* `m < z⁵` and `q₁q₂q₃ > z³`, so `q₄ < z²`. For any pair `i<j`, the other
two factors multiply to more than `z²`, hence
`q_i q_j² = m·q_j/(q_k q_l) < m·z²/z² = m < 2N/3`. All six pairs qualify. ∎

**Why `d_S ≤ d̃_S` matters.** It is *not* cosmetic. When `q_i = q_j`, two
distinct index pairs give the *same* product `Q`. The measured de-duplication
loss is **3.37 %** at `10⁷` (full enumeration) and **1.85 %** at `10⁸` (sampling).
An earlier draft of this note wrote Lemmas 1 and 3 directly for `d_S`; a
brute-force checker found **161 counterexamples** at `10⁷`, e.g.
`3344657 = 29·29·41·97` (`d_S = 4`, `d̃_S = 6`). See `docs/08`, mistake 12.

## 5. The one missing step

Let `I_z = { m ∈ [N/3, 2N/3] : m has no prime factor ≤ z }` (so `C_N ⊆ I_z`), and for a
condition `cond` on `Ω_z` write

```
R_C  = #{ m ∈ I_z  : cond(m) } / |I_z|        ← purely multiplicative, computable
R'_C = #{ m ∈ C_N  : cond(m) } / |C_N|        ← carries the extra condition "N−m prime"
```

The gap between `(L)` and `(T)` closes if `R'_C ≤ (1+ε)·R_C` with `ε` small enough
(requiring `ε ≤ 0.30 / RHS·|C_N| − 1` = **0.70–0.89**).

Measured ratios (`docs/07`, `docs/12` §7.1):

| `cond` | `10⁷` | `10⁸` |
|---|---|---|
| `Ω_z = 3` | 1.0237 | 1.0126 |
| `Ω_z = 3 ∧ q₃ < 2q₂` | 1.0398 | 1.0054 |
| `Ω_z = 3 ∧ q₃ < 2q₁` | 1.0888 | **0.9905** |
| `Ω_z = 4` | 1.1156 | 1.0849 |

The deviations are `1 %–12 %`, five times smaller than the `70 %` the ledger
allows, and they shrink from `10⁷` to `10⁸`. **But they are not proved**, and the
difference `Σ_{m∈I_z}(1_{N−m prime} − δ)·cond(m)` is precisely the parity error of
the sieve. That is the honest boundary of this work.

## 6. Robustness

* **Dropping the `Ω_z = 4` term entirely** (`6N₄` ≈ 0.016–0.025 of `|C_N|`) leaves
  `0.1426 / 0.1518 / 0.1512` — still far below `0.30`. The argument therefore does
  not depend on any information about `Ω_z = 4`.
* **Lowering `z`** to 20 at `N = 10⁷` (definition value is 25) raises the ledger to
  `0.190668`, still below `0.30`; `Ω_z = 5` then occurs once (counted via `C(5,2) = 10`),
  which is why F1 must cite `z = ⌊N^{1/5}⌋` explicitly.

## 7. Reproducing

```bash
python scripts/l2final12.py 7            # N = 10^7, full enumeration, ~40 s
python scripts/l2final12.py 8            # N = 10^8, full enumeration, ~6 min
python scripts/l2final12.py 9 1500000    # N = 10^9, 1.5e6 samples, ~6 min
python scripts/l2verify_dtil.py 7        # Lemma 1/3/F1 brute-force check -> all zero
python scripts/l2verify_dS.py 7          # same check written for d_S -> 60 / 101 failures (expected)
python scripts/l2ledger_check.py 7       # 0.137646 <= 0.142443 <= 0.158905
python scripts/l2indep.py 7              # the missing-step ratios
python scripts/l2final12.py 7 --z 20     # robustness in z
python scripts/skel_exec.py              # standalone copy of the skeleton in docs/12 §9
```

Requires Python 3 with `numpy`. Every script takes the **exponent** (so `7` means
`N = 10⁷`); `l2final12.py` additionally accepts a sample count and `--z`.

Recorded stdout for the runs quoted above is in `data/`.

## 8. Layout

```
README.md     this file
NOTICE.md     attribution, references, "not peer reviewed"
docs/         00 index .. 12 (the single-file statement is 12)
scripts/      115 reproducible scripts (the ones cited above are self-contained)
data/         stdout of the runs quoted in this README
```

The single-file, publication-shaped statement is **`docs/12-可检验命题-单文件自包含.md`**
(in Chinese; the mathematics is language-independent). `docs/00` is the index and
contains a table of conclusions that were tried and **refuted**, so that later
readers do not spend time re-deriving them.

## 9. Status

Draft, unpublished, not peer reviewed. Compiled `2026-12-03`.
