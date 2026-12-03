# NOTICE

## Status

Research notes. **Not a proof, not peer reviewed, not submitted anywhere.**

Compiled `2026-12-03` from a private working session. The author is not a
professional number theorist; the material is offered in case the *reduction*
(§1 of `README.md`, §4 of `docs/12`) is useful to someone who is.

## What is original here (in the search that was performed — not a claim of priority)

* The exact formula `d̃_S(m) = 1 + [q₃ < t·q₂] + [q₃ < t·q₁]` for `Ω_z = 3`
  with `t = (2N/3)/m`, and the companion fact `Ω_z = 4 ⟹ d̃_S ≡ 6`.
* The ledger `Σ_Q A_Q ≤ N₃ + A₂ + A₁ + 6N₄` and its three-scale numerics
  (`0.1589 / 0.1754 / 0.1767` against a threshold of `0.30`).
* The quantitative record of ~15 routes that were tried and refuted
  (`docs/06`, `docs/07` §4), each with a script name and a number.

## What is standard

Double counting, `Ω_z(m) ≤ 4` from `z⁵ > 2N/3`, Cauchy–Schwarz, and the
`Selberg–Delange`/`Buchstab` toolkit referred to in `docs/06`.

## References (statements and constants only — no proof of theirs is used)

* E. Bombieri, J. B. Friedlander, H. Iwaniec — *Primes in arithmetic progressions
  to large moduli*, and the well-factorable sieve weights.
* J. Maynard — *Primes in arithmetic progressions to large moduli II*,
  `arXiv:2006.07088` (Thm A: level `4/7`; Thm 1.1: triply well factorable `3/5`;
  Thm 1.2: linear-sieve weights `7/12`).
* A. Pascadi — *Smooth numbers in arithmetic progressions to large moduli*,
  `arXiv:2304.11696` (`66/107`).
* J. Lichtman, A. Pascadi — *On the exponents of distribution of primes and smooth
  numbers*, `arXiv:2505.00653` (`5/8`, without the Selberg eigenvalue conjecture).
* S. Baier — *Bombieri–Vinogradov type theorem for sparse sets of moduli*,
  `arXiv:math/0602116`.
* J. Friedlander, H. Iwaniec — *Asymptotic sieve for primes* (the parity barrier).
* D. Bharadwaj, B. Rodgers — *Large prime factors of well-distributed sequences*,
  `arXiv:2402.11884`.
* H. Halberstam, H.-E. Richert — *Sieve Methods*.

These are cited because they were read while establishing what does **not** apply
to the present reduction (`docs/06`, `docs/12` §10); none of their estimates is
used in `(L)`.

## Reproducibility

Every number in `README.md` was produced by a script in `scripts/` on a single
16 GB Windows machine; the recorded stdout is in `data/`. No random seeds are
involved except in sampling runs, which use `numpy.random.default_rng(20261203)`.
