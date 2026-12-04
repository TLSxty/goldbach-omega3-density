# NOTICE

## Status

**A paper draft containing a complete, unconditional analytic proof.** It has *not* been
peer reviewed, *not* submitted anywhere, and *not* formalised in Lean. Two `o(1)`
constants are not made explicit, so the theorem is "for all sufficiently large even `N`",
not numerically quantified. "Unconditional" here means: the only external inputs are
published theorems, and no unproven hypothesis (GRH, Elliott–Halberstam,
Bombieri–Vinogradov, BFI, Selberg's eigenvalue conjecture, the `21/41` level of `τ₃`, …)
is assumed.

Compiled `2026-12-04` from a private working session. The author is not a professional
number theorist. The material is offered because the *reduction* turned out to close:
the target reduces to one published theorem plus three elementary lemmas.

## What is original here (in the search that was performed — not a claim of priority)

* **The exact cancellation of the sieve factor.** The target quantity is
  `#{m ∈ C_N : Ω(N−m) = 3}` where `C_N` is the *doubly* rough set. Because numerator and
  denominator are sifted by the *same* condition `P⁻(N−m) > z`, the factor
  `V₁(z) = ∏_{3≤p≤z, p∤N}(1 − 1/(p−1))` cancels identically, and the problem becomes a
  purely multiplicative question about `Ω_z` alone. Measured agreement:
  `|C_N|/(|I_z|V₁) = 0.999979 / 1.000011` and `Num/(N₃V₁) = 0.996313 / 1.000420`
  at `N = 10⁷ / 10⁸`.
* **The threefold counting** `T_N = ⅓|𝒜_N*|`. Each `W` with `Ω_z(W) = 3` has exactly
  three prime factors counted with multiplicity, hence exactly three pairs `(m, n)` with
  `mn = W`. This removes a non-multiplicative constraint (`m ≤ n²`) that an earlier draft
  imposed to sharpen the count, and thereby *loosens* the sieve input while *tightening*
  the final constant from `0.245172` to `0.206114`.
* **The volume asymptotics** `N_k = (N/3L)J_k(1+O(1/L))` with
  `J_k = (1/k!)∫_{𝒟_k} ∏_{i<k} du_i/(u_i(1−Σu))`, `J₂ = ln 4` **exact**, and the
  identification `Σ_k J_k = 5e^{−γ}` (verified numerically to `9×10⁻⁶`).
* **The dimension count `κ = 1`.** The pair `(m, n)` looks two-dimensional, but the
  sifting condition acts only on the product `mn`, and each product occurs exactly three
  times, so this is a one-dimensional sieve with constant multiplicity 3. Getting this
  wrong doubles the constant (`(2e^γ/s)²` instead of `2e^γ/s`) and the bound fails.
* **The quantitative record of ~30 routes that were tried and refuted**
  (`docs/07`, `docs/19`–`docs/23`, `docs/28`), each with a script name and a number.

## What is standard

Double counting; `Ω_z(m) ≤ 4` from `(z+1)⁵ > 2N/3`; the Buchstab identity and Mertens;
Rosser–Iwaniec's linear sieve (upper-bound function `F(s) = 2e^γ/s` on `1 ≤ s ≤ 3`);
Selberg's upper-bound sieve; the fundamental lemma; the prime number theorem in
arithmetic progressions (Siegel–Walfisz) and Brun–Titchmarsh.

## References (statements and constants only — no proof of theirs is reproduced)

* É. Fouvry, G. Tenenbaum — *Multiplicative functions in large arithmetic progressions
  and applications*, `arXiv:2004.04766v2`. **Lemma 4.10 (the convolution principle)** is
  the one external analytic input: it gives level of distribution `1/2` for convolutions
  `α ∗ β` with `β` of Siegel–Walsz type. The paper's own `x^{2/7}` threshold belongs to
  its §5 application to `Λ(n₁)Λ(n₂)Λ(n₃)` and does **not** constrain Lemma 4.10.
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
