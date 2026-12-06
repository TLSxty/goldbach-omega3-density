# Odd part of a shifted integer with exactly three prime factors, in a doubly-sifted interval

**A self-contained account of one unconditional density bound.**

---

> **Status of this document.** This is an unpublished, unrefereed manuscript. It is
> written so that a reader can check every step without reading the `final/` tree.
> Where a step depends on work of others it is marked ⟦EXT⟧ and the exact
> statement used is quoted. Where the step is elementary and proved here it is
> marked ⟦HERE⟧. Section 10 lists what a referee should attack first.
>
> **Authorship.** Proved and written in a human–AI collaboration; see `README.md`
> and `NOTICE.md`. The human supplied the two decisive structural ideas (the
> tripling count of §3 and the observation that a set appearing in one of the
> quoted theorems is a set of sums of two squares, not a set of primes). The AI
> agent carried out everything else, including finding three serious errors in
> its own earlier drafts.

---

## 1. Statement

Fix a large even integer $`N`$ and put

```math
z=\lfloor N^{1/5}\rfloor,\qquad
L=\log N,\qquad
P^-(k)=\text{least prime factor of }k .
```

Let

```math
I_z=\Bigl\lbrace m\in\Bigl(\tfrac N3,\tfrac{2N}3\Bigr]:\ P^-(m)\gt z\Bigr\rbrace,
\qquad
C_N=\bigl\lbrace m\in I_z:\ P^-(N-m)\gt z\bigr\rbrace.
```

Both $`I_z`$ and $`C_N`$ are the sets surviving a sieve of level $`z`$; $`C_N`$ is the
*central doubly-sifted set*. Write $`\Omega(n)`$ for the number of prime factors of
$`n`$ counted with multiplicity, and let

```math
T_N=\#\lbrace m\in C_N:\ \Omega(N-m)=3\rbrace.
```

> **Theorem 1.1.** As $`N\to\infty`$ through even integers,
> ```math
> T_N\ \le\ 0.206248\thinspace|C_N|\thinspace\bigl( 1+o(1)\bigr).
> 
> ```
> In particular $`T_N\lt 0.30\thinspace|C_N|`$ for all sufficiently large even $`N`$.

The constant is not best possible and no attempt was made to optimise it; what
matters is the factor $`0.30/0.206248=1.454560`$ of room, which is what absorbs
every error term in the proof.

**What this is and is not.** It is a statement about the *density* of one odd part
inside a set that has already been sifted twice. It is **not** a statement about
parity: nothing here separates $`\Omega(N-m)=3`$ from $`\Omega(N-m)=2`$, and the
method is blind to that distinction, exactly as every other known method is. The
interest, if any, is that $`0.30`$ is reached **unconditionally**, with no
assumption on zeros of $`L`$-functions, on the Elliott–Halberstam conjecture, or on
the level of distribution beyond $`1/2`$.

---

## 2. The whole proof on one page

Notation: $`\mathcal A_N`$ is a set of pairs defined in §3; $`N_3`$ counts the
$`z`$-rough $`W`$ with $`\Omega_z(W)=3`$; $`V_1`$ is a sieve density and $`F`$ the linear
sieve upper-bound function.

```math
\underbrace{T_N=\tfrac13\bigl(|\mathcal A_N^{\ast}|+e^{\ast}(N)\bigr),\quad e^{\ast}(N)\le e(N)=o(N_3)}_{\S3,\ \text{tripling}}
\ \Longrightarrow\ T_N\ \le\ \underbrace{N_3V_1F(\tfrac52)(1+o(1))}_{\S6,\ \text{linear sieve}}
```

and on the other side

```math
\underbrace{|C_N|=|I_z|V_1(1+\eta),\quad|\eta|\le\eta_0}_{\S6.4,\ \text{fundamental lemma}}
\qquad\text{with }\eta_0=e^{-5\log 5+O(1)}=3.2\times10^{-4}.
```

Dividing, the factor $`V_1`$ cancels **exactly** — the numerator and the denominator
are sieved by the same primes with the same local densities — and

```math
\frac{T_N}{|C_N|}
\ \le\ \frac{N_3}{|I_z|}\cdot\frac{F(\tfrac52)}{1+\eta}\cdot(1+o(1))
\ \le\ \frac{P_3\thinspace F(\tfrac52)}{1-\eta_0}
```

where $`P_3=\lim N_3/|I_z|`$ is computed explicitly in §5. **Note the sign of
$`\eta`$**: (6.2) writes $`|C_N|=|I_z|V_1(1+\eta)`$ with $`|\eta|\le\eta_0`$, so the
worst case for the *ratio* is $`\eta=-\eta_0`$ (a small denominator), and the plain
factor is $`1/(1-\eta_0)=(1-\eta_0)^{-1}`$, **not** $`(1+\eta)/(1-\eta)`$ — the latter
is smaller than the true bound whenever $`\eta\lt0`$, so it cannot be used as an
intermediate step. Numerically

```math
\frac{0.144657108\times1.424857934}{1-3.2\times10^{-4}}
=0.2061818\ldots\lt 0.206248\lt 0.30 .
```

The constant $`0.206248`$ quoted in Theorem 1.1 is the slightly **looser**
$`(\cdots)/(1-2\eta_0)`$; it is what the Lean development checks
(`P3F52_upper = 206248/1000000`), and it remains valid because
$`1/(1-\eta_0)\lt 1/(1-2\eta_0)`$. Either way the conclusion $`\lt0.30`$ is
unaffected — but the derivation has to use the sign that is actually worst-case.

Everything else in this paper is either the definition of $`\mathcal A_N`$ (§3), the
evaluation of $`P_3`$ (§5), or one of the two sieve inputs: the asymptotic for the
denominator (§6.4) and the distribution level for the numerator (§7).

---

## 3. The tripling count ⟦HERE⟧

This step replaces a weight $`c(W)\in\lbrace 1,2\rbrace`$ used in an earlier draft. It is the
only non-standard idea in the paper and it is what makes the sieve
one-dimensional.

### 3.1 Definition

```math
\mathcal A_N=\Bigl\lbrace(m,n):\ n\gt z\ \text{prime},\ P^-(m)\gt z,\ \Omega_z(m)=2,\ mn\in\bigl(\tfrac N3,\tfrac{2N}3\bigr]\Bigr\rbrace,
```

```math
\mathcal A_N^{\ast}=\bigl\lbrace(m,n)\in\mathcal A_N:\ P^-(N-mn)\gt z\bigr\rbrace,
```

where $`\Omega_z(m)`$ counts prime factors of $`m`$ exceeding $`z`$ **with multiplicity**.
Since $`m`$ is $`z`$-rough, $`\Omega_z(m)=\Omega(m)`$; the subscript only records which
sieve we are inside.

### 3.2 The map, and what it is not

For $`W\in I_z`$ with $`\Omega_z(W)=3`$ write $`W=q_1q_2q_3`$, $`z\lt q_1\le q_2\le q_3`$,
with multiplicity. Taking each prime factor once gives three **slots**

```math
(m,n)=\Bigl(\tfrac{W}{q_1},q_1\Bigr),\ \Bigl(\tfrac{W}{q_2},q_2\Bigr),\ \Bigl(\tfrac{W}{q_3},q_3\Bigr),
```

each satisfying $`n\gt z`$ prime, $`P^-(m)\gt z`$, $`\Omega_z(m)=2`$, $`mn=W\in(N/3,2N/3]`$.

> **But three slots are not three distinct pairs.** When $`W`$ has a repeated prime
> factor the slots coincide:
>
> | shape of $`W`$ | $`\mu(W)`$ (distinct prime factors) | distinct pairs $`(W/q,\thinspace q)`$ |
> |---|---|---|
> | $`q_1q_2q_3`$, all distinct | 3 | 3 |
> | $`q^2r`$, $`q\neq r`$ | 2 | **2** |
> | $`q^3`$ | 1 | **1** |
>
> So $`\mathcal A_N`$ as a *set* does not have exactly $`3N_3`$ elements. An earlier
> draft of this paper asserted it did, via a "3-to-1 surjection"; that assertion
> was false. The correct statement follows.

Put

```math
e(N)=\sum_{\substack{W\in I_z\cr \Omega_z(W)=3}}\bigl( 3-\mu(W)\bigr)\ge0,
\qquad
e^{\ast}(N)=\sum_{\substack{W\in C_N\cr \Omega_z(W)=3}}\bigl( 3-\mu(W)\bigr)\ \le e(N).
```

> **Lemma 3.1.** With $`N_3=\#\lbrace W\in I_z:\Omega_z(W)=3\rbrace`$ and $`T_N`$ as in §1,
> ```math
> |\mathcal A_N|=3N_3-e(N),\qquad |\mathcal A_N^{\ast}|=3T_N-e^{\ast}(N). \qquad(3.1)
> 
> ```
> In particular $`|\mathcal A_N|\le3N_3`$ and, since $`e^{\ast}(N)\ge0`$,
> $`T_N\le\tfrac13|\mathcal A_N^{\ast}|+\tfrac13e^{\ast}(N)\le\tfrac13|\mathcal A_N^{\ast}|+\tfrac13e(N)`$.
> **The defect points the *wrong way* for a bare $`T_N\le\tfrac13|\mathcal A_N^{\ast}|`$**:
> a repeated prime factor makes $`|\mathcal A_N^{\ast}|`$ *smaller* than $`3T_N`$, not larger
> (at $`N=10^7`$: $`3T_N=52{,}545`$ against $`|\mathcal A_N^{\ast}|=51{,}471`$), so that
> inequality is false and an earlier draft of §2 asserted it. What survives is
> $`T_N\le\tfrac13|\mathcal A_N^{\ast}|+e^{\ast}(N)/3`$, and since
> $`e(N)=O(N^{4/5})=o(N_3)`$ by Remark 3.2, the second term is $`o(N_3)`$ and is
> absorbed by the $`(1+o(1))`$ of §6. This is the one place where the defect has to
> be *paid for* rather than merely ignored.

*Proof.* The map $`(m,n)\mapsto mn`$ sends $`\mathcal A_N^{\ast}`$ onto
$`\lbrace W\in C_N:\Omega_z(W)=3\rbrace`$; inside a fibre the first component $`m=W/q`$ is
determined by $`q`$, and the admissible $`q`$ are precisely the distinct prime factors
of $`W`$. So the fibre size is $`\mu(W)`$ and

```math
|\mathcal A_N^{\ast}|=\sum_{W\in C_N}\mu(W)=\sum_{W\in C_N}\bigl( 3-(3-\mu(W))\bigr)=3T_N-e^{\ast}(N).
```

The first identity is the same argument with $`C_N`$ replaced by $`I_z`$. $`\square`$

> **Machine-checked — the identity itself, not just the inequality.** In
> `lean/P3/Triple.lean` (no `sorry`, axioms `propext / Classical.choice / Quot.sound`):
> for $`W\ne0`$ the fibre of $`(m,n)\mapsto mn`$ over $`W`$ is *exactly*
> $`\lbrace(W/q,q):q`$ a distinct prime factor of $`W`$ with $`q\gt z\rbrace`$, so its
> cardinality is $`\omega(W)`$ (`fibre_eq_image`, `card_fibre_eq`,
> `card_fibre_eq_omega`); distinct $`W`$ have disjoint fibres (`fibre_disjoint`,
> `card_biUnion_fibre`); hence for any finite set $`S`$ of admissible $`W`$ with
> $`\Omega_z(W)=3`$, $`3|S|-\bigl|\bigcup_{W\in S}\text{fibre}(W)\bigr|=\sum_{W\in S}(3-\omega(W))`$
> (`deficit_eq_sum`, `deficit_eq_sum_of_omega3`). That is (3.1) with $`S=I_z`$ (resp.
> $`S`$ the elements of $`C_N`$), i.e. the *equality*, and `deficit_mem` adds that
> each summand lies in $`\lbrace0,1,2,3\rbrace`$. The older, weaker statements
> `card_fibre_le`, `card_fibre_le_three`, `card_biUnion_fibre_le` are still in the
> file as the inequality-only route. An earlier version of this note said only the
> inequality had been checked; that was true when written and is now out of date.

> **Remark 3.2 (size of the defect).** $`\mu(W)\lt 3`$ happens only for $`W=q^2r`$
> (loses 1) or $`W=q^3`$ (loses 2), so, counting the loss $`3-\mu(W)`$ rather than
> the number of such $`W`$,
> ```math
> e(N)\ \le\ \#\lbrace z\lt q,r\ \text{prime},\ q\ne r:\ q^2r\in(\tfrac N3,\tfrac{2N}3]\rbrace+2\,\#\lbrace z\lt q:\ q^3\in(\tfrac N3,\tfrac{2N}3]\rbrace,
> 
> ```
> and for each $`q`$ there are at most $`2N/(3q^2)`$ choices of $`r`$, while the
> $`q^3`$ sum contributes at most $`2(N/z)^{1/3}`$ (each $`q\le(2N/3)^{1/3}`$ is
> counted once, with weight $`2`$); whence
> ```math
> e(N)\ \ll\ \sum_{z\lt q\le(2N/3z)^{1/2}}\frac{2N}{3q^2}+O\bigl((N/z)^{1/3}\bigr)\ \ll\ \frac Nz=N^{4/5}. \qquad(3.2)
> 
> ```
> The bound is unchanged: the factor $`2`$ on the $`q^3`$ term is absorbed by the
> $`O(\cdot)`$, and $`(N/z)^{1/3}=N^{4/15}=o(N^{4/5})`$ regardless.

> Since $`N_3\asymp N/L`$, $`e(N)/N_3=O(N^{-1/5}L)=o(1)`$.

**Measured.** At $`N=10^7`$, $`z=25`$: $`N_3=60{,}510`$; counting slots gives exactly
$`3N_3=181{,}530`$; $`e(N)=3{,}714=3{,}700+2\cdot7`$ (3,700 of shape $`q^2r`$ and 7 of
shape $`q^3`$); as a set $`|\mathcal A_N|=177{,}816`$, so $`e(N)/(3N_3)=2.05\%`$. At
$`N=10^8`$: $`e(N)=20{,}619`$ and the ratio drops to $`1.11\%`$, consistent with
$`N^{-1/5}`$. Also $`T_N=17{,}515`$, $`e^{\ast}(N)=1{,}074`$, $`|\mathcal A_N^{\ast}|=51{,}471`$.

> **Why Remark 3.2 is all we need — and where the defect does have to be paid.**
> There are two uses of §3.2 and only one of them is free.
>
> *Free:* the numerator bound. By (3.1), $`T_N=\tfrac13\bigl(|\mathcal A_N^{\ast}|+e^{\ast}(N)\bigr)`$,
> so $`T_N\le\tfrac13|\mathcal A_N^{\ast}|+\tfrac13e(N)`$; the first term is what §6
> bounds, and the second is $`o(N_3)`$ by Remark 3.2, absorbed by the $`(1+o(1))`$.
> The defect enters neither the sieve (whose condition depends only on $`W`$) nor
> the main term (which is $`N_3`$, not $`|\mathcal A_N|`$).
>
> *Not free, but harmless:* the naive chain $`|\mathcal A_N^{\ast}|\le|\mathcal A_N|\le3N_3`$
> is **wrong in the first step** — the fibres are *smaller* than 3 on repeated prime
> factors, so $`|\mathcal A_N^{\ast}|\le|\mathcal A_N|`$ holds but
> $`T_N\le\tfrac13|\mathcal A_N^{\ast}|`$ does not. An earlier draft used the naive
> chain and stated the false inequality; the corrected route above is what §2 now
> says. Since $`e(N)/N_3=O(N^{-1/5}L)=o(1)`$, the repaired bound loses nothing.
>
> This is why §3.2's original error was a *statement* error and not a gap — but the
> repair is not "the defect only helps": it costs one $`o(N_3)`$, which the
> $`(1+o(1))`$ pays.
>
> **How big the payment actually is, numerically.** Against the *sieve main term*
> $`N_3V_1F(\tfrac52)`$ the repair costs $`e(N)/(3N_3V_1F)=4.94\%`$ at $`N=10^7`$ and
> $`2.96\%`$ at $`N=10^8`$ — two orders of magnitude more than the $`0.064\%`$ that
> $`(1-2\eta_0)^{-1}`$ costs. The asymptotic size is
> $`e/(3N_3V_1F)\asymp N^{-1/5}L^2\to0`$, which is a genuine $`o(1)`$ but a very slow
> one: the $`N^{-1/5}`$ alone needs a 32-fold increase in $`N`$ to halve the term. The
> theorem is asymptotic, so
> this is harmless; but a reader who checks the bound numerically at $`10^7`$ will
> see the $`o(1)`$ as $`\approx 5\%`$ rather than as invisible, and nothing here is
> hidden inside an unnamed constant.

---

## 4. The involution, and why the numerator and the denominator are the same sieve

The map $`m\mapsto N-m`$ is an involution of $`(\tfrac N3,\tfrac{2N}3]`$, so

```math
T_N=\#\lbrace m\in C_N:\Omega(N-m)=3\rbrace=\#\lbrace m\in I_z:\ \Omega_z(m)=3,\ P^-(N-m)\gt z\rbrace.
```

Read the right-hand side as: *among the $`z`$-rough $`m`$ with exactly three prime
factors, how many have a $`z`$-rough complement?* The role of §3 is to make the
second condition amenable to a one-dimensional sieve:

* the objects being sieved are the **products** $`W=mn`$, and the condition to be
  sieved is $`W\not\equiv N \pmod p`$ for $`p\le z`$;
* the density of the condition is $`1/(p-1)`$ for every $`p\nmid N`$, because $`m`$ is
  $`z`$-rough (so $`p\nmid m`$) and the prime factor $`n`$ ranges over $`\mathbb F_p^{\ast}`$;
* the multiplicity of the fibre over $`W`$ is a bounded ($`\le3`$) variable weight
  rather than a constant — harmless for upper bounds, see §6.3.

---

## 5. The constant $`P_3`$ ⟦HERE⟧

### 5.1 What $`P_3`$ is

$`N_k`$ counts the $`z`$-rough $`W\in(N/3,2N/3]`$ with $`\Omega_z(W)=k`$. Writing
$`u_i=\log q_i/L`$ and letting

```math
\mathcal D_k=\Bigl\lbrace(u_1,\dots,u_{k-1}):\ u_i\ge\tfrac15,\ \textstyle\sum_{i\lt k}u_i\le\tfrac45\Bigr\rbrace
```

(the last factor being determined by $`\sum u_i=1`$), the standard orthant-lattice
computation gives

```math
N_k=\frac{N}{3L}J_k(1+\theta_k),\qquad |\theta_k|\le\frac{16}{L},
\qquad
J_k=\frac1{k!}\int_{\mathcal D_k}\prod_{i\lt k}\frac{\mathrm du_i}{u_i\bigl( 1-\sum_{i\lt k}u_i\bigr)}.
```

There is no ordering constraint in $`\mathcal D_k`$; the $`1/k!`$ already accounts for
it. (Adding a constraint $`a\le b`$ would compute $`J_3=1/6`$ and $`J_4=1/24`$, which
are wrong.) The constant $`16`$ in $`|\theta_k|\le16/L`$ is explicit and is derived in
`final/25-补篇A-体积渐近.md` §A.8.

### 5.2 The normalisation identity — and a correction

Since $`\mathcal D_k`$ forces $`u_i\ge1/5`$, for $`k=5`$ the condition
$`\sum_{i\lt 5}u_i\le4/5`$ together with the four lower bounds forces *equality*, so
$`\mathcal D_5`$ has measure zero and $`J_5=0`$; for $`k\ge6`$, $`\mathcal D_k=\emptyset`$.
Hence

```math
\sum_{k\ge1}J_k=\sum_{k\le4}J_k=J_1+J_2+J_3+J_4 .
```

> **Correction (this was wrong in earlier drafts).** The sum is
> ```math
> \sum_{k\ge1}J_k=5\thinspace\omega(5)=2.8072723413422836\ldots,
> 
> ```
> where $`\omega`$ is the Buchstab function, **not** $`5e^{-\gamma}=2.8072974178344\ldots`$.
> The two differ by $`2.5076\times10^{-5}`$, which is exactly $`5(\omega(\infty)-\omega(5))`$
> with $`\omega(\infty)=e^{-\gamma}`$.
>
> The earlier derivation expanded $`\Phi(x,z)=x\prod_{p\le z}(1-1/p)(1+O(e^{-c\sqrt L}))`$
> and dropped the Buchstab factor $`\omega(u)`$. That expansion is only valid as
> $`u=\log x/\log z\to\infty`$; here $`u\to5`$ is bounded and $`\omega(5)=0.5614545`$,
> so dropping it overestimates $`|I_z|`$ by $`1/\omega(5)=1.7811`$. Because the same factor
> was simultaneously *inserted* on the $`N_k`$ side, dividing the two errors left a
> residual of only $`8.93\times10^{-6}`$ — which is why the mistake survived several
> rounds of numerical checks. The general identity
> $`\sum_{k\le\lfloor n\rfloor}J_k(n)=n\thinspace\omega(n)`$ has been verified numerically to
> 30 digits at $`n=4.0,\ 4.4,\ 5.0`$.

### 5.3 The values

```math
J_1=1,\qquad J_2=\ln 4=1.3862943611\ldots\ (\text{exact}),
```

```math
J_3\in[0.406091404617495,\ 0.406091862372616],\qquad
J_4\in[0.014886335767236,\ 0.014886357687497],
```

the intervals coming from piecewise monotonicity plus endpoint evaluation (widths
$`4.6\times10^{-7}`$ and $`2.2\times10^{-8}`$; $`J_4`$'s integrand is unimodal with peak
at $`s=1/10`$, so the segmentation matters). The enclosure of
$`\sum_{k\le4}J_k`$ has width $`4.8\times10^{-7}`$ and centre
$`2.8072723413423128`$; the value $`5\omega(5)=2.807272341342284`$ lies strictly
inside it, at distance $`2.9\times10^{-14}`$ from the centre — that is,
$`6\times10^{-8}`$ of the width, not a natural place to stop if the two sides
were merely close. Three independent numerical routes (the one-dimensional
reduction, a two-dimensional direct integral, and a three-dimensional direct
integral) agree to 21 significant digits. Therefore

```math
P_3=\frac{J_3}{\sum_{k\le4}J_k}\in[0.144656919795,\ 0.144657107572].
```

The **naive truncation** $`J_3/\sum_{k\le4}J_k`$ and the **exact normalisation**
$`J_3/(5\omega(5))`$ differ by `1.2e-8` in absolute value and `8.5e-8` relatively
(`0.1446570829` against `0.1446570952`), which is `6.6\%` of the width `1.9e-7` of
the quoted interval for $`P_3`$. That is the honest figure: the two routes are not
equal, they are both far inside the enclosure, and the enclosure is what the
theorem uses. Do not read the `6\times10^{-8}` of the preceding paragraph as an
accuracy for this comparison — it measures where $`5\omega(5)`$ sits inside the
enclosure of $`\sum_{k\le4}J_k`$, a different statement about a different pair of
numbers.

---

## 6. The linear sieve ⟦EXT⟧ + ⟦HERE⟧

### 6.1 The tool

> **⟦EXT⟧ Lemma 6.1 (Rosser–Iwaniec linear sieve).** Let $`\mathcal A`$ be a
> sequence with non-negative weights, total weight $`X`$, sieve density $`g(p)`$,
> $`V(z)=\prod_{p\le z}(1-g(p))`$, $`s=\log D/\log z`$. Then
> ```math
> S(\mathcal A,\mathcal P(z))\le X\thinspace V(z)\thinspace F(s)\thinspace(1+o(1))\quad(1\le s\le3),
> \qquad
> S(\mathcal A,\mathcal P(z))\ge X\thinspace V(z)\thinspace f(s)\thinspace(1+o(1))\quad(2\le s\le4),
> 
> ```
>
> ```math
> F(s)=\frac{2e^\gamma}{s},\qquad f(s)=\frac{2e^\gamma\log(s-1)}{s},\qquad F(\infty)=f(\infty)=\frac{2e^\gamma}{C_2},
> 
> ```
> the $`o(1)`$ being uniform in $`X`$ for $`D`$ in the stated range.
>
> *Source used:* the $`F`$ and $`f`$ functions are (2.8) and (2.9) of
> Iwaniec, *On the error term in the linear sieve*, Acta Arith. **19** (1971),
> 1–22; the same two formulae are (6.14) and (6.15) of Friedlander–Iwaniec,
> *Opera de Cribro*, AMS Colloq. Publ. **57** (2010), §6. See also
> Rosser–Schoenfeld, *Illinois J. Math.* **6** (1962), 64–94, for the original
> definition. The remainder hypothesis required is
> $`\sum_{d\lt D}|r(d)|\ll X L^{-A}`$ for every $`A`$, supplied here by §7. The
> weighted form actually used (variable multiplicity, §6.3) is spelled out in
> `final/26-补篇B-带权线性筛.md`, and only the upper bound is used.

### 6.2 Application

Take $`D=N^{1/2}`$, $`z=N^{1/5}`$, so $`s=5/2`$:

```math
F(\tfrac52)=\frac{2e^\gamma}{2.5}=\frac45e^\gamma=1.4248579343921584\ldots,
\qquad
f(\tfrac52)=\frac{2e^\gamma\log\frac32}{2.5}=0.577730176\ldots
```

Because $`\log D/\log z`$ uses only the *product* $`X=mn`$, the sieve is
one-dimensional: $`\kappa=1`$, $`g(p)=1/(p-1)`$, $`V(z)=V_1(z)`$. It is **not**
two-dimensional — a genuine two-dimensional sieve would have $`g(p)\approx2/p`$ and
the constant would be $`(2e^\gamma/s)^2`$, larger by a factor $`1.42`$.

> **A notational debt, paid here.** Strictly, the distribution input of §7.2 bounds
> $`Q`$ by $`X^{1/2}/(\log X)^A`$ where $`X`$ is the *product of the two sequence lengths*
> in the block, and §7.4 shows that a dyadic block can only guarantee $`X\gt N/12`$.
> We therefore fix once and for all
> ```math
> D:=\frac{N^{1/2}}{\sqrt{12}\thinspace(\log N)^A},
> ```
> which is exactly the level every contributing block supplies. Then
> ```math
> s=\frac{\log D}{\log z}=\frac52-\frac52\thinspace\frac{\log12}{L}-5A\thinspace\frac{\log L}{L}\lt \frac52 .
> ```
> Since $`F`$ is *decreasing*, $`F(s)\gt F(5/2)`$: quoting $`F(5/2)`$ is legitimate only
> because $`F(s)=F(5/2)\thinspace(1+O(\log L/L))`$, and that factor is absorbed into the
> $`(1+o(1))`$ of (6.1) — the same $`o(1)`$ that absorbs the $`O(L)`$ dyadic blocks of
> §7.4. Everywhere in this paper "$`s=5/2`$" is shorthand for "$`s=5/2-o(1)`$". What
> must not be done is to treat the corrections as *separate*: they are not
> independent, they all live inside one $`(1+o(1))`$. Numerically, at $`L=1000`$ and
> $`A=10`$ the two correction terms are $`0.0062`$ and $`0.345`$, so the constant
> $`\sqrt{12}`$ costs under two per cent of what $`A=10`$ already costs.

### 6.3 The weight, honestly

The sieve is applied to the weighted sequence $`a_W=\#\lbrace(m,n)\in\mathcal A_N:mn=W\rbrace`$,
which by §3.2 takes the values

```math
a_W=\begin{cases}3,&\mu(W)=3,\cr 2,&\mu(W)=2\ (W=q^2r),\cr 1,&\mu(W)=1\ (W=q^3),\cr 0,&W\notin I_z.\end{cases}
```

This is a **variable** multiplicity, not a constant one. Only two facts are used:

* $`a_W\le3`$, hence $`X=\sum_W a_W\le3N_3`$;
* the sieve bound is monotone in $`X`$, and $`|\mathcal A_N^{\ast}|\le X`$.

Both push in the same (safe) direction, so

```math
|\mathcal A_N^{\ast}|\ \le\ |\mathcal A_N|\thinspace V_1(z)\thinspace F(\tfrac52)\thinspace(1+o(1))\ \le\ 3N_3\thinspace V_1\thinspace F(\tfrac52)(1+o(1)). \qquad(6.1)
```

**No lower bound is used anywhere**, which is why the variable multiplicity costs
nothing. (A lower bound would require treating the $`\mu=1,2`$ strata separately.)

### 6.4 The denominator: the fundamental lemma ⟦EXT⟧

§2 also needs an *asymptotic* for $`|C_N|`$, not merely an upper bound.

> **⟦EXT⟧ Lemma 6.2 (fundamental lemma, asymptotic form).** Let $`\mathcal A`$ be a
> non-negative sequence with a sieve decomposition $`|\mathcal A_d|=g(d)X+r(d)`$ for
> squarefree $`d`$, $`g`$ multiplicative with $`g(p)\lt 1`$, and
> $`\sum_{d\lt D}|r(d)|\ll XL^{-A}`$ for every $`A`$. Put $`V(z)=\prod_{p\le z}(1-g(p))`$
> and $`u=\log X/\log z`$. Then for fixed $`u\gt 1`$,
> ```math
> S(\mathcal A,\mathcal P(z))=X\thinspace V(z)\thinspace\bigl( 1+O(e^{-u\log u+O(u)})\bigr).
> 
> ```
> *Source used:* the classical fundamental lemma; see Friedlander–Iwaniec,
> *Opera de Cribro*, AMS Colloq. Publ. **57** (2010), Ch. 6, or Iwaniec's
> sieve-methods notes, Theorem 2.2. The error is $`u^{-u+o(u)}`$-shaped, **not**
> $`(\log X)^{-1}`$: it comes from iterating Buchstab's identity a fixed number of
> times, and the Buchstab function $`\omega(u)`$ of §5.2 is exactly what appears.
>
> **Two caveats, stated rather than hidden.** (a) $`u`$ here is the ratio of the
> *interval length* to the sieve level; it must not be confused with the
> sieve-level ratio $`s=\log D/\log z=5/2`$ of §6.2. They are different numbers
> ($`u\to5`$, $`s\to5/2`$), and confusing them turns $`e^{-5\log5}`$ into
> $`e^{-\frac52\log\frac52}`$, an error of two orders of magnitude.
> (b) We have not consulted those two books directly; the statement is the
> standard one, but the theorem numbering is unchecked (§10, item 7).

Apply it to $`\mathcal A=1_{I_z}`$, sieving the condition $`p\nmid N-m`$ for $`p\le z`$.
For $`3\le p\le z`$ with $`p\nmid N`$, exactly one of the $`p-1`$ residues
$`m\not\equiv0\ (p)`$ is forbidden, so $`g(p)=1/(p-1)`$. For $`p\mid N`$ the condition is
automatic, because $`m\in I_z`$ is $`p`$-rough; so $`g(p)=0`$ (this covers $`p=2`$, as $`N`$ is
even and every $`m\in I_z`$ is odd whenever $`z\ge5`$). Hence $`V(z)=V_1(z)`$ of §1.

*Why the level may be taken at its maximal value here.* The parameter $`u`$ of
Lemma 6.2 is $`\log D/\log z`$, where $`D`$ is the level at which the remainder
$`r(d)=|\mathcal A_d|-g(d)X`$ is controlled. In §7 the level is capped at
$`N^{1/2}/(\log N)^A`$ because there $`\mathcal A_d`$ is a *bilinear* count that needs a
distribution theorem. Here $`\mathcal A=1_{I_z}`$ is **thin**: a single residue class
mod $`d`$ holds $`|I_z|/d+O(1)`$ elements of $`I_z`$, and $`|I_z|/\varphi(d)=|I_z|/d+O(|I_z|/d^2)`$,
so $`r(d)=O(1)+O(|I_z|/d^2)`$ and $`\sum_{d\lt D}|r(d)|\ll D+|I_z|/z`$ — which is
$`\ll|I_z|L^{-A}`$ for $`D`$ anywhere below $`|I_z|/L^A`$. So the level can be pushed to
the trivial range, $`u=\log|I_z|/\log z\to5`$, and **this is the one place in the
paper where the trivial bound on large moduli is worth more than a distribution
theorem.** Consequently

```math
|C_N|=|I_z|\thinspace V_1(z)\thinspace(1+\eta),\qquad |\eta|\le\eta_0\thinspace(1+O(\log L/L)),\qquad \eta_0:=e^{-5\log 5+O(1)}=3.2\times10^{-4}. \qquad(6.2)
```

> **The $`O(1)`$ in the exponent is a constant, not a slack term.** Lemma 6.2 gives
> $`e^{-u\log u+O(u)}`$, and $`u\to5`$, so what it gives is $`C\cdot5^{-5}`$ for an
> absolute constant $`C`$ that the lemma does not name. (6.2) therefore writes
> $`\eta_0=e^{-5\log5+O(1)}`$ and not $`\eta_0=5^{-5}`$: the $`O(1)`$ is *inside*
> $`\eta_0`$, not left to the reader.
>
> This costs nothing, and the margin is what makes the abbreviation safe. The
> relative deficit enters only through $`C\cdot5^{-5}`$, so the bound survives every
> $`C\le976`$ — see the block below, which computes the threshold from
> $`0.2062478/0.30`$. Any bookkeeping constant arising from iterating Buchstab's
> identity a fixed number of times is many orders below $`10^3`$.
> **But note what is and is not being claimed.** The abbreviation is safe *because*
> the margin is large, not because $`C`$ is known; writing $`\eta_0=5^{-5}`$ and
> silently setting $`C=1`$, as earlier drafts did, was sloppy rather than wrong —
> it would only have become an error had the margin been below $`10^3`$. It is worth
> stating explicitly all the same, because the same abbreviation with $`C`$ unknown
> is *not* safe in any argument whose margin is smaller than that, and this paper
> has other places (the $`O(\log L/L)`$ corrections) where it is only safe because
> everything collapses into one $`(1+o(1))`$.
>
> **Why the $`O(\log L/L)`$ is written out.** $`u=\log|I_z|/\log z=5(1-\log L/L+o(1))`$, a
> little *below* $`5`$; since $`u\mapsto e^{-u\log u}`$ is decreasing there,
> $`e^{-u\log u}=5^{-5}\bigl( 1+O(\log L/L)\bigr)`$, i.e. slightly **above** $`5^{-5}`$.
> Quoting $`\eta_0=3.2\times10^{-4}`$ alone would be off by a relative
> $`O(\log L/L)`$. That factor is harmless — it is absorbed into the final
> $`(1+o(1))`$, exactly like the $`F(s)=F(5/2)(1+O(\log L/L))`$ of §6.2 and the
> $`O(L)`$ blocks of §7.4 — but a referee will ask, and the answer is that all three
> corrections live in **one** $`(1+o(1))`$, not three separate ones. Once
> $`N_0`$ is asked for (which this paper does not do), they stop being free.

> **Why an asymptotic, and not the provable lower bound.** Replacing (6.2) by the
> *provable* lower bound $`|C_N|\ge|I_z|V_1f(5/2)`$ gives
> ```math
> \frac{T_N}{|C_N|}\le P_3\frac{F(5/2)}{f(5/2)}
> =0.1446571\times\frac{1.424858}{0.577730}=0.356768\gt 0.30,
> 
> ```
> a hard failure: $`f`$ sits $`42\%`$ below $`F`$, and the whole budget is $`107\%`$. So
> the theorem genuinely needs the asymptotics. What it buys is that numerator and
> denominator are sieved by the same primes with the same densities, so $`V_1`$
> cancels *exactly* and only the $`3.2\times10^{-4}`$ residual survives in the ratio.
> That cancellation is the content of the phrase "the sieve factor cancels"; it is
> not a figure of speech.

> **The argument is robust in $`\eta`$, with room to spare.** Write (6.2) as
> $`|C_N|=|I_z|V_1(1+\eta)`$. The ratio then satisfies
> ```math
> \frac{T_N}{|C_N|}\le\frac{P_3F(5/2)}{1+\eta}\cdot\frac{1}{1-2\eta_0},
> 
> ```
> and the bound stays below $`0.30`$ for every $`\eta\gt-0.3125`$; the quoted
> $`\eta=-5^{-5}=-3.2\times10^{-4}`$ (with the sign convention of (6.2), i.e.
> $`|C_N|`$ *below* its sieve main term) leaves a factor $`1.4546`$ of room, so the
> error constant in Lemma 6.2 would have to be larger than $`976\times5^{-5}`$
> before the conclusion failed. Nothing in the rest of the paper is sensitive to a
> constant of that size. The two-sided statement is that the whole remaining
> margin is spent on $`P_3F(5/2)`$, not on $`\eta`$.

**Notation warning.** The letter $`X`$ is used twice with different meanings: in §6 it
is the *sieve total weight* (so $`X=|\mathcal A_N|\le3N_3`$), while in §7 it is the
*convolution product* $`X=MN_1`$, the quantity whose size sets the level. Both are
$`\asymp N`$, which is why the same letter was tempting; they are never used in the
same inequality.

---

## 7. Distribution level $`\theta=1/2`$ ⟦EXT⟧

### 7.1 What has to be shown

The sieve of §6 needs, for the $`D`$ fixed in (6.2) and *only* for admissible
moduli — those with $`(d,N)=1`$, on which the sieve density $`g(d)=\prod_{p\mid d}g(p)`$
is non-zero —

```math
\sum_{\substack{d\mid\mathcal P(z),\ d\le D\cr (d,N)=1}}\Bigl\vert\#\lbrace(m,n)\in\mathcal A_N:\ mn\equiv N\ (d)\rbrace-g(d)\thinspace|\mathcal A_N|\Bigr\vert\ \ll\ \frac{N}{L^{A-1}} . \qquad(7.1)
```

On squarefree $`d`$ with $`(d,N)=1`$ one has the identity
$`g(d)=\prod_{p\mid d}1/(p-1)=1/\varphi(d)`$ — **exactly**, not up to a factor:
$`\varphi(d)=\prod_{p\mid d}(p-1)`$ for squarefree $`d`$, so the two reciprocals agree.
(The factor $`d/\varphi(d)=\prod_{p\mid d}(1-1/p)^{-1}`$ belongs to $`1/\varphi(d)`$
versus $`1/d`$, i.e. to the comparison with a *uniform* main term, and does not
appear here.) Hence the main term in (7.1) is literally $`|\mathcal A_N|/\varphi(d)`$
as in the standard linear sieve, and $`V_1(z)`$ of §1 is exactly $`\prod(1-g(p))`$. **The restriction $`(d,N)=1`$ is not cosmetic.** For $`p\mid N`$
with $`p\le z`$ the density is $`g(p)=0`$, not $`1/(p-1)`$: $`m`$ is $`z`$-rough so $`p\nmid m`$,
and $`n\gt z\ge p`$ is prime so $`p\nmid n`$, whence $`mn\equiv N\equiv0\ (p)`$ has **no**
solutions and $`|\mathcal A_N|/\varphi(p)`$ is a pure overcount. At $`N=10^6`$, $`z=15`$,
$`|\mathcal A_N|=20{,}964`$: for $`d=5\mid N`$ the true count is $`0`$ while
$`|\mathcal A_N|/\varphi(5)=5{,}241`$, and likewise $`d=15`$ gives $`0`$ against
$`2{,}620.5`$ — a summand far larger than $`N/L^{A-1}`$. Writing (7.1) over all
$`d\mid\mathcal P(z)`$ would therefore be **false**, and the moduli that the sieve
actually consumes never include them.

Since the modulus can be as large as $`N^{1/2}`$, and the summand is a *bilinear*
count, this is exactly the range covered by the convolution principle.

**The interval constraint is carried by $`\Delta^{u,v}`$, not by $`\Delta`$.** The
sum in (7.1) is over pairs with $`mn\in(N/3,2N/3]`$, and $`\Delta^{u,v}`$ of §7.2 is
defined precisely by the extra multiplicative condition $`u\lt mn\le v`$. So the
object to which Lemma 7.1 is applied is
$`\Delta^{u,v}_{\alpha,\beta}(M,N_1;q,a)`$ with $`u=N/3`$, $`v=2N/3`$ — **not** the
unrestricted $`\Delta`$. Lemma 7.1 states its bound "uniformly for $`1\le u\lt v`$",
which is exactly the clause that pays for this; without it the lemma would only
bound pairs with $`mn`$ in a full dyadic range $`(X/4,X]`$, and our interval would
have to be decomposed further, which §7.4 explains we must not do.


### 7.2 The tool

> **⟦EXT⟧ Lemma 7.1 (Fouvry–Tenenbaum, convolution principle).** Let
> $`A\gt 0`$, $`K\gt 0`$, $`\varepsilon\gt 0`$. There is $`B=B(A,K,\varepsilon)`$ such that,
> uniformly for $`D\ge1`$, $`M,N\ge e^{(\log X)^\varepsilon}`$,
> $`Q\le X^{1/2}/(\log X)^A`$, and all sequences
> $`\alpha=(\alpha_m)\in\mathbb C^{\mathbb N^{\ast}}`$, $`\beta=(\beta_n)\in\mathbb C^{\mathbb N^{\ast}}\cap SW(D,K)`$ with
> $`|\alpha_m|\le\tau_K(m)`$, $`|\beta_n|\le\tau_K(n)`$,
> ```math
> \sum_{\substack{q\le Q\cr(q,D)=1}}\max_{(a,q)=1}\bigl\vert\Delta_{\alpha,\beta}(M,N;q,a)\bigr\vert
> \ \ll\ \frac{X}{(\log X)^A}, \qquad(7.2)
> 
> ```
> and the same with $`\Delta`$ replaced by $`\Delta^{u,v}`$ for $`1\le u\lt v`$.
>
> *Source used:* Fouvry & Tenenbaum, *Trans. Amer. Math. Soc.* **375** (2022),
> no. 1, 245–299, DOI `10.1090/tran/8442`, Lemma 4.10 (§4.4). The lemma is quoted
> there as "a straightforward variation of [BFI 1986, Theorem 0(b)]"; the authors
> give no proof, and the statement carries **no** $`x^{2/7}`$ restriction — that
> restriction belongs to Lemmas 4.7–4.9, which additionally require the sieving
> condition $`P^-(n)\le e^{(\log_2 n)^2}\Rightarrow\beta_n=0`$. We use only 4.10.

Here $`SW(D,K)`$ is the Siegel–Walfisz condition: for every $`A\gt 0`$ and uniformly in
$`N\ge1`$, $`d\ge1`$, $`k\ge1`$, $`(\ell D,k)=1`$,

```math
\sum_{\substack{n\sim N\cr n\equiv\ell\ (k),\ (n,d)=1}}\beta_n-\frac1{\varphi(k)}\sum_{\substack{n\sim N\cr (n,dk)=1}}\beta_n
\ \ll\ \frac{\lVert\beta\rVert_N\thinspace\tau(d)^K\sqrt N}{(\log 2N)^A}.
```

### 7.3 $`1_{\lbrace n\gt z\text{ prime}\rbrace}\in SW(1,K)`$ ⟦HERE⟧

Write $`\beta_n=1`$ for primes $`n\gt z`$ in the relevant range, $`\lVert\beta\rVert_{N_1}=\pi(N_1)^{1/2}`$,
so the permitted error is $`\pi(N_1)^{1/2}\sqrt{N_1}/(\log N_1)^A=N_1/(\log N_1)^{A+1/2}`$,
which is $`\ll`$ the main term $`\pi(N_1)\asymp N_1/\log N_1`$.

*Removing the coprimality with $`d`$.* Both sides of the $`SW(D,K)`$ condition are
restricted by coprimality, and we have to pay for the difference. If $`(n,d)\gt 1`$
then $`n\mid d`$ (as $`n`$ is prime), so the left side omits at most
$`\omega(d)\le\tau(d)`$ primes; the right side omits the primes $`p\mid dk`$ with
$`N_1\lt p\le2N_1`$, of which there are at most $`\omega(dk)\le\tau(d)+\tau(k)`$.
So the total loss is $`O\bigl(\tau(d)+\tau(k)\bigr)`$, not $`2\tau(d)`$ — the
$`\tau(k)`$ term is easy to miss because $`k`$ does not appear in the weight, and an
earlier draft did miss it. Both are harmless: the $`\tau(d)`$ part is absorbed by
the factor $`\tau(d)^K`$ on the right for $`K\ge1`$, and the $`\tau(k)`$ part is
absorbed by $`N_1`$ itself, since $`\tau(k)=k^{o(1)}=N^{o(1)}`$ while
$`N_1\asymp N^{1-p}\ge N^{1/5}`$. Concretely, since
$`\lVert\beta\rVert_{N_1}\sqrt{N_1}=\pi(N_1)^{1/2}N_1^{1/2}\asymp N_1/L^{1/2}`$, the
right side of the $`SW`$ inequality is $`\asymp N_1\tau(d)^K/L^{A+1/2}`$, so it
suffices that $`4\bigl(\tau(d)+\tau(k)\bigr)\le N_1\tau(d)^K/L^{A+1/2}`$. Taking
$`\tau(d)=1`$ isolates the worst case for $`k`$, which is therefore
$`\tau(k)\le N_1/L^{A+1/2}`$; since $`\log N_1\ge\tfrac15\log N`$, this holds for
every $`k`$ as soon as $`\tfrac15\log N\ge(A+\tfrac12)\log\log N+O(1)`$, i.e.
$`\log N\ge 3\times10^{2}`$ when $`A=10`$ (the root of $`L/5=(A+\tfrac12)\log L`$ is
$`L=299.33`$). That is a threshold depending on $`A`$ alone, consistent with the
"sufficiently large" of §1.

*The range of $`k`$.* Split at $`k\le(\log N_1)^{A+2}`$ and $`k\gt (\log N_1)^{A+2}`$.

- **Small $`k`$:** the classical Siegel–Walfisz theorem,
  $`\pi(N_1;k,\ell)=\mathrm{li}(N_1)/\varphi(k)+O(N_1e^{-c\sqrt{\log N_1}})`$,
  gives what is needed. ⟦EXT⟧ (Siegel–Walfisz; e.g. Iwaniec–Kowalski, Cor. 5.29
  for the Möbius form, or Davenport, §22.)
- **Large $`k`$:** Brun–Titchmarsh, $`\pi(N_1;k,\ell)\le2N_1/(\varphi(k)\log(N_1/k))`$,
  together with $`\varphi(k)\gg k/\log\log k`$ ⟦EXT⟧ (Mertens; explicit constants
  are classical).

Neither range can be dropped. The classical Siegel–Walfisz theorem is uniform only
for $`k\le(\log N_1)^{C}`$, whereas the definition of $`SW(D,K)`$ asks for all
$`k\ge1`$; the large-$`k`$ range must therefore be supplied by Brun–Titchmarsh. Note
also that for $`k\gt N_1/2`$ the interval $`(N_1,2N_1]`$ has length $`N_1\lt 2k`$, so a
residue class meets **at most two** integers, not one — the estimate only gets
easier.

> **This is the only place where the theorem is not explicit.** Both inputs above
> are *ineffective in their constants*: the first goes through a possible Siegel
> zero. (The coprimality bookkeeping in the preceding paragraph is *not* a gap of
> this kind — it costs only a threshold, and that threshold is written.) The theorem of §1 is therefore a theorem for all sufficiently large $`N`$,
> not for $`N\ge N_0`$ with a written $`N_0`$. See `final/31-有效化-链条闭合.md` for how far an explicit
> $`N_0`$ can be pushed with present tools, and `final/29-N0-路线图.md` for why the remaining step
> is research-level. It does not affect the constant.

### 7.4 Completion

Apply Lemma 7.1 in its **interval form** with
$`\alpha_m=1_{\lbrace P^-(m)\gt z,\ \Omega_z(m)=2\rbrace}`$,
$`\beta_n=1_{\lbrace n\gt z\ \text{prime}\rbrace}`$, $`K=2`$, $`A=10`$, $`X=MN_1\asymp N`$,
and $`u=N/3`$, $`v=2N/3`$. Both are $`0/1`$ sequences, so
$`|\alpha_m|,|\beta_n|\le\tau_K`$ is trivial, and every pair in $`\mathcal A_N`$ has
$`mn\in(N/3,2N/3]`$, which is the region $`\Delta^{u,v}`$ singles out. Taking the
> **Two hypotheses of Lemma 7.1 that are easy to overlook, and why they hold here.**
> (i) The lemma requires $`M,N_1\ge e^{(\log X)^\varepsilon}`$ for some fixed
> $`\varepsilon\gt0`$. In a block, $`m\in[M,2M)`$ and $`n\in[N_1,2N_1)`$, and the
> two sequences are supported on $`m\gt z^2`$ and $`n\ge z`$, so
> $`M\gt z^2/2`$ and $`N_1\gt z/2`$: the smaller of the two is $`\asymp z=N^{1/5}`$.
> Since $`\log X\le\log N`$, it suffices to have
> $`\tfrac15\log N-\log2\ge(\log N)^\varepsilon`$, which holds with
> $`\varepsilon=1/5`$ for $`\log N\ge11.63`$, i.e. $`N\ge1.13\times10^{5}`$; with
> $`\varepsilon=1/4`$ for $`\log N\ge12.95`$, i.e. $`N\ge4.22\times10^{5}`$. Any
> constant below the threshold is absorbed in "for all sufficiently large $`N`$".
> (ii) Here is why (7.1) carries the condition $`(d,N)=1`$, and it is not
> bookkeeping. The second sum inside $`\Delta_{\alpha,\beta}`$ runs over
> $`(mn,q)=1`$; for $`d\mid\mathcal P(z)`$ that restriction is *automatic*, because
> $`p\mid d`$ forces $`p\le z`$ while $`mn`$ is $`z`$-rough. So $`\Delta`$ really is
> "count minus $`|\mathcal A_N^{(block)}|/\varphi(d)`$", and summing the blocks gives
> "count minus $`|\mathcal A_N|/\varphi(d)`$" — which is only a *small* difference
> when $`(d,N)=1`$. If $`p\mid N`$ with $`p\le z`$, then $`mn\equiv N\equiv0\pmod p`$
> has **no** solution ($`p\nmid m`$ because $`I_z`$ is $`p`$-rough, and $`p\nmid n`$
> because $`n\gt z\ge p`$ is prime), while $`|\mathcal A_N|/\varphi(d)\gt0\`$: the
> summand equals the *whole main term* for that modulus. Measured at $`N=10^6`$,
> $`z=15`$: for $`d=5`$ the truth is $`0`$ against $`|\mathcal A_N|/\varphi(5)=5241`$,
> and for $`d=15`$ it is $`0`$ against $`2620.5`$. That is why the sum in (7.1) is
> restricted to $`(d,N)=1`$ — matching $`V_1`$, which also excludes $`p\mid N`$.
> (iii) The $`\max_{(a,q)=1}`$ of the lemma dominates our single class $`a=N`$,
> available precisely because $`(d,N)=1`$.

> **Why the indicator of a single interval is not circular here.** In the Fibonacci
> table of dependence at the end of this paper, the interval constraint is listed
> as a *constraint on the objects*, not as an input to the theorem: $`\Delta^{u,v}`$
> by definition ranges only over pairs with $`u\lt mn\le v`$, and our pairs satisfy
> that with $`u=N/3`$, $`v=2N/3`$. The uniformity in $`(u,v)`$ is what lets us take
> that particular pair of endpoints; without it one would have to enlarge the
> interval to a full dyadic range, and then the count is over *all* pairs
> $`m\asymp M`$, $`n\asymp N_1`$, not just ours.

uniformity in $`(u,v)`$ supplied by Lemma 7.1, its conclusion reads
$`\sum_{d\le D}\bigl\vert\Delta^{u,v}_d\bigr\vert\ll N/L^{A}`$ for each dyadic block,
and this is exactly the left side of (7.1).

Take $`A=10`$. Then (7.1) holds with the right side $`N/L^{9}`$, and the sieve of §6
delivers the error term $`o(1)`$ relative to the main term. Taking $`A`$ larger only
improves things.

**A remark on the block decomposition.** The $`m`$-range is cut into $`\asymp L`$
dyadic blocks; for a fixed block $`N_1\asymp N/M`$ and the $`n`$-interval is **not**
sub-divided (sub-dividing would put $`s`$ below $`5/2`$; see `final/31-有效化-链条闭合.md` §5). The number
of blocks is $`\mathcal B(N)\le3(2L/(5\log2)+2)`$, which is $`O(L)`$, not $`O(L^2)`$.

> **The $`X`$ of a block is not the $`X`$ of the sieve, and the difference costs $`\log 12`$.**
> Lemma 7.1 bounds $`Q`$ by $`X^{1/2}/(\log X)^A`$ with $`X=MN_1`$ the *product of the two
> block lengths*, not the mass of $`\mathcal A_N`$. For a block, $`m\in[M,2M)`$ and
> $`n\in[N_1,2N_1)`$ give $`X\le mn\le 2N/3`$ on the one hand, and $`mn\lt 4X`$ on the
> other, so
> ```math
> \frac{N}{12}\ \lt\ X\ \le\ \frac{2N}{3}
> ```
> (the bound is attained: at $`N=10^8`$ the smallest block has $`X/N=0.0839`$; and it
> is not an artefact of our decomposition — Fouvry–Tenenbaum note right after their
> (4.7) that $`\Delta^{u,v}_{\alpha,\beta}`$ *vanishes* when $`u\gt 4X`$, so a block with
> $`X\le N/12`$ contributes nothing at all, and every block that does contribute
> satisfies the bound above). So the smallest level a block supplies is
> $`(N/12)^{1/2}/(\log N)^A`$, not $`N^{1/2}/(\log N)^A`$.
>
> **The repair is the $`\sqrt{12}`$ already folded into $`D`$ in §6.2.** With that
> definition every contributing block supplies the same $`D`$ (for $`X\ge N/12`$,
> $`X^{1/2}/(\log X)^A\ge (N/12)^{1/2}/(\log N)^A=D`$), so Lemma 7.1 applies uniformly
> across the decomposition with a single $`Q=D`$. In the notation of §6.2 this costs
> ```math
> s=\frac{\log D}{\log z}=\frac52-\frac52\thinspace\frac{\log12}{L}-5A\thinspace\frac{\log L}{L}.
> ```
> Both correction terms are $`O(\log L/L)`$; at $`L=1000`$ ($`A=10`$) they are $`0.0062`$ and
> $`0.345`$, so the new one is under two per cent of the one §6.2 already pays for
> (and the ratio only improves as $`L`$ grows). It therefore enters the same single
> $`(1+o(1))`$ of (6.1) and changes nothing:
> $`F(s)=F(5/2)(1+O(\log L/L))`$, which is the factor §6.2 already charges, and $`F`$ is
> decreasing, so quoting $`F(5/2)`$ remains the conservative choice.
>
> The point of writing this down is that a referee reading $`X=MN_1\asymp N`$ in the
> line above is entitled to ask which $`X`$ the level is measured against, and the
> answer — the product of the block lengths, with a constant $`\sqrt{12}`$ lost — should
> be on the page rather than in a footnote.

---

## 8. Constants, and the numerical evidence

### 8.1 The constant chain

| quantity | value | source |
|---|---|---|
| $`J_1`$ | $`1`$ | exact |
| $`J_2`$ | $`\ln4=1.386294361119891`$ | exact |
| $`J_3`$ | $`[0.406091404617495,\thinspace 0.406091862372616]`$ | §5.3, `h20rigor3.py` (`n=2·10^6`); see below |
| $`J_4`$ | $`[0.014886335767236,\thinspace 0.014886357687497]`$ | §5.3, `h20rigor3.py` |
| $`\sum_{k\le4}J_k`$ | $`5\omega(5)=2.807272341342284`$ | §5.2 |
| $`P_3`$ | $`[0.144656919795,\thinspace 0.144657107572]`$ | $`J_3/\sum_{k\le4}J_k`$ |
| $`F(5/2)`$ | $`\tfrac45e^\gamma=1.4248579343921584`$ | closed form |
| $`P_3F(5/2)`$ | $`[0.206115559934,\thinspace 0.206115827491]`$ | product |
| $`\eta_0`$ | $`e^{-5\log5+O(1)}=3.2\times10^{-4}`$ | §6.4, Lemma 6.2 |
| $`1/(1-2\eta_0)`$ | $`1.00064040986231`$ | |
| $`P_3F(5/2)/(1-2\eta_0)`$ | $`0.2062478261`$ (sharp, from the interval upper ends) | §5.3, §6.4 |
| **$`T_N/\lvert C_N\rvert \le`$** | $`\mathbf{0.206248}`$ (the ceiling used in the proof) | §2, appendix C |
| margin | $`0.30/0.206248=1.454560`$ (sharp value: $`0.30/0.2062478261=1.4545608`$) | |
| absolute gap | $`0.0937522`$ (31.2507%) | |
| threshold on $`P_3`$ | $`0.30/F(5/2)=0.2105473`$ | actual $`0.1446571`$ |

> **Which of the three routes the table quotes.** The $`J_3,J_4`$ rows are the
> interval of `h20rigor3.py` (the tightest of the three). The other two are wider
> and also prove the bound, so quoting the tightest is legitimate — but the
> table must not be read as the *intersection*: `h20rigor4.py` gives
> $`[0.406091518695564,\thinspace0.406091748294489]`$ and `h20rigor5_iv.py`
> (true interval arithmetic) gives
> $`[0.406089344716454,\thinspace0.406093922277009]`$. All three contain
> $`0.406091633495`$, and the union of all three is
> $`[0.406089344716454,\thinspace0.406093922277009]`$, still far below the
> threshold. The proof only needs *one* valid interval, and any of the three
> will do; if a referee prefers the one with the fewest implementation
> assumptions, that is `h20rigor5_iv.py`, and it costs nothing but a wider
> interval.

### 8.2 What the numbers actually verify

At $`N=10^7`$, $`z=25`$:

```math
|I_z|=545{,}289,\quad N_3=60{,}510,\quad |C_N|=158{,}418,\quad T_N=17{,}515,
```

```math
\frac{T_N}{|C_N|}=0.110562,\qquad \frac{N_3}{|I_z|}=0.110969 .
```

The bound at this $`N`$ is $`(N_3/|I_z|)F(5/2)=0.158115`$, i.e. $`1.4301`$ times the
truth, and the ratio of bound to truth converges to $`F(5/2)=1.424858`$ — exactly as
§2 predicts, since the sieve factor $`V_1`$ cancels between numerator and
denominator. At $`N=10^8`$, $`z=39`$ (since $`\lfloor (10^8)^{1/5}\rfloor=\lfloor 39.81\rfloor=39`$): $`|I_z|=4{,}957{,}370`$, $`N_3=618{,}183`$,
$`|C_N|=1{,}305{,}242`$, $`T_N=162{,}830`$, $`T_N/|C_N|=0.124751`$, bound ratio $`1.4243`$.

The combinatorial content of §3 was checked pointwise: the number of admissible
pairs, counted with multiplicity, is exactly $`3N_3=181{,}530`$, with zero
factorisation failures; de-duplicated it is $`177{,}816`$, the difference being
$`e(N)=3{,}714`$ (3,700 of shape $`q^2r`$, 7 of shape $`q^3`$).

> **What these numbers do *not* verify.** The ratios $`J_k/\sum J_k`$ have not
> converged at $`N=10^7`$ ($`L=16.1`$): the asymptotic predicts $`J_1/\sum=0.3562`$ while
> the measurement gives $`0.3968`$, and for $`J_3`$ it predicts $`0.1447`$ against
> $`0.1053`$. Anyone who tests Theorem 1.1 at $`N=10^7`$ expecting to see the constant
> $`P_3`$ will conclude, wrongly, that the theorem fails. The convergence is
> $`O(1/L)`$, and the constant is only reached at astronomical $`N`$. What *is* tested
> at $`N=10^7`$ is the *combinatorics* (§3) and the identity $`|C_N|=|I_z|V_1(1+\eta)`$
> with $`\eta`$ of the predicted size.

---

## 9. Routes that were tried and failed

These are recorded so that a reader does not repeat them. Each has a quantitative
obituary.

| route | why it fails |
|---|---|
| merged-weight Selberg sieve $`(\tilde d_S)`$ | requires $`R_{\min}\ge1.3346`$; even $`D=\sqrt{2N/3}`$ leaves a factor $`1.33`$ short |
| plain Selberg sieve | needs level $`2\theta`$ (moduli up to $`D^2`$); at $`\theta=1/2`$ that is level $`1.0`$ |
| per-triple allocation of $`\theta`$ | best variant gains $`0.85\%`$ over uniform $`\theta=1/2`$ while demanding a much stronger $`\tau_2`$ input |
| building an $`x^{1/5}`$-segment distribution theorem from scratch | the Fouvry–Tenenbaum machinery forces $`n_j\gt x^{2/7}=x^{0.2857}`$, but our $`q_i\gt x^{0.2}`$ lie on the excluded side |
| swapping the order of the $`q_3`$-average and the $`(q_1,q_2)`$-sum | provable bound is $`5{,}133\times`$ the truth, $`66\times`$ the budget; the true cancellation comes from 1,117 values of $`Q`$ |
| replacing the distribution input by the fundamental lemma | the fundamental lemma is blind to $`\Omega_z=3`$: it gives $`\lvert I_z\rvert F(s)/\varphi(d)`$, and we need $`P_3\lvert I_z\rvert /\varphi(d)`$ — a factor $`1/P_3=6.9`$ |
| lower-bound sieve instead of asymptotics | $`0.1446571\times1.424858/0.577730=0.356768\gt 0.30`$ — hard failure (the lower-bound function $`f`$ is $`42\%`$ smaller than $`F`$, and the budget is only $`107\%`$) |
| circle method | minor arcs are not the obstruction (decay $`0.381`$, same order as primes), but the major arcs have no Hua-type $`L^s`$ mechanism |
| free $`z`$ re-selection | $`T_N`$ is tied to $`z=N^{1/5}`$; changing $`z`$ changes the sieved object |
| single-sequence Bombieri–Vinogradov | for fixed $`m`$ the $`n`$-range has length $`\asymp N/m`$, so at the top of the $`m`$-range ($`m\asymp N/z`$) the length is $`\asymp z`$ and BV only reaches moduli $`\sqrt z`$: always $`s=1/2\lt 1`$, **independently of $`z`$** |
| Fouvry–Radziwiłł, all branches | every branch requires $`N\ll M^{1/72}`$ or worse; ours is $`N_1\asymp N^{1-p}`$ with $`p\le4/5`$ |
| Yang's $`x^{5/8}`$ convolution BV | level is ample but requires well-factorable weights; ours are indicator functions |
| Liu's effective BV | error is $`x(\log\log x)^9/(\log x)^2`$ — a growing factor, never enough |

---

## 10. What a referee should check first

Ordered by "probability of hiding a fatal error", highest first.

1. **§7.3, the claim $`\beta\in SW(1,K)`$.** This is the only place the proof
   touches an ineffective theorem, and it is load-bearing. In particular:
   (a) the coprimality bookkeeping costs $`O\bigl(\tau(d)+\tau(k)\bigr)`$, not
   $`2\tau(d)`$ — the $`\tau(k)`$ term comes from the right side, where the
   primes $`p\mid dk`$ are omitted; check that $`\tau(d)^K`$ absorbs the first and
   $`N_1`$ the second; (b) the large-$`k`$ range genuinely covers $`k`$ beyond
   $`(\log N_1)^{A+2}`$ where neither Siegel–Walfisz nor the PNT is uniform.
2. **§5.2, the normalisation.** The identity $`\sum_kJ_k=5\omega(5)`$ replaced an
   earlier, wrong $`5e^{-\gamma}`$. Check: $`J_5=0`$ because $`\mathcal D_5`$ has measure
   zero; the Buchstab factor $`\omega(u)`$ must be present because $`u\to5`$ is bounded.
   A wrong normalisation moves the constant by only $`8.9\times10^{-6}`$ in
   *relative* terms ($`1.3\times10^{-6}`$ absolute in $`P_3`$, $`1.8\times10^{-6}`$
   in the final bound) — small enough to be invisible in a sanity check, large
   enough to be a real error. It is not cancelled by the $`O(1/L)`$ convergence:
   it is a systematic bias in the constant itself.
3. **§3, the tripling count.** $`|\mathcal A_N|\le3N_3`$ with defect $`O(N^{4/5})`$.
   The point to check is that the defect can only *decrease* the count of pairs,
   so the upper bound on $`|\mathcal A_N|`$ survives — but see the warning at the
   end of this item, because the *same* defect helps in one chain and hurts in the
   other. Precisely (and this part is machine-checked, see
   `FORMALIZATION.md`): the fibres $`\lbrace(m,n):mn=W\rbrace`$ are pairwise disjoint,
   so $`|\mathcal A_N|=3N_3-e(N)`$ with $`e(N)=\sum_{W}(3-\omega(W))`$, and $`\omega(W)\le3`$
   for every $`W`$ with $`\Omega_z(W)=3`$. The weight $`a_W`$ of §6.3 is a *different*
   object, introduced later when the tripling count is fed into the sieve.
   **The direction is not the same in both chains.** For
   $`\lvert\mathcal A_N^{\ast}\rvert\le\lvert\mathcal A_N\rvert\le3N_3`$ the defect
   *helps*; for the naive $`T_N\le\tfrac13\lvert\mathcal A_N^{\ast}\rvert`$ it
   *hurts*, and that inequality is false as stated — see Lemma 3.1, which carries
   the extra $`\tfrac13e^{\ast}(N)`$. An earlier draft asserted that the defect
   "only makes the bound looser", which is true of one chain and the exact
   opposite of the other.
4. **§6.3, monotonicity.** "Sieve bound monotone in $`X`$" is used to go from
   $`X=|\mathcal A_N|`$ to $`3N_3`$; and $`|\mathcal A_N^{\ast}|\le X`$ is used on the other
   side. Both are trivially true but both are used, so they should be stated.
5. **§7.4, the block decomposition.** $`s=5/2`$ requires that the $`n`$-interval is not
   sub-divided. Sub-dividing is natural-looking and would silently cost the theorem.
6. **§5.3, the interval arithmetic.** $`J_3,J_4`$ are given as intervals from
   piecewise monotonicity; an independent re-derivation of those intervals is the
   cheapest external check available.
7. **§6.4, the fundamental lemma.** Two things: (a) that the relevant ratio is
   $`u=\log(\text{interval})/\log z\to5`$, **not** the sieve-level ratio
   $`s=5/2`$ — the error is $`e^{-u\log u}`$, and using $`s`$ there would change it by
   two orders of magnitude; (b) that the *asymptotic* form is used, since the
   provable lower bound alone fails (§9, row "lower-bound sieve"). The two
   bibliographic references for this lemma were **not** consulted directly. This
   item is last only because the statement itself is classical; if the numbering
   is wrong it is still a citation problem and not a mathematical one.
   (c) that $`\eta`$ in (6.2) is $`\eta_0(1+O(\log L/L))`$ and not $`\eta_0`$ — see the
   note under (6.2); the difference is absorbed into the final $`o(1)`$ but must not
   be silently dropped if $`N_0`$ is ever asked for.

**What is *not* claimed.** The constant is not optimal; no parity barrier is
broken; the result says nothing about $`\Omega=2`$; the $`o(1)`$ is not explicit in
$`N`$; and this manuscript has not been refereed by anyone.

---

## Appendix: where each ⟦EXT⟧ input is used

| ⟦EXT⟧ input | used in | what breaks without it |
|---|---|---|
| linear sieve, $`F(s)=2e^\gamma/s`$ (§6.1) | §6.2 | no upper-bound function $`F(s)`$ |
| Fouvry–Tenenbaum, convolution principle (§7.2) | §7.4 | moduli only reach $`N^{1/4}`$-ish |
| Siegel–Walfisz | §7.3 small $`k`$ | $`SW`$ fails, Lemma 7.1 inapplicable |
| Brun–Titchmarsh | §7.3 large $`k`$ | $`SW`$ fails for $`k\gt (\log N_1)^C`$ |
| $`\varphi(k)\gg k/\log\log k`$ | §7.3 large $`k`$ | same |
| fundamental lemma, $`u\to5`$ ($`\eta_0`$), Lemma 6.2 | §6.4 | $`\lvert C_N\rvert =\lvert I_z\rvert V_1(1+\eta)`$ unavailable |
| Buchstab / Mertens | §5.2, §5.3 | normalisation of $`J_k`$ |

Machine-checked companion: the arithmetic core of the inequality, together with
four elementary lemmas — including the fibre bound behind the tripling count of
Section 3 — is formalised in Lean 4.36.0 with Mathlib and has no
`sorry` and no extra axioms — see `FORMALIZATION.md` and `lean/P3/`. The four
analytic inputs above are **not** formalised; Mathlib has none of them, and
formalising them is a multi-year project.
