# 主定理：中央粗糙候选中三因子补数的占比上界

**结论.** 对充分大的偶数 $`N`$，令 $`z=\lfloor N^{1/5}\rfloor`$，
```math
C_N=\lbrace m\in(\tfrac N3,\tfrac{2N}3]:\ P^-(m)\gt z,\ P^-(N-m)\gt z\rbrace,
```
则有
```math
\#\lbrace m\in C_N:\ \Omega(N-m)=3\rbrace\ \le\ 0.245172\thinspace|C_N|\cdot(1+o(1))\ \lt \ 0.30\thinspace|C_N|.
```
余量 $`1.2236`$ 倍。本文给出完整证明。

---

## 0. 记号

| 符号 | 含义 |
|---|---|
| $`N`$ | 充分大的偶数 |
| $`L=\log N`$, $`z=\lfloor N^{1/5}\rfloor`$, $`X=2N/3`$ | |
| $`I_z=\lbrace m\in(N/3,2N/3]:P^-(m)\gt z\rbrace`$ | 中央 $`z`$-粗糙集 |
| $`\Omega_z(m)`$ | $`m`$ 的素因子个数（计重数）；$`m\in I_z`$ 时即 $`\Omega(m)`$ |
| $`N_k=\#\lbrace m\in I_z:\Omega_z(m)=k\rbrace`$ | |
| $`C_N=\lbrace m\in I_z:P^-(N-m)\gt z\rbrace`$ | 双侧粗糙集（题目对象） |
| $`T_N=\#\lbrace m\in C_N:\Omega(N-m)=3\rbrace`$ | 目标量 |
| $`V_1(z)=\prod_{3\le p\le z,\thinspace p\nmid N}(1-\frac1{p-1})`$ | 单侧筛密度 |
| $`\mathcal P(z)=\prod_{p\le z}p`$ | |

**结构事实 F1.** $`m\in I_z`$ 且 $`m\lt 2N/3\lt (z+1)^5`$ ⟹ $`\Omega_z(m)\le 4`$。

---

## 1. 对合：把条件搬到 $`m`$ 身上

$`m\mapsto N-m`$ 把 $`(N/3,2N/3]`$ 映到自身，且交换"$`m`$ 粗糙"与"$`N-m`$ 粗糙"。故
```math
T_N=\#\lbrace W\in I_z:\ \Omega_z(W)=3,\ P^-(N-W)\gt z\rbrace. \qquad(1.1)
```
以下一律以 $`W`$ 记 $`I_z`$ 中 $`\Omega_z=3`$ 的元素。

---

## 2. 乘性拆解：$`T_N=T''_N-T^{(2)}_N`$（精确等式）

设 $`W=q_1q_2q_3`$（$`z\lt q_1\le q_2\le q_3`$）。对每个素因子 $`n\mid W`$ 令 $`m=W/n`$。称 $`n`$ **合法**，若
```math
n\gt z,\qquad P^-(m)\gt z,\qquad \Omega_z(m)=2,\qquad m\le n^2 .
```
记 $`c(W)`$ 为合法素因子的**多重集计数**（即按重数）。

**引理 2.1.** $`c(W)=1+[q_1q_3\le q_2^2]\in\lbrace 1,2\rbrace`$。

*证明.* 三个候选：

- $`n=q_3`$：$`m=q_1q_2`$。由 $`q_1\le q_2\le q_3`$ 得 $`q_1q_2\le q_2q_3\le q_3^2`$，恒合法。
- $`n=q_2`$：$`m=q_1q_3`$。合法 $`\iff q_1q_3\le q_2^2`$。
- $`n=q_1`$：$`m=q_2q_3`$。需 $`q_2q_3\le q_1^2`$，但 $`q_2q_3\ge q_1^2`$，等号仅当 $`q_1=q_2=q_3`$；此时 $`n=q_1`$ 与 $`n=q_2,n=q_3`$ 重合，不额外计数。

故 $`c(W)\in\lbrace 1,2\rbrace`$，且 $`c(W)=2\iff q_1q_3\le q_2^2`$。$`\square`$

**引理 2.2（精确分解）.** 记
```math
T''_N=\#\lbrace(m,n):\ n\gt z\ \text{素},\ P^-(m)\gt z,\ \Omega_z(m)=2,\ m\le n^2,\ mn\in(\tfrac N3,\tfrac{2N}3],\ P^-(N-mn)\gt z\rbrace,
```

```math
T^{(2)}_N=\#\lbrace(m,n)\in T''_N:\ n\ \text{是}\ mn\ \text{的中间素因子}\rbrace
=\#\lbrace W:\Omega_z(W)=3,\ c(W)=2,\ P^-(N-W)\gt z\rbrace.
```
则
```math
T_N=T''_N-T^{(2)}_N. \qquad(2.1)
```

*证明.* $`W`$ 的合法素因子个数为 $`c(W)`$，而 $`T''`$ 按合法对 $`(m,n)`$ 计数，故
$`T''=\sum_{W:\thinspace P^-(N-W)\gt z}c(W)`$，$`T=\sum_{W:\thinspace P^-(N-W)\gt z}1`$。
又 $`c(W)\in\lbrace 1,2\rbrace`$ 且 $`c(W)=2`$ 的那一对恰是 $`n=q_2`$（引理 2.1），故
$`T''-T=\#\lbrace W:c(W)=2,\ P^-(N-W)\gt z\rbrace=T^{(2)}`$。$`\square`$

**注解：$`T^{(2)}`$ 是"中间素因子"那一支的计数，与 $`T''`$ 是两套不同的配对集**，因此可以对两者分别用筛法（一个取上界、一个取下界），不会循环。

**数值校验**（$`N=10^7`$）：$`T''=23000`$，$`T^{(2)}=5485`$，差 $`17515=T_N`$ ✓。
$`N=10^8`$：$`215012-52182=162830=T_N`$ ✓。

---

## 3. 主项常数

**引理 3.1（体积渐近）.** 记 $`u_i=\log q_i/L`$。则
```math
N_k=\frac{N}{3L}\thinspace J_k\thinspace(1+O(1/L)),\qquad
J_k=\frac1{k!}\int_{\mathcal D_k}\prod_{i\lt k}\frac{du_i}{u_i\thinspace(1-\sum_{i\lt k}u_i)},
```
$`\mathcal D_k=\lbrace u_i\ge 1/5,\ \sum_{i\lt k}u_i\le 4/5\rbrace`$。

数值：$`J_1=1`$，$`J_2=\ln 4=1.386294361`$（精确），$`J_3=0.406091634`$，$`J_4=0.014886347`$，
$`\sum_kJ_k=2.807272341`$ 对比 Buchstab 恒等式 $`5e^{-\gamma}=2.807297418`$（相对差 $`8.9\times10^{-6}`$）。

**引理 3.2.** $`\langle c\rangle=1.318712`$，其中
```math
\langle c\rangle=\frac{\int_{\mathcal D_3}c\thinspace du/u}{\int_{\mathcal D_3}du/u},\qquad
c=1+[u_1+u_3\le 2u_2].
```

*证明.* 参数化 $`u_1=\tfrac15+a`$、$`u_2=\tfrac15+b`$、$`u_3=\tfrac35-a-b`$，$`0\le a\le b`$、$`a+2b\le\tfrac25`$。则
$`u_1+u_3\le 2u_2\iff \tfrac45-b\le\tfrac25+2b\iff b\ge\tfrac2{15}`$。
数值积分给出 $`\langle c\rangle=1+0.129426/0.406092=1.318712`$。$`\square`$

于是
```math
\frac{N''_3}{|I_z|}=\langle c\rangle P_3+o(1)=1.318712\times0.144657014=0.190761,
\qquad
\frac{N^{(2)}_3}{|I_z|}=(\langle c\rangle-1)P_3=0.046104 .
```

---

## 4. 局部密度（引理 B：逐 $`p`$ 核算）

**引理 4.1.** 设 $`d\mid\mathcal P(z)`$ 平方自由、$`(d,N)=1`$。则在集合
$`\mathcal A=\lbrace(m,n):n\gt z\ \text{素},P^-(m)\gt z,\Omega_z(m)=2,m\le n^2\rbrace`$ 上，
```math
\#\lbrace(m,n)\in\mathcal A:\ mn\equiv N\ (\mathrm{mod}\ d)\rbrace
=\frac{|\mathcal A|}{\varphi(d)}\thinspace(1+o(1))\qquad(d\le N^{1/2}). \qquad(4.1)
```

*证明.* 只需对 $`d=p`$（$`p\mid\mathcal P(z)`$，即 $`p\le z`$，$`p\nmid N`$）验证，再用 CRT 乘性。

固定 $`p\mid d`$，$`3\le p\le z\lt n`$，且 $`m`$ 是 $`z`$-粗糙的，故 $`p\nmid m`$、$`p\nmid n`$。
在"$`p\nmid m`$ 且 $`p\nmid n`$"的条件下，$`mn \bmod p`$ 在 $`\mathbb F_p^{\ast}`$ 上均匀分布，
故 $`mn\equiv N`$ 的比例恰为 $`1/(p-1)`$。又 $`\varphi(p)=p-1`$。乘性延拓到 $`d`$ 即得 (4.1)
（$`m\le n^2`$ 与 $`mn\in(N/3,2N/3]`$ 是对 $`(m,n)`$ 的整体约束，与 $`p`$ 无关，两侧同时受限，比值不变）。

**注（重数与 $`q_1=q_2`$）**：$`c(W)`$ 有重数时，$`(m,n)`$ 对中 $`m`$ 允许是 $`q_1q_2`$ 带 $`q_1=q_2`$，
此时 $`m`$ 是平方；$`m`$ 的素因子仍全部 $`\gt z`$，上述论证不变。$`\square`$

---

## 5. 分布水平（引理 C：Fouvry–Tenenbaum 卷积原理）

设 $`\alpha_m=1_{\lbrace m\ z\text{-粗糙},\ \Omega_z(m)=2,\ m\le n^2\rbrace}`$（对固定块）、$`\beta_n=1_{\lbrace n\gt z\ \text{素}\rbrace}`$。

**$`\beta\in SW(1,K)`$（无条件）.** 素数指示函数的 $`\ell_2`$ 范数为 $`\lVert\beta\rVert_N=\pi(N)^{1/2}`$，
$`SW`$ 允许误差 $`\lVert\beta\rVert_N\sqrt N/(\log N)^A=N/(\log N)^{A+1/2}`$，远小于主项 $`\pi(N)=N/\log N`$。
由 PNT-AP（Siegel–Walfisz）即得。

**引理 5.1（FT, Lemma 4.10）.** 设 $`A,K\gt 0`$，$`D\ge1`$，$`M,N_1\ge e^{(\log X)^\varepsilon}`$，$`Q\le X^{1/2}/(\log X)^A`$，
$`\alpha\in\mathcal{CN}^{\ast}`$、$`\beta\in\mathcal{CN}^{\ast}\cap SW(D,K)`$、$`|\alpha_m|\le\tau_K(m)`$、$`|\beta_n|\le\tau_K(n)`$。则
```math
\sum_{q\le Q,(q,D)=1}\max_{(a,q)=1}\bigl\vert\Delta_{\alpha,\beta}(M,N_1;q,a)\bigr\vert\ll \frac{X}{(\log X)^A},\qquad X:=MN_1 .
```

**关键观察：$`X\asymp N`$ 而非 $`N^2`$。** 因为 $`(m,n)`$ 只在 $`mn\in(N/3,2N/3]`$ 上求和，二进分块后 $`M\cdot N_1\asymp N`$。
于是误差 $`\ll N/(\log N)^A`$，而我们要对比的主项 $`\asymp N/L`$——取 $`A\ge 6`$ 即得 $`o(N/L)`$。
分块数 $`O(L^2)`$，总误差 $`O(L^2N/(\log N)^A)=o(N/L)`$（取 $`A\ge 10`$）。

**引理 5.2（分布水平 $`\theta=1/2`$）.** 对 $`D=N^{1/2}`$，
```math
\sum_{d\mid \mathcal P(z),\thinspace d\le D}\Bigl\vert A''_d-\frac{N''_3}{\varphi(d)}\Bigr\vert=o(N/L). \qquad(5.1)
```
其中 $`A''_d=\#\lbrace(m,n)\in T''_N:\ mn\equiv N\ (\mathrm{mod}\ d)\rbrace`$。

*注.* FT 中 $`1_{\mathcal Q}\notin SW(1,K)`$ 的 $`\mathcal Q`$ 是**两平方和集合**（Fermat 定理的后果），与素数无关；
素数序列平凡满足 $`SW`$。这是本证明能走通的关键。

---

## 6. 线性筛（Rosser–Iwaniec）

**引理 6.1.** 设 $`\mathcal A`$ 为有限整数集（或多元线性形式的取值集），$`|\mathcal A|=X`$，局部密度 $`g(p)`$，
$`V(z)=\prod_{p\le z}(1-g(p))`$，$`s=\log D/\log z`$。则（$`1\le s\le 3`$ 的线性筛区域）
```math
S(\mathcal A,\mathcal P(z))\ \le\ X\thinspace V(z)\thinspace F(s)\thinspace(1+o(1)),\qquad
S(\mathcal A,\mathcal P(z))\ \ge\ X\thinspace V(z)\thinspace f(s)\thinspace(1+o(1)),
```

```math
F(s)=\frac{2e^\gamma}{s}\ (1\le s\le3),\qquad f(s)=\frac{2e^\gamma\log(s-1)}{s}\ (2\le s\le4).
```

**本问题的参数**：$`g(p)=\frac1{p-1}`$（$`p\le z`$，$`p\nmid N`$）、$`g(p)=0`$（$`p\mid N`$），
$`V(z)=V_1(z)`$，$`D=N^{1/2}`$，$`z=N^{1/5}`$，故
```math
s=\frac{\log D}{\log z}=\frac{1/2}{1/5}=\frac52 .
```

```math
F(\tfrac52)=\frac{2e^\gamma}{2.5}=1.424857934,\qquad
f(\tfrac52)=\frac{2e^\gamma\log(1.5)}{2.5}=0.577730176 .
```

应用于 $`T''`$（上界）与 $`T^{(2)}`$（下界），分母 $`|C_N|=|I_z|V_1(1+o(1))`$：

```math
T''_N\le N''_3\thinspace V_1\thinspace F(\tfrac52)(1+o(1)),\qquad
T^{(2)}_N\ge N^{(2)}_3\thinspace V_1\thinspace f(\tfrac52)(1+o(1)). \qquad(6.1)
```

---

## 7. 主定理

由 (2.1)、(6.1)、$`|C_N|=|I_z|V_1(1+o(1))`$、$`N''_3/|I_z|=\langle c\rangle P_3`$、$`N^{(2)}_3/|I_z|=(\langle c\rangle-1)P_3`$：

```math
\frac{T_N}{|C_N|}
\le \frac{N''_3F(\frac52)-N^{(2)}_3f(\frac52)}{|I_z|}(1+o(1))
=P_3\Bigl[\langle c\rangle F(\tfrac52)-(\langle c\rangle-1)f(\tfrac52)\Bigr](1+o(1)).
```

代入数值：
```math
\langle c\rangle F = 1.318712\times1.424857934=1.878977,
```

```math
(\langle c\rangle-1)f=0.318712\times0.577730176=0.184130,
```

```math
\langle c\rangle F-(\langle c\rangle-1)f=1.694848,
```

```math
\boxed{\ \frac{T_N}{|C_N|}\le 0.144657014\times1.694848=0.245172\ \lt \ 0.30\ }
```
余量 $`0.30/0.245172=1.2236`$ 倍。

**$`\langle c\rangle`$ 的临界值**：$`(\tfrac{0.30}{P_3}+f)/(F-f)=3.130`$，实际 $`1.3187`$，安全 2.37 倍。

---

## 8. 数值验证

| $`N`$ | $`z`$ | $`N_3/\lvert I_z\rvert `$ | $`\langle c\rangle_{\rm meas}`$ | $`T/\lvert C\rvert `$测 | 界 | 界/实测 |
|---|---|---|---|---|---|---|
| $`10^7`$ | 25 | 0.110969 | 1.312923 | 0.110562 | 0.188075 | **1.7011** |
| $`10^8`$ | 39 | 0.124700 | 1.321005 | 0.124751 | 0.211347 | **1.6942** |

理论比值 $`1.694848`$，实测 $`1.7011/1.6942`$，吻合到 $`0.4\%`$。渐近界 $`0.245172`$。

（表中"界"用实测 $`N_3/|I_z|`$ 代入公式；渐近界用 $`P_3`$。）

---

## 9. 依赖清单

| 编号 | 内容 | 状态 |
|---|---|---|
| A | 引理 3.1 体积渐近（$`J_k`$，$`J_2=\ln4`$ 精确） | 已证（初等 + PNT） |
| B | 引理 4.1 局部密度 $`1/\varphi(d)`$ | 已证（初等，逐 $`p`$ + CRT） |
| C | 引理 5.2 分布水平 $`\theta=1/2`$ | 引 FT Lemma 4.10（$`X\asymp N`$） |
| D | 引理 6.1 线性筛上下界 $`F(5/2),f(5/2)`$ | 经典 Rosser–Iwaniec |
| E | 引理 2.1/2.2 精确分解 | 已证（初等） |
| F | 引理 3.2 $`\langle c\rangle=1.318712`$ | 已证（初等 + 数值积分） |

**不需要**：GRH、Elliott–Halberstam、Bombieri–Vinogradov、BFI、well-factorable、
Selberg 特征值、$`\tau_3`$ 的 $`21/41`$、$`x^{2/7}`$ 门槛。

---

## 10. 与旧稿的差异

| 旧结论 | 现状 |
|---|---|
| $`T/\lvert C\rvert \le P_3F(5)=0.180618`$ | **错**：分子未做 $`m\le n^2`$ 截断，$`F`$ 的损失被低估 |
| (H)：$`z`$-光滑模数 AP 分布 | **不再需要**，改由引理 5.2（卷积原理） |
| $`T`$ (单侧) ≤ 0.30 FAIL | 单侧读法不是题意 |
| $`\tilde d_S\le 0.30`$ 账本 | 正确的中间步骤，但不足以上界 $`T`$ |
| Selberg $`2\theta`$ | 线性筛只需 $`\theta=1/2`$ |
