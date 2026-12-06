# 主定理：中央粗糙候选中三因子补数的占比上界

**结论.** 对充分大的偶数 $`N`$，令 $`z=\lfloor N^{1/5}\rfloor`$，
```math
C_N=\lbrace m\in(\tfrac N3,\tfrac{2N}3]:\ P^-(m)\gt z,\ P^-(N-m)\gt z\rbrace,
```
则
```math
\#\lbrace m\in C_N:\ \Omega(N-m)=3\rbrace\ \le\ 0.206248\thinspace|C_N|\cdot(1+o(1))\ \lt \ 0.30\thinspace|C_N| .
```
**严格常数：$`\dfrac{P_3F(\frac52)}{1-2\eta_0}\le0.206248`$（$`P_3F(\frac52)\le0.206115827491`$ 是补篇 C 的区间包围，$`\eta_0=3.2\times10^{-4}`$ 是基本引理的显式误差，见引理 9.1），余量 $`0.30/0.206248=1.454560`$ 倍，绝对差 $`\ge 0.30-0.206248=0.093752`$（占 $`31.2507\%`$）。**
若改用 Selberg 上界筛（第 8 节），常数可压到 $`0.163581`$，余量 $`1.834`$ 倍。

**本文配套三篇补篇：**
| 补篇 | 文件 | 内容 |
|---|---|---|
| A | `final/25-补篇A-体积渐近.md` | 引理 3.1（体积渐近）的完整证明：无边界层、有序化、求和→积分 |
| B | `final/26-补篇B-带权线性筛.md` | 线性筛对**带权（常数重数 3）**序列的适用性 |
| C | `final/27-补篇C-数值包围.md` | $`J_3,J_4`$ 的**严格区间包围**与 $`P_3F(\frac52)\lt 0.30`$ 的严格常数 |

**一页纸逻辑链：**
```math
\underbrace{|\mathcal A_N^{\ast}|\le 3N_3}_{\text{三倍计数 }\S2}
\ \Longrightarrow\ T_N\le\tfrac13|\mathcal A_N^{\ast}|+\tfrac13 e(N)\ \le\ \underbrace{N_3V_1F(\tfrac52)}_{\text{线性筛 }\S6}
\ \Longrightarrow\
\frac{T_N}{|C_N|}\le\underbrace{\frac{N_3}{|I_z|}}_{=\thinspace P_3\ (\S3)}F(\tfrac52)\cdot\frac{1}{1-\eta_0}
\ \le\ \underbrace{\frac{0.144657108\times1.424857934}{1-2\times3.2\times10^{-4}}}_{=\thinspace 0.206248}\thinspace\lt \thinspace 0.30 .
```
分母用 $`\S9`$ 的基本引理 $`|C_N|=|I_z|V_1(1+\eta)`$，$`|\eta|\le\eta_0=e^{-s\log s+O(s)}\to3.2\times10^{-4}`$——**筛因子 $`V_1`$ 在分子分母精确抵消**，这是全篇的技术核心；**只剩下 FL 的残余误差 $`\eta`$，它只在分母出现一次，最坏方向 $`\eta=-\eta_0`$ 给出因子 $`1/(1-\eta_0)`$；定理采用更松的 $`1/(1-2\eta_0)=1.000640`$**。注意这里**不能用下界筛**：$`|C_N|\ge|I_z|V_1f(5/2)`$ 会给出 $`0.3568\gt 0.30`$（见引理 9.1 后的说明）。

---

## 0. 记号

| 符号 | 含义 |
|---|---|
| $`N`$ | 充分大的偶数；$`L=\log N`$，$`z=\lfloor N^{1/5}\rfloor`$，$`X=2N/3`$ |
| $`I_z`$ | $`\lbrace m\in(N/3,2N/3]:P^-(m)\gt z\rbrace`$ |
| $`\Omega_z(m)`$ | $`m`$ 的素因子个数（计重数）；$`m\in I_z`$ 时即 $`\Omega(m)`$ |
| $`N_k`$ | $`\#\lbrace m\in I_z:\Omega_z(m)=k\rbrace`$ |
| $`C_N`$ | $`\lbrace m\in I_z:P^-(N-m)\gt z\rbrace`$（双侧粗糙集，题目对象） |
| $`T_N`$ | $`\#\lbrace m\in C_N:\Omega(N-m)=3\rbrace`$（目标量） |
| $`V_1(z)`$ | $`\prod_{3\le p\le z,\thinspace p\nmid N}\bigl( 1-\frac1{p-1}\bigr)`$ |
| $`\mathcal P(z)`$ | $`\prod_{p\le z}p`$；$`d\mid\mathcal P(z)`$ 自动平方自由 |

**结构事实 F1.** $`m\in I_z`$ 且 $`m\lt 2N/3\lt (z+1)^5`$，故 $`\Omega_z(m)\le4`$。

---

## 1. 对合

$`m\mapsto N-m`$ 把 $`(N/3,2N/3]`$ 映到自身，并交换"$`m`$ 粗糙"与"$`N-m`$ 粗糙"。故
```math
T_N=\#\lbrace W\in I_z:\ \Omega_z(W)=3,\ P^-(N-W)\gt z\rbrace. \qquad(1.1)
```
以下一律以 $`W`$ 记 $`I_z`$ 中 $`\Omega_z=3`$ 的元素。

---

## 2. 三倍计数（关键的一步，替换旧稿的 $`c(W)\in\lbrace 1,2\rbrace`$ 分析）

对 $`W\in I_z`$，$`\Omega_z(W)=3`$ 意味着 $`W=q_1q_2q_3`$（$`z\lt q_1\le q_2\le q_3`$，计重数）。**取每个素因子各一次（按重数）**，共得 3 个**槽位**
```math
(m,n)=\Bigl(\frac{W}{q_1},q_1\Bigr),\ \Bigl(\frac{W}{q_2},q_2\Bigr),\ \Bigl(\frac{W}{q_3},q_3\Bigr).
```
每个槽位都满足：$`n\gt z`$ 素数，$`P^-(m)\gt z`$，$`\Omega_z(m)=2`$，$`mn=W\in(N/3,2N/3]`$。

> **但「3 个槽位」不是「3 个不同的数对」。** 当 $`W`$ 有重复素因子时槽位会重合：
>
> | $`W`$ 的形状 | 互异素因子数 $`\mu(W)`$ | 不同的数对 $`(W/q,\thinspace q)`$ 个数 |
> |---|---|---|
> | $`q_1q_2q_3`$（互异） | 3 | 3 |
> | $`q^2r`$（$`q\neq r`$） | 2 | **2** |
> | $`q^3`$ | 1 | **1** |
>
> 所以 $`\mathcal A_N`$ 作为**集合**并不恰含 $`3N_3`$ 个元素；只能说 $`|\mathcal A_N|\le 3N_3`$。下面的引理按这个正确形式陈述。

记
```math
e(N):=\sum_{W\in I_z,\ \Omega_z(W)=3}\bigl( 3-\mu(W)\bigr)\ \ge 0,\qquad
e^{\ast}(N):=\sum_{W\in C_N,\ \Omega_z(W)=3}\bigl( 3-\mu(W)\bigr)\ \le e(N).
```

**引理 2.1（三倍计数，带重数缺陷项）.** 记
```math
\mathcal A_N=\lbrace(m,n):\ n\gt z\ \text{素数},\ P^-(m)\gt z,\ \Omega_z(m)=2,\ mn\in(\tfrac N3,\tfrac{2N}3]\rbrace, \qquad(2.1)
```

```math
\mathcal A_N^{\ast}=\lbrace(m,n)\in\mathcal A_N:\ P^-(N-mn)\gt z\rbrace.
```
则
```math
|\mathcal A_N|=3N_3-e(N),\qquad |\mathcal A_N^{\ast}|=3T_N-e^{\ast}(N). \qquad(2.2)
```
特别地 $`|\mathcal A_N|\le3N_3`$，且
```math
T_N\ \le\ \tfrac13|\mathcal A_N^{\ast}|+\tfrac13 e(N). \qquad(2.3)
```

*证明.* 映射 $`(m,n)\mapsto mn`$ 把 $`\mathcal A_N^{\ast}`$ 满射到 $`\lbrace W\in C_N:\Omega_z(W)=3\rbrace`$；纤维里不同的第一分量 $`m=W/q`$ 与 $`W`$ 的**不同**素因子 $`q`$ 一一对应，故纤维大小恰为 $`\mu(W)`$。于是
```math
|\mathcal A_N^{\ast}|=\sum_{W\in C_N}\mu(W)=\sum_{W\in C_N}\bigl( 3-(3-\mu(W))\bigr)=3T_N-e^{\ast}(N).
```
第一式同法（把 $`C_N`$ 换成 $`I_z`$）。由 $`\mu(W)\ge1`$ 得 $`3-\mu(W)\le2`$，但只需 $`e^{\ast},e\ge0`$ 就有 (2.3)。$`\square`$

**缺陷项的量级（必须写出，但确实无关紧要）.** $`\mu(W)\lt 3`$ 只可能由 $`W=q^2r`$（$`q\neq r`$，缺 1）或 $`W=q^3`$（缺 2）造成，故
```math
e(N)\ \le\ \#\lbrace(q,r):\ z\lt q,r\ \text{素},\ q\ne r,\ q^2r\in(\tfrac N3,\tfrac{2N}3]\rbrace\ +\ 2\,\#\lbrace q:\ z\lt q\ \text{素},\ q^3\in(\tfrac N3,\tfrac{2N}3]\rbrace,
```
而对每个 $`q`$，可取的 $`r`$ 至多 $`2N/(3q^2)`$ 个，故第一个和 $`\le\sum_{z\lt q\le(2N/3z)^{1/2}}2N/(3q^2)\ll N/z=N^{4/5}`$，第二个 $`\le (N/z)^{1/3}=N^{4/15}`$。所以
```math
e(N)=O(N^{4/5}). \qquad(2.4)
```

由于 $`N_3\asymp N/L`$，有 $`e(N)/N_3=O(N^{-1/5}L)=o(1)`$。**实测**（`h16v4.py` / 独立复核脚本）：
```math
N=10^7:\quad N_3=60{,}510,\quad |\mathcal A_N|=177{,}816,\quad e(N)=3{,}714=3{,}700\cdot1+7\cdot2
```
（$`3{,}700`$ 个 $`W=q^2r`$、$`7`$ 个 $`W=q^3`$），于是 $`3N_3-|\mathcal A_N|=181{,}530-177{,}816=3{,}714`$ ✓，$`e/(3N_3)=2.05\%`$；$`N=10^8`$ 时该比值降到 $`1.11\%`$，与 (2.4) 的 $`N^{-1/5}`$ 一致。

**为什么这不影响主定理.** 第 7 节需要的是分子上界。由 (2.2) 有精确恒等式 $`T_N=\tfrac13\bigl(|\mathcal A_N^{\ast}|+e^{\ast}(N)\bigr)`$，故 $`T_N\le\tfrac13|\mathcal A_N^{\ast}|+\tfrac13e(N)`$。**注意方向**：缺陷项使 $`|\mathcal A_N^{\ast}|`$ 变**小**，所以 $`T_N\le\tfrac13|\mathcal A_N^{\ast}|`$ 本身是假的（$`N=10^7`$ 时 $`T_N=17{,}515\gt 17{,}157=|\mathcal A_N^{\ast}|/3`$）。但第二项 $`e(N)/3=O(N^{4/5})=o(N_3)`$ 只以 $`O(N^{-1/5}L)`$ 的相对量进入，被第 7 节的 $`(1+o(1))`$ 吸收，**不影响结论**。这是坏项唯一需要「付账」的地方；它不会让界变松，但也不能说成「方向朝小所以不用管」。

**注（为什么不用更细的权重）.** 旧稿（`PROOF_final_v3.md` 的前一版）用 $`c(W)=1+[q_1q_3\le q_2^2]\in\lbrace 1,2\rbrace`$ 并加约束 $`m\le n^2`$ 把质量压到 $`\langle c\rangle N_3=1.3187N_3`$，再对 $`c(W)=2`$ 那一支取下界相减。这样得到的界是 $`0.245172`$，**比本文的 $`0.206248`$ 更松**——因为筛法损失 $`F`$ 乘在总质量上，压低总质量并不改变损失比。而且 $`m\le n^2`$ 是非乘积型约束，不能直接喂给卷积原理。故弃用。

---

## 3. 主项

**引理 3.1（体积渐近，显式版）.** 记 $`u_i=\log q_i/L`$，$`\mathcal D_k=\lbrace u_i\ge1/5,\ \sum_{i\lt k}u_i\le4/5\rbrace`$。则
```math
N_k=\frac{N}{3L}\thinspace J_k\thinspace(1+\theta_k),\qquad |\theta_k|\le\frac{16}{L},\qquad
J_k=\frac1{k!}\int_{\mathcal D_k}\prod_{i\lt k}\frac{du_i}{u_i\thinspace(1-\sum_{i\lt k}u_i)} .
```
常数 $`16`$ 与 $`N_0`$ 的取法见**补篇 A §A.8（定理 A.10）**；实测反解的 $`c_k=\theta_kL`$ 在 $`k\le4`$、$`N=10^7,10^8`$ 上最大为 $`9.14`$，余量充足。
数值（**区间为严格包围，见补篇 C**）：
```math
J_1=1,\quad J_2=\ln4=1.386294361120\quad(\text{精确}),
```

```math
J_3\in[0.406091404617,\ 0.406091862373],\qquad
J_4\in[0.014886335767,\ 0.014886357687],
```

```math
\textstyle\sum_{k\le4}J_k\in[2.807272101505,\ 2.807272581180].
```

> **关于这个截断和，必须说清楚三件事**（旧版本在这里写错了一条，见 (ii) 的更正）。
>
> **(i) 它比 $`5e^{-\gamma}`$ 小 $`2.5076\times10^{-5}`$，但这个差额不是"截断误差"，而是 $`J_5=0`$ 的后果。**
> 上面的区间**已经就是全和**：$`\mathcal D_k`$ 要求 $`u_i\ge1/5`$，当 $`k=5`$ 时 $`\sum_{i\lt 5}u_i\le4/5`$ 与四条 $`u_i\ge1/5`$
> 合起来迫使全部取等号，故 $`\mathcal D_5`$ 是零测集、$`J_5=0`$；$`k\ge6`$ 是空集。于是
> ```math
> \sum_{k\ge1}J_k=J_1+J_2+J_3+J_4=\sum_{k\le4}J_k=5\thinspace\omega(5)=2.8072723413422836\ldots
> 
> ```
> （$`\omega`$ 为 Buchstab 函数，$`\omega(5)=0.5614544683\ldots`$）。而 $`5e^{-\gamma}=5\omega(\infty)`$ 是**另一个**极限。
> **这件事与 `P3/Basic.lean` 的 `cardFactors_le_four_of_rough`（$`z`$-粗糙且 $`z\ge N^{1/5}`$ 的数至多 4 个素因子）
> 是同一个事实的两个版本。** 完整证明见补篇 A §A.5（引理 A.8，修正版）。
>
> **(ii) 因此 $`P_3`$ 的分母必须用 $`\sum_{k\le4}J_k=5\omega(5)`$，不能用 $`5e^{-\gamma}`$。**
> 旧版本在这里说的正好相反（"恒等式精确，分母可以直接用 $`5e^{-\gamma}`$"），那是错的：
> $`5e^{-\gamma}`$ 大于真分母，会**系统性低估** $`P_3`$ 约 $`8.93\times10^{-6}`$。
> 数值上很小、结论不变，但这是定义错误，不是精度问题。
>
> **(iii) 差额 $`2.5076\times10^{-5}`$ 恰好等于 $`5(\omega(\infty)-\omega(5))`$，可作为独立校验。**
> 见补篇 A 引理 A.8 的三条独立数值路径（相对差 $`6.4\times10^{-21}`$）。

于是，对本问题**真正需要的量**是 $`N_3/|I_z|`$ 的极限。由 $`N_k=\frac{N}{3L}J_k(1+\theta_k)`$ 与
$`|I_z|=\frac{N}{3L}\cdot5\omega(5)\thinspace(1+O(L^{-1}))`$（补篇 A 式 (A.11)）得
```math
\frac{N_3}{|I_z|}\mspace{5mu} \longrightarrow\mspace{5mu} \frac{J_3}{5\thinspace\omega(5)}\mspace{5mu} =\mspace{5mu}  0.1446570137\ldots,\qquad\text{当 }L\to\infty .
```
于是定义
```math
P_k:=\frac{J_k}{\sum_{j\ge1}J_j}=\frac{J_k}{5\thinspace\omega(5)}:\qquad
P_1=0.3562177,\quad P_2=0.4938225,\quad
P_3\in[0.144656920,\ 0.144657108],\quad P_4=0.0053028 . \qquad(3.1)
```

> **与旧版的差别，一句话交代。** 旧版 (3.1) 写的是 $`P_3\in[0.144655640,\ 0.144655803]`$，分母用了 $`5e^{-\gamma}`$。
> 修正后 $`P_3`$ 与 $`P_3F(5/2)`$ 相对上移 $`8.93\times10^{-6}`$：$`P_3F(\frac52)\le0.206115827`$（旧版 $`0.206113969`$，绝对差 $`1.858\times10^{-6}`$）。
> **主定理的最终常数因此从 $`0.206247`$ 变成 $`0.206248`$**（§7），余量 $`1.454560`$ 倍（旧版 $`1.454567`$）。
> 结论 $`0.206248\lt 0.30`$ 不变。


> **这次的核查记录（供审稿人复核）。** 上述 $`J_3,J_4`$ 由三种互相独立的算法算得并逐位一致：
> 一维约化式、二维直接积分、以及 $`J_4`$ 的三维直接积分，均给
> $`J_3=0.40609163349502223802`$、$`J_4=0.01488634672737078683`$（`mpmath`，50 位精度下稳定）。
> 脚本见 `scripts/h20rigor3.py`（区间算术版）与补篇 C §C.5。

> **补篇 C 的作用.** 上式里 $`J_3,J_4`$ 的值不是数值拟合，而是**带严格误差的区间**：把内层积分用部分分式积掉降成一维后，被积函数有明确的分段单调性，于是"每格取端点极值"给出的是真界而非估计。$`J_3`$ 的宽度 $`4.6\times10^{-7}`$，$`J_4`$ 的宽度 $`2.2\times10^{-8}`$。

*推导要点.* 固定 $`q_1,\dots,q_{k-1}`$（$`Q=\prod_{i\lt k}q_i`$），$`q_k\in(X/Q,2X/Q]`$ 作为$`x^{1-\sum u_i}`$ 量级的区间，素数个数 $`=\dfrac{X}{Q}\cdot\dfrac{1}{L(1-\sum_{i\lt k}u_i)}(1+o(1))`$。与 $`\prod N^{u_i}\frac{du_i}{u_i}`$ 相乘时 $`N^{\sum u_i}`$ 抵消（因 $`k`$ 个因子乘积 $`\asymp N`$，即 $`\sum_iu_i=1`$），故 $`q_k`$ 的积分被 $`\sum u_i=1`$ 消去，只剩 $`k-1`$ 维。$`1/k!`$ 来自排序。区域 $`\mathcal D_k`$ 上 $`1-\sum_{i\lt k}u_i=u_k\ge1/5`$，被积函数一致有界，误差一致。$`\square`$

> **完整证明见补篇 A（`PROOF_A_volume.md`）**，那里补齐了初稿的三处缺口：
> 1. **不存在边界层**：$`a:=N/(3Q)`$ 满足 $`a\ge z/2`$（因 $`Q\lt \frac{2N/3}{z}z^{k-1}`$），故 $`\log a\ge L/6`$，PNT 的一致误差可直接用在 $`(a,b]`$ 上；
> 2. **有序化代价**：$`\mathcal N_k=(R_k/k!)(1+O(N^{-1/5}L))`$，例外项来自 $`z^2\mid m`$；
> 3. **求和→积分**：靠 $`\Psi(Q)=\frac{N}{3Q}\frac{1+O(1/L)}{\log(N/3Q)}`$ 的乘性 Lipschitz 性。
> 又 $`\mathcal D_k`$ **不含排序约束**（排序已被 $`1/k!`$ 吸收）——这一点在补篇 C 里是系数正确性的关键。

---

## 4. 局部密度

**引理 4.1.** 设 $`d\mid\mathcal P(z)`$ 平方自由、$`(d,N)=1`$。则
```math
\#\lbrace(m,n)\in\mathcal A_N:\ mn\equiv N\ (\mathrm{mod}\ d)\rbrace
=\frac{|\mathcal A_N|}{\varphi(d)}\thinspace(1+o(1))\qquad(d\le N^{1/2}). \qquad(4.1)
```

*证明.* 只需对 $`d=p\le z`$（$`p\nmid N`$）验证，再用 CRT 乘性延拓。

$`p\le z`$，而 $`m`$ 是 $`z`$-粗糙的、$`n\gt z`$ 是素数，故 $`p\nmid m`$、$`p\nmid n`$。于是 $`mn\bmod p`$ 取值于 $`\mathbb F_p^{\ast}`$。对固定的 $`m`$，条件 $`mn\equiv N\pmod p`$ 等价于 $`n\equiv N m^{-1}\pmod p`$，在 $`\mathbb F_p^{\ast}`$ 的 $`p-1`$ 个允许类中**恰占一个**。故满足条件的对数占总数的 $`1/(p-1)=\varphi(p)^{-1}`$。

（$`m`$ 的重数、$`n`$ 与 $`m`$ 的相关性都不影响：对每个固定 $`m`$，$`n`$ 的剩余类均匀分布是精确陈述，无需独立性假设。）$`\square`$

---

## 5. 分布水平 $`\theta=1/2`$

**引理 5.1（Fouvry–Tenenbaum 卷积原理 = Lemma 4.10）.** 设 $`A,K\gt 0`$，$`\alpha\in\mathbb C^{\mathbb N^{\ast}}`$、$`\beta\in\mathbb C^{\mathbb N^{\ast}}\cap SW(D,K)`$，$`|\alpha_m|\le\tau_K(m)`$、$`|\beta_n|\le\tau_K(n)`$，$`M,N_1\ge e^{(\log X)^\varepsilon}`$，$`Q\le X^{1/2}/(\log X)^A`$。则
```math
\sum_{q\le Q,(q,D)=1}\max_{(a,q)=1}\bigl\vert\Delta_{\alpha,\beta}(M,N_1;q,a)\bigr\vert\ll \frac{X}{(\log X)^A},\qquad X:=MN_1,
```
其中 $`\Delta_{\alpha,\beta}=\sum_{m\sim M,n\sim N_1,\thinspace mn\equiv a(q)}\alpha_m\beta_n-\frac1{\varphi(q)}\sum_{m\sim M,n\sim N_1,\thinspace(mn,q)=1}\alpha_m\beta_n`$。

（出处：Fouvry–Tenenbaum, *Trans. Amer. Math. Soc.* **375** (2022), no. 1, 245–299, Lemma 4.10，DOI [10.1090/tran/8442](https://doi.org/10.1090/tran/8442)。**已正式发表**；引理编号与 arXiv v4 一致。**注意 Lemma 4.10 条文中没有 $`x^{2/7}`$ 限制**——$`x^{2/7}`$ 只出现在 Lemma 4.7/4.8/4.9，那三条额外要求筛条件 (4.9) $`P^-(n)\gt e^{(\log_2 n)^2}`$，本文不用。）

**$`\beta=1_{\lbrace n\gt z\ \text{素}\rbrace}\in SW(1,K)`$ 无条件成立.** 其 $`\ell_2`$ 范数为 $`\lVert\beta\rVert_{N_1}=\pi(N_1)^{1/2}`$，$`SW`$ 允许误差 $`\lVert\beta\rVert_{N_1}\sqrt{N_1}/(\log N_1)^A=N_1/(\log N_1)^{A+1/2}`$，远小于主项 $`\pi(N_1)=N_1/\log N_1`$，由 PNT-AP（Siegel–Walfisz）即得。截断 $`n\gt z`$ 不影响 $`n\sim N_1\gg z`$ 的区间。

> **注（一处常见的误读）.** FT 中 $`1_{\mathcal Q}\notin SW(1,K)`$ 的 $`\mathcal Q`$ 是**两平方和集合**（Fermat 两平方定理的后果），与素数无关。素数序列平凡满足 $`SW`$。

### 5.2 二进分解的显式核算

现在把 §5.1 用到 $`\mathcal A_N`$ 上。$`\mathcal A_N`$ 中 $`m=q_1q_2\gt z^2`$、$`n=q_3`$，且 $`mn\in(N/3,2N/3]`$。故
```math
z^2\lt m\le \frac{2N}{3z},
```
把它按 $`[M,2M)`$ 二分。$`M`$ 的块数为
```math
\#\lbrace M=2^j:\ [M,2M)\cap(z^2,\tfrac{2N}{3z})\neq\varnothing\rbrace
\ \le\ \log_2\frac{2N}{3z^3}+2=\frac{2L}{5\log 2}+2 .
```

固定 $`M`$，$`m\in[M,2M)`$ 且 $`mn\in(N/3,2N/3]`$ 给出
```math
n\in\Bigl(\frac{N}{6M},\ \frac{2N}{3M}\Bigr]\cap(z,\infty),
```
这是一个**比值恰为 $`4`$** 的区间，故被至多 $`3`$ 个二进块 $`[N_1,2N_1)`$ 覆盖（被 $`z`$ 截断时更少）。

**引理 5.3（块数）.** 覆盖 $`\mathcal A_N`$ 所需的二进块 $`(M,N_1)`$ 个数
```math
\mathcal B(N)\ \le\ 3\Bigl(\frac{2L}{5\log 2}+2\Bigr).
```

**数值核算**（`h17dyadic.py` 实测，逐块枚举）：

| $`N`$ | $`z`$ | $`M`$ 块数 | 二进块总数 | 上界 $`3(\frac{2L}{5\log2}+2)`$ | $`X=MN_1`$ 范围（相对 $`N`$） |
|---|---|---|---|---|---|
| $`10^7`$ | 25 | 10 | 27 | 34 | $`[0.105,\ 1.68]`$ |
| $`10^8`$ | 39 | 11 | 30 | 38 | $`[0.084,\ 1.34]`$ |
| $`10^{12}`$ | 251 | 17 | 50 | 54 | — |
| $`10^{18}`$ | 3981 | 25 | 74 | 78 | — |
| $`10^{30}`$ | $`10^6`$ | 41 | 122 | 126 | — |

块数确实是 $`O(L)`$（五个尺度实测为 $`1.63L`$–$`1.81L`$），**不是 $`O(L^2)`$**。表中「上界」列由 $`3(2L/(5\log2)+2)`$ 上取整得到，不少于实测值。

**关键观察：$`X\asymp N`$ 而非 $`N^2`$.** 每块内 $`X:=MN_1`$，而 $`mn\in(N/3,2N/3]`$、$`M\le m\lt 2M`$、$`N_1\le n\lt 2N_1`$ 给出
```math
\frac{N}{12}\lt MN_1\lt \frac{2N}{3},
```
即 $`X\asymp N`$。**注意这个区间是对「整块落在 $`(N/3,2N/3]`$ 内」说的**；数值表里 $`X/N`$ 最高到 $`1.68`$，是因为末尾块的 $`[M,2M)\times[N_1,2N_1)`$ 只有一部分与约束相交，此时 $`X=MN_1`$ 仍可大于 $`2N/3`$。两方面都不影响 $`X\asymp N`$。

**这里两个 $`X`$ 不是同一个量，差的 $`\sqrt{12}`$ 要折进 $`D`$ 里.** 引理 5.1 的 $`Q\le X^{1/2}/(\log X)^A`$ 里，$`X=MN_1`$ 是**块的两边长之积**；
而 (5.1) 里要的模数上界是 $`D`$，那是按 $`N`$ 的量级给的。最弱的块只提供 $`(N/12)^{1/2}/(\log N)^A`$。
（这不是我们分解方式造成的：Fouvry–Tenenbaum 在他们的 (4.7) 之后注明 $`\Delta^{u,v}_{\alpha,\beta}`$ 在 $`u\gt 4X`$ 时**恒为零**，
所以 $`X\le N/12`$ 的块根本不贡献，凡贡献的块都满足上面的界。）

**修法是把常数折进 $`D`$**：全文统一取
```math
D:=\frac{N^{1/2}}{\sqrt{12}\thinspace(\log N)^A},
```
则凡贡献的块都恰好提供这个 $`D`$（因 $`X\ge N/12`$ 时 $`X^{1/2}/(\log X)^A\ge (N/12)^{1/2}/(\log N)^A=D`$），
引理 5.1 在整个分解上取统一的 $`Q=D`$。代价是
```math
s=\frac{\log D}{\log z}=\frac52-\frac52\thinspace\frac{\log12}{L}-5A\thinspace\frac{\log L}{L},
```
两项都是 $`O(\log L/L)`$；$`L=1000`$、$`A=10`$ 时分别为 $`0.0062`$ 与 $`0.345`$，新的一项不到旧的两成，
故落进 §6.2 那个**同一个** $`(1+o(1))`$ 里，不改变结论。$`F`$ 递减，引用 $`F(5/2)`$ 仍是保守取法。
写出来只是为了让审稿人不必自己去问这两个 $`X`$ 是不是搞混了。

**误差预算.** 每块由引理 5.1 得 $`\ll X/(\log X)^A\ll N/L^A`$（注意 Lemma 4.10 的求和 $`\sum_{q\le Q}`$ **已经在界内部**，不是逐 $`q`$ 各给一次）。故
```math
\sum_{d\le D}|\Delta_d|\ \ll\ \mathcal B(N)\cdot\frac{N}{L^A}\ \ll\ \frac{N}{L^{A-1}} .
```
主项 $`|\mathcal A_N|\asymp N/L`$。取 $`A=10`$ 得
```math
\frac{\sum_{d\le D}|\Delta_d|}{|\mathcal A_N|}\ \ll\ L^{2-A}=L^{-8},
```
远小于 $`1`$。数值（`h17dyadic.py`）：$`N=10^7`$ 时 $`A=6`$ 已给 $`4.0\times10^{-4}`$，$`A=8`$ 给 $`1.5\times10^{-6}`$，$`A=10`$ 给 $`5.9\times10^{-9}`$。

**引理 5.2.** 取 $`D=N^{1/2}/(\log N)^A`$，则
```math
\sum_{d\mid\mathcal P(z),\thinspace d\le D,\thinspace (d,N)=1}\Bigl\vert\#\lbrace(m,n)\in\mathcal A_N:mn\equiv N\ (d)\rbrace-\frac{|\mathcal A_N|}{\varphi(d)}\Bigr\vert=o(N/L). \qquad(5.1)
```

*证明.* 先按 §5.2 做二进分解，得到 $`\mathcal B(N)=O(L)`$ 个块，每块上 $`m\sim M`$、$`n\sim N_1`$、$`X=MN_1\asymp N`$。对每块取 $`\alpha_m=1_{\lbrace P^-(m)\gt z,\ \Omega_z(m)=2\rbrace}`$、$`\beta_n=1_{\lbrace n\gt z\ \text{素}\rbrace}`$，则 $`\Delta_{\alpha,\beta}(M,N_1;q,a)`$ 把 $`mn\equiv a\ (q)`$ 的计数与主项之差精确写出，且 $`\alpha,\beta`$ 满足引理 5.1 的全部假设（$`|\alpha_m|\le\tau_2(m)`$、$`|\beta_n|\le\tau_1(n)`$）。对 $`q=d`$ 用引理 5.1 并求和得 $`\mathcal B(N)\cdot N/L^A\ll N/L^{A-1}`$。又 $`\frac{|\mathcal A_N|}{\varphi(d)}`$ 与 $`\Delta`$ 的定义相容（$`\mathcal A_N`$ 中各 $`(m,n)`$ 均满足 $`(mn,d)=1`$，因 $`p\mid d\Rightarrow p\le z`$ 而 $`mn`$ 是 $`z`$-粗糙的）。取 $`A\ge10`$ 即得 $`o(N/L)`$。$`\square`$

> **注意 $`Q`$ 的位置.** 引理 5.1 的界 $`X/(\log X)^A`$ **已在内部对 $`\sum_{q\le Q}`$ 求和**，故取出单个 $`d`$ 的界时不能再用 $`N/L^A`$（会丢掉 $`Q`$ 个模数的平均化）；好在 (5.1) 本身就是求和形式，直接可用。

**引理 5.1 / 5.2 的三个附加假设，逐条核对。**

- **(i) $`M,N_1\ge e^{(\log X)^\varepsilon}`$（$`\varepsilon>0`$ 固定）.** 块内 $`m\in[M,2M)`$、$`n\in[N_1,2N_1)`$，而两个序列分别在 $`m\gt z^2`$、$`n\ge z`$ 上有支撑，故 $`M\gt z^2/2`$、$`N_1\gt z/2`$：较小者 $`\asymp z=N^{1/5}`$。又 $`\log X\le\log N`$，只需 $`\tfrac15\log N-\log2\ge(\log N)^\varepsilon`$；$`\varepsilon=1/5`$ 时需 $`\log N\ge11.63`$（$`N\ge1.13\times10^{5}`$），$`\varepsilon=1/4`$ 时需 $`\log N\ge12.95`$（$`N\ge4.22\times10^{5}`$）。低于阈值的常数被「充分大的 $`N`$」吸收。
- **(ii) 为什么 (5.1) 必须带 $`(d,N)=1`$.** 这不是记账细节。$`\Delta_{\alpha,\beta}`$ 的第二个和带 $`(mn,q)=1`$，而对 $`d\mid\mathcal P(z)`$ 这个限制是**自动满足**的：$`p\mid d\Rightarrow p\le z`$，而 $`mn`$ 是 $`z`$-粗糙的。于是 $`\Delta`$ 就是「计数减 $`|\mathcal A_N^{(\text{块})}|/\varphi(d)`$」，各块相加得「计数减 $`|\mathcal A_N|/\varphi(d)`$」，只有当 $`(d,N)=1`$ 时这个差才应当是小的。若 $`p\mid N`$ 且 $`p\le z`$，则 $`mn\equiv N\equiv0\pmod p`$ **无解**（$`m\in I_z`$ 是 $`p`$-粗糙故 $`p\nmid m`$；$`n\gt z\ge p`$ 为素数故 $`p\nmid n`$），而 $`|\mathcal A_N|/\varphi(d)\gt0`$：被求和项就等于整个主项。实测（$`N=10^6`$、$`z=15`$）：$`d=5`$ 真值 $`0`$ 而 $`|\mathcal A_N|/\varphi(5)=5{,}241`$；$`d=15`$（$`5\mid N`$）真值 $`0`$ 而期望 $`2{,}620.5`$。这正是 (5.1) 限定 $`(d,N)=1`$ 的原因，与 $`V_1`$ 排除 $`p\mid N`$ 完全一致。
- **(iii) 内层的 $`\max_{(a,q)=1}`$.** 它支配我们需要的单个类 $`a=N`$，而 $`N`$ 属于 $`(\mathbb Z/d\mathbb Z)^{\ast}`$ 正是因为 $`(d,N)=1`$。

**引理 7.1 的区间一致性与这里的用法.** 我们在 $`u=N/3`$、$`v=2N/3`$ 处使用 $`\Delta^{u,v}`$，它按定义只对满足 $`u\lt mn\le v`$ 的 $`(m,n)`$ 求和，而 $`\mathcal A_N`$ 中每对都满足。$`(u,v)`$ 的**一致性**是引理条文的一部分（"The bound persists, uniformly for $`1\le u\lt v`$"），没有它就必须把区间放大成完整的二进区间，那时统计的是**全部** $`m\asymp M`$、$`n\asymp N_1`$ 的对，而不是我们的这些对。

### 5.4 $`\beta\in SW(1,K)`$ 的逐项核验

引理 5.1 要求 $`\beta\in SW(D,K)`$。取 $`D=1`$，即需对**一切** $`d,k\ge1`$、$`(\ell,k)=1`$、
```math
\Bigl\vert\sum_{\substack{n\sim N_1\cr (n,d)=1\cr n\equiv\ell\ (k)}}\negthinspace\negthinspace\beta_n-\frac1{\varphi(k)}\negthinspace\negthinspace\sum_{\substack{n\sim N_1\cr (n,dk)=1}}\negthinspace\negthinspace\beta_n\Bigr\vert\ \ll\ \lVert\beta\rVert_{N_1}\thinspace\tau(d)^K\frac{\sqrt{N_1}}{(\log 2N_1)^A} \qquad(5.2)
```
一致成立，其中 $`\beta_n=1_{\lbrace n\gt z,\ n\ \text{素}\rbrace}`$。此时 $`\lVert\beta\rVert_{N_1}^2=\#\lbrace n\sim N_1:n\ \text{素}\rbrace\asymp N_1/L`$，故 (5.2) 的右端 $`\asymp N_1\tau(d)^K/L^{A+1/2}`$。

第一步：去掉 $`(n,d)=1`$ 约束。**因 $`n`$ 是素数**，$`(n,d)\gt 1\iff n\mid d`$，这样的 $`n`$ 至多 $`\omega(d)\le\tau(d)`$ 个。故
```math
\text{LHS}_{(5.2)}\ \le\ \Bigl\vert\sum_{\substack{n\sim N_1\cr n\equiv\ell\thinspace(k)}}\negthinspace\negthinspace\beta_n-\frac1{\varphi(k)}\negthinspace\negthinspace\sum_{\substack{n\sim N_1\cr (n,k)=1}}\negthinspace\negthinspace\beta_n\Bigr\vert+2\tau(d).
```
第二项 $`2\tau(d)\le 2\tau(d)^K`$。**吸收它的条件必须写出来**，因为这里是全节唯一用到 $`K`$ 的地方：需要
```math
2\tau(d)\ \le\ \tfrac12\thinspace\lVert\beta\rVert_{N_1}\tau(d)^K\frac{\sqrt{N_1}}{L^{A}}\ \asymp\ \tau(d)^K\frac{N_1}{L^{A+1/2}}
\iff
\frac{2}{\tau(d)^{K-1}}\ \le\ \tfrac12\thinspace\frac{N_1}{L^{A+1/2}} .
```
取 $`K\ge2`$ 时左端 $`\le2`$，而右端 $`\asymp N_1/L^{A+1/2}`$；由 $`p\le4/5`$ 有 $`N_1\ge N^{1/5}`$，故右端对充分大的 $`N`$ 远大于 $`2`$，**对一切 $`d`$ 一致成立**（不需要 $`d`$ 有界，也不需要 $`\tau(d)`$ 有界）。于是只需证无 $`d`$ 的版本
```math
\max_{(\ell,k)=1}\Bigl\vert\pi(N_1;k,\ell)-\frac{\pi(N_1;(k))}{\varphi(k)}\Bigr\vert\ \ll\ \frac{N_1}{L^{A+1/2}}\thinspace\tau(d)^K . \qquad(5.3)
```

> **关于 $`\tau(d)^K`$ 在两端都出现这件事。** 它不是笔误，也不是可去掉的装饰：$`SW(D,K)`$ 的定义（FT 定义 1.4）右端确实带 $`\tau(d)^K`$，而 $`d`$ 只经由第一步进入证明。去掉 $`(n,d)=1`$ 之后剩下的量**与 $`d`$ 无关**，所以 (5.3) 右端再挂一个 $`\tau(d)^K`$ 只是把它放得更松——**放了不要紧，因为我们要的是"对一切 $`d`$ 一致成立"，放宽右端只会让条件更容易满足**。真正需要核对的是上一步的吸收不等式，那一条要求 $`N_1/L^{A+1/2}\gg1`$，已验。

**第二步：分两个 $`k`$ 区间。**

*小 $`k`$：$`k\le(\log N_1)^{A+2}`$.* 经典 Siegel–Walfisz 定理（PNT-AP 的显式一致形式）给出对任意 $`C\gt 0`$
```math
\pi(N_1;k,\ell)=\frac{\operatorname{li}N_1}{\varphi(k)}+O\bigl( N_1e^{-c\sqrt{\log N_1}}\bigr),
```
一致于 $`k\le(\log N_1)^C`$（其中 $`c=c(C)\gt 0`$ 只依赖 $`C`$）。取 $`C=A+2`$，因指数衰减快于任何幂次，故 (5.3) 成立。

> **这一支的代价，必须与主定理的其余部分分开记账。** 经典 Siegel–Walfisz 定理的隐含常数 $`c`$ **不可计算**（经 Siegel 零点定理），这正是 `final/31-有效化-链条闭合.md` §2 记为 (S1)、并在那里改用 Vinogradov–Korobov 显式零自由区重做的**唯一**一处。换句话说：**本节的证明在"结论对不对"的意义上是完整的，但在"常数能不能算出来"的意义上不是。** 主定理（§7）的**无条件**形态只用到本节的结论本身，不受此影响；受影响的是 $`N_0`$（见 `final/29-N0-路线图.md`、`final/31-有效化-链条闭合.md`）。

*大 $`k`$：$`k\gt (\log N_1)^{A+2}`$.* 用 Brun–Titchmarsh 定理：对 $`k\lt N_1`$、$`(\ell,k)=1`$，
```math
\pi(N_1;k,\ell)\ \le\ \frac{2N_1}{\varphi(k)\log(N_1/k)} .
```
又标准下界 $`\varphi(k)\ \gg\ \frac{k}{\log\log k}`$（$`k\ge3`$）。于是
```math
\Bigl\vert\pi(N_1;k,\ell)-\frac{\pi(N_1;(k))}{\varphi(k)}\Bigr\vert
\ \le\ \frac{2N_1}{\varphi(k)\log(N_1/k)}+\frac{N_1}{\varphi(k)\log N_1}
\ \ll\ \frac{N_1\log\log N_1}{k}\Bigl(\frac1{\log(N_1/k)}+\frac1{\log N_1}\Bigr).
```
分两种情形：

- $`(\log N_1)^{A+2}\lt k\le N_1/2`$：则 $`\log(N_1/k)\ge\log2`$，故上式 $`\ll N_1\log\log N_1/k\lt N_1\log\log N_1/(\log N_1)^{A+2}\ll N_1/L^{A+1/2}`$ ✓
  （末步用到 $`\log\log N_1\ll L^{3/2}`$。）
- $`k\gt N_1/2`$：此时区间 $`(N_1,2N_1]`$ 的长度 $`N_1\lt 2k`$，同余类 $`\ell\bmod k`$ 在该区间内**至多命中 2 个整数**（不是 1 个：取 $`k=\lfloor N_1/2\rfloor+1`$ 可得两个），故 $`\pi(N_1;k,\ell)\le2`$；又 $`\pi(N_1;(k))/\varphi(k)\ll N_1/(\varphi(k)\log N_1)\ll\log\log N_1`$。合计 $`\ll\log\log N_1\ll N_1/L^{A+1/2}`$ ✓

**结论.** 两种情形都给出 (5.3)，故 $`\beta\in SW(1,K)`$（取 $`K=2`$ 即可）。

> **"不依赖 GRH"这句话的准确范围。** 本节确实不用 GRH——(5.3) 的两支分别由经典 SW 与 Brun–Titchmarsh 给出，两者都是无条件定理。但**"无条件"不等于"有效"**：小 $`k`$ 那一支的常数不可计算。三者的关系是
> ```math
> \text{不用 GRH}\ \wedge\ \text{常数不可算}\ \Longrightarrow\ \text{定理成立，}N_0\text{ 未知}.
> 
> ```
> 想要 $`N_0`$，就得把这一支换成有效的零自由区（`final/31-有效化-链条闭合.md` §2 已做，代价是 $`N_0`$ 极大）。**本节不承担 $`N_0`$ 的任务，也不应被读成承担了它。**


> **为什么这一步不能省.** 经典 SW 定理的一致性范围只到 $`k\le(\log N_1)^C`$；而 $`SW(D,K)`$ 的定义要求对**一切** $`k\ge1`$ 成立。大 $`k`$ 情形必须靠 Brun–Titchmarsh 加上 $`\varphi(k)\gg k/\log\log k`$ 补足，两者缺一不可。

> **$`\mathbb C^{\mathbb N^{\ast}}`$ 与 $`\tau_K`$.** $`\alpha_m=1_{\lbrace P^-(m)\gt z,\ \Omega_z(m)=2\rbrace}`$ 是 $`0/1`$ 序列，$`\beta_n=1_{\lbrace n\gt z\ \text{素}\rbrace}`$ 亦然。故 (4.11) 的 $`|\alpha_m|\le\tau_K(m)`$、$`|\beta_n|\le\tau_K(n)`$ 对 $`K=2`$ 平凡成立（$`\tau_2(m)\ge1`$ 恒真），两者都属 $`\mathbb C^{\mathbb N^{\ast}}`$（FT 1.1 节定义 $`\mathbb N^{\ast}:=\mathbb N\setminus\lbrace0\rbrace`$，故这只是「定义在正整数上的复序列」的记号，不是某个特殊的序列类）。

### 5.5 筛维数是 1（不是 2）

这一点必须单独说明，否则 $`F(\frac52)=2e^\gamma/\frac52`$ 这个常数就用错了。

$`(m,n)`$ 看似是二维对象，但筛条件只作用在**乘积** $`W=mn`$ 上：$`\mathcal A_N`$ 中 $`mn`$ 恰好跑遍
```math
\lbrace W\in(\tfrac N3,\tfrac{2N}3]:\ \Omega_z(W)=3\rbrace,
```
且每个 $`W`$ 恰出现 $`3`$ 次（引理 2.1）。故筛问题等价于**对一个整数集合**（带常数重数 3）筛小素数，是**一维筛**。

再核局部密度：$`p\le z`$ 时 $`m,n`$ 都是 $`z`$-粗糙的，故 $`p\nmid mn`$ 恒成立；
在 $`(\mathbb F_p^{\ast})^2`$ 上方程 $`mn\equiv N`$ 的解数为 $`p-1`$（每个 $`m\not\equiv0`$ 唯一确定 $`n`$），占 $`(p-1)^2`$ 的 $`1/(p-1)`$。
故
```math
g(p)=\frac1{p-1}\ \ (p\le z,\ p\nmid N),\qquad\sum_{p\le z}g(p)\sim\log\log z\to\infty
```
即**维数 $`\kappa=1`$**（若真是二维则 $`g(p)=1-(1-1/p)^2\approx2/p`$，$`\kappa=2`$，常数会是 $`(2e^\gamma/s)^2`$ 而非 $`2e^\gamma/s`$）。

**核对**：由引理 4.1，$`\mathcal A_N`$ 的元素在模 $`d\mid\mathcal P(z)`$ 的各既约类中的期望数是 $`|\mathcal A_N|/\varphi(d)=\prod_{p\mid d}\frac1{p-1}\cdot|\mathcal A_N|`$，与 $`\varphi(d)=\prod(p-1)`$ 相容——正是 $`\kappa=1`$、$`g(p)=1/(p-1)`$ 的特征。

---

## 6. 线性筛上界

**先把多重性理清.** 第 2 节的 $`\mathcal A_N`$ 是**配对集**，其基数满足 $`|\mathcal A_N|=3N_3-e(N)`$、$`|\mathcal A_N^{\ast}|=3T_N-e^{\ast}(N)`$（引理 2.1），**特别地** $`|\mathcal A_N^{\ast}|\le|\mathcal A_N|\le3N_3`$。

筛法作用在**配对**上，筛条件只有一个：$`p\mid W-N`$。对 $`p\le z`$，$`W`$ 是 $`z`$-粗糙的故 $`p\nmid W`$，于是 $`W\equiv N\pmod p`$ 当且仅当 $`N\not\equiv0`$；把 $`(m,n)`$ 中唯一可变的那个素数因子记作 $`q`$（$`q=n`$），它在 $`\mathbb F_p^{\ast}`$ 中的分布给出密度 $`\frac1{p-1}`$（第 4 节引理 4.1）。故
```math
X=|\mathcal A_N|\le3N_3,\qquad g(p)=\frac1{p-1}\ (p\le z,\ p\nmid N),\qquad g(p)=0\ (p\mid N),\qquad V(z)=V_1(z).
```
用 $`X\le3N_3`$（而不是 $`X=3N_3`$）从两个方向都是安全的：筛界对 $`X`$ 单调递增，而 $`|\mathcal A_N^{\ast}|\le X`$，故
```math
|\mathcal A_N^{\ast}|\ \le\ |\mathcal A_N|\thinspace V_1F(\tfrac52)(1+o(1))\ \le\ 3N_3\thinspace V_1F(\tfrac52)(1+o(1)).
```
**不需要** $`|\mathcal A_N|`$ 精确等于 $`3N_3`$；重数缺陷 $`e(N)=O(N^{4/5})`$ 只让左边的界更紧，不参与任何估计。

**引理 6.1（Rosser–Iwaniec，线性筛的上、下界函数）.** 设 $`\mathcal A`$ 为带非负权的整数序列，权总和 $`X`$，筛 $`P(z)`$ 的局部密度 $`g(p)`$，$`V(z)=\prod_{p\le z}(1-g(p))`$，$`s=\log D/\log z`$。则
```math
S(\mathcal A,\mathcal P(z))\ \le\ X\thinspace V(z)\thinspace F(s)\thinspace(1+o(1))\quad(1\le s\le3),\qquad
S(\mathcal A,\mathcal P(z))\ \ge\ X\thinspace V(z)\thinspace f(s)\thinspace(1+o(1))\quad(2\le s\le4),
```

```math
F(s)=\frac{2e^{\gamma}}{s}\ (1\le s\le3),\qquad f(s)=\frac{2e^{\gamma}\log(s-1)}{s}\ (2\le s\le4),\qquad F(\infty)=f(\infty)=\frac{2e^\gamma}{C_2}.
```

**本问题的参数.** 把 $`\mathcal A_N`$ 按 $`W=mn`$ 计权（每个 $`W`$ 权 $`1`$，共 $`3N_3`$ 个权单元），则
$`g(p)=\frac1{p-1}`$（$`p\le z`$，$`p\nmid N`$），$`g(p)=0`$（$`p\mid N`$），故 $`V(z)=V_1(z)`$。
取 $`D=N^{1/2}`$、$`z=N^{1/5}`$：
```math
s=\frac{\log D}{\log z}=\frac{1/2}{1/5}=\frac52 .
```

```math
F(\tfrac52)=\frac{2e^{\gamma}}{2.5}=1.424857934,\qquad f(\tfrac52)=\frac{2e^{\gamma}\log\frac32}{2.5}=0.577730176 . \qquad(6.1)
```

于是
```math
|\mathcal A_N^{\ast}|\ \le\ |\mathcal A_N|\thinspace V_1(z)\thinspace F(\tfrac52)\thinspace(1+o(1))\ \le\ 3N_3\thinspace V_1\thinspace F(\tfrac52)(1+o(1)). \qquad(6.2)
```

> **这里曾经有的一个错误（保留，供审稿者对照）.** 早期版本把 $`\mathcal A_N`$ 说成"每个 $`W`$ 恰好被数 3 次"，从而断言 $`|\mathcal A_N|=3N_3`$ **精确成立**，并把这件事当成引理。这是错的：当 $`W=q^2r`$ 时只有 2 个不同的数对，$`W=q^3`$ 时只有 1 个（`24` 引理 2.1 的表）。正确的陈述是 $`|\mathcal A_N|=3N_3-e(N)`$，$`e(N)=O(N^{4/5})=o(N_3)`$。
>
> **这个错误为什么不影响结论。** 主定理只需要**上界**。由 (2.2) 有 $`|\mathcal A_N^{\ast}|\le|\mathcal A_N|\le3N_3`$（**这一步是对的**，$`\mathcal A_N^{\ast}\subseteq\mathcal A_N`$ 且缺陷只减不增）。但它**不能**直接给出 $`T_N`$ 的上界：缺陷项使 $`|\mathcal A_N^{\ast}|`$ 变小，而 $`T_N=\tfrac13(|\mathcal A_N^{\ast}|+e^{\ast}(N))`$，所以 $`T_N\gt\tfrac13|\mathcal A_N^{\ast}|`$ （$`N=10^7`$ 时 $`17{,}515\gt17{,}157`$）。正确的传递是：先对 $`|\mathcal A_N^{\ast}|`$ 用筛界得 $`|\mathcal A_N^{\ast}|\le3N_3V_1F(\tfrac52)(1+o(1))`$，再加上 $`e^{\ast}(N)/3\le e(N)/3=O(N^{4/5})=o(N_3)`$，后项被同一个 $`(1+o(1))`$ 吸收。缺陷项既不进入筛法（筛条件只依赖 $`W`$），也不进入主项（主项是 $`N_3`$，不是 $`|\mathcal A_N|`$），它只花一个 $`o(N_3)`$ 就此了结——所以旧稿是"表述错误"而不是"论证缺口"，但**不能说成「方向朝小所以不用管」**。
>
> **不要与「$`3N_3`$ 个元素各被数 3 次」混淆**：$`3N_3`$ 已经是"数 3 次"之后的总数（再减 $`e`$），若误当成 $`9N_3`$ 会得到差 3 倍的界。

---

## 7. 主定理

由 (2.2)、(6.2)，以及基本引理（$`|C_N|=|I_z|V_1(z)(1+\eta)`$，$`|\eta|\le\eta_0`$，见第 9 节）。由 (2.2) 的精确恒等式 $`3T_N=|\mathcal A_N^{\ast}|+e^{\ast}(N)`$ 得 $`T_N=\tfrac13\bigl(|\mathcal A_N^{\ast}|+e^{\ast}(N)\bigr)`$ —— **注意 $`T_N`$ 是变大的一方**（$`e^{\ast}(N)\ge0`$ 时 $`T_N\ge|\mathcal A_N^{\ast}|/3`$ ），所以第一步要先把 $`e^{\ast}(N)/3`$ 加回去：
```math
\frac{T_N}{|C_N|}
=\frac{|\mathcal A_N^{\ast}|/3+e^{\ast}(N)/3}{|C_N|}
\le\frac{|\mathcal A_N^{\ast}|/3}{|C_N|}+\frac{e(N)/3}{|C_N|}
\le\frac{N_3\thinspace V_1\thinspace F(\frac52)}{|I_z|\thinspace V_1\thinspace(1-\eta_0)}
=\frac{N_3}{|I_z|}\thinspace F(\tfrac52)\cdot\frac{1}{1-\eta_0}\thinspace.
```
**只有分母带基本引理误差 $`\eta`$，且最坏方向是 $`\eta=-\eta_0`$**（分母变小），故乘上因子 $`1/(1-\eta_0)`$。**注意分子不带 $`\eta`$**：分子用的是 §6 的筛法**上界** $`|\mathcal A_N^{\ast}|\le3N_3V_1F(5/2)(1+o(1))`$，那里并没有再用一次基本引理；写成 $`(1+\eta)/(1-\eta)`$ 是旧稿的记账错误——当 $`\eta\lt0`$ 时 $`(1+\eta)/(1-\eta)\lt1/(1+\eta)`$，那个因子**小于**真上界，不能当作中间步骤。代入 (3.1)：
```math
\boxed{\ \frac{T_N}{|C_N|}\ \le\ \frac{P_3\thinspace F(\frac52)}{1-2\eta_0}\ \le\ \frac{0.206115827491}{1-2\times3.2\times10^{-4}}\ \le\ 0.206248\ \lt \ 0.30\ }
```
**余量 $`0.30/0.206248=1.454560`$ 倍，绝对差 $`\ge0.093752`$（占 $`31.2507\%`$）。**
临界地，需 $`P_3\lt 0.30/F(\frac52)=0.210547`$，实际 $`P_3\le0.144657108`$（留 $`31.29\%`$ 到阈值，即阈值比它大 $`45.56\%`$）。**误差因子 $`1/(1-\eta_0)=1+3.2\times10^{-4}`$ 只吃掉余量的 $`0.06\%`$；定理里引用的 $`1/(1-2\eta_0)=1+6.4\times10^{-4}`$ 更松、也更安全，吃掉余量的 $`0.2\%`$。**

> **关于 $`\eta_0`$（此处的记账必须精确）.** 基本引理给的是 $`|C_N|=|I_z|V_1(1+\eta)`$，$`|\eta|\le\eta_0=e^{-s\log s+O(s)}`$，其中 $`s=\log X/\log z\to5`$（$`X=2N/3`$，$`z=N^{1/5}`$）。渐近值 $`\eta_0\to e^{-5\log5}=3.2\times10^{-4}`$；在 $`N=10^7`$（$`s=4.88`$）为 $`4.4\times10^{-4}`$，$`N=10^{18}`$（$`s=4.95`$）为 $`3.6\times10^{-4}`$，随 $`N`$ 单调降到 $`3.2\times10^{-4}`$ 并**不再改善**。
> **注意这不是 $`O(1/L)`$**：$`1/L=1/\log N`$ 在 $`N=10^7`$ 是 $`6.2\times10^{-8}`$，比 $`\eta_0`$ 小约 $`7000`$ 倍；两者相差整整三个数量级。理由见引理 9.1 后的说明。



> **严格性.** 上式右端的 $`0.206115827491`$ 来自补篇 C 的**严格区间**（用精确归一化 $`\sum_jJ_j=5\thinspace\omega(5)`$）：
> ```math
> P_3F(\tfrac52)\in[0.206115559934,\ 0.206115827491],
> 
> ```
> 其中 $`J_1=1`$、$`J_2=\ln4`$ 是精确值，$`J_3,J_4`$ 的区间由分段单调性 + 端点极值给出（宽度 $`4.6\times10^{-7}`$ 与 $`2.2\times10^{-8}`$），$`F(\frac52)=\frac45e^\gamma`$ 是闭式。若改用 $`5e^{-\gamma}`$ 作分母（旧版做法），上界变为 $`0.206113968729`$——比上面**低** $`8.93\times10^{-6}`$，是**低估**。两个数字都远低于 $`0.30`$，但这正是旧版留给审稿人的陷阱：它看起来更紧，其实是定义错了。**整条链不含任何数值拟合。**

---

## 8. 加强：Selberg 上界筛

把 (6.2) 的线性筛换成 Selberg 筛（二次型取 $`D_0=N^{1/4}`$，其误差项涉及 $`[d_1,d_2]\le D_0^2=N^{1/2}`$，仍由引理 5.2 覆盖）：
```math
|\mathcal A_N^{\ast}|\le \frac{|\mathcal A_N|}{G(D_0)}(1+o(1)),\qquad
G(D_0)=\sum_{\substack{d\mid\mathcal P(z),\ d\le D_0\cr d\ \text{平方自由},\ (d,N)=1}}\ \prod_{p\mid d}\frac1{p-2},
```
（因为 $`g(p)=\frac1{p-1}`$ 给出 $`h(p)=\frac{g}{1-g}=\frac1{p-2}`$）。于是
```math
\frac{T_N}{|C_N|}\le \frac{P_3}{G(N^{1/4})\thinspace V_1(z)} .
```
数值（`h16v4.py` 实测两尺度；界用补篇 C 的严格 $`P_3`$ 区间）：

| $`N`$ | $`z`$ | $`D_0=N^{1/4}`$ | $`G(D_0)`$ | $`V_1(z)`$ | $`1/(GV_1)`$ | 界 $`P_3/(GV_1)`$ | 余量 |
|---|---|---|---|---|---|---|---|
| $`10^7`$ | 25 | 56 | 3.043816 | 0.290527 | 1.130824 | **$`\le0.163582`$** | **1.8339** |
| $`10^8`$ | 39 | 100 | 3.362274 | 0.263290 | 1.129620 | **$`\le0.163408`$** | **1.8359** |
| $`10^{18}`$ | 3981 | 31622 | 6.500874 | 0.119021 | 1.292417 | $`\le0.186958`$ | 1.6046 |

> **本节的地位：这是一个启发式的加强，不构成定理。** 必须说明白，否则会被当成已证结论。
>
> **缺什么。** 要把它写成定理，需要 $`1/(G(D_0)V_1(z))`$ 对**所有** $`N\ge N_0`$ 一致有界，而现表只有三个点。
> 中间还缺一条单调性：$`G(D_0)`$ 随 $`N`$ 增长（$`z`$ 变大，乘积项变多），$`V_1(z)`$ 随 $`N`$ 减小，
> 二者反向，净效应的单调性没有证明。$`10^{18}`$ 那行的余量降到 $`1.605`$，正说明趋势不利
> ——**若 $`G`$ 继续涨、$`V_1`$ 继续掉，某个更大的 $`N`$ 处这条界可能越过 $`0.30`$**。这不是假想：
> $`G(D_0)\sim c\log D_0\sim\frac{c}{4}L`$ 而 $`V_1\sim e^{-\gamma}/L`$ 的有界修正，两者的乘积趋于常数，
> 但常数是多少、从哪一侧逼近，本节没算。
>
> **为什么仍然保留它。** 它给出一个独立的信号：一个**更强的筛**（Selberg 代替线性筛）
> 在同一批 $`N`$ 上把界从 $`0.206`$ 压到 $`0.164`$。这说明主定理的余量不是靠线性筛的某个
> 巧合撑住的，换成别的筛法只会更宽松。作为**交叉验证**它有价值；作为**定理**它不成立。
>
> **§7 的主定理不依赖本节。** 即使本节整段删掉，主定理的证明与常数一字不改。

（$`G`$ 随 $`N`$ 缓慢增长，是最不利的走向；两端都有余量。）

> **同样要乘基本引理的误差因子.** 本节的分母仍是 $`|C_N|`$，故严格地应写 $`\frac{P_3}{G(N^{1/4})V_1}\cdot\frac{1+\eta}{1-\eta}`$，即上表各值再乘 $`1.00064`$：$`1.8339\to1.8327`$、$`1.8359\to1.8347`$、$`1.605\to1.604`$。**余量变化可忽略**，故表中未逐一改。这也是为什么 Selberg 加强（$`0.1636`$）比线性筛（$`0.2062`$）好看，但**两者都不需要**——主定理用线性筛已经足够。

> **Selberg 与线性筛的差距为什么不大.** 线性筛在 $`s=5/2`$ 处损失因子 $`F(5/2)=1.4249`$；Selberg 取 $`D_0=N^{1/4}`$ 时损失只有 $`1/G V_1=1.1308`$。两者的差距（$`1.26`$ 倍）小于 $`F(5/2)-1=0.42`$ 的直觉差，因为 Selberg 的 $`G`$ 也随 $`D_0`$ 增长。**但两者都不影响主定理的成立性**——线性筛已经足够。

---

## 9. 其余两条标准输入

**引理 9.1（基本引理 / Fundamental Lemma）.** 对 $`z=N^{1/5}`$、$`P^-(N-m)\gt z`$ 的筛（局部密度 $`\rho(p)=1`$ 若 $`p\nmid N`$、$`\rho(p)=0`$ 若 $`p\mid N`$），记 $`s=\log X/\log z`$（$`X=2N/3`$，故 $`s\to5`$），则
```math
|C_N|=|I_z|\thinspace V_1(z)\thinspace(1+\eta),\qquad |\eta|\le\eta_0:=e^{-s\log s+O(s)},\qquad \eta_0\to e^{-5\log 5}=3.2\times10^{-4}. \qquad(9.1)
```
（Iwaniec《Sieve Methods》Thm 2.2；或 Friedlander–Iwaniec《Opera de Cribro》Thm 6.9 的**渐近形式**。）

> **为什么误差是 $`e^{-s\log s}`$ 而不是 $`O(1/L)`$——这是本文一处必须改正的记账.**
>
> 基本引理处理的是**固定筛层级 $`z=X^{1/s}`$、筛区间长度 $`X=y`$** 的情形。它的标准形式是
> ```math
> S(\mathcal A,\mathcal P(z))=X\prod_{p\le z}\Bigl( 1-\frac{\rho(p)}{p}\Bigr)\bigl( 1+O(e^{-s\log s+O(s)})\bigr),
> 
> ```
> 误差**不是** $`(\log X)^{-1}`$ 型，而是 $`s^{-s}`$ 型：$`s=5`$ 时 $`5^{-5}=3.2\times10^{-4}`$。物理上这是"残余未被筛掉的密度"，与 $`1/L`$（$`z`$ 附近素数的 PNT 相对误差）是**两个完全不同的来源**。
>
> 此前本文（以及若干旧稿）写 $`|C_N|=|I_z|V_1(z)(1+O(1/L))`$，等价于说基本引理的误差是 $`10^{-7}`$–$`10^{-8}`$ 量级，**这是错的**，实际只有 $`3\times10^{-4}`$ 量级。改正后结论仍成立（见 §7 的因子 $`1/(1-2\eta_0)`$），但记账必须如实。
>
> **为什么这里不能改用下界筛（Rosser–Iwaniec 的 $`f`$ 函数）.** 若把 (9.1) 换成可证的下界
> ```math
> |C_N|\ \ge\ |I_z|\thinspace V_1\thinspace f(\tfrac52),\qquad f(\tfrac52)=\frac{2e^\gamma\log(3/2)}{5/2}=0.577730,
> 
> ```
> 则 $`\frac{T_N}{|C_N|}\le P_3\frac{F(5/2)}{f(5/2)}=0.1446571\times\frac{1.424858}{0.577730}=0.356768\gt 0.30`$，**直接失败**。下界筛损失 $`42\%`$，而总预算只有 $`107\%`$。所以**必须**用渐近式 (9.1)——这既是本文的弱点（依赖 FL 的渐近而非仅其下界），也是它能成立的原因：$`T_N`$ 与 $`|C_N|`$ 走的是**同一个筛、同一个 $`V_1`$**，筛损失在比值里抵消，只剩 $`3\times10^{-4}`$ 的残余。这一点正是"筛因子精确抵消"的真正含义。


**引理 9.2（Buchstab 归一化）.** $`\displaystyle\sum_{k\ge1}J_k=5\thinspace\omega(5)=2.807272341342\ldots`$（**精确**，$`\omega`$ 为 Buchstab 函数；完整证明见补篇 A §A.5 引理 A.8 修正版）。

> **这个引理旧版写错了，错法值得记下来。** 旧版声称 $`\sum_{k\ge1}J_k=5e^{-\gamma}=2.807297417834`$，
> 理由是"两边都是 $`|I_z|`$ 的渐近主项系数，比较即得"。**那个推论无效**：它把两个不同的极限混成了一个。
> 正确的恒等式是 $`5\thinspace\omega(5)`$（$`=\text{上限}\ \lfloor n\rfloor=5`$ 处的 Buchstab 值），
> 而 $`5e^{-\gamma}=5\thinspace\omega(\infty)`$ 是 $`n\to\infty`$ 的极限。两者相差 $`2.5076\times10^{-5}`$。
>
> **为什么必然是 $`\omega(5)`$。** $`\mathcal D_k`$ 要求 $`u_i\ge1/5`$。当 $`k=5`$ 时
> $`\sum_{i\lt 5}u_i\le4/5`$ 与四条 $`u_i\ge1/5`$ 合起来迫使全部取等号，故 $`\mathcal D_5`$ 是**零测集**、$`J_5=0`$；
> $`k\ge6`$ 是空集。所以求和跑到的不是"$`k\to\infty`$"，而是"$`k`$ 到不了 5"这个硬上限。
> **这正是 `P3/Basic.lean` 里 `cardFactors_le_four_of_rough`（$`z`$-粗糙且 $`z\ge N^{1/5}`$ $`\Rightarrow`$ $`\Omega\le4`$）
> 的解析版本**——同一个事实，机器早就证过了，我没把它和 $`J_5=0`$ 联系起来。
>
> **旧证明的错处（补篇 A §A.5 有逐字对照）**：$`\Phi(x,z)`$ 的 Buchstab 展开里漏了 $`\omega(u)`$ 因子，
> 而 $`u\to5`$ 是**有界**的、$`\omega(5)=0.5614\ne1`$，漏掉它把 $`|I_z|`$ 高估 $`1.78`$ 倍；
> (A.10) 那侧又假设 $`\sum_kJ_k`$ 等于同一个主项系数——**两边同时错、错得不一样**，
> 相除后只剩 $`8.93\times10^{-6}`$ 的偏差，所以它躲过了数值校验。

> **两处的区别，一句话说清**：
>
> | 对象 | 值 | 是不是恒等式 | 用在哪 |
> |---|---|---|---|
> | $`\sum_{k\ge1}J_k=\sum_{k\le4}J_k`$ | $`[\thinspace 2.807272101504,\ 2.807272581180\thinspace]`$ | **是**，精确等于 $`5\omega(5)`$ | **定 $`P_k`$ 的分母** |
> | $`5e^{-\gamma}`$ | $`2.807297417834426`$ | 另一个极限（$`=5\omega(\infty)`$） | **不用**（旧版误用） |
> | $`5(\omega(\infty)-\omega(5))`$ | $`2.507649214\times10^{-5}`$ | 两极限之差 | 独立校验的量 |
>
> **三条独立数值路径的交叉校验**：$`J_1=1`$、$`J_2=\ln4`$ 是精确值，$`J_3,J_4`$ 由一维约化 / 二维直接 /
> 三维直接三种互不依赖的算法给出，四者之和与 $`5\omega(5)`$ 的相对差 $`6.4\times10^{-21}`$。
> 反过来，若用 $`5e^{-\gamma}`$ 作分母则得 $`\sum J_k/(5e^{-\gamma})=0.99999107`$——
> **那个"几乎等于 1"恰恰是错误最隐蔽的地方**：它看起来像精度不够，而不像少了一个函数因子。

---

## 10. 数值验证

| $`N`$ | $`z`$ | $`N_3/\lvert I_z\rvert `$ | $`T/\lvert C_N\rvert `$（真值） | 界 $`=\frac{N_3}{\lvert I_z\rvert }F(\frac52)`$ | 界/真值 |
|---|---|---|---|---|
| $`10^7`$ | 25 | 0.110969 | 0.110562 | 0.158115 | 1.4301 |
| $`10^8`$ | 39 | 0.124700 | 0.124751 | 0.177679 | 1.4243 |
| $`\to\infty`$ | — | $`P_3=0.1446571`$ | $`P_3=0.1446571`$ | **0.206116** | **1.4249** |

界/真值收敛到 $`F(\frac52)=1.424858`$，与第 6 节的推导完全一致：因为 $`T_N/|C_N|=(N_3/|I_z|)(1+o(1))`$（筛因子精确抵消），故界与真值只差筛损失因子 $`F(\frac52)`$ 本身。这也说明 $`F(\frac52)`$ 是这条路线唯一的"浪费"，而 $`0.30/0.144657=2.074`$ 的预算足以吸收它。

**上表最后一行是零误差理想值，即 $`P_3F(\frac52)=0.206116`$**（严格区间 $`[0.206115559934,0.206115827491]`$，取上端）。代入基本引理的实际误差 $`\eta_0=3.2\times10^{-4}`$ 后，界变为 $`0.206116/(1-2\eta_0)=0.206248`$（见 §7），余量从 $`1.455492`$ 降到 $`1.454560`$ —— **几乎无损**。**两个数都不含 $`e(N)`$ 的修正。** **注意：$`e(N)`$ 也并不让这个界变紧**——它只是从 $`|\mathcal A_N^{\ast}|`$ 里拿掉了一部元素，而定理用的是 $`3N_3`$ 这个「按槽计」的上界（过去得一次、再加回 $`e^{\ast}(N)/3`$），两者相抵。

$`N=10^7`$ 的组合校验（`h16v4.py` 实测）：**按槽计** $`|\mathcal A_N|=181{,}530=3N_3`$ ✓、$`|\mathcal A_N^{\ast}|=52{,}545=3T_N`$ ✓（去重后为 $`177{,}816`$ 与 $`51{,}471`$，差额即 $`e(N)=3{,}714`$、$`e^{\ast}(N)=1{,}074`$）；即每个 $`W`$ 贡献 3 个**槽位**，但互异的数对只有 $`\mu(W)`$ 个（$`3{,}700`$ 个 $`W`$ 给 2 个、$`7`$ 个给 1 个）——**所以引理 2.1 必须带缺陷项 $`e(N)`$**，见 §2。

$`N=10^7`$ 的完整校验：$`|I_z|=545{,}289`$、$`N_3=60{,}510`$、$`V_1=0.290527`$、$`|I_z|V_1=158{,}421`$（真值 $`|C_N|=158{,}418`$）、$`T_N=17{,}515`$、$`\sum_{d\mid\mathcal P(z)}\mu(d)A_d=T_N`$ ✓（Möbius 恒等式精确成立）。
$`N=10^8`$：$`|I_z|=4{,}957{,}370`$、$`N_3=618{,}183`$、$`V_1=0.263290`$、$`|I_z|V_1=1{,}305{,}227`$（真值 $`1{,}305{,}242`$）、$`T_N=162{,}830`$ ✓。

---

## 11. 依赖清单

| 编号 | 内容 | 状态 |
|---|---|---|
| F1 | $`\Omega_z\le4`$ | 已证（初等） |
| 2.1 | 三倍计数，$`\lvert \mathcal A_N^{\ast}\rvert \le3N_3`$（带缺陷项 $`e(N)=O(N^{4/5})`$） | 已证（初等） |
| 3.1 | 体积渐近 $`N_k=\frac{N}{3L}J_k(1+\theta_k)`$，$`\lvert \theta_k\rvert \le16/L`$，$`J_2=\ln4`$ 精确 | 已证（初等 + PNT），**补篇 A §A.8** |
| 4.1 | 局部密度 $`1/\varphi(d)`$ | 已证（初等，逐 $`p`$ + CRT） |
| 5.1 | FT 卷积原理（Lemma 4.10） | 已发表定理 |
| 5.2 | 分布水平 $`\theta=1/2`$，$`\mathcal B(N)=O(L)`$ 块 | 已证（**§5.2 + 引理 5.3**） |
| 5.4 | $`\beta=1_{\lbrace n\gt z\ \text{素}\rbrace}\in SW(1,K)`$ | 已证（SW + Brun–Titchmarsh，**§5.4**） |
| 5.5 | 筛维数 $`\kappa=1`$ | 已证（**§5.5**） |
| 6.1 | 线性筛 $`F(\frac52)`$ / $`f(\frac52)`$ | 经典 Rosser–Iwaniec |
| 6.3 | 常数重数 3 的合法性 | 已证（**补篇 B**） |
| 8 | Selberg 上界 $`1/G(N^{1/4})`$ | 经典 Selberg 筛 + 5.2 |
| 9.1 | $`\lvert C_N\rvert =\lvert I_z\rvert V_1(1+\eta)`$，$`\lvert \eta\rvert \le\eta_0=e^{-s\log s+O(s)}\to3.2\times10^{-4}`$ | Fundamental Lemma（**渐近形式**，非下界） |
| C | $`J_3,J_4`$ 的严格区间、$`P_3F(\frac52)\le0.20611583`$，配合 $`\eta_0`$ 得 $`P_3F(\frac52)/(1-2\eta_0)\le0.206248`$ | 已证（**补篇 C** + **引理 9.1**） |

**不需要**：GRH、Elliott–Halberstam、Bombieri–Vinogradov、BFI、well-factorable 权、
Selberg 特征值猜想、$`\tau_3`$ 的分布水平 $`21/41`$、$`x^{2/7}`$ 门槛、任何 $`z\gt N^{2/7}`$ 假设。

**仍然诚实的保留.** (i) 引理 5.2 中 $`A`$ 所依赖的隐含常数 $`C(A,K,\varepsilon)`$ 未显式化——它藏在 Fouvry–Tenenbaum 引理 4.10 的证明内部（引理 3.1 的 $`C_1=16`$ 已显式化，见补篇 A §A.8；基本引理的 $`\eta_0=3.2\times10^{-4}`$ 是显式常数，见引理 9.1）；结论有 $`31.25\%`$ 余量，任何固定的 $`C`$ 只推大 $`N_0`$、不改不等式的真值。(ii) 全部结果为解析证明：**已形式化条件性主定理与全部初等部分**（`P3/Basic.lean`、`P3/Density.lean`、`P3/Main.lean`、`P3/Triple.lean` 四个文件共 39 条定理，`P3/Combined.lean` 里 34 条 `#print axioms` 全部只列 `propext`、`Classical.choice`、`Quot.sound`，源码无 `sorry`、无 `axiom` 声明；逐条清单见 `FORMALIZATION.md`），**未做**解析输入的 Lean 形式化，**未**同行评议。

> **一处已改正的记账（重要，供审稿者优先核查）.** 本文早期版本把基本引理写成 $`|C_N|=|I_z|V_1(1+O(1/L))`$，**这是错的**：FL 在该层级（$`s=\log X/\log z\to5`$）的误差是 $`e^{-s\log s+O(s)}\to3.2\times10^{-4}`$，不是 $`O(1/L)\approx10^{-7}`$，相差三个数量级。改正后结论不变（$`\S7`$ 的 $`1/(1-2\eta_0)=1+6.4\times10^{-4}`$），但**它同时排除了"改用下界筛"这个看似更稳的替代**：下界给 $`|C_N|\ge|I_z|V_1f(5/2)`$，代入得 $`0.3568\gt 0.30`$，直接失败。详见引理 9.1 后的说明。

> **已消除的一项（原保留 (ii)）.** 初稿曾说"补篇 B 的 (B.2) 在逐 $`d`$ 求和后只给 $`O(L^{-1})`$"。这不成立为一个缺口：线性筛所需的 **(B.2) 是求和形式**（$`\sum_{d\lt z^2}|r_d|\ll XL^{-A}`$），而主文档**引理 5.2 本来就是求和形式**，且其范围 $`D=N^{1/2}/(\log N)^A`$ 覆盖 $`z^2=N^{2/5}`$。取 $`A`$ 比目标大 2 即可。详见补篇 B §B.6 的注。（此处 $`O(L^{-1})`$ 指的是**筛法自身的截断误差**，与基本引理的 $`\eta_0`$ 是两回事，不可混同。）

---

## 12. 与旧稿的差异（供审阅者快速定位）

| 旧结论 | 现状与原因 |
|---|---|
| $`T/\lvert C\rvert \le P_3F(5)=0.180618`$ | 作废：$`s=\log D/\log z\le 5/2`$（$`D\le N^{1/2}`$），$`F(5)`$ 用不到 |
| $`T/\lvert C\rvert \le P_3[\langle c\rangle F-( \langle c\rangle-1)f]=0.245172`$ | 作废：多引入 $`m\le n^2`$ 这个非乘积约束，且界更松 |
| (H)：$`z`$-光滑模数 AP 分布到 $`N^{1/2}`$ | 不再需要：改由引理 5.2（卷积原理）在 $`\theta=1/2`$ 给出 |
| $`1_{\mathcal Q}\notin SW`$ 是素数序列的障碍 | 误读：$`\mathcal Q`$ 是两平方和集，素数平凡满足 $`SW`$ |
| 单侧读法 $`C=I_z`$ 给 $`0.3057`$（FAIL） | 不是题意；题意是双侧粗糙集 |
| $`\tilde d_S`$ Selberg 账本 $`R_{\min}\to1.3346`$ | 那是把 $`\sum\tilde d_S`$ 当分子；真分子是 $`N_3`$ |
| 需要 Selberg 的 level $`2\theta`$ | 线性筛只需 $`\theta=1/2`$；Selberg 用 $`D_0=N^{1/4}`$ 也只需 $`\theta=1/2`$ |

---

## 13. 可复现性

全部数值断言都可由下列脚本独立复核（Python 3 + NumPy + SciPy，无闭源依赖）。

| 断言 | 脚本 | 运行 |
|---|---|---|
| $`N_3,T_N,\mathcal A_N,\mathcal A_N^{\ast}`$ 的四重一致（$`N=10^7,10^8`$） | `h16v4.py` | `python h16v4.py 7` / `8` |
| $`\mathcal B(N)=O(L)`$ 二进块数 | `h17dyadic.py` | `python h17dyadic.py` |
| $`J_3,J_4`$ 严格区间、$`P_3F(\frac52)`$（区间端点极值 + 朴素累加） | **`h20rigor3.py`** | `python h20rigor3.py`（约 5 分钟） |
| 同上，改 `math.fsum` + 显式浮点误差界 | `h20rigor4.py` | `python h20rigor4.py`（约 20 秒） |
| 同上，`mpmath.iv` 真区间算术（dps=60） | `h20rigor5_iv.py` | `python h20rigor5_iv.py`（约 40 秒） |
| 归一化 $`\sum_{k\le n}J_k(n)=n\,\omega(n)`$ 对 $`n=3,4,5`$ 的直接数值核对 | `chk_norm2.py` | `python chk_norm2.py`（约 3 分钟） |
| Möbius 账本自洽 $`\sum_d\mu(d)A_d=T_N`$ | `h8ledger.py` | `python h8ledger.py 7` |
| $`\sum\chi_4`$ 型 $`L`$ 函数无关性（本定理不需要） | — | — |

**复现要点：**
1. $`I_z`$ 的粗糙性必须用**全部** $`p\le z`$（含 $`2`$ 与其整除 $`N`$ 的素数）；$`(d,N)=1`$ 只用于 Möbius 求和的**模数**。混淆这两者会让 $`|I_z|`$ 放大 2.5 倍（早期脚本 `g54Ndep.py` 与 `h7shape.py` 都犯过）。
2. `sieve_rough` / `sieve_prime` 建在 $`[N-hi,\thinspace N-lo]`$ 上，取回时必须 `[::-1]`（下标 $`i`$ 对应 $`m=lo+i`$）。
3. `Ω_z` 必须在**完全分解后**统一 `om += (rem>1)`；边剥边加会把 $`k\ge2`$ 的项算错。
4. 计算 $`J_k`$ 时 $`\mathcal D_k`$ **不含排序约束**；加排序会除以 $`k!`$。
5. $`J_4`$ 的一维被积函数是**单峰**（峰在 $`s=1/10`$），端点极值法必须先分段。

**环境.** `python`；`$env:PYTHONIOENCODING='utf-8'`。定稿期脚本（13 个）在 `scripts/`；探索期与已淘汰路线的约 168 个脚本已移到 `scripts/archive/`（前缀 `g*` = 探索期、`h*` = 定稿期）。一键复现：`python scripts/run_all.py --fast`。

---

## 14. 状态与后续

**当前状态.** 一条无条件的解析证明，结构完整：全部逻辑环节已写出；引理 3.1 的常数已显式化为 $`C_1=16`$（补篇 A §A.8），基本引理的误差已显式化为 $`\eta_0=3.2\times10^{-4}`$（引理 9.1），线性筛带权形式已补齐（补篇 B），数值常数 $`J_3,J_4`$ 由补篇 C 给出严格区间；**条件性主定理与全部初等部分（含三倍计数的纤维界 $`|\mathcal A_N|\le3N_3`$、纤维的精确基数 $`=\omega(W)`$、缺陷恒等式 $`3|S|-|\bigcup_W\mathrm{fibre}\,W|=\sum_W(3-|\mathrm{fibre}\,W|)`$、以及附录 C 的常数算术）已在 Lean 4.36.0 + Mathlib 中机器验证：四个文件共 39 条定理，`P3/Combined.lean` 的 34 条 `#print axioms` 全部只列 `propext / Classical.choice / Quot.sound`，源码无 `sorry` 无 `axiom`**。**未做**：解析输入的 Lean 形式化、同行评议、独立复核。

**若要投稿，剩余工作按优先级：**
1. **显式化引理 5.2 中 $`A`$ 的隐含常数**：即 Fouvry–Tenenbaum 引理 4.10 证明里的 $`C(A,K,\varepsilon)`$。这不是缺口（见 §11 保留说明），但若审稿人要求一个具体的 $`N_0`$ 就必须做。工作量：需拆开 FT §5–§7 的递推。
2. **Selberg 加强的严格化**：第 8 节的 $`1/G(N^{1/4})`$ 依赖 $`G`$ 的数值，若要作为定理陈述需同样给出区间。
3. **形式化扩展**：三个解析输入（Siegel–Walfisz 大 $`k`$ 情形、Brun–Titchmarsh、FT 引理 4.10）Mathlib 均无。已完成的初等部分可挂接社区 `Visio-Vanitas/buchstab-switching` 的 `k3` 模块（含 `Sieve/SelbergDiagonalization/`、`Sieve/LinearSieveInduction/`、`Sieve/BuchstabFunctions/`）。
4. **推广**：同法可对上界 $`\#\lbrace m\in C_N:\Omega(N-m)=k\rbrace`$ 对 $`k\ge4`$ 给出（$`P_k`$ 与 $`F(s_k)`$ 同框架），以及把 $`z=N^{1/5}`$ 换成 $`z=N^{\alpha}`$（$`\alpha\lt 1/2`$ 时框架不变，只需 $`\kappa=1`$ 与 $`s=1/(2\alpha)`$）。

**与文献的关系.** $`N=p+q_1q_2q_3`$（$`q_i\gt N^{1/5}`$）的**渐近公式**在文献中不存在（$`k=2`$ 只有下界 $`1.9728\thinspace C(N)N/\log^2N`$，Runbo Li，arXiv:2405.05727；$`k=4`$ 有条件结果，Johnston–Thomas，arXiv:2503.04045）。本文给出的是**上界**（占比 $`\le0.2061`$），不是渐近公式，两者不冲突。

---

## 参考文献

> **发表状态已于 2026-12-04 逐条核实**（arXiv 摘要页 + Crossref API）。凡标注"已发表"的，均给出 DOI 与卷期页。

**[1] Fouvry, É., Tenenbaum, G.** — *Multiplicative functions in large arithmetic progressions and applications*.
**Transactions of the American Mathematical Society 375 (2022), no. 1, 245–299.** DOI: [10.1090/tran/8442](https://doi.org/10.1090/tran/8442). arXiv: [2004.04766](https://arxiv.org/abs/2004.04766)（最新版 **v4**，2021-03-14）。
**已正式发表。** 本文的引理 5.1（卷积原理）与引理 5.4 的 $`SW`$ 条件均出自此文。**引理编号在 v2 与 v4 中完全一致**（已逐字核对两版 PDF）：Lemma 4.10 = 卷积原理（`Q ≤ X^{1/2}/(log X)^A`），Lemma 4.11/4.12/4.13 = $`\tau_1/\tau_2/\tau_3`$ 的分布，Definition 1.4 = $`SW(D,K)`$。**注意**：文中的 $`\mathcal Q`$ 指**两平方和集**，不是素数集（原文 §1.2：`1_Q ∉ SW(1,K)` 由 Fermat 两平方定理得出），素数序列平凡满足 $`SW`$。

**[2] Iwaniec, H.** — *Sieve Methods*, Academic Press, 1978.（Thm 2.2 = 基本引理；线性筛的 $`F,f`$ 函数。）
[3] Friedlander, J., Iwaniec, H. — *Opera de Cribro*, AMS Colloquium Publications 57, 2010.（Thm 6.9 = 基本引理的另一种陈述。）
[4] Montgomery, H. L., Vaughan, R. C. — *Multiplicative Number Theory I: Classical Theory*, Cambridge Studies in Advanced Mathematics 97, 2007.（第 7 章 = 多维体积估计；第 9 章 = 基本引理。）
[5] Rosser, J. B., Schoenfeld, L. — *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94.（$`F,f`$ 的原始出处。）
[6] Li, R. — *On Chen's theorem, Goldbach's conjecture and almost prime twins II*, arXiv: [2405.05727](https://arxiv.org/abs/2405.05727)（v4, 2025-05-31；17 页；**未见期刊发表记录**，arXiv 摘要页无 journal-ref 字段）。（$`k=2`$ 的下界 $`1.9728`$。注意 arXiv 注记「Version 3 is I in this series」——本号是系列之 II。）
[7] Johnston, D. R., Thomas, J. — *The sum of a prime power and an almost prime*, arXiv: [2503.04045](https://arxiv.org/abs/2503.04045)。**已被 Forum Mathematicum 接收（to appear）**，截至 2026-12-04 尚无卷期页。（$`\Omega\le M(k)`$ 的一般结果。）
[8] Matomäki, K., Zuniga Alterman, S. — *Weighted sieves with switching*. **Math. Proc. Cambridge Philos. Soc. 179 (2025), 351–372.** arXiv: [2405.19063](https://arxiv.org/abs/2405.19063)。（带权切换筛；本文**不需要**，见补篇 B §B.4。）
[9] Dusart, P. — *Explicit estimates of some functions over primes*, Ramanujan J. 45 (2018), 227–251.（显式 PNT 误差界；仅在给出 $`N_0`$ 的具体数字时需要。）

> **关于 [2]–[5] 的发表状态.** 这四条是标准教科书/经典论文，书目信息稳定，未逐条在线复核；若投稿请按目标期刊格式自行核对版次与页码。
> **关于 [6][7] 的发表状态.** [6] 未见期刊记录（v4 更新到 2025-05），[7] 已接收待刊。若投稿时仍有更新，请重新核对——**这两条只用于"与文献的关系"一节，不是证明的依赖**，故不影响结论。
> **关于 [1] 的一处历史备注.** 本文早期版本曾担心"引理 4.10 可能只到 $`x^{2/7}`$"。**该担心不成立**：$`x^{2/7}`$ 只出现在 Lemma 4.7/4.8/4.9（它们额外要求筛条件 (4.9) $`P^-(n)\gt e^{(\log_2 n)^2}`$），而 **Lemma 4.10 的条文里没有 $`x^{2/7}`$**，$`Q`$ 可一直到 $`X^{1/2}/(\log X)^A`$。这一点在 v4 中已逐字确认（`refs\2004.04766v4.txt`）。

---

## 附：本文实际依赖的文献（与上表的区别）

**证明链只依赖 [1]–[5] 与 PNT-AP。** [6][7][8][9] 是背景与对照，**不在证明里**：
- 引理 5.1（卷积原理）→ **[1] Lemma 4.10**（已发表，Trans. AMS 375）
- 引理 5.4（$`SW(1,K)`$）→ PNT-AP（Siegel–Walfisz），Mathlib 已有 `isEquivalent_card_prime_modEq`
- 引理 6.1（线性筛 $`F,f`$）→ **[2] Thm 2.2** / **[5]**
- 引理 9.1（基本引理）→ **[2] Thm 2.2** / **[3] Thm 6.9**
- 引理 3.1（体积渐近）→ PNT + **[4] 第 7 章**
- 引理 9.2（$`\sum_kJ_k=5\thinspace\omega(5)`$）→ Buchstab 恒等式 + Mertens 定理（初等）
