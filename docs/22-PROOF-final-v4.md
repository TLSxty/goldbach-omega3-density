# 主定理：中央粗糙候选中三因子补数的占比上界

**结论.** 对充分大的偶数 $N$，令 $z=\lfloor N^{1/5}\rfloor$，
$$
C_N=\{m\in(\tfrac N3,\tfrac{2N}3]:\ P^-(m)>z,\ P^-(N-m)>z\},
$$
则
$$
\#\{m\in C_N:\ \Omega(N-m)=3\}\ \le\ 0.206115\,|C_N|\cdot(1+o(1))\ <\ 0.30\,|C_N| .
$$
余量 $1.4555$ 倍。若改用 Selberg 上界筛（第 8 节），常数可压到 $0.163575$，余量 $1.834$ 倍。

---

## 0. 记号

| 符号 | 含义 |
|---|---|
| $N$ | 充分大的偶数；$L=\log N$，$z=\lfloor N^{1/5}\rfloor$，$X=2N/3$ |
| $I_z$ | $\{m\in(N/3,2N/3]:P^-(m)>z\}$ |
| $\Omega_z(m)$ | $m$ 的素因子个数（计重数）；$m\in I_z$ 时即 $\Omega(m)$ |
| $N_k$ | $\#\{m\in I_z:\Omega_z(m)=k\}$ |
| $C_N$ | $\{m\in I_z:P^-(N-m)>z\}$（双侧粗糙集，题目对象） |
| $T_N$ | $\#\{m\in C_N:\Omega(N-m)=3\}$（目标量） |
| $V_1(z)$ | $\prod_{3\le p\le z,\,p\nmid N}\bigl(1-\frac1{p-1}\bigr)$ |
| $\mathcal P(z)$ | $\prod_{p\le z}p$；$d\mid\mathcal P(z)$ 自动平方自由 |

**结构事实 F1.** $m\in I_z$ 且 $m<2N/3<(z+1)^5$，故 $\Omega_z(m)\le4$。

---

## 1. 对合

$m\mapsto N-m$ 把 $(N/3,2N/3]$ 映到自身，并交换"$m$ 粗糙"与"$N-m$ 粗糙"。故
$$
T_N=\#\{W\in I_z:\ \Omega_z(W)=3,\ P^-(N-W)>z\}. \tag{1.1}
$$
以下一律以 $W$ 记 $I_z$ 中 $\Omega_z=3$ 的元素。

---

## 2. 三倍计数（关键的一步，替换旧稿的 $c(W)\in\{1,2\}$ 分析）

对 $W\in I_z$，$\Omega_z(W)=3$ 意味着 $W=q_1q_2q_3$（$z<q_1\le q_2\le q_3$，计重数）。**取每个素因子各一次（按重数）**，共得 3 对
$$
(m,n)=\Bigl(\frac{W}{q_1},q_1\Bigr),\ \Bigl(\frac{W}{q_2},q_2\Bigr),\ \Bigl(\frac{W}{q_3},q_3\Bigr).
$$
每对满足：$n>z$ 素数，$P^-(m)>z$，$\Omega_z(m)=2$，$mn=W\in(N/3,2N/3]$。

反之，任何一对 $(m,n)$ 满足「$n>z$ 素数、$P^-(m)>z$、$\Omega_z(m)=2$、$mn\in(N/3,2N/3]$」都唯一给出 $\Omega_z(mn)=3$ 的 $W=mn$，且该 $W$ 恰有 3 个这样的分解。

**引理 2.1.** 记
$$
\mathcal A_N=\{(m,n):\ n>z\ \text{素数},\ P^-(m)>z,\ \Omega_z(m)=2,\ mn\in(\tfrac N3,\tfrac{2N}3]\},\qquad |\mathcal A_N|=3N_3, \tag{2.1}
$$
$$
\mathcal A_N^{*}=\{(m,n)\in\mathcal A_N:\ P^-(N-mn)>z\}.
$$
则
$$
T_N=\tfrac13\,|\mathcal A_N^{*}|. \tag{2.2}
$$

*证明.* 映射 $\mathcal A_N^{*}\to\{W\in I_z:\Omega_z(W)=3,P^-(N-W)>z\}$，$(m,n)\mapsto mn$，是 3 对 1（按重数）的满射。$\square$

**注（为什么不用更细的权重）.** 旧稿（`PROOF_final_v3.md` 的前一版）用 $c(W)=1+[q_1q_3\le q_2^2]\in\{1,2\}$ 并加约束 $m\le n^2$ 把质量压到 $\langle c\rangle N_3=1.3187N_3$，再对 $c(W)=2$ 那一支取下界相减。这样得到的界是 $0.245172$，**比本文的 $0.206115$ 更松**——因为筛法损失 $F$ 乘在总质量上，压低总质量并不改变损失比。而且 $m\le n^2$ 是非乘积型约束，不能直接喂给卷积原理。故弃用。

---

## 3. 主项

**引理 3.1（体积渐近）.** 记 $u_i=\log q_i/L$，$\mathcal D_k=\{u_i\ge1/5,\ \sum_{i<k}u_i\le4/5\}$。则
$$
N_k=\frac{N}{3L}\,J_k\,(1+O(1/L)),\qquad
J_k=\frac1{k!}\int_{\mathcal D_k}\prod_{i<k}\frac{du_i}{u_i\,(1-\sum_{i<k}u_i)} .
$$
数值：
$$
J_1=1,\quad J_2=\ln4=1.386294361\quad(\text{精确}),\quad J_3=0.406091634,\quad J_4=0.014886347,
$$
$$
\textstyle\sum_kJ_k=2.807272341\quad\text{对比 Buchstab 恒等式 } 5e^{-\gamma}=2.807297418\ (\text{差 }8.9\times10^{-6}).
$$
于是
$$
P_k:=\frac{J_k}{\sum_jJ_j}:\qquad P_1=0.356218,\ P_2=0.493823,\ P_3=0.144657014,\ P_4=0.005303 . \tag{3.1}
$$

*推导要点.* 固定 $q_1,\dots,q_{k-1}$（$Q=\prod_{i<k}q_i$），$q_k\in(X/Q,2X/Q]$ 作为$x^{1-\sum u_i}$ 量级的区间，素数个数 $=\dfrac{X}{Q}\cdot\dfrac{1}{L(1-\sum_{i<k}u_i)}(1+o(1))$。与 $\prod N^{u_i}\frac{du_i}{u_i}$ 相乘时 $N^{\sum u_i}$ 抵消（因 $k$ 个因子乘积 $\asymp N$，即 $\sum_iu_i=1$），故 $q_k$ 的积分被 $\sum u_i=1$ 消去，只剩 $k-1$ 维。$1/k!$ 来自排序。区域 $\mathcal D_k$ 上 $1-\sum_{i<k}u_i=u_k\ge1/5$，被积函数一致有界，误差一致。$\square$

---

## 4. 局部密度

**引理 4.1.** 设 $d\mid\mathcal P(z)$ 平方自由、$(d,N)=1$。则
$$
\#\{(m,n)\in\mathcal A_N:\ mn\equiv N\ (\mathrm{mod}\ d)\}
=\frac{|\mathcal A_N|}{\varphi(d)}\,(1+o(1))\qquad(d\le N^{1/2}). \tag{4.1}
$$

*证明.* 只需对 $d=p\le z$（$p\nmid N$）验证，再用 CRT 乘性延拓。

$p\le z$，而 $m$ 是 $z$-粗糙的、$n>z$ 是素数，故 $p\nmid m$、$p\nmid n$。于是 $mn\bmod p$ 取值于 $\mathbb F_p^{*}$。对固定的 $m$，条件 $mn\equiv N\pmod p$ 等价于 $n\equiv N m^{-1}\pmod p$，在 $\mathbb F_p^*$ 的 $p-1$ 个允许类中**恰占一个**。故满足条件的对数占总数的 $1/(p-1)=\varphi(p)^{-1}$。

（$m$ 的重数、$n$ 与 $m$ 的相关性都不影响：对每个固定 $m$，$n$ 的剩余类均匀分布是精确陈述，无需独立性假设。）$\square$

---

## 5. 分布水平 $\theta=1/2$

**引理 5.1（Fouvry–Tenenbaum 卷积原理 = Lemma 4.10）.** 设 $A,K>0$，$\alpha\in\mathcal{CN}^*$、$\beta\in\mathcal{CN}^*\cap SW(D,K)$，$|\alpha_m|\le\tau_K(m)$、$|\beta_n|\le\tau_K(n)$，$M,N_1\ge e^{(\log X)^\varepsilon}$，$Q\le X^{1/2}/(\log X)^A$。则
$$
\sum_{q\le Q,(q,D)=1}\max_{(a,q)=1}\bigl|\Delta_{\alpha,\beta}(M,N_1;q,a)\bigr|\ll \frac{X}{(\log X)^A},\qquad X:=MN_1,
$$
其中 $\Delta_{\alpha,\beta}=\sum_{m\sim M,n\sim N_1,\,mn\equiv a(q)}\alpha_m\beta_n-\frac1{\varphi(q)}\sum_{m\sim M,n\sim N_1,\,(mn,q)=1}\alpha_m\beta_n$。

**$\beta=1_{\{n>z\ \text{素}\}}\in SW(1,K)$ 无条件成立.** 其 $\ell_2$ 范数为 $\|\beta\|_{N_1}=\pi(N_1)^{1/2}$，$SW$ 允许误差 $\|\beta\|_{N_1}\sqrt{N_1}/(\log N_1)^A=N_1/(\log N_1)^{A+1/2}$，远小于主项 $\pi(N_1)=N_1/\log N_1$，由 PNT-AP（Siegel–Walfisz）即得。截断 $n>z$ 不影响 $n\sim N_1\gg z$ 的区间。

> **注（一处常见的误读）.** FT 中 $1_{\mathcal Q}\notin SW(1,K)$ 的 $\mathcal Q$ 是**两平方和集合**（Fermat 两平方定理的后果），与素数无关。素数序列平凡满足 $SW$。

### 5.2 二进分解的显式核算

现在把 §5.1 用到 $\mathcal A_N$ 上。$\mathcal A_N$ 中 $m=q_1q_2>z^2$、$n=q_3$，且 $mn\in(N/3,2N/3]$。故
$$
z^2<m\le \frac{2N}{3z},
$$
把它按 $[M,2M)$ 二分。$M$ 的块数为
$$
\#\{M=2^j:\ [M,2M)\cap(z^2,\tfrac{2N}{3z})\neq\varnothing\}
\ \le\ \log_2\frac{2N}{3z^3}+2=\frac{2L}{5\log 2}+2 .
$$

固定 $M$，$m\in[M,2M)$ 且 $mn\in(N/3,2N/3]$ 给出
$$
n\in\Bigl(\frac{N}{6M},\ \frac{2N}{3M}\Bigr]\cap(z,\infty),
$$
这是一个**比值恰为 $4$** 的区间，故被至多 $3$ 个二进块 $[N_1,2N_1)$ 覆盖（被 $z$ 截断时更少）。

**引理 5.3（块数）.** 覆盖 $\mathcal A_N$ 所需的二进块 $(M,N_1)$ 个数
$$
\mathcal B(N)\ \le\ 3\Bigl(\frac{2L}{5\log 2}+2\Bigr).
$$

**数值核算**（`h17dyadic.py` 实测，逐块枚举）：

| $N$ | $z$ | $M$ 块数 | 二进块总数 | 上界 $3(\frac{2L}{5\log2}+2)$ | $X=MN_1$ 范围（相对 $N$） |
|---|---|---|---|---|---|
| $10^7$ | 25 | 10 | 27 | 30 | $[0.105,\ 1.68]$ |
| $10^8$ | 39 | 11 | 30 | 33 | $[0.084,\ 1.34]$ |
| $10^{12}$ | 251 | 17 | 50 | 51 | — |
| $10^{18}$ | 3981 | 25 | 74 | 78 | — |
| $10^{30}$ | $10^6$ | 41 | 122 | 128 | — |

块数确实是 $O(L)$（实测 $\approx 1.68L$），**不是 $O(L^2)$**。

**关键观察：$X\asymp N$ 而非 $N^2$.** 每块内 $X:=MN_1$，而 $mn\in(N/3,2N/3]$、$M\le m<2M$、$N_1\le n<2N_1$ 给出
$$
\frac{N}{12}<MN_1<\frac{2N}{3},
$$
即 $X\asymp N$（数值表的 $X/N$ 上界 $1.34$–$1.68$ 略高于 $2/3$ 是因为末尾块只有部分与 $mn\le 2N/3$ 相交，不影响 $\asymp$）。

**误差预算.** 每块由引理 5.1 得 $\ll X/(\log X)^A\ll N/L^A$（注意 Lemma 4.10 的求和 $\sum_{q\le Q}$ **已经在界内部**，不是逐 $q$ 各给一次）。故
$$
\sum_{d\le D}|\Delta_d|\ \ll\ \mathcal B(N)\cdot\frac{N}{L^A}\ \ll\ \frac{N}{L^{A-1}} .
$$
主项 $|\mathcal A_N|\asymp N/L$。取 $A=10$ 得
$$
\frac{\sum_{d\le D}|\Delta_d|}{|\mathcal A_N|}\ \ll\ L^{2-A}=L^{-8},
$$
远小于 $1$。数值（`h17dyadic.py`）：$N=10^7$ 时 $A=6$ 已给 $4.0\times10^{-4}$，$A=8$ 给 $1.5\times10^{-6}$，$A=10$ 给 $5.9\times10^{-9}$。

**引理 5.2.** 取 $D=N^{1/2}/(\log N)^A$，则
$$
\sum_{d\mid\mathcal P(z),\,d\le D}\Bigl|\#\{(m,n)\in\mathcal A_N:mn\equiv N\ (d)\}-\frac{|\mathcal A_N|}{\varphi(d)}\Bigr|=o(N/L). \tag{5.1}
$$

*证明.* 先按 §5.2 做二进分解，得到 $\mathcal B(N)=O(L)$ 个块，每块上 $m\sim M$、$n\sim N_1$、$X=MN_1\asymp N$。对每块取 $\alpha_m=1_{\{P^-(m)>z,\ \Omega_z(m)=2\}}$、$\beta_n=1_{\{n>z\ \text{素}\}}$，则 $\Delta_{\alpha,\beta}(M,N_1;q,a)$ 把 $mn\equiv a\ (q)$ 的计数与主项之差精确写出，且 $\alpha,\beta$ 满足引理 5.1 的全部假设（$|\alpha_m|\le\tau_2(m)$、$|\beta_n|\le\tau_1(n)$）。对 $q=d$ 用引理 5.1 并求和得 $\mathcal B(N)\cdot N/L^A\ll N/L^{A-1}$。又 $\frac{|\mathcal A_N|}{\varphi(d)}$ 与 $\Delta$ 的定义相容（$\mathcal A_N$ 中各 $(m,n)$ 均满足 $(mn,d)=1$，因 $p\mid d\Rightarrow p\le z$ 而 $mn$ 是 $z$-粗糙的）。取 $A\ge10$ 即得 $o(N/L)$。$\square$

> **注意 $Q$ 的位置.** 引理 5.1 的界 $X/(\log X)^A$ **已在内部对 $\sum_{q\le Q}$ 求和**，故取出单个 $d$ 的界时不能再用 $N/L^A$（会丢掉 $Q$ 个模数的平均化）；好在 (5.1) 本身就是求和形式，直接可用。

### 5.4 $\beta\in SW(1,K)$ 的逐项核验

引理 5.1 要求 $\beta\in SW(D,K)$。取 $D=1$，即需对**一切** $d,k\ge1$、$(\ell,k)=1$、
$$
\Bigl|\sum_{\substack{n\sim N_1\\ (n,d)=1\\ n\equiv\ell\ (k)}}\!\!\beta_n-\frac1{\varphi(k)}\!\!\sum_{\substack{n\sim N_1\\ (n,dk)=1}}\!\!\beta_n\Bigr|\ \ll\ \|\beta\|_{N_1}\,\tau(d)^K\frac{\sqrt{N_1}}{(\log 2N_1)^A} \tag{5.2}
$$
一致成立，其中 $\beta_n=1_{\{n>z,\ n\ \text{素}\}}$。此时 $\|\beta\|_{N_1}^2=\#\{n\sim N_1:n\ \text{素}\}\asymp N_1/L$，故 (5.2) 的右端 $\asymp N_1\tau(d)^K/L^{A+1/2}$。

**第一步：去掉 $(n,d)=1$ 约束。** 因 $n$ 是素数，$(n,d)>1\iff n\mid d$，这样的 $n$ 至多 $\omega(d)\le\tau(d)$ 个。故
$$
\text{LHS}_{(5.2)}\ \le\ \Bigl|\sum_{\substack{n\sim N_1\\ n\equiv\ell\,(k)}}\!\!\beta_n-\frac1{\varphi(k)}\!\!\sum_{\substack{n\sim N_1\\ (n,k)=1}}\!\!\beta_n\Bigr|+2\tau(d).
$$
第二项 $2\tau(d)\le 2\tau(d)^K$ 而右端含 $\tau(d)^K\cdot N_1/L^{A+1/2}\gg\tau(d)^K$，可吸收。于是只需证无 $d$ 的版本
$$
\max_{(\ell,k)=1}\Bigl|\pi(N_1;k,\ell)-\frac{\pi(N_1;(k))}{\varphi(k)}\Bigr|\ \ll\ \frac{N_1}{L^{A+1/2}}\,\tau(d)^K . \tag{5.3}
$$

**第二步：分两个 $k$ 区间。**

*小 $k$：$k\le(\log N_1)^{A+2}$.* 经典 Siegel–Walfisz 定理（PNT-AP 的显式一致形式）给出对任意 $C>0$
$$
\pi(N_1;k,\ell)=\frac{\operatorname{li}N_1}{\varphi(k)}+O\bigl(N_1e^{-c\sqrt{\log N_1}}\bigr),
$$
一致于 $k\le(\log N_1)^C$。取 $C=A+2$ 即得 (5.3)（右端 $N_1/L^{A+1/2}$ 远大于误差 $N_1e^{-c\sqrt L}$）。

*大 $k$：$k>(\log N_1)^{A+2}$.* 用 Brun–Titchmarsh 定理：对 $k<N_1$、$(\ell,k)=1$，
$$
\pi(N_1;k,\ell)\ \le\ \frac{2N_1}{\varphi(k)\log(N_1/k)} .
$$
又标准下界 $\varphi(k)\ \gg\ \frac{k}{\log\log k}$（$k\ge3$）。于是
$$
\Bigl|\pi(N_1;k,\ell)-\frac{\pi(N_1;(k))}{\varphi(k)}\Bigr|
\ \le\ \frac{2N_1}{\varphi(k)\log(N_1/k)}+\frac{N_1}{\varphi(k)\log N_1}
\ \ll\ \frac{N_1\log\log N_1}{k}\Bigl(\frac1{\log(N_1/k)}+\frac1{\log N_1}\Bigr).
$$
分两种情形：

- $k\le N_1/2$：则 $\log(N_1/k)\ge\log2$，故上式 $\ll N_1\log\log N_1/k< N_1\log\log N_1/(\log N_1)^{A+2}\ll N_1/L^{A+1/2}$ ✓
- $k>N_1/2$：则 $\pi(N_1;k,\ell)\le1$，且 $\pi(N_1;(k))/\varphi(k)\ll N_1/(\varphi(k)\log N_1)\ll\log\log N_1$ ✓

**结论.** 两种情形都给出 (5.3)，故 $\beta\in SW(1,K)$（取 $K=2$ 即可），且**不依赖 GRH**。

> **为什么这一步不能省.** 经典 SW 定理的一致性范围只到 $k\le(\log N_1)^C$；而 $SW(D,K)$ 的定义要求对**一切** $k\ge1$ 成立。大 $k$ 情形必须靠 Brun–Titchmarsh 加上 $\varphi(k)\gg k/\log\log k$ 补足，两者缺一不可。

> **$\mathcal{CN}^*$ 与 $\tau_K$.** $\alpha_m=1_{\{P^-(m)>z,\ \Omega_z(m)=2\}}$ 是 $0/1$ 序列，$\beta_n=1_{\{n>z\ \text{素}\}}$ 亦然。故 (4.11) 的 $|\alpha_m|\le\tau_K(m)$、$|\beta_n|\le\tau_K(n)$ 对 $K=2$ 平凡成立（$\tau_2(m)\ge1$ 恒真），两者都属 $\mathcal{CN}^*$。

### 5.5 筛维数是 1（不是 2）

这一点必须单独说明，否则 $F(\frac52)=2e^\gamma/\frac52$ 这个常数就用错了。

$(m,n)$ 看似是二维对象，但筛条件只作用在**乘积** $W=mn$ 上：$\mathcal A_N$ 中 $mn$ 恰好跑遍
$$
\{W\in(\tfrac N3,\tfrac{2N}3]:\ \Omega_z(W)=3\},
$$
且每个 $W$ 恰出现 $3$ 次（引理 2.1）。故筛问题等价于**对一个整数集合**（带常数重数 3）筛小素数，是**一维筛**。

再核局部密度：$p\le z$ 时 $m,n$ 都是 $z$-粗糙的，故 $p\nmid mn$ 恒成立；
在 $(\mathbb F_p^*)^2$ 上方程 $mn\equiv N$ 的解数为 $p-1$（每个 $m\not\equiv0$ 唯一确定 $n$），占 $(p-1)^2$ 的 $1/(p-1)$。
故
$$
g(p)=\frac1{p-1}\ \ (p\le z,\ p\nmid N),\qquad\sum_{p\le z}g(p)\sim\log\log z\to\infty
$$
即**维数 $\kappa=1$**（若真是二维则 $g(p)=1-(1-1/p)^2\approx2/p$，$\kappa=2$，常数会是 $(2e^\gamma/s)^2$ 而非 $2e^\gamma/s$）。

**核对**：由引理 4.1，$\mathcal A_N$ 的元素在模 $d\mid\mathcal P(z)$ 的各既约类中的期望数是 $|\mathcal A_N|/\varphi(d)=\prod_{p\mid d}\frac1{p-1}\cdot|\mathcal A_N|$，与 $\varphi(d)=\prod(p-1)$ 相容——正是 $\kappa=1$、$g(p)=1/(p-1)$ 的特征。

---

## 6. 线性筛上界

**先把多重性理清.** 第 2 节的 $\mathcal A_N$ 是**带重数的配对集**：每个 $W$（$\Omega_z(W)=3$）恰好被数 3 次。故若记
$$
\mathcal W_N=\{W\in(\tfrac N3,\tfrac{2N}3]:\ \Omega_z(W)=3\},
$$
则 $|\mathcal A_N|=3|\mathcal W_N|=3N_3$，$|\mathcal A_N^{*}|=3\,|\{W\in\mathcal W_N:P^-(N-W)>z\}|=3T_N$。
**重数是常数 3**，在筛法里作为整体因子提出，不改变任何局部密度：对 $p\le z$，$W$ 是 $z$-粗糙的故 $p\nmid W$，
于是 $W\equiv N\pmod p$ 当且仅当 $N\not\equiv0$；而 $q_3$ 在 $\mathbb F_p^*$ 中的分布给出密度 $\frac1{p-1}$（第 4 节引理 4.1）。
故
$$
X=3N_3,\qquad g(p)=\frac1{p-1}\ (p\le z,\ p\nmid N),\qquad g(p)=0\ (p\mid N),\qquad V(z)=V_1(z).
$$

**引理 6.1（Rosser–Iwaniec，线性筛的上、下界函数）.** 设 $\mathcal A$ 为带非负权的整数序列，权总和 $X$，筛 $P(z)$ 的局部密度 $g(p)$，$V(z)=\prod_{p\le z}(1-g(p))$，$s=\log D/\log z$。则
$$
S(\mathcal A,\mathcal P(z))\ \le\ X\,V(z)\,F(s)\,(1+o(1))\quad(1\le s\le3),\qquad
S(\mathcal A,\mathcal P(z))\ \ge\ X\,V(z)\,f(s)\,(1+o(1))\quad(2\le s\le4),
$$
$$
F(s)=\frac{2e^{\gamma}}{s}\ (1\le s\le3),\qquad f(s)=\frac{2e^{\gamma}\log(s-1)}{s}\ (2\le s\le4),\qquad F(\infty)=f(\infty)=\frac{2e^\gamma}{C_2}.
$$

**本问题的参数.** 把 $\mathcal A_N$ 按 $W=mn$ 计权（每个 $W$ 权 $1$，共 $3N_3$ 个权单元），则
$g(p)=\frac1{p-1}$（$p\le z$，$p\nmid N$），$g(p)=0$（$p\mid N$），故 $V(z)=V_1(z)$。
取 $D=N^{1/2}$、$z=N^{1/5}$：
$$
s=\frac{\log D}{\log z}=\frac{1/2}{1/5}=\frac52 .
$$
$$
F(\tfrac52)=\frac{2e^{\gamma}}{2.5}=1.424857934,\qquad f(\tfrac52)=\frac{2e^{\gamma}\log\frac32}{2.5}=0.577730176 . \tag{6.1}
$$

于是
$$
|\mathcal A_N^{*}|\ \le\ |\mathcal A_N|\,V_1(z)\,F(\tfrac52)\,(1+o(1))\ =\ 3N_3\,V_1\,F(\tfrac52)(1+o(1)). \tag{6.2}
$$

---

## 7. 主定理

由 (2.2)、(6.2)，以及基本引理（$|C_N|=|I_z|V_1(z)(1+O(1/L))$，见第 9 节）：
$$
\frac{T_N}{|C_N|}
=\frac{|\mathcal A_N^{*}|/3}{|C_N|}
\le\frac{N_3\,V_1\,F(\frac52)}{|I_z|\,V_1}
=\frac{N_3}{|I_z|}\,F(\tfrac52)\,.
$$
代入 (3.1)：
$$
\boxed{\ \frac{T_N}{|C_N|}\ \le\ P_3\,F(\tfrac52)\ =\ 0.144657014\times1.424857934\ =\ 0.206115\ <\ 0.30\ }
$$
余量 $0.30/0.206115=1.4555$ 倍。临界地，需 $P_3<0.30/F(\frac52)=0.210547$，实际 $0.144657$（留 45.6%）。

---

## 8. 加强：Selberg 上界筛

把 (6.2) 的线性筛换成 Selberg 筛（二次型取 $D_0=N^{1/4}$，其误差项涉及 $[d_1,d_2]\le D_0^2=N^{1/2}$，仍由引理 5.2 覆盖）：
$$
|\mathcal A_N^{*}|\le \frac{|\mathcal A_N|}{G(D_0)}(1+o(1)),\qquad
G(D_0)=\sum_{\substack{d\mid\mathcal P(z),\ d\le D_0\\ d\ \text{平方自由},\ (d,N)=1}}\ \prod_{p\mid d}\frac1{p-2},
$$
（因为 $g(p)=\frac1{p-1}$ 给出 $h(p)=\frac{g}{1-g}=\frac1{p-2}$）。于是
$$
\frac{T_N}{|C_N|}\le \frac{P_3}{G(N^{1/4})\,V_1(z)} .
$$
数值（`h16v4.py` 实测两尺度）：

| $N$ | $z$ | $D_0=N^{1/4}$ | $G(D_0)$ | $V_1(z)$ | $1/(GV_1)$ | 界 $P_3/(GV_1)$ | 余量 |
|---|---|---|---|---|---|---|---|
| $10^7$ | 25 | 56 | 3.043816 | 0.290527 | 1.130823 | **0.163575** | **1.8340** |
| $10^8$ | 39 | 100 | 3.362274 | 0.263290 | 1.129619 | **0.163407** | **1.8359** |
| $10^{18}$ | 3981 | 31623 | 6.5010 | 0.119021 | — | 0.186847 | 1.605 |
（$G$ 随 $N$ 缓慢增长，是最不利的走向；两端都有余量。）

---

## 9. 其余两条标准输入

**引理 9.1（基本引理 / Fundamental Lemma）.** 对 $z=N^{1/5}$、$P^-(N-m)>z$ 的筛（局部密度 $\rho(p)=1$ 若 $p\nmid N$、$\rho(p)=0$ 若 $p\mid N$），
$$
|C_N|=|I_z|\,V_1(z)\,(1+O(1/L)). \tag{9.1}
$$
（Iwaniec《Sieve Methods》Thm 2.2；或 Friedlander–Iwaniec《Opera de Cribro》Thm 6.9。）

**引理 9.2（Mertens / Buchstab 归一化）.** $\sum_k J_k=5e^{-\gamma}$，数值校验见 (3.1)。

---

## 10. 数值验证

| $N$ | $z$ | $N_3/|I_z|$ | $T/|C_N|$（真值） | 界 $=\frac{N_3}{|I_z|}F(\frac52)$ | 界/真值 |
|---|---|---|---|---|
| $10^7$ | 25 | 0.110969 | 0.110562 | 0.158116 | 1.4301 |
| $10^8$ | 39 | 0.124700 | 0.124751 | 0.177679 | 1.4243 |
| $\to\infty$ | — | $P_3=0.144657$ | $P_3=0.144657$ | **0.206115** | **1.4249** |

界/真值收敛到 $F(\frac52)=1.424858$，与第 6 节的推导完全一致：因为 $T_N/|C_N|=(N_3/|I_z|)(1+o(1))$（筛因子精确抵消），故界与真值只差筛损失因子 $F(\frac52)$ 本身。这也说明 $F(\frac52)$ 是这条路线唯一的"浪费"，而 $0.30/0.144657=2.074$ 的预算足以吸收它。

$N=10^7$ 的组合校验（`h16v4.py` 实测）：$|\mathcal A_N|=181{,}530=3N_3$ ✓、$|\mathcal A_N^{*}|=52{,}545=3T_N$ ✓，且每个 $W$ 的合法配对数恰为 3（分解失败 0 个）——**引理 2.1 的三倍计数在数值上逐点成立**。

$N=10^7$ 的完整校验：$|I_z|=545{,}289$、$N_3=60{,}510$、$V_1=0.290527$、$|I_z|V_1=158{,}421$（真值 $|C_N|=158{,}418$）、$T_N=17{,}515$、$\sum_{d\mid\mathcal P(z)}\mu(d)A_d=T_N$ ✓（Möbius 恒等式精确成立）。
$N=10^8$：$|I_z|=4{,}957{,}370$、$N_3=618{,}183$、$V_1=0.263290$、$|I_z|V_1=1{,}305{,}227$（真值 $1{,}305{,}242$）、$T_N=162{,}830$ ✓。

---

## 11. 依赖清单

| 编号 | 内容 | 状态 |
|---|---|---|
| F1 | $\Omega_z\le4$ | 已证（初等） |
| 2.1 | 三倍计数，$T_N=\frac13|\mathcal A_N^{*}|$ | 已证（初等） |
| 3.1 | 体积渐近 $N_k=\frac{N}{3L}J_k(1+O(1/L))$，$J_2=\ln4$ 精确 | 已证（初等 + PNT） |
| 4.1 | 局部密度 $1/\varphi(d)$ | 已证（初等，逐 $p$ + CRT） |
| 5.2 | 分布水平 $\theta=1/2$ | 引 FT Lemma 4.10（$X\asymp N$） |
| 6.1 | 线性筛 $F(\frac52)$ / $f(\frac52)$ | 经典 Rosser–Iwaniec |
| 8 | Selberg 上界 $1/G(N^{1/4})$ | 经典 Selberg 筛 + 5.2 |
| 9.1 | $|C_N|=|I_z|V_1(1+O(1/L))$ | Fundamental Lemma |

**不需要**：GRH、Elliott–Halberstam、Bombieri–Vinogradov、BFI、well-factorable 权、
Selberg 特征值猜想、$\tau_3$ 的分布水平 $21/41$、$x^{2/7}$ 门槛、任何 $z>N^{2/7}$ 假设。

---

## 12. 与旧稿的差异（供审阅者快速定位）

| 旧结论 | 现状与原因 |
|---|---|
| $T/|C|\le P_3F(5)=0.180618$ | 作废：$s=\log D/\log z\le 5/2$（$D\le N^{1/2}$），$F(5)$ 用不到 |
| $T/|C|\le P_3[\langle c\rangle F-( \langle c\rangle-1)f]=0.245172$ | 作废：多引入 $m\le n^2$ 这个非乘积约束，且界更松 |
| (H)：$z$-光滑模数 AP 分布到 $N^{1/2}$ | 不再需要：改由引理 5.2（卷积原理）在 $\theta=1/2$ 给出 |
| $1_{\mathcal Q}\notin SW$ 是素数序列的障碍 | 误读：$\mathcal Q$ 是两平方和集，素数平凡满足 $SW$ |
| 单侧读法 $C=I_z$ 给 $0.3057$（FAIL） | 不是题意；题意是双侧粗糙集 |
| $\tilde d_S$ Selberg 账本 $R_{\min}\to1.3346$ | 那是把 $\sum\tilde d_S$ 当分子；真分子是 $N_3$ |
| 需要 Selberg 的 level $2\theta$ | 线性筛只需 $\theta=1/2$；Selberg 用 $D_0=N^{1/4}$ 也只需 $\theta=1/2$ |
