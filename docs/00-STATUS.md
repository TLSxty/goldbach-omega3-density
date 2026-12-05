# 当前状态（2026-12-04）

## 一句话

`T_N ≤ 0.30|C_N|` 的证明已完成，写在 `24-PROOF-final-v4.md`，**无条件**——只依赖
已发表的定理（Fouvry–Tenenbaum 引理 4.10、Siegel–Walsz、Brun–Titchmarsh、Rosser–Iwaniec
线性筛），不假设 GRH / ELLIOTT–HALBERSTAM / Bombieri–Vinogradov / BFI / Selberg 特征值猜想。

```math
\#\lbrace m\in C_N:\Omega(N-m)=3\rbrace\ \le\ 0.206248\thinspace|C_N|\thinspace(1+o(1))\ \lt \ 0.30\thinspace|C_N|
```

余量 $0.30/0.206248 = 1.454561$ 倍。

> 本文件在 2026-12-03 曾写「已归约到一条研究级缺口 (H)，(H) 本身未证」。
> **那个说法已经过时**：缺口 (H) 由 Fouvry–Tenenbaum 引理 4.10 补齐（见 `24` §5）。
> 保留这段说明是为了让读过旧版的人一眼看到改了什么。

---

## 1. 证明链（四步）

记号：$L=\log N$，$X=2N/3$，$z=\lfloor N^{1/5}\rfloor$，
$I_z=\lbrace m\in(N/3,2N/3]:P^-(m)\gt z\rbrace$，$C_N=\lbrace m\in I_z:P^-(N-m)\gt z\rbrace$，
$`T_N=\#\lbrace m\in C_N:\Omega(N-m)=3\rbrace`$，$`N_3=\#\lbrace m\in I_z:\Omega_z(m)=3\rbrace`$。

1. **对合** $m\mapsto N-m$ 把 $(N/3,2N/3]$ 映到自身，故分子分母都只看 $m\in I_z$，
   补数条件只出现在筛里。
2. **三倍计数**：$\mathcal A_N=\lbrace(m,n):n\gt z\text{ 素},P^-(m)\gt z,\Omega_z(m)=2,mn\in(N/3,2N/3]\rbrace$，
   映射 $(m,n)\mapsto mn$ 的纤维大小等于 $W$ 的**互异**素因子个数 $\mu(W)\in\lbrace 1,2,3\rbrace$，故 $|\mathcal A_N|=3N_3-e(N)$、$|\mathcal A_N^{\ast}|=3T_N-e^{\ast}(N)$，其中缺陷项 $e(N)=O(N^{4/5})=o(N_3)$（实测 $N=10^7$ 时 $e=3{,}714$，占 $`2.05\%`$）。**只需 $|\mathcal A_N^{\ast}|\le3N_3$**，方向朝小，不影响结论。
3. **一维筛**：$|\mathcal A_N^{\ast}|\le |\mathcal A_N|V_1F(5/2)\le 3N_3V_1F(5/2)$（筛维数 $\kappa=1$，因为筛条件只看乘积）。
4. **分布水平 $\theta=1/2$**：由 Fouvry–Tenenbaum 引理 4.10，取 $Q\le X^{1/2}/(\log X)^A$。

合并得 $T_N/|C_N| \le P_3F(5/2)/(1-2\eta_0) \le 0.206248$。

---

## 2. 关键常数（全部严格）

| 量 | 值 | 出处 |
|---|---|---|
| $J_1$ | $1$ | 精确 |
| $J_2$ | $\ln 4 = 1.386294361119891$ | 精确 |
| $J_3$ | $[0.406091404617495,\ 0.406091862372616]$ | `27` 补篇 C |
| $J_4$ | $[0.014886335767236,\ 0.014886357687497]$ | `27` 补篇 C |
| $\sum_k J_k$ | $5\thinspace\omega(5)=2.807272341342284$ | 精确恒等式（`25` 引理 A.8，**修正**：旧版误作 $5e^{-\gamma}$） |
| $P_3=J_3/\sum J_k$ | $[0.144656919795,\ 0.144657107572]$ | |
| $F(5/2)$ | $(4/5)e^{\gamma}=1.424857934392158$ | Rosser–Iwaniec |
| $P_3F(5/2)$ | $[0.206115559934,\ 0.206115827491]$ | |
| $\eta_0$ | $e^{-5\log 5+O(1)} = 3.2\times10^{-4}$ | `24` 引理 9.1 |
| 最终界 | $0.206115827491/(1-2\times3.2\times10^{-4}) = 0.206248$ | |

临界阈值是 $P_3 \lt 0.210547$，实际 $P_3 \le 0.144657$。

---

## 3. 数值核验（$N=10^7,10^8$）

| $N$ | $\lVert I_z\rVert$ | $N_3$ | $\lVert C_N\rVert$ | $T_N$ | $T_N/\lVert C_N\rVert$ | $\lVert C_N\rVert/(\lVert I_z\rVert V_1)$ | $T_N/(N_3V_1)$ |
|---|---|---|---|---|---|---|---|
| $10^7$ | 545,289 | 60,510 | 158,418 | 17,515 | 0.110562 | 0.999979 | 0.996313 |
| $10^8$ | 4,957,370 | 618,183 | 1,305,242 | 162,830 | 0.124751 | 1.000011 | 1.000420 |

**筛因子精确抵消**——这是整个论证能成立的原因：分子分母共用同一个筛、同一个 $V_1$，
筛损失在比值里消掉，只剩 $3.2\times10^{-4}$ 的残余。没有这个抵消，$F(5/2)=1.4249$
的损失会把界推到 $0.30$ 以上。

---

## 4. 已被定量否决的路线

详见 `06-已否决路线清单.md` 与 `08-方法论与教训.md`。最要紧的四条：

| 路线 | 死因 |
|---|---|
| 下界筛替代渐近式 | $0.1446571\times1.424858/0.577730 = 0.356768 \gt 0.30$，**硬失败** |
| 用基本引理绕开分布水平 | 基本引理对 $\Omega_z=3$ 是盲的，给 $\lvert I_z\rvert F(s)/\phi(d)$，要的是 $P_3\lvert I_z\rvert /\phi(d)$，差 $1/P_3=6.9$ 倍 |
| 自建 $x^{1/5}$ 段分布定理 | Fouvry–Tenenbaum 的 $\tau_3$ 机器强制 $n_j \gt x^{2/7}=x^{0.2857}$，我们 $q_i\gt x^{0.2}$ 落在被排除侧 |
| 交换 $q_3$ 的 AP 与 $(q_1,q_2)$ 求和 | 可证界是真值 5,133 倍、预算 66 倍（`g92swap.py`） |

---

## 5. 已形式化 / 未形式化

完整清单见仓库根目录的 **`FORMALIZATION.md`**。摘要：

**已机器验证**（Lean 4.36.0 + Mathlib，零 `sorry`，公理只有 `propext / Classical.choice / Quot.sound`）：
- $\Omega\le 4$（`cardFactors_le_four_of_rough`）
- 筛密度 $g(p)=1/(p-1)$（`density_unitPairs`）
- **三倍计数的纤维界** $|\mathcal A_N|\le 3N_3$（`card_biUnion_fibre_le`，`P3/Triple.lean`）
- **主定理的算术内核** `density_bound`：由筛界 + 基本引理 + 体积渐近推出 $T\le(3/10)C$

**未形式化**：Fouvry–Tenenbaum 引理 4.10、Siegel–Walsz、Brun–Titchmarsh、
体积渐近的 $C_1=16$、线性筛带权形式、Selberg 加强、全部数值包围。

**所以：定理是纸面证明，不是机器验证的定理。** 机器验证的是中间那段算术不等式
（正是容易藏下一个因子 3 或一次漏乘 $1/(1-2\eta_0)$ 的地方）。

---

## 6. $N_0$ 显式化：定理为什么仍是 $N\to\infty$ 形式

主定理里有一个 $o(1)$。它只有三个来源，其中**两个已经显式**：

| 来源 | 状态 |
|---|---|
| 体积渐近（引理 3.1） | **已显式**：$C_1=16$，$\lvert\theta_k\rvert\le16/L$（`25` §A.8） |
| 基本引理残余 | **已显式**：$\eta_0=e^{-5\log5}=3.2\times10^{-4}$（引理 9.1） |
| 分布水平输入（引理 5.2 = Fouvry–Tenenbaum 引理 4.10） | **常数不可算** |

第三项卡住的不是「难算」，是**性质**：引理 4.10 追溯到底经过经典 Siegel–Walfisz 定理，
而 Siegel 零点存在与否原理上不可判定，所以任何经过 SW 的证明都不可能给出显式常数。

### 6.1 两处记账必须先修正

`24` §5.2 把筛法误差 $B(N)\cdot N/L^{A-1}$ 与 $|\mathcal A_N|\asymp N/L$ 相比，得相对误差 $L^{2-A}$。
正确的分母是**筛法主项** $X\cdot V(z)\cdot F(s)$，它含 $V_1(z)\asymp\kappa_1/L$，于是

```math
\varepsilon_{\rm sieve}=\frac{B(N)L^{2-A}}{J_3\kappa_1F(s)}\ \sim\ 0.640\thinspace L^{3-A},
```

**比 `24` 多一个 $L$**。对主定理没有影响（$A=10$ 时仍是 $o(1)$），只影响 $N_0$ 的数值。

第二处是体积渐近的 $16/L$（`25` §A.8，$|\theta_k|\le16/L$），算有限 $L$ 时必须计入：

```math
\text{bound}(L,A)=P_3F(s)\cdot\Bigl( 1+\frac{16}{L}\Bigr)\cdot\frac{1+\eta_0}{1-\eta_0},
```

$L=100$ 时它把 $0.206248$ 抬到 $0.239245$，$L=500$ 时抬到 $0.212846$。

### 6.2 门槛

$F(s)=2e^\gamma/s$ 单调递减，解 $P_3F(s)\cdot(1+\eta_0)/(1-\eta_0)=0.30$：

```math
s^{\ast}=1.718716032454,\qquad \theta^{\ast}=s^{\ast}/5=0.343743206491 ,
```

即只要分布水平做到 $D=N^{s/2}$ 且 $s\ge1.71872$，主定理就成立。

### 6.3 两条条件性路线，数字已经算出来

判据：$s=5/2-5A\log L/L$，$\varepsilon_{\rm sieve}\le0.30/\text{bound}-1$，且 SW 误差满足
$|\pi(y;q,a)-\mathrm{li}(y)/\phi(q)|\le\lVert\beta\rVert_y\sqrt y(\log y)^{-A}$。脚本 `scripts/h22n0.py`。

| 路线 | 最优 $A$ | $L_0$ | $N_0$ | 状态 |
|---|---:|---:|---:|---|
| **GRH** + Ernvall-Hytönen–Palojärvi Cor. 2 | 3.75 | 161.53 | $10^{70.15}$ | 条件性 |
| **无 Siegel 零点** + Khale Thm 1.1 | 3.50 | 86\,968.54 | $10^{37\thinspace 770}$ | 条件性（Khale 也不排除单个实零点） |

GRH 路线对 $C_1$ 敏感（$C_1:16\to2$ 使 $N_0$ 降到 $10^{54}$）；Khale 路线完全不敏感（$L$ 太大）。

### 6.4 六条现成路线全部落空

逐条代入的确切理由见 **`30-有效化的可行性.md`**。摘要：

| 路线 | 死因 |
|---|---|
| Liu 有效 BV | 误差是 $(\log\log x)^9(\log x)^{-2}$，**增长型**，无论 $N$ 多大都不收敛 |
| Akbary–Hambrook / Sedunova | 只跑 $\ell(d)\gt D_1$ 的模数，**把 Siegel 零点模数切掉而不是治好** |
| Johnston Thm 1.6 | (1.17) 要求 $r(d)$ 本身就是素数 AP 误差；我们的 $r(d)$ 是二重卷积 |
| Fouvry–Radziwiłł | 每个分支都要求 $N\ll M$：需 $p\ge71/72$、$83/90$、$529/630$、$\gt 45/46$，我们 $p\le4/5$ |
| Yang（level $5/8$） | 级别够，但要求 **well-factorable 权**，我们的 $\alpha,\beta$ 都不是 |
| BFI 本身（level $4/7$） | 同样只对 well-factorable 权成立 |

**no-go（对任何 $z$ 成立）**：固定 $m$ 块时 $n$ 的区间长度 $\asymp N/m$；在 $m$ 的上端 $m\asymp N/z$ 处长度 $\asymp z$，单序列 BV 只能触到模数 $\sqrt z$，故 $s=\log\sqrt z/\log z=\tfrac12\lt 1$，**与 $z$ 的取法无关**。而基本引理只在 $s\ge1$ 成立。所以卷积原理不是方便的工具，而是这条路线唯一可能的分布水平来源。详见 `30-有效化的可行性.md` §3。

### 6.5 四段拆解：其中三段已经打通

不去找现成的替换品，而是逐环节问「这一段到底能不能显式化」：

| 环节 | 状态 |
|---|---|
| **S1** 小模数 $d\le(\log N)^{A+2}$ | **打通**——用 Khale（arXiv:2210.06457）的显式 Vinogradov–Korobov 零自由区，代价 $L\ge5.09\times10^{5}$（$A=3.5$ 最优，偏保守的充分判据） |
| **S2** 大模数 $d\gt (\log N)^{A+2}$ | **本来就没病**——Brun–Titchmarsh + $\varphi(d)\gg d/\log\log d$ 都是初等显式的 |
| **S3** 至多一个例外模数 $k_1$ | **打通**——用 Johnston 的交替和扣掉，代价 $R(q_1)\le1.707\lt 2.075$（需对 3 的幂做有限验证） |
| **S4** dispersion 主体 | **未打通**——需要 BFI 1986 定理 6 的有效版本 |

### 6.6 结论

$\theta=1/2$ 这条路的完整状态是：**只要补上「有效版 BFI dispersion 定理」，
本证明就给出 $N_0=\exp(5.09\times10^{5})\approx10^{2.21\times10^{5}}$ 的显式版本**
（$A=3.5$、$L=5.09\times10^{5}$、$s=2.49839$、$\varepsilon_{\text{sieve}}\approx1.8\times10^{-3}$、
$\text{bound}\approx0.20640\lt 0.30$，余量 $1.4534$ 倍）。

瓶颈已经完全移到 (S4)：筛法侧在 $L\ge167$ 就合格，Vinogradov–Korobov 侧要 $L\ge5.09\times10^{5}$，
而 $N_0$ 由后者决定。

与前三条不同，这条缺口不是「查表 / 算常数」，而是「追踪一篇 Acta Mathematica 的证明里的常数」。
**但它不是「材料拿不到」**——查证结果如下：

| 材料 | 可获得性 |
|---|---|
| BFI 1986（Acta Math. 156） | Springer 付费墙；PDF 端点返回 259,043 字节 HTML 壳 |
| **BFI 的官方更正**（arXiv:1903.01371，2019，3 页） | **公开可下载**，明写 *"The corrections do not affect the statements of any of the theorems in the paper"* |
| BFI II（Math. Ann. 277） | **已下载**（GDZ，2,271,042 字节 / 35 页），纯扫描无文本层，需 OCR |
| BFI III（JAMS 2） | ams.org 返回 403；**本文不需要**（它才把 level 推到 4/7，本文只要 1/2） |

补丁的两处内容对本项目**都无害**：①Kloosterman 多重和的末项从 $D^2NRS^{-1}$ 削弱为 $D^2NR$，
但原作者注明 *"In most of our uses of this lemma we have $S=1$ so things remain as before"*，
而本文的用法正是 $S=1$（`24` 引理 5.1 的 $D=1$ 情形）；②分离变量论证改为按整体模数 $\delta q_0k$
处理，代价只有 $x^{\varepsilon}$。因此 (S4) 的剩余难点是：(S4-a) 把 dispersion 中间那步
对 $\beta$ 用 SW 的地方换成 §2–§4 的显式版本；(S4-b) 把 $(\log X)^{C}$ 型常数写成显式的
$B(A,K,\varepsilon)$。**这两条是工作量问题，不是可获得性问题。**

补一条**解析上的**确认，说明为什么现成品都不行：Fouvry–Radziwiłł 定理 1.1 的两项
在 $M=X^a$、$N=X^{1-a}$、$Q=X^\theta$ 下分别要求 $a\gt (19+33\theta)/36$（$\theta=1/2$ 时 $a\gt 71/72$）
与 $a\gt 29/14\gt 1$（恒不可能），而我们 $a=p\in(2/5,4/5)$。

全部推导与数值见 **`29-N0-路线图.md`**，路线判据见 **`30-有效化的可行性.md`**，
四段拆解与代价核算见 **`31-有效化-链条闭合.md`**。

---

## 7. 文件索引

| 文件 | 内容 |
|---|---|
| `24-PROOF-final-v4.md` | **主证明**（14 节 + 参考文献），权威 |
| `25-补篇A-体积渐近.md` | 引理 3.1 的严格化，$C_1=16$ 的六项误差追踪 |
| `26-补篇B-带权线性筛.md` | 带权线性筛（引理 6.1） |
| `27-补篇C-数值包围.md` | $J_3,J_4,P_3F(5/2)$ 的严格区间 |
| `29-N0-路线图.md` | $N_0$ 显式化：三处 $o(1)$、两处记账修正、两条条件性路线的数字 |
| `30-有效化的可行性.md` | 六条现成分布水平输入逐条代入为何全落空 + 单序列 BV 的 no-go |
| `31-有效化-链条闭合.md` | 四段拆解：S1/S2/S3 全部显式化，缺口收敛到 BFI dispersion 一条 |
| `FORMALIZATION.md`（仓库根） | 已形式化 / 未形式化对照 |
| `12-可检验命题-单文件自包含.md` | v3 时代的单文件陈述（**历史存档**，结论已被 `24` 取代） |
| `09-复现指南.md` | 环境、命令、预期输出 |
| `06` / `08` | 被否决路线、方法论教训 |

脚本在 `../scripts/`，数值输出在 `../data/`。
