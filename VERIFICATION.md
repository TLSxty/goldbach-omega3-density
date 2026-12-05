# ==== 本仓库核验状态 ====

> 一页纸：**已经机器验证了什么、已经数值验证了什么、还只是论证了什么。**
> 本文件只写结论与证据位置，不写推导。推导在 `PAPER.md` 与 `final/`。
> 每次提交前若改动了任一条目，必须同步更新 `CHANGELOG.md`。

---

## 1. 一句话

$`\#\lbrace m\in\mathcal C_N:\ \Omega(N-m)=3\rbrace\ \le\ 0.206248\lvert\mathcal C_N\rvert\ \lt\ 0.30\lvert\mathcal C_N\rvert`$，对一切充分大的偶数 $`N`$ 成立，**无条件**。

- 余量 $`1.454561`$（相对），绝对差 $`0.093752`$。
- 依赖 5 项外部定理，见 `PAPER.md` 附录与 `final/24-PROOF-定理与证明.md`。
- **没有 `N_0`**：$`N_0`$ 未显式给出（原因与三条补救路线见 `final/29`、`final/30`、`final/31`）。
- **未经任何人类审读**。

---

## 2. 三级核验状态

图例：**✅ 机器/数值验证** ｜ **📄 论证（人工可查，未机器化）** ｜ **⚠️ 外部输入（未验证，属引理）**

### 2.1 已机器验证（Lean 4.36.0 + Mathlib）

`lake env lean P3/Combined.lean` 退出码 0，**34 条** `#print axioms` **全部只含**
`propext`、`Classical.choice`、`Quot.sound`（`pow_length_le_prod` 更少，只需 `propext`），
**无 `sorry`、无自定义公理、无 `native_decide`、无 `partial`**（见 `FORMALIZATION.md`）。

**A 组 — 素因子与纤维（`P3/Basic.lean`、`P3/Triple.lean`）**

| # | 定理 | 覆盖的论文环节 |
|---|---|---|
| 1 | `pow_length_le_prod` | 乘积估计（唯一只用 `propext` 的） |
| 2 | `pow_cardFactors_le_of_rough` | $`(z+1)^{\Omega(m)}\le m`$ |
| 3 | `cardFactors_le_four_of_rough` | $`m\lt(z+1)^5`$ 且 $`z`$-rough $`\Rightarrow\Omega(m)\le4`$，即 $`J_5=0`$ 的组合影子 |
| 3a | `OmegaZ_eq_cardFactors_of_rough` | **§3.1 的那句「$`z`$-rough 时 $`\Omega_z(m)=\Omega(m)`$」**，对 Mathlib 的 `ArithmeticFunction.cardFactors` 验证 |
| 3b | `OmegaZ_le_cardFactors` | 一般地 $`\Omega_z(m)\le\Omega(m)`$（无 rough 要求） |
| 4 | `card_fibre_le` | §3 纤维界（三倍计数的核心不等式） |
| 5 | `card_fibre_le_three` | §3 $`a_W\le3`$ |
| 6 | `card_biUnion_fibre_le` | §3 并集界 $`=3N_3`$ |

**B 组 — 纤维的精确结构（`P3/Triple.lean`，本轮新增 6 条）**

这一组把 §3.2 的表格从「不等式」升级为「等式」：对 $`z`$-rough 的 $`W`$，
`fibre z W` 与「$`W`$ 的大于 $`z`$ 的相异素因子集合」**一一对应**（$`q\mapsto(W/q,q)`$）。

| # | 定理 | 内容 |
|---|---|---|
| 7 | `mem_fibre` *（助手，不受审计）* | 纤维成员展开式 |
| 8 | `isRoughL_of_dvd` *（助手，不受审计）* | $`z`$-rough 沿正除数传递 |
| 9 | `fibre_eq_image` | **$`\text{fibre}\,z\,W=(\text{大素因子集}).\text{image}\,(q\mapsto(W/q,q))`$** |
| 10 | `card_fibre_eq` | 纤维大小 = 大素因子个数 |
| 11 | `card_fibre_eq_primeFactors_card` | **$`\lvert\text{fibre}\,z\,W\rvert=\omega(W)`$** |
| 12 | `card_fibre_eq_three` / `_two` / `_one` | §3.2 三行：$`q_1q_2q_3\to3`$、$`q^2r\to2`$、$`q^3\to1`$ |
| 11a | `card_fibre_eq_omega` | **$`\lvert\text{fibre}\,z\,W\rvert=\omega(W)`$**（Mathlib 的 `ArithmeticFunction.cardDistinctFactors`），即 $`e(N)`$ 定义里的 $`3-\omega(W)`$ |

**B2 组 — 纤维的不交性与差额恒等式（`P3/Triple.lean`，本轮新增 4 条）**

这一组说明 (3.1) 里的 $`e(N)`$ **不是**「不同 $`W`$ 之间撞车」造成的误差，
而是每个 $`W`$ 自己的纤维不足 3 个元素的**局部缺陷之和**——这正是 $`e(N)=O(N^{4/5})`$ 的前提。

| # | 定理 | 内容 |
|---|---|---|
| 12a | `fibre_disjoint` | **$`W_1\neq W_2\Rightarrow\text{fibre}\,W_1\perp\text{fibre}\,W_2`$**：一对 $`(m,n)`$ 决定其乘积 $`W`$，故只属于一个纤维 |
| 12b | `card_biUnion_fibre` | **$`\lvert\bigcup\rvert=\sum\lvert\text{fibre}\rvert`$**：并集是不交并，`card_biUnion_le` 的不等号变等号 |
| 12c | `deficit_eq_sum` | **差额恒等式**：若各纤维 $`\le3`$，则 $`3\lvert S\rvert-\lvert\bigcup_W\text{fibre}\,W\rvert=\sum_W(3-\lvert\text{fibre}\,W\rvert)`$ |
| 12c' | `deficit_eq_sum_of_omega3` | 同一恒等式，但用 §3.3 实际可得的前提 $`\Omega_z(W)=3`$、$`W\neq0`$ 表述 |
| 12d | `deficit_mem` | 每个局部缺陷落在 $`\lbrace0,1,2,3\rbrace`$ |

**C 组 — 模 $`p`$ 单位对密度（`P3/Density.lean`）**

| # | 定理 | 内容 |
|---|---|---|
| 13 | `unitPairs_inj` | $`a\mapsto(a,a^{-1}c)`$ 单射 |
| 14 | `unitPairs_eq_image` | 单位对集合 = 该映射的像 |
| 15 | `card_units_zmod` | $`\lvert(\mathbb Z/p)^\times\rvert=p-1`$ |
| 16 | `card_unitPairs` | 单位对计数 $`=p-1`$ |
| 17 | `density_unitPairs` | 密度 $`=1/(p-1)`$，即 $`g(p)=1/(p-1)`$、$`\kappa=1`$ |

**D 组 — 常数链（`P3/Main.lean`，本轮新增 6 条）**

| # | 定理 | 内容 |
|---|---|---|
| 18 | `density_bound` | 主定理的算术核心：7 条假设 $`\Rightarrow T\le\frac3{10}C`$ |
| 19 | `slack_positive` | $`0.206248\lt0.3`$ |
| 20 | `eta0_eq` | $`\eta_0=5^{-5}=1/3125`$ |
| 21 | `p3f52_inflated_le` | **$`P_3F(\tfrac52)/(1-2\eta_0)\le0.206248`$，余量 $`3.26\times10^{-8}`$** |
| 22 | `p3f52_le_inflated_ceiling` | 等价的另一写法 |
| 23 | `eta0_lt_eps` | $`\eta_0\le0.312`$，即 $`o(1)`$ 被 31.2% 的余量吸收 |
| 24 | `final_constant_lt` | 端到端：$`0.206248/(1-2\eta_0)\lt3/10`$ |
| 25 | `p3f52_le_plain` | $`P_3F(\tfrac52)\le0.206248`$ — 把膨胀后的界归为紧界，因为 $`1-2\eta_0\le1`$ |
| 26 | `main_bound_concrete` | **端到端的定理形式**：假设里只剩四条解析输入与 $`\varepsilon\le0.312`$，再无 $`P_3`$/$`F`$/天花板符号 |

> 第 21 条值得单独说明：它把附录 C 里「$`P_3F(5/2)`$ 上界 × $`1/(1-2\eta_0)`$ 之后仍 $`<0.206248`$」
> 这一步变成一行 `norm_num`，而**余量只有 $`3.26\times10^{-8}`$**。也就是说，若把
> $`P_3F(5/2)`$ 先按六位小数向上取整再除以 $`1-2\eta_0`$，结论会**假**；除法必须在包围内部完成。
> 这正是论文为什么把天花板写在**膨胀后**的量上。

> 上表的 **34 条受审计定理**就是 `Combined.lean` 里 34 行 `#print axioms` 的全部；
> 差出的 5 条助手（`le_of_mem_primeFactorsList`、`mem_fibre`、
> `isRoughL_of_dvd`、`filter_primeFactors_of_rough`、`fibre_pairwiseDisjoint`）只在其他证明
> 内部使用，故不单独列入。

**没有形式化的**：$`J_k`$ 的积分定义、$`\Sigma_kJ_k=5\omega(5)`$、线性筛、Fouvry–Tenenbaum、Siegel–Walfisz、Brun–Titchmarsh、体积渐近 $`C_1=16`$、数值包围。

### 2.2 已数值验证（可一键复跑）

全部由 `python scripts/run_all.py --fast` 覆盖，输出在 `data/*.out`。

| 结论 | 脚本 | 实测值 | 状态 |
|---|---|---|---|
| `J₁ = 1`，`J₂ = ln 4 = 1.3862943611198906` | `chk_norm2.py` | 精确 | ✅ |
| `J₃(5) = 0.406091633495022238` | `chk_norm2.py` | 直接数值积分 | ✅ |
| `J₄(5) = 0.0148863467273707868` | `chk_norm2.py` | 直接数值积分 | ✅ |
| `J₅(5) ≈ 6.4×10⁻¹²⁶`，即 `J₅ = 0` | `chk_norm2.py` | 数值零 | ✅ |
| **`Σ_{k≤n} J_k(n) = n·ω(n)`** | `chk_norm2.py` | `n=3,4,5` 相对差 ≤ `1.8×10⁻³¹` | ✅ |
| `J₃ ∈ [0.40608934, 0.40609392]`（真区间算术） | `h20rigor5_iv.py` | 宽度 `4.6×10⁻⁶` | ✅ |
| `J₄ ∈ [0.01488579, 0.01488689]`（真区间算术） | `h20rigor5_iv.py` | 宽度 `1.1×10⁻⁶` | ✅ |
| `5ω(5) = 2.8072723413422836` 落在 `ΣJ_k` 区间内 | `h20rigor5_iv.py` | `True` | ✅ |
| `P₃F(5/2) ≤ 0.2061171`（最宽的那条区间） | `h20rigor5_iv.py` | 余量 `1.45548` | ✅ |
| `P₃F(5/2) ≤ 0.2061158`（最紧的那条区间） | `h20rigor3.py` | 余量 `1.45549` | ✅ |
| `h₃` 在 `[0, 2/5]` 严格递减 | `h20rigor4.py` | 4×10⁵ 点，违反 0 个；且 `\|N'D\| ≥ 0.8 > N\|D'\| ≤ 0.0811` | ✅ |
| `G = φ₁φ₂` 单峰，峰在 `s* = 1/10` | `h20rigor4.py` | 两段违反 0 个；`G'(1/10) = -8.0×10⁻⁵¹` | ✅ |
| `N=10⁷`：`\|I_z\|=545289`、`N₃=60510`、`\|C_N\|=158418`、`T_N=17515`、`T/\|C_N\|=0.110562` | `h16v4.py 7` | 与 `final/00-STATUS.md` 逐位一致 | ✅ |
| `e(10⁷) = 3714`（3700 个 `q²r` + 7 个 `q³`） | `h16v4.py 7` | `3N₃ - \|𝒜_N\| = 181530 - 177816 = 3714` | ✅ |
| `N=10⁸`：`\|I_z\|=4957370`、`N₃=618183`、`\|C_N\|=1305242`、`T_N=162830`、`T/\|C_N\|=0.124751` | `h16v4.py 8` | 与文档一致 | ✅ |
| `e(10⁸) = 20619`（20593 个 `q²r`） | `h16v4.py 8` | 一致性通过 | ✅ |
| `Σ_d μ(d)A_d = T_N`（Möbius 恒等式） | `h8ledger.py 7` | `17515 = 17515` | ✅ |
| `θ` 从 0.2 到 1.0 十档，`θ=1/2` 那档 `S(D) = 0.2876` 已在平台区 | `h8ledger.py 7` | 十档全部 PASS | ✅ |
| `\|I_z\|/(LEN·V_m) = 0.999991`、`\|C_N\|/(\|I_z\|V₁) = 0.999979`（`10⁷`） | `h16v4.py 7` | 基本引理的数值旁证 | ✅ |
| 同上（`10⁸`）：`1.000001`、`1.000011` | `h16v4.py 8` | 同上 | ✅ |
| 体积渐近的常数 `C₁ = 16` 对实测 `c_k` 成立 | `h21C1.py` | `max\|c_k\| = 9.144 < 16` | ✅ |
| `B(N) = O(L)`，实测 `10⁷` 下 27 个二进块 vs 理论 `0.4L/ln2 = 9.3` | `h17dyadic.py` | 比值常数，`A≥6` 时 `o(1)` | ✅ |
| 三种筛方案的数值对照 | `h15verify.py` | 见 `data/h15verify.out` | ✅ |
| `N₀` 的三条路线数字 | `h22n0.py` | GRH `10^70.15`、VK `10^37770` | ✅（数字，非定理） |
| `θ_min(n)` 表中 `n* = 4.2132612825`、`θ_min = 0.2373458309` | `h23nstar.py` | 与 `final/30` 一致 | ✅ |

### 2.3 只有论证（人工可查，未机器化）

| 环节 | 位置 | 为什么难机器化 |
|---|---|---|
| §3 三倍计数（从定义到 $`\lvert\mathcal A_N\rvert\le3N_3`$） | `PAPER.md` §3 | 纤维界已形式化，但整链未接上（缺「对合」的形式化） |
| §4 对合、分子分母同一筛 | `PAPER.md` §4 | 非算术构造，需大量集合论包装 |
| §5.2 归一化 $`\Sigma_kJ_k=5\omega(5)`$ | `PAPER.md` §5.2 | 已数值验证（2.2），解析证明未形式化 |
| §6.2–§6.4 线性筛 + 基本引理 | `PAPER.md` §6 | Mathlib 无任何筛法 |
| §7 分布水平 $`\theta=1/2`$ | `PAPER.md` §7 | Mathlib 无分布定理 |

### 2.4 外部输入（⚠️ 属引理，本仓库不验证）

1. **Fouvry–Tenenbaum 卷积原理**（Lemma 4.10, *Trans. AMS* 375 (2022) 245–299）：原文只说 "a straightforward variation of [BFI 1986, Thm 0(b)]"，**原文未给证明**。
2. **Siegel–Walfisz**：常数不可计算（Siegel 零点）。
3. **Brun–Titchmarsh**。
4. $`\varphi(k)\gg k/\log\log k`$。
5. **Rosser–Iwaniec 线性筛**。

---

## 3. 复核入口（按性价比排序）

**最快的开始：**
```bash
python scripts/run_all.py --fast      # 全部快脚本，约 5 分钟，输出落到 data/
python scripts/run_all.py             # 加上 N=10^8 那一项，约 16 分钟
```

单跑：

| 顺序 | 做什么 | 实测耗时 | 收益 |
|---|---|---|---|
| 1 | `python scripts/h20rigor5_iv.py` | 39 s | 真区间算术下的常数链（最无可争议的一条） |
| 2 | `python scripts/h20rigor3.py` | 4 s | 单调性包围，最快给出 `P₃F(5/2)` 区间 |
| 3 | `python scripts/h20rigor4.py` | 19 s | 同上 + 浮点误差显式记账 |
| 4 | `python scripts/h16v4.py 7` | 14 s | `N=10⁷` 全枚举，验证 `e(N)` 与三倍计数 |
| 5 | `python scripts/chk_norm2.py` | 184 s | 归一化恒等式 `ΣJ_k = nω(n)`（k 维直接积分，最慢但最独立） |
| 6 | `python scripts/h8ledger.py 7` | 9 s | Möbius 恒等式 `Σ_d μ(d)A_d = T_N` |
| 7 | `python scripts/h15verify.py` / `h22n0.py` / `h23nstar.py` / `h17dyadic.py` / `h21C1.py` | 各 < 10 s | 其余数值断言 |
| 8 | `lake env lean P3/Combined.lean`（在 `work/lean` 下，需 `lake exe cache get`） | 首跑 665 s（含 Mathlib 装载）；有缓存后更快 | 39 个定理中受审计的 34 条 |
| 9 | 通读 `PAPER.md` §3、§7.3 | 数小时 | 唯二可能藏致命错误的段落 |

> 实测环境：Windows / Python 3（Anaconda）/ 单核串行 / Lean 4.36.0 + Mathlib。
> `python scripts/run_all.py --fast` → 12 个脚本全 exit 0，289 s；
> `lake env lean P3/Combined.lean` → exit 0，34 行 `#print axioms` 全部只含
> `propext, Classical.choice, Quot.sound`。**以上两组都在 2026-12-06 重跑确认过。**

---

## 4. 已知的、已修复的与仍开放的

- **已修复**：$`\Sigma_kJ_k`$ 的归一化（旧版误用 $`5e^{-\gamma}`$，见 `final/25` §A.5）；§C.2 单调性论证的假不等式（见 `final/27` 勘误块）；GitHub 数学渲染的六类故障（见 `CHANGELOG.md`）。
- **仍开放**：$`N_0`$ 的显式化（`final/29`–`final/31`）；§7.3 的 $`\beta\in SW(1,K)`$ 未经同行复核；无人类审读。
