## 2026-12-06（第十九轮）— 五处城形的行内公式定界符

**改了什么.** `PAPER.md:99`、`PAPER.md:723`、`PAPER.md:735`、`PAPER.md:736`、`CHANGELOG.md:645` 五行的 `$`…`` `$ `` 开闭不配对，已补齐。

**错在哪里.** 开头或结尾缺一个反引号。这类行在 GitHub 上会把整段 TeX 当普通文本显示，在我自己的 PDF 排版链里也会被当成纯文本逃过。

**结论是否受影响.** 不受。五处都是排版层面的定界符，没有一处改动数学内容。

**为何以前没发现.** 此前的验收只看 MathJax 是否报错，而这些行**根本没有送到 MathJax**。新增的全仓定界符扫描是按「非围栏行上 `$` 与 `` `$ `` 的计数是否相等」判定的，不依赖渲染器。已把它列为提交前的四道扫描之一（另三道：MathJax 4.1.3 渲染、表格内 code span 竖线、段落级 `**` 配对）。

**证据.** `check3.mjs` → `total pieces: 4326 bad: 0`；新扫描→ `REMAINING: 0`（排除 `$env:` / `$TEMP` 这类 shell 变量乧误报）；`PAPER.pdf` 重建后文本层 0 处泄露 TeX。

---

## 2026-12-06（第十八轮）— 拼写：`Siegel–Walsz` 还剩 5 处

- **改了什么**：`NOTICE.md`、`README.md`、`final/00-STATUS.md`（2 处）、`archive/11-形式化可行性.md`
  里的 `Siegel–Walsz` → `Siegel–Walfisz`。
- **错在哪**：第十七轮我只改了 `final/24` 与 `FORMALIZATION.md` 里的两处，没有全仓扫。
  `Walsz` 是漏掉 `fi` 的拼写错误，在英文读者眼里很显眼——尤其 `NOTICE.md` 和 `README.md`
  是外部访问者最先读到的两个文件。
- **刻意保留的 2 处**：`CHANGELOG.md`（本文件，记录这次修正本身）与
  `archive/28-GAP-H-verdict-superseded.md`（**逐字引用旧稿原文**，改了就不是引用了）。
- **结论是否受影响**：不受影响。
- **证据在哪**：全仓 `Select-String -Pattern "Walsz"` 复核，除上述 2 处外为 0。

## 2026-12-06（第十七轮）— §11 保留段落的加粗标记又出错一次

- **改了什么**：`final/24-PROOF-定理与证明.md` §11「仍然诚实的保留」那一段。
- **错在哪**：第十五轮修改这段时，我在 (ii) 里同时开了「已形式化…全部初等部分」和「未做…未同行评议」
  两个加粗区间，但只闭合了一个，段尾又多出一个 `**`（该行共 7 个 `**`）。这与第十四轮是**同一类错误，
  同一个写法**：在一句话里塞进多个 `**` 开关。
- **结论是否受影响**：不受影响，纯渲染。
- **证据在哪**：段落级加粗配对扫描报 `0`；`check3.mjs` 报 `bad: 0`。
- **教训**：改中文长段落时，**每段只在段首用一次 `**`**，不要在一句话内部反复开关加粗。

## 2026-12-06（第十六轮）— `FORMALIZATION.md` 的两处不准确

- **改了什么**：`FORMALIZATION.md` 的 "What is machine-checked" 与 "NOT verified by machine" 两节。
- **错在哪**：(1) 正文说机器验证了「the 40-line arithmetic inequality」，并只列了**三项**初等引理；
  实际是 39 条定理，其中也包括 `|fibre W|=ω(W)` 与缺陷恒等式。(2) 「Siegel–Walsz」是拼写错误，
  应为 **Siegel–Walfisz**（出现两次）。(3) 「数值包围」一行写「`hscale` is an assumption, so the Lean
  file does not check this number」，容易被读成 Lean 对常数什么都没查；实际上 `p3f52_inflated_le`、
  `p3f52_le_inflated_ceiling`、`p3f52_le_plain`、`eta0_lt_eps`、`main_bound_concrete` 都在 Lean 里
  把 `0.1446572 × 1.424858` 推到 `≤ 0.206248`，**唯一由人负责的是「Python 区间 → 这两个有理数」这一步**。
- **结论是否受影响**：不受影响，是描述不准。
- **证据在哪**：`Combined.lean` 的 34 条 `#print axioms`；`lean/P3/*.lean` 扫描 `sorry`/`axiom` 全 0。

## 2026-12-06（第十五轮）— `final/24` 低估了自己的形式化成果

- **改了什么**：`final/24-PROOF-定理与证明.md` §11 的「仍然诚实的保留 (ii)」、§14 的「当前状态」、§13 的可复现性表。
- **错在哪**：两处都写「已形式化条件性主定理与**四个初等引理**」。四个是**文件数**，不是定理数；实际
  四个文件共 39 条定理、`Combined.lean` 里有 34 条 `#print axioms`。§13 的表还漏了 `h20rigor4.py`、
  `h20rigor5_iv.py`、`chk_norm2.py` 三个脚本（补篇 C 与补篇 A 的严格性正是靠它们）。
- **结论是否受影响**：不受影响，这里是**低估**而非高估——把已有的机器验证成果说小了。
- **证据在哪**：`FORMALIZATION.md` 的逐条清单；`python` 统计 `^theorem` 得 6/5/9/19，合计 39；
  `Combined.lean` 的 `^#print axioms` 计数 34；五个 `.lean` 文件扫描 `sorry` / `axiom` 均 0。
- **为什么重要**：外部审读时，审稿人依据的正是「哪些已机器验证」这句话；把它写小了会让人以为形式化
  只是象征性的。

## 2026-12-06（第十四轮）— `final/24` 第 600 行的一处 markdown 结构缺陷

- **改了什么**：`final/24-PROOF-定理与证明.md` 第 600 行（§10 数值验证的收尾段）。
- **错在哪**：原文在一句话里出现了三次 `**` 加粗开关（`**两个数都不含 … 修正。**注意：…变紧**——`），
  其中「注意」那一对没有闭合，末句又从段尾多出一个游离的 `**`。GitHub 的渲染器会把这一段的强调
  边界错配，整句会以意外的形式呈现（部分文字被吞进错误的加粗区间）。同段落在旧版里已经被改过一次
  （第十轮的 `e(N)` 方向修正），加粗标记是在那次改写中引入的。
- **结论是否受影响**：不受影响。这只是渲染层缺陷，没有数学内容变化。
- **证据在哪**：全仓段落级加粗配对扫描（剥掉代码围栏与行内代码后，逐段统计未转义的 `**` 个数，
  要求为偶数）现在报 `0`；`D:\goldbach\tools\mj4\check3.mjs` 仍为 `total pieces: 4317 bad: 0`。
- **为什么之前没被发现**：此前所有校验脚本检查的都是**数学**（MathJax 能否解析、定界符是否配对、
  表格竖线是否转义），从来没有检查**强调标记**的配对。这是一类独立于数学的 markdown 缺陷，
  已把段落级 `**` 配对扫描加入常规验收。

## 2026-12-06（第十三轮）— 引理 7.1 的 $`\varepsilon`$ 阈值算错了数

外审材料定稿前，把 `PAPER.md` §7.4 里「两个容易忽略的假设」逐条当作待验证命题重算了一遍，第一条的数算错了。

### 改了什么

1. **$`\varepsilon`$ 阈值：`1766` 是错的，真值 `1.13×10^5`（$`\varepsilon=1/5`$）。**
   原文写「$`z\ge e^{(\log X)^{1/5}}`$ 等价于 $`(\log N)^{4/5}\ge5`$，即 $`N\ge e^{5^{5/4}}=1766`$」。
   推导时漏了 $`z\approx N^{1/5}/2`$ 的因子 $`2`$（块上只有 $`M\gt z^2/2`$、$`N_1\gt z/2`$，因为 $`m\in[M,2M)`$）。正确的判据是
   ```math
   \tfrac15\log N-\log2\ \ge\ (\log N)^{\varepsilon},
   ```
   解得：$`\varepsilon=1/5`$ 时 `log N ≥ 11.6337`（$`N\ge1.128\times10^{5}`$）；$`\varepsilon=1/4`$ 时 `12.9509`（$`4.212\times10^{5}`$）；$`\varepsilon=1/3`$ 时 `16.0880`（$`9.704\times10^{6}`$）。
   数值由二分法在 `$env:TEMP\epssolve.py` 求得。
2. 同步改 `PAPER.md` §7.4 (i) 与 `final/24` §5.3 (i) 两处（同一句话的两个语言版本）。
3. **结论不变**：阈值仍是常数，被「for all sufficiently large $`N`$」吸收；定理、常数、Lean 全部不动。但这属于「引用一个引理时的假设核对」，属 §10 让审稿人查的那一类，必须准确。

### 顺带记录：§7.4 的 (4) 不是单调论证

原文「$`X^{1/2}\ge(N/12)^{1/2}`$ 且 $`\log X\lt\log N`$，故 $`X^{1/2}/(\log X)^A\ge(N/12)^{1/2}/(\log N)^A`$」读起来像「分子变大、分母变小」，但正确读法是两个因子**同时**大于 1：

```math
\frac{X^{1/2}/(\log X)^A}{(N/12)^{1/2}/(\log N)^A}=\Bigl(\frac{12X}{N}\Bigr)^{1/2}\Bigl(\frac{\log N}{\log X}\Bigr)^{A}\ \gt\ 1 .
```

已在 `PAPER.md` §7.4 的块里把这行写出，避免审稿人误以为用了单调性。

### 验证

- MathJax 4.1.3 全仓：`total pieces: 4267 bad: 0`。
- `$env:TEMP\chkdelim.py`：`total malformed: 0`。

### 教训

这是**第三次**同一类错误：把「块内变量 $`\in[M,2M)`$」当成「$`\ge M`$」直接取端点（前两次是 `M,N_1≥e^{(\log X)^\varepsilon}` 初版与 §2 的 `(1+\eta)/(1-\eta)`）。二进块永远只给 $`[M,2M)`$ 区间，任何「$`\ge M`$」都要减半。已把这条写进 `final/09-复现指南.md` 的易错点清单。

## 2026-12-06（第十二轮）— 块上的 $`X`$ 不是筛的 $`X`$

外部审读准备前最后一次自审收尾：读 `PAPER.md` §7.4 时发现一个此前谁也没提、正文也没处理的细节。

### 改了什么

1. **$`X=MN_1`$ 的真实范围是 $`N/12\lt X\le 2N/3`$，不是 $`X\asymp N`$ 就完事。**
   单块上 $`m\in[M,2M)`$、$`n\in[N_1,2N_1)`$，配合 $`mn\in(N/3,2N/3]`$ 与 $`mn\lt 4X`$，得 $`N/12\lt X\le 2N/3`$。
   实测（`h17dyadic.py` 逐块枚举）：$`N=10^7`$ 时 $`X/N\in[0.105,1.68]`$、$`N=10^8`$ 时 $`[0.084,1.34]`$、$`N=10^{12}`$ 时 $`[0.137,2.20]`$。
   即最小块只给 $`D/\sqrt{12}`$ 的水平。
2. **代价是 $`\tfrac52\log12/L`$，不是「低一个量级」。** 代入 $`s=\log D/\log z`$ 得
   $`s=\tfrac52-\tfrac52\log12/L-5A\log L/L`$，两项都是 $`O(\log L/L)`$：$`L=1000`$、$`A=10`$ 时为
   $`0.0062`$ 与 $`0.345`$（新项占 1.8%），落进同一个 $`(1+o(1))`$。
   *（本条目原先写的「低一个量级、$`L=16.1`$ 时 $`0.154`$ 对 $`3.45`$」是错的：$`\tfrac52\log12/L=0.385`$，
   $`5A\log L/L`$ 在 $`A=10`$、$`L=16.1`$ 时是 $`8.62`$，比值 4.5%，且「低一个量级」在 $`L=16`$ 附近不成立。现已改正。）*
3. **修法是改定义，不是加脚注。** 全文统一取
   $`D:=N^{1/2}/(\sqrt{12}\thinspace(\log N)^A)`$，则凡贡献的块（$`X\ge N/12`$）都恰好提供这个 $`D`$，
   引理 5.1 在整个分解上取统一的 $`Q=D`$。`PAPER.md` §6.2 的债务块据此重写，§7.1 的 $`D`$ 改为指向 (6.2)，
   §7.4 末尾与 `final/24` §5.2 各加同义段落。
4. **$`X`$ 的上界 $`2N/3`$ 只对整块成立**：数值表里 $`X/N`$ 最高到 $`1.68`$，来自末尾块只有部分与约束相交。
   这不影响 $`X\asymp N`$，但原文没解释，现在补上。

### 结论是否受影响

不受影响。$`F`$ 递减，$`s`$ 变小则 $`F(s)`$ 变大，用 $`F(5/2)`$ 是保守取法，方向安全；
代价已含在 §6.2 的 $`(1+o(1))`$ 中。主定理常数 $`0.206248`$、余量 $`1.4546`$、Lean 的 39 定理 / 34 条审计全部不变。

### 证据

`$env:TEMP\xr.py`（调用 `h17dyadic.blocks`）输出如上三行；`D:\node\node.exe D:\goldbach\tools\mj4\check3.mjs` → `total pieces: 4170 bad: 0`。

## 2026-12-06（第十一轮）— 把 FT 的引理条文逐条对上去

这一轮不做新的数学，只做一件事：把 `PAPER.md` §7.2 的引理 7.1 与它的出处
Fouvry–Tenenbaum, *Trans. AMS* **375** (2022), Lemma 4.10 的原文摆在一起，
逐字对齐。结果发现三处「读起来像另一个东西」的地方，都不影响结论，但都会让审稿人停顿。

### 改了什么

1. **$`CN^{\ast}`$ 不是序列类.** FT 的 1.1 节原文是 `N* := N \ {0}`，所以
   $`\alpha=(\alpha_m)\in\mathbb C^{\mathbb N^{\ast}}`$ 只是「定义在正整数上的复序列」。
   `PAPER.md` §7.2 把它排成 $`CN^{\ast}`$、`final/24` 排成 $`\mathcal{CN}^{\ast}`$ 并称之为「一个类」，
   读者会去找这个类而找不到。已统一改为 $`\mathbb C^{\mathbb N^{\ast}}`$ 并加一句说明。

2. **Lemma 4.10 的两个假设此前从未在文中核对过**（虽然都成立）.
   (i) 要求 $`M,N\ge e^{(\log X)^\varepsilon}`$：这里两端都不小于 $`z=N^{1/5}`$，而
   $`z\ge e^{(\log X)^{1/5}}\iff(\log N)^{4/5}\ge5\iff N\ge e^{5^{5/4}}=1766`$，故 $`\varepsilon=1/5`$ 可用。
   (ii) 引理里的 $`\max_{(a,q)=1}`$ 支配我们的单个类 $`a=N`$，而 $`N`$ 是模 $`d`$ 的单位当且仅当 $`(d,N)=1`$。

3. **为什么 (7.1) 必须带 $`(d,N)=1`$，把理由写出来而不是当成约定.**
   $`\Delta_{\alpha,\beta}`$ 的内层和带 $`(mn,q)=1`$；对 $`d\mid\mathcal P(z)`$ 这个限制**自动满足**
   （$`mn`$ 是 $`z`$-粗糙、$`d`$ 是 $`z`$-光滑），所以 $`\Delta`$ 确实是「计数减 $`|\mathcal A_N|/\varphi(d)`$」。
   当 $`p\mid N`$、$`p\le z`$ 时，$`mn\equiv N\equiv0\pmod p`$ **无解**，而 $`|\mathcal A_N|/\varphi(d)\gt0`$：
   被求和项等于整个主项。实测（$`N=10^6`$、$`z=15`$）：$`d=5`$ 真值 $`0`$ 对 $`5{,}241`$；
   $`d=15`$ 真值 $`0`$ 对 $`2{,}620.5`$。所以这个限制是让 (7.1) 成立的**原因**，且与 $`V_1`$ 排除 $`p\mid N`$ 一致。

### 结论是否受影响

不受影响。主定理、常数链、Lean 形式化一字未动。

### 证据

- FT 原文（`D:\goldbach\refs\2004.04766v4.txt`）：1.1 节 `N* := N \ {0}`；
  Definition 1.4（SW）；Lemma 4.10 位于 §4.4，含「persists, uniformly for `1 <= u < v`」子句。
- MathJax 4.1.3 全仓：4093 片段、0 报错；定界符扫描 0 处畸形。
- 提交 `587d90c`。

---

## 2026-12-06（第十轮）— 自审收尾：`final/24` 七处缺陷

用户已裁定自审只做到 `final/24` 为止。本轮通读 `final/24-PROOF-定理与证明.md`（695 行），
发现 7 处缺陷，其中 3 处是 `PAPER.md` 已修但未同步到中文主证明的同一批错误。

### 改了什么

1. **补遗且影响读者的同步错**：三个补篇文件名仍写作 `PROOF_A_volume.md` / `PROOF_B_weights.md` / `PROOF_C_numeric.md`，
   实际路径是 `final/25-补篇A-体积渐近.md` / `final/26-补篇B-带权线性筛.md` / `final/27-补篇C-数值包围.md`。
2. **一页纸逻辑链的因子错误**（同 `PAPER.md` 第四轮）：$`F(\tfrac52)\cdot\frac{1+\eta}{1-\eta}`$ 改为 $`F(\tfrac52)\cdot\frac{1}{1-\eta_0}`$。
   分子用的是筛法**上界**，不再经过基本引理，故不带 $`\eta`$。
3. **Remark 3.2 的 $`q^3`$ 项缺系数 2**（同 `PAPER.md`）：$`e(N)`$ 数的是损失量 $`3-\mu(W)`$，
   $`W=q^3`$ 时该量为 2。实测 $`e(N)=3{,}714=3{,}700\cdot1+7\cdot2`$ 已证明旧上界 $`3{,}707`$ 反被自己的数据打破。
   同时补上 $`q\ne r`$ 以排除 $`q^2r`$ 与 $`q^3`$ 的重叠。
4. **(5.1) 缺 $`(d,N)=1`$**（同 `PAPER.md` 第三轮）：$`p\mid N`$ 时 $`mn\equiv N\pmod p`$ 无解，
   而右端给 $`|\mathcal A_N|/\varphi(p)`$ 非零。$`d=5`$ 时真值 0 对期望 $`5{,}241`$ 。
5. **第 10 节的结尾句方向说错**：旧文「$`e(N)`$ 只让界朝小，不会让界变松」。
   实际上 $`e(N)`$ 也**不让这个界变紧**：它从 $`|\mathcal A_N^{\ast}|`$ 拿掉元素，而定理用 $`3N_3`$ 这个按槽上界、
   再加回 $`e^{\ast}(N)/3`$，两者相抵。
6. **二进块表的「上界」列算错**：$`3(2L/(5\log2)+2)`$ 在 $`N=10^7,10^8`$ 分别是 $`33.9,37.9`$ 而非 $`30,33`$。
   已改为上取整 $`34,38,54,78,126`$；实测比值改写为「$`1.63L`$–$`1.81L`$」（五个尺度实测）。
7. **第 13 节的环境说明过时**：脚本已分流为 `scripts/`（13 个）与 `scripts/archive/`（168 个），
   并补上一键复现命令 `python scripts/run_all.py --fast`。

另附修：第 10 节数值表 $`N=10^7`$ 行的界 $`0.158116`$ 改为 $`0.158115`$（取自 `data/h16v4_7.out`）；
删除 `§5.4` 重复出现两次的同一个引用块。

### 结论是否受影响

不受影响。主定理常数与余量一字不改：$`0.206248\lt 0.30`$，$`1.454560`$ 倍，绝对差 $`0.093752`$。

### 证据在哪

`data/h16v4_7.out`、`data/h17dyadic.out`；本轮用 `mpmath`​/​`Fraction` 重算了表格与上界列。
MathJax 4.1.3 全仓 `total pieces: 3943 bad: 0`；`chkdelim.py` 报 `total malformed: 0`。

## 2026-12-06 (round 14) — the margin was being quoted two different ways

**What changed.** 余量数字在全仓被清理成一致的两组（锋利组 / 取整组），并修正一行陈旧的 Selberg 启发式数值。

`0.30/0.206248` 在不同文件里出现为 `1.454561`、`1.454560`、`1.454559` 三种写法。
真值是 `1.4545595593654241`，**四舍五入到六位小数为 `1.454560`**。内容都对，但同一个数字三种写法会让审稿人质疑其他数字。
已统一为 `1.454560`（取整组）与 `1.455492`（锋利组，`0.30/0.206115827491`）。

另有三处把**锋利端的界**贴上**取整组的余量**，已逐一修正：
- `final/27` 开头引用块（`0.206115827491` 应配 `1.455492`，不是 `1.454561`）
- `final/09` §3 的期望值行（同上）
- `final/27` 的旧版对照数（`0.206113969` 对应 `1.455505`，不是 `1.455507`；
  后者属于匠围下端 `0.206113736394`）

**一行陈旧的数字.** `final/24` 的 Selberg 启发式表里 `10^{18}` 行写着
`G=6.5010`、`界 ≤ 0.186847`、`余量 1.605`。用现在的 `h15verify.selberg_G`
（已加 `d | P(z)` 过滤）重算是 `G=6.500874`、`界 ≤ 0.186958`、`余量 1.6046`。
差异来自早期版本把含 `p > z` 的 `d` 以权重 1 算了进去。本节开头就声明是启发式，
所以这不影响任何定理，但对不上就是对不上。

**结论变了吗？** 没有。`0.206248`、余量 1.4546、绝对差 `0.093752`、
Lean 里的 `206248/1000000` 全部不动。

**证据.** `$TEMP/fix24*.py`、`$TEMP/fixmarg*.py`、`$TEMP/fix27*.py` 为逐处编辑；
`selberg_G` 的 `10^{18}` 重算与正在使用的脚本一致。
MathJax 4.1.3: `total pieces: 3940, bad: 0`；畸形定界符 0。

## 2026-12-06 (round 13) — supplements A and B: five errors the paper's own numbers already contradicted

**What changed.** `final/25-补篇A-体积渐近.md`, `final/26-补篇B-带权线性筛.md`.

This round read the two supplements against their own arithmetic instead of
re-deriving them from scratch. Five defects came out, all of them of the same
shape as the (2.2) error fixed in round 3: **the stated derivation does not yield
the stated conclusion, even though the conclusion is true**.

### 1. (B.5) was not derived — `T_N <= |A*|/3` has the wrong sign
Supplement B said
`|A*| = 3T_N - e*(N) >= 3T_N - 2T_N = T_N` (using `e*(N) <= 2T_N`) and concluded
`T_N <= N_3 V_1 F(5/2)`. The displayed line proves `|A*| >= T_N`, not
`T_N <= |A*|/3`; the two are not related. The correct step adds the deficit back:
`T_N = (|A*| + e*(N))/3 <= |A*|/3 + e(N)/3`, and `e(N)/3 = o(N_3)` by the paper's
own Remark 3.2. Same conclusion, correct route. This is the third place where the
same sign error survived; the other two were `PAPER.md` (2.2) in round 3 and
item 3 of the referee list in round 10.

### 2. (A.11) was missing a factor 5
Mertens gives `prod_{p<=z}(1-1/p) = e^{-gamma}/log z = 5e^{-gamma}/L`. The line
therefore reads `(N/3) * (5e^{-gamma}/L) * omega(5)`, i.e.
`(N/3L) * 5e^{-gamma} * 5 omega(5)` — the `5` from `log z = L/5` and the `omega`
multiply, they are not the same object. The old text wrote
`(N/3L) * 5e^{-gamma} * omega(5)`, dropping one `5`. Harmless for the comparison
with (A.10) — both sides were missing the same factor — which is exactly why it
survived.

### 3. A.5 quoted 4e-8 where the true distance is 2.8e-13
`5 omega(5)` sits `2.84e-13` from the centre of the rigorous enclosure
`[2.807272101504, 2.807272581180]`, i.e. `1.2e-6` of the half-width, not `4e-8`.
The `4.8e-7` half-width and the `2.8e-13` offset were being read off one another.
The following paragraph also conflated the `6.4e-21` inter-algorithm agreement
with the enclosure width; both are now labelled.

### 4. A.8.3's table column was mislabelled `L = 50`
The PNT terms `T2, T3` grow like `L^2 exp(-c0 sqrt(L/6))` between `L=50` and
`L=1210`; at `L=50` with `c0=1` they are `279 + 171`, not `8`. The column is
`L = 1210`, the smallest `L` satisfying the PNT budget in A.8.4. The claim that the
total is maximal at `L=50` was false. Conclusion `C_1 = 16` survives, with a wide
margin (`6.2882` at `L = 1210`).

### 5. A.3 said `c = +1.177` where it is `c = -1.097`
A.8.6 already recorded this, but beside the text rather than in it, leaving the
main line wrong for anyone reading A.3 alone. Now fixed in place.

**Does the conclusion change?** No. `0.206248`, the `1.4546` margin, `C_1 = 16`,
`sum_k J_k = 5 omega(5)` and every Lean statement are untouched.

**Evidence.**
`$TEMP/chkA.py` prints the T-terms at `L = 50,100,...,2000` and shows the PNT
budget crossing 8 at `L = 1210`; `$TEMP/fixA*.py` are the exact edits.
MathJax 4.1.3 `total pieces: 3940, bad: 0`; malformed delimiters 0.

## 2026-12-06 (round 12) — `eta_0 = 5^{-5}` quietly assumed the unnamed constant is 1

**What changed.** `PAPER.md` (6.2) and the note under it in §6.4.

**What was wrong.** Lemma 6.2 gives
`S(A, P(z)) = X V(z)(1 + O(e^{-u log u + O(u)}))`. With `u -> 5` that is
`C * 5^{-5}` for an absolute constant `C` that the lemma does not name. (6.2) then
defined `eta_0 := 5^{-5} = 3.2e-4` and used `|eta| <= eta_0`. In other words the
paper was reading the `O(u)` in the exponent as zero, i.e. taking `C = 1`, without
saying so.

**Why it is nevertheless harmless.** The deficit enters only through `C * 5^{-5}`,
and the bound survives every `C <= 976`. Recomputed:
`1 + eta >= 0.2062478/0.30 = 0.68749`, so `eta >= -0.31251`, so
`C <= 0.31251 / 3.2e-4 = 976.6`. A bookkeeping constant from a fixed number of
Buchstab iterations is nowhere near `10^3`.

**What the fix is.** (6.2) now writes `eta_0 := e^{-5 log 5 + O(1)} = 3.2e-4`, so
the unnamed constant is visibly *inside* the quantity rather than dropped. The note
below states explicitly that this is safe *because* the margin is 976-fold, not
because `C` is known, and flags that the same abbreviation would not be safe in an
argument with a smaller margin — which is why the `O(log L/L)` corrections elsewhere
are only allowed to cancel into a single `(1+o(1))`.

**Does the conclusion change?** No. `0.206248` and the `1.4546` margin stand; the
Lean development is untouched, since it never encoded `eta_0` as a symbolic
`5^{-5}` but only as the rational `1/3125` plus the separate hypothesis
`eta0 <= 312/1000`, which is what actually gets used.

**Evidence.** `$TEMP/n62.py` reproduces `P_3F(5/2)/(1-3.2e-4) = 0.2061818...`,
`P_3F(5/2)/f(5/2) = 0.356768`, `1/(1-2 eta_0) = 1.0006404`;
`$TEMP/wk.py` at 50 digits gives `5 omega(5) = 2.8072723413422836...`,
`5 e^{-gamma} = 2.8072974178344...`, difference `2.5076e-5`, and
`1/omega(5) = 1.7810883` (§5.2 previously wrote `1/0.5614 = 1.78`).
MathJax 4.1.3 `total pieces: 3881, bad: 0`; malformed delimiters 0.

## 2026-12-06 (round 11) — Lean counts corrected again: 39 theorems, 34 audits

**What changed.** `FORMALIZATION.md` and `VERIFICATION.md`.

**What was wrong.** Both files still said "thirty-five `#print axioms` lines" and
`FORMALIZATION.md` still said "There are 37 named theorems", with a per-file split
of 6/5/19/7. Recounted directly from the sources:

    P3/Basic.lean     6 theorems
    P3/Density.lean   5
    P3/Triple.lean   19
    P3/Main.lean      9        (not 7 -- p3f52_le_plain and main_bound_concrete
    total            39         were added later and never counted)

`Combined.lean` prints **34** audit lines. Five of the 39 are helpers used only
inside other proofs and are deliberately not audited: `le_of_mem_primeFactorsList`,
`mem_fibre`, `isRoughL_of_dvd`, `filter_primeFactors_of_rough`,
`fibre_pairwiseDisjoint`. 39 − 5 = 34.

**Why it kept drifting.** The counts were maintained by hand in three places
(`FORMALIZATION.md` prose, `FORMALIZATION.md` name list, `VERIFICATION.md` tables)
and each addition updated one or two of them. The name list is now generated from
`Combined.lean` itself, and the per-file counts were checked by a script that
partitions the theorem names by file and diffs them against the audit list -- both
directions must come out empty.

**Does the conclusion change?** No. Every one of the 34 audited theorems compiles
and depends only on `[propext, Classical.choice, Quot.sound]`; the numbers were
wrong, not the verification.

**Evidence.** `Combined.lean` re-parsed: 39 `^theorem` declarations in the sources,
39 in `Combined`, zero set difference either way, zero duplicates; 34
`^#print axioms` lines. MathJax 4.1.3 `total pieces: 3861, bad: 0`; malformed
delimiters 0.

## 2026-12-06 (round 10) — §10 was telling referees to check a wrong formula

**What changed.** `PAPER.md` §10, items 1, 2 and 3.

**What was wrong.** §10 is the list a referee is told to work from, so a stale
entry there is worse than a stale entry anywhere else: it directs attention to the
wrong inequality and certifies the wrong one as fine.

1. Item 1 still said the removal of `(n,d)=1` "costs `<= 2 tau(d)`". §7.3 had
   already been corrected to `O(tau(d) + tau(k))`, because the right-hand side of
   the `SW` condition also drops the primes `p | dk`. The item now states the
   correct cost and says where the `tau(k)` term comes from.
2. Item 2 said a wrong normalisation "moves the constant by only `9e-6`" without
   saying relative or absolute. Measured: `8.93e-6` relative in `sum J_k`,
   `1.29e-6` absolute in `P_3`, `1.84e-6` absolute in the final bound
   (`5e^{-gamma}` versus `5 omega(5)`). Both are now given, together with the
   reason the error is not washed out by the `O(1/L)` convergence: it is a
   systematic bias in the constant, not a truncation.
3. Item 3 opened with "the defect can only *decrease* the count, so the upper
   bound survives" and stopped there. That sentence is true of the chain
   `|A_N^*| <= |A_N| <= 3 N_3` and the exact opposite of the naive
   `T_N <= (1/3)|A_N^*|`, which is **false** — the whole point of the Lemma 3.1
   correction. A referee reading item 3 in isolation would have been told the
   dangerous direction was safe. The item now names both chains and states that
   an earlier draft had the direction backwards.

**Does the conclusion change?** No. All three are exposition; no number in the
theorem moves. But item 3 was actively misleading about which inequality to
audit, and that is the one kind of error a "what to check first" list must not
contain.

**Evidence.** `$TEMP/p3wrong.py` (60-digit arithmetic for the normalisation
figures); `PAPER.md` re-read after the splice; MathJax 4.1.3 `total pieces: 3856,
bad: 0`; malformed-delimiter scan `total malformed: 0`.

## 2026-12-06 (round 9) — a self-inflicted error, reverted: `z = 40` was wrong

**What changed.** `PAPER.md` §8.2, one clause.

**What was wrong.** An earlier self-review pass changed "`z=39`" to "`z=40`" on the
grounds that `z = floor(N^{1/5})` with `N = 10^8`. That floor is `39`
(`39.8107...`), not `40`, so the edit introduced an error into a line that had been
correct. Reverted, and the reason is now spelled out inline
(`floor((10^8)^{1/5}) = floor(39.81) = 39`) so that the same mistake is harder to
repeat.

**Does the data change?** No. No prime lies between `39` and `40`, so `|I_z|` is
unchanged: an independent segmented sieve gives `|I_z| = 4,957,370` for both `z=39`
and `z=40`, matching the value in the table. The error was in the prose only.

**A note on `scripts/h16v4.py`.** It computes `z = int(N ** 0.2)`, which is a
floating-point truncation rather than a true floor. On `N = 10^8` the two agree
(`39`); in general they can differ by one near a perfect fifth power. This is
recorded here rather than changed, because changing it would alter the reported
`|I_z|` for some `N` and the paper's table is quoted at `10^7` and `10^8` only.

**Evidence.** Independent segmented sieve in `$TEMP/izchk.py`; `PAPER.md` re-read
after the edit; MathJax 4.1.3 `total pieces: 3844, bad: 0`.

## 2026-12-06 (round 8) — self-review: `P_3` truncation vs normalisation agree to 1.2e-8, not 6e-21

**What changed.** `PAPER.md` §5.3, the closing paragraph.

**What was wrong.** The text said the naive truncation `J_3 / sum_{k<=4} J_k` and
the exact normalisation `J_3 / (5 omega(5))` "agree to `6e-21`", and justified it by
"`5 omega(5)` lies inside the enclosure of `sum_{k<=4} J_k`". The justification does
not support the claim: lying inside an enclosure of width `4.8e-7` says the two
denominators differ by at most `2.4e-7`, which after division is a difference of
order `1.2e-8` in `P_3`, not `6e-21`.

**The measured numbers** (60-digit arithmetic on the published intervals):

    sum_{k<=4} J_k in [2.8072721015046216, 2.8072725811800036], width 4.80e-7
    5 omega(5)                = 2.8072723413422836
    J_3 / sum  (sharp upper)  = 0.14465708285510348
    J_3 / 5omega(5)           = 0.14465709521379929
    difference                = 1.24e-8 absolute, 8.54e-8 relative

That is `6.6%` of the width `1.9e-7` of the quoted `P_3` interval, i.e. a real
amount inside the enclosure but nowhere near agreement. The paragraph now states
these figures and warns explicitly not to read the `6e-8` of the preceding
paragraph as an accuracy for this comparison — that number measures where
`5 omega(5)` sits inside the enclosure, a different statement.

**Does the conclusion change?** No, but only because the paper uses the *enclosure*.
`P_3 <= 0.144657107572` holds for both routes, and `P_3 F(5/2) <= 0.206115827491 <
0.30` either way. What changes is that a reader can no longer be led to believe the
two denominators are interchangeable to 21 digits.

**Evidence.** `mpmath` at `dps=60`, script output reproduced above; the endpoint
interval for `sum_{k<=4} J_k` is `J_1 + J_2 + J_3^{lo} + J_4^{lo}` to
`J_1 + J_2 + J_3^{hi} + J_4^{hi}` with the `J_3, J_4` intervals of §5.3. MathJax
4.1.3: `total pieces: 3844, bad: 0`.

## 2026-12-06 (round 7) — self-review: the interval constraint of Section 7 could be read as unhandled

**What changed.** `PAPER.md` §7.1 (a new paragraph after the display) and §7.4 (the
first paragraph, rewritten).

**What was wrong.** §7.4 said "Apply Lemma 7.1 ... Every pair `(m,n)` in `A_N` has
`mn` in `(N/3,2N/3]`, so `X = MN_1` and Lemma 7.1's conclusion reads
`sum_{d<=D} |Delta_d| << N/L^A`". Read literally, that applies the **unrestricted**
`Delta`, which counts pairs with `mn` in a full dyadic range. Our constraint is
`mn in (N/3,2N/3]`, a range of ratio 2 sitting strictly *inside* one dyadic range,
so a reader is entitled to ask: is the multiplicative condition absorbed, and if so
where?

**The answer, now written out.** It is absorbed by `Delta^{u,v}`: Fouvry–Tenenbaum
define (4.7) `Delta_{alpha,beta}(M,N;q,a)` without the condition and then introduce
`Delta^{u,v}` by adding exactly `u < mn <= v`, the condition being the one we need.
Lemma 4.10 states its bound "uniformly for `1 <= u < v`" — that clause *is* the
payment. So §7.1 now says explicitly that the object is
`Delta^{u,v}_{alpha,beta}(M,N_1;q,a)` with `u = N/3`, `v = 2N/3`, and §7.4 says the
same in the application and adds that without the uniformity clause one would have
to decompose the interval further, which §7.4 forbids.

**Does the conclusion change?** No. It closes a reading gap: the proof used a
statement it never named.

**Evidence.** `refs/2004.04766v4.txt` lines 818–839 (definitions of `Delta` and
`Delta^{u,v}`), lines 920–935 (Lemma 4.10, including "uniformly for `1 <= u < v`"),
lines 345–354 (Definition 1.4, `SW(D,K)`). MathJax 4.1.3: `total pieces: 3845,
bad: 0`.

## 2026-12-06 (round 6) — self-review: `g(d) = d/phi(d)` was wrong

**What changed.** `PAPER.md` §7.1, the sentence right after display (7.1).

**What was wrong.** The text read

    g(d) = prod_{p|d} 1/(p-1) = d/phi(d),  up to the factor d/phi(d) << log log d

which is self-contradictory and numerically false. For squarefree `d`,

    phi(d) = prod_{p|d} (p-1),  so  prod_{p|d} 1/(p-1) = 1/phi(d)   exactly.

Check: `d = 15`, `phi = 8`, `prod 1/(p-1) = 1/2 * 1/4 = 1/8` — equal, while
`d/phi(d) = 15/8`. The factor `d/phi(d) = prod (1-1/p)^{-1}` is the ratio between
`1/phi(d)` and `1/d`; it belongs to a comparison with a *uniform* main term and has
nothing to do with this identity.

**The fix.** The sentence now states `g(d) = 1/phi(d)` exactly, notes that
`phi(d) = prod(p-1)` for squarefree `d`, and says where `d/phi(d)` actually belongs.

**Does the conclusion change?** No. It makes the main term of (7.1) literally
`|A_N|/phi(d)`, which is the standard linear-sieve form, and confirms
`V_1(z) = prod (1-g(p))`.

**Evidence.** The identity was checked for d = 3, 5, 7, 15, 21, 35, 105, 385: all
equal to 1/phi(d) to 15 digits, none equal to d/phi(d). MathJax 4.1.3:
`total pieces: 3830, bad: 0`.

## 2026-12-06 (round 5) — self-review: two margins were being mixed, and 8.1 quoted one route as three

**What changed.** `final/27-补篇C-数值包围.md` (the margin line at the end of C.4) and
`PAPER.md` §8.1 (the `J_3`/`J_4` rows plus a new note under the table).

**What was wrong, part 1.** Appendix C ended with

    余量 >= 0.30/0.206115827491 = 1.454561,   绝对差 >= 0.093886 (31.30%)

but `0.30/0.206115827491 = 1.455492` and the gap at that value is `0.0938842`
(31.2947%). The numbers `1.454561` and `0.093886` were computed from two different
quantities: `1.454559` belongs to the **ceiling** `0.206248`, `0.0938842` belongs to
the **sharp** upper end `0.206115827491`. Writing them on one line silently mixes
the two. Corrected, with a note explaining which margin belongs to which constant.

**What was wrong, part 2.** The `J_3`/`J_4` rows of §8.1 were labelled "§5.3, three
routes", but they are the interval of `h20rigor3.py` alone. The other two routes
give

| script | J_3 interval |
|---|---|
| `h20rigor3.py` (n = 2e6) | [0.406091404617495, 0.406091862372616] |
| `h20rigor4.py` (n = 4e6) | [0.406091518695564, 0.406091748294489] |
| `h20rigor5_iv.py` (dps = 60) | [0.406089344716454, 0.406093922277009] |

so the three are nested, not identical, and their union is the last one. A reader
who assumes "three routes" means "all three agree" would be misled. The rows are now
labelled with the script they come from, and a note gives the other two intervals
and states plainly that the proof needs one valid interval and any of the three
suffices — the least assumption-laden being `h20rigor5_iv.py`.

**Does the conclusion change?** No. Every candidate interval keeps `P_3F(5/2)` below
`0.2061171` and hence below `0.30`; the margins move in the fourth decimal only.

**Evidence.** `0.30/0.206115827491 = 1.4554923...`, `0.30/0.206248 = 1.4545595...`
(40-digit decimal arithmetic); the three intervals are printed by the scripts
themselves in `data/`; MathJax 4.1.3 whole repository: `total pieces: 3823, bad: 0`.

## 2026-12-06 (round 4) — self-review: the sign of $\eta$ in the §2 chain

**What changed.** `PAPER.md` §2 (the display before "where $P_3=\lim N_3/|I_z|$") and
`final/24-PROOF-定理与证明.md` §7 (the display and the sentence after it).

**What was wrong.** Both documents derived

    T_N/|C_N| <= (N_3/|I_z|) F(5/2) (1+eta)/(1-eta),   (1+eta)/(1-eta) <= 1/(1-2 eta_0)

and justified the factor `(1+eta)/(1-eta)` by saying "the numerator and the
denominator each carry a fundamental-lemma error eta, in opposite directions".
That is not true. The numerator bound of §6 is a **sieve upper bound**,
`|A*_N| <= 3 N_3 V_1 F(5/2) (1+o(1))`, and no fundamental lemma is used there. Only
the denominator carries eta, via (6.2). So the true factor is `1/(1+eta)`, and with
`|eta| <= eta_0` its worst case is `1/(1-eta_0)`.

Why the wrong expression is not merely cosmetic: for `eta < 0` one has

    (1+eta)/(1-eta) < 1/(1+eta)

so the claimed intermediate quantity is **smaller than the true upper bound** and
cannot serve as a bound at all. At `eta = -eta_0`: `0.999360205` against
`1.000320102`.

**The fix.** Both documents now write `1/(1-eta_0)`, with a paragraph explaining
that only the denominator carries eta and why the old factor fails. The theorem
constant quoted in Theorem 1.1 stays `0.206248` = `P_3F(5/2)/(1-2 eta_0)`, which is
*looser* than `P_3F(5/2)/(1-eta_0)` and therefore remains valid; the Lean
development checks exactly that looser ceiling (`P3F52_upper = 206248/1000000`).

**Does the conclusion change?** No. `1/(1-eta_0) < 1/(1-2 eta_0)` pointwise, so
every bound proved with the looser factor is still true, and the sharper chain now
gives `0.2061818 < 0.206248 < 0.30`.

**Evidence.** `0.144657108 x 1.424857934 / (1 - 3.2e-4) = 0.20618180622...`
(exact rational arithmetic); MathJax 4.1.3 over the whole repository:
`total pieces: 3808, bad: 0`.

## 2026-12-06 (round 3) — self-review: (7.1) must be restricted to $(d,N)=1$

**What changed.** `PAPER.md` §7.1, equation (7.1) and the paragraph under it.

**What was wrong.** (7.1) summed over *all* `d | P(z)` with the main term
`|A_N|/phi(d)`. That is false. For `p | N` with `p <= z`:

* `m` is `z`-rough, so `p ∤ m`;
* `n > z >= p` is prime, so `p ∤ n`;
* hence `mn ≡ N ≡ 0 (p)` has **no** solution, while `|A_N|/phi(p)` is a large overcount.

Numerically at `N = 10^6`, `z = 15`, `|A_N| = 20,964`:

| d | d divides N | true count of `mn ≡ N (d)` | `|A_N|/phi(d)` |
|---|---|---|---|
| 3 | no | 10,464 | 10,482.0 |
| 5 | **yes** | **0** | **5,241.0** |
| 7 | no | 3,478 | 3,494.0 |
| 11 | no | 2,112 | 2,096.4 |
| 13 | no | 1,740 | 1,747.0 |
| 15 | **yes** (5 divides N) | **0** | **2,620.5** |

A single summand already exceeds `N/L^{A-1}` by orders of magnitude, so the
unrestricted sum cannot converge to the claimed bound.

**The fix.** Sum only over admissible moduli: add `(d,N) = 1` to the summation
conditions and write the main term as `g(d)|A_N|` with
`g(d) = prod_{p|d} 1/(p-1) = d/phi(d)`, which on `(d,N)=1` is `|A_N|/phi(d)` up to
the factor `d/phi(d) << log log d` already absorbed in §6. This matches the three
other places where the same restriction already appears: `V_1(z) = prod_{3<=p<=z, p∤N}(1-1/(p-1))`
in §6.2, the `(q,D)=1` in the Fouvry–Tenenbaum Lemma 7.1 (§7.2), and the sieve
input of §6.3.

**Does the conclusion change?** No. The excluded moduli are exactly the ones the
sieve never consumes, so the restricted sum is the one that is actually needed,
and §7.3 proves the Siegel–Walfisz condition for `alpha = 1_{I_z}` for every
admissible modulus. The bound on `T_N` is unchanged.

**Evidence.** Enumeration script output reproduced in the table above; the whole
`PAPER.md` re-rendered through MathJax 4.1.3 (`total pieces: 3778, bad: 0`).

## 2026-12-06（第八轮）— 自审发现一处**方向性**错误

**改什么**：`PAPER.md` §2 一页证明的链式、`PAPER.md` 引理 3.1 的 `In particular`
行、`PAPER.md` 的 `Why Remark 3.2 is all we need` 块、`final/00-STATUS.md` 第 2 步、
`final/24-PROOF-定理与证明.md` 的链式图、第 7 节第一步与「为什么不影响结论」块、`README.md` 三处。

**错在哪**：三个文档都把 $`T_N\le\tfrac13|\mathcal A_N^{\ast}|`$ 当成上界来用。
但由 (3.1)/(2.2) 的精确恒等式 $`3T_N=|\mathcal A_N^{\ast}|+e^{\ast}(N)`$ 有
$`T_N=\tfrac13(|\mathcal A_N^{\ast}|+e^{\ast}(N))`$，缺陷项使 $`|\mathcal A_N^{\ast}|`$ 变**小**，
所以 $`T_N`$ **大于** $`|\mathcal A_N^{\ast}|/3`$ 而不是小于。实测反证：$`N=10^7`$ 时
$`3T_N=52{,}545`$，$`|\mathcal A_N^{\ast}|=51{,}471`$，$`T_N=17{,}515\gt17{,}157`$。旧写法的
「缺陷只会让界变松」是错的——恰恰相反。

**结论受影响吗**：不受。正确传递是
$`T_N\le\tfrac13|\mathcal A_N^{\ast}|+\tfrac13e(N)`$，而
$`e(N)/3=O(N^{4/5})=o(N_3)`$ 被 §6 的 $`(1+o(1))`$ 吸收。但它**必须被写出来**：
这是全文唯一需要为缺陷项「付账」的地方。实测付账量：相对筛法主项
$`N_3V_1F(\tfrac52)`$ 为 $`4.94\%`$（$`N=10^7`$）与 $`2.96\%`$（$`N=10^8`$）——比
$`(1-2\eta_0)^{-1}`$ 的 $`0.064\%`$ 大两个数量级。

**证据在哪**：`scripts/h16v4.py 7`
输出 $`|\mathcal A_N|=177{,}816`$ vs $`3N_3=181{,}530`$ 差 $`e=3{,}714`$；
$`|\mathcal A_N^{\ast}|=51{,}471`$ vs $`3T_N=52{,}545`$ 差 $`e^{\ast}=1{,}074`$,
$(51{,}471+1{,}074)/3=17{,}515=T_N$ 精确成立。

---

# Changelog

本仓库的所有实质性改动记录在这里。**核心文档（`final/`、`PAPER.md`）只放最终结论**；
每一次修正、每一次被推翻的旧结论、每一次自查发现的缺陷，都写在本文件里，不再往核心文档里堆。

格式：倒序，最新在前。每条写明「改了什么 / 为什么改 / 证据在哪 / 对结论有无影响」。

---

## 2026-12-06（第七轮）— 自审：§3.2 的 Remark 3.2 系数错，以及 "machine-checked" 说明已过期

按 `PAPER.md:663` 自列的审稿优先级查 §3（三倍计数）。**发现一处真实的数学错误。**

### 1. Remark 3.2 的 $`q^3`$ 项系数漏了 2（**已修**）

旧文：

> $`e(N)\le\#\lbrace z\lt q,r:\ q^2r\in I\rbrace+\#\lbrace z\lt q:\ q^3\in I\rbrace`$

**错在**：$`W=q^3`$ 时 $`3-\mu(W)=3-1=2`$，不是 1。旧式把"这类 $`W`$ 的个数"当成了
"损失量"。论文自己的实测行就是反证：$`N=10^7`$ 时 $`e(N)=3{,}714=3{,}700+2\cdot7`$，
而旧上界只给 $`3{,}700+7=3{,}707\lt3{,}714`$。**上界被自己的数据打破。**

现在改为（并加 $`q\ne r`$ 以排除 $`q^2r`$ 与 $`q^3`$ 的重叠）：

```math
e(N)\ \le\ \#\lbrace z\lt q,r\ \text{prime},\ q\ne r:\ q^2r\in(\tfrac N3,\tfrac{2N}3]\rbrace+2\,\#\lbrace z\lt q:\ q^3\in(\tfrac N3,\tfrac{2N}3]\rbrace
```

**对结论的影响**：无。$`(N/z)^{1/3}=N^{4/15}`$，吸收掉系数 2 后仍是 $`O(N^{4/5})=o(N_3)`$，
而 Remark 3.2 只需要 $`o(N_3)`$ 这个量级。但这是一个**应当被抓住的错误**：
它说明"界比实测小"这条最基本的自检此前没做过。

### 2. "Machine-checked" 说明已过期（**已修**）

Lemma 3.1 后面那段写「被机器验证的是不等式，不是恒等式 $`|\mathcal A_N|=3N_3-e(N)`$」。
这在写的时候是对的，但现在 Lean 里已有 `fibre_eq_image`、`card_fibre_eq`、
`card_fibre_eq_omega`、`fibre_disjoint`、`card_biUnion_fibre`、`deficit_eq_sum`、
`deficit_eq_sum_of_omega3`、`deficit_mem` 八条，**恒等式本身（而不只是不等式）
已被验证**。说明已改写，并注明旧说法为何过期。

### 证据

- 数值：`3714 == 3700 + 2*7` 为真；旧上界 `3707 < 3714`。
- Lean 源码：`D:\goldbach\work\lean\P3\Triple.lean` 中 `card_fibre_eq_omega`
  的语句是 `(fibre z W).card = ArithmeticFunction.cardDistinctFactors W`。
- 渲染：MathJax 4.1.3 全仓 `total pieces: 3642 bad: 0`。

## 2026-12-06（第六轮）— 自审第一轮：`PAPER.md` §8.1 与 §10 的三处不一致

核验顺序 4→2→1→3 中的**第 1 步（自审）**开始。按 `PAPER.md:663` 自列的优先级，
第一个要查的是 §7.3（唯一触及非有效定理的承重点）；但查的过程中先在 §8.1 与 §10
发现了三处与 Lean 对不上的地方，先记在这里。

### 1. §8.1 把两条常数路线混成了一行（**已修**）

论文里有**两套**不同的最终常数，都正确，但含义不同：

| 路线 | 算法 | 值 |
|---|---|---|
| 尖锐（区间上端） | `0.206115827491 / (1 − 2η₀)` | `0.2062478261` |
| 取整（Lean 用） | `0.1446572 × 1.424858 / (1 − 2η₀)` | `0.2062479674` |

原表只有一行 `0.2062478261`，同时又在别处（§2、`NOTICE.md`、`README.md`）用
`0.206248` 作界，读者无法判断哪个是"定理里的数"。现在表里两行分列，并注明
`0.206248` 是**证明用的天花板**、尖锐值只是余量估计。

`FORMALIZATION.md` 第 2 条 caveat 同步改写：明说 Lean 走的是取整路线，
余量只有 `3.26·10⁻⁸`，而尖锐路线余量 `1.7·10⁻⁷`；两处都过了天花板。

**对结论的影响**：无。`0.206248 < 0.30` 未变。

### 2. §10 第 3 条把 §3 与 §6.3 的记号混在了一起（**已修**）

原文让审稿人检查「§3 三倍计数里 $`a_W\in\lbrace1,2,3\rbrace`$ 只通过 $`a_W\le3`$ 使用」。
但 $`a_W`$ 是 §6.3 引入的**筛权**，§3 里根本没有这个对象；§3 的差额是
$`e(N)=\sum_W(3-\omega(W))`$。现在改成 Lean 里那条精确等式
（`deficit_eq_sum` / `card_fibre_eq_omega`），并明说 $`a_W`$ 是后来才出现的另一个对象。

### 3. §3.3 的 `e(N)=3,714` 分解写法易误读（未改，仅记录）

原文写 `e(N)=3,714=3,700+2·7`，意思是 3,700 个 $`q^2r`$ 型（每个贡献 1）
加 7 个 $`q^3`$ 型（每个贡献 2）。**数学正确**，但 `+2·7` 的写法与
「3,700 of shape $`q^2r`$, 7 of shape $`q^3`$」并排时会让人以为 7 是数量、
2 是系数，实际两处都对。暂不改，因为改法都会引入新的歧义；留待外部审读反馈。

### 证据

`PAPER.md` 的数学检查：`total pieces: 3586 bad: 0`（MathJax 4.1.3）；
表格行内竖线 0 处。`lake env lean P3/Combined.lean` 未受影响（本轮不动 Lean 源码）。

---

## 2026-12-06（第五轮）— 把附录 C 真正接到 `density_bound` 上

### 发现的问题

`density_bound` 的第六个假设是 $`P_3F(5/2)\le 0.206248`$，但附录 C 给出的是
**膨胀后**的量：

```text
P3_upper * F52_upper / (1 - 2*eta0)  <=  0.206248
```

也就是 $`P_3F(5/2)\le 0.206248\,(1-2\eta_0)`$。要走到 `density_bound` 用的那条，
需要一步 $`1-2\eta_0\le 1`$。**这一步此前没有任何定理做过**：`density_bound` 里的
`hscale` 是个自由参数，`p3f52_inflated_le` 又没人调用，于是两者之间是断开的。
换句话说，此前「形式化已覆盖常数链」这句话，实际上缺了最后一环。

这不是数学错误（$`\eta_0=1/3125`$，$`1-2\eta_0=0.99936`$，方向显然），
而是**形式化与论文之间的翻译不忠实**——论文里「据附录 C 得 $`P_3F(5/2)<0.206248`$」
是一句话带过的，形式化里却没人说。

### 改了什么

新增两条（`P3/Main.lean`）：

| 定理 | 内容 |
|---|---|
| `p3f52_le_plain` | 从膨胀界推出普通界：$`P_3F(5/2)\le 0.206248`$ |
| `main_bound_concrete` | **`density_bound` 的实例化版本**：$`P_3`$、$`F(5/2)`$、$`\eta_0`$ 全部代入已发布值，不再有任何自由数值参数 |

`main_bound_concrete` 的形状值得单看一眼：它的假设里**没有** `P3`、`F52`、
`206248/1000000` 这些符号了，只有四条解析输入（§2 的三倍计数、§6 的筛、
§9 的基本引理、§3 的体积渐近）+ `eps ≤ 0.312`。结论仍是最初的
$`T_N\le\frac3{10}\lvert C_N\rvert`$。

### 对结论的影响

无。这两条只是把已有的两半接起来；数学方向没变，常数没变。

### 证据

`lake env lean P3/Combined.lean`（cwd `D:\goldbach\work\lean`）exit 0，
**35** 行 `#print axioms` 全部 `[propext, Classical.choice, Quot.sound]`
（`pow_length_le_prod` 只含 `[propext]`）。

### 计数

四个源文件现有 **39** 条 `theorem`/`lemma`（6 + 5 + 19 + 9），其中 4 条是只在
证明内部使用的辅助引理，不审计，故审计行 39 − 4 = 35。

---

## 2026-12-06（第四轮）— 补上两条「论文里断言、Lean 里没有」的桥

### 改了什么

`#print axioms` 从 28 条增至 **33** 条（另加 `card_fibre_eq_omega`、`deficit_eq_sum_of_omega3` 两条，以及把审计行数从 32 补到 33 的那次重排），新增：

| 定理 | 文件 | 内容 |
|---|---|---|
| `OmegaZ_eq_cardFactors_of_rough` | `P3/Basic.lean` | **`Ω_z(m) = Ω(m)`**（`m` 为 `z`-rough 时），对 Mathlib 的 `ArithmeticFunction.cardFactors` 验证 |
| `OmegaZ_le_cardFactors` | `P3/Basic.lean` | 一般地 `Ω_z(m) ≤ Ω(m)`，无需 rough 条件 |
| `card_fibre_eq_omega` | `P3/Triple.lean` | **`\|fibre z W\| = ω(W)`**，对 Mathlib 的 `ArithmeticFunction.cardDistinctFactors` 验证 |
| `deficit_eq_sum_of_omega3` | `P3/Triple.lean` | 差额恒等式在 §3.3 实际前提（`Ω_z(W)=3`、`W≠0`）下的形式 |

### 为什么值得做

`PAPER.md` §3.1 有一句话，读起来像注释，其实是承重的：

> Since `m` is `z`-rough, `Ω_z(m) = Ω(m)`; the subscript only records which sieve
> we are inside.

这句话是 §3.3 从 `Ω_z`（依赖筛的对象）过渡到 `Ω`（无参数的对象）的唯一理由，
也是 `N₃` 能写成「`W` 的性质」而不是「`(W,z)` 的性质」的原因。但它此前**没有任何检查**
——`OmegaZ` 与 Mathlib 的 `Ω` 是两个不同的定义，一个用 `factorization` 求和，
一个用 `primeFactorsList.length`，两者相等需要证明。

同理，§3.2 表格末列写的是 `3 − μ(W)`，而 §3.3 里 `e(N)` 的定义写的是 `3 − ω(W)`；
`card_fibre_eq_omega` 把这两个记号对齐到 Mathlib 的标准 `ω` 上。

### 对结论的影响

无。两条桥都只把「文档里的断言」变成「机器验证的等式」，前提与结论都不动。

### 证据

`lake env lean P3/Combined.lean`（cwd `D:\goldbach\work\lean`）exit 0，
33 行 `#print axioms` 全部 `[propext, Classical.choice, Quot.sound]`。

### 备注

`if_pos` 在 Mathlib 里已弃用（提示改用 `ite_eq_left`），但仍在用；暂不追新，
以免与锁定的 Mathlib rev `fc4f59e5` 不一致。

---

## 2026-12-06（第三轮）— 纤维不交性与差额恒等式：`e(N)` 的来源被机器验证

### 改了什么

`P3/Triple.lean` 新增 4 条定理（`#print axioms` 从 24 条增至 28 条）：

| 定理 | 内容 |
|---|---|
| `fibre_disjoint` | `W₁ ≠ W₂` ⟹ 两个纤维不交 |
| `card_biUnion_fibre` | 并集基数 **等于** 各纤维基数之和（不再是 `≤`） |
| `deficit_eq_sum` | 若各纤维 ≤ 3，则 `3·\|S\| − \|⋃\| = Σ(3 − \|fibre\|)` |
| `deficit_mem` | 每个局部缺陷 ∈ {0,1,2,3} |

### 为什么值得做

§3.3 把三倍计数写成**恒等式** `|𝒜_N| = 3N₃ − e(N)`，并断言 `e(N) = O(N^{4/5})`。
此前 Lean 只有 `|𝒜_N| ≤ 3N₃`（`card_biUnion_fibre_le`）——不等式与恒等式之间的
差额从何而来，**没有任何机器检查**。

新证明的内容是：一对 `(m, n)` 决定乘积 `W = mn`，所以它只属于一个纤维；
于是 `|⋃| = Σ|fibre|` 是**等式**，差额完全来自「单个纤维不足 3 个元素」。
这正好把 `e(N)` 化为 §3.2 表格里那两行退化形状（`q²r`、`q³`）的计数，
是 `e(N) = O(N^{4/5})` 的前提，也是审阅者可能追问「凭什么说 e(N) 只来自退化形状」的答案。

### 对结论的影响

无。(3.1) 与主定理未变；新增的是把 (3.1) 的**来源**机器化。

### 证据

`lake env lean P3/Combined.lean`（cwd `D:\goldbach\work\lean`）exit 0，
输出 28 行 `#print axioms`，全部为 `[propext, Classical.choice, Quot.sound]`
（`pow_length_le_prod` 只需 `[propext]`）。

### 顺带修掉的两个问题

1. `Combined.lean` 重建时曾把每个源文件的 `namespace GoldbachP3 … end GoldbachP3`
   一并拼进同一个命名空间，导致声明名变成 `GoldbachP3.GoldbachP3.*`、且
   `mem_fibre` 重复声明报错。已改为**剥离各源文件的 namespace 开闭行**，外层只留一个。
   这是 `Combined.lean` 生成脚本的缺陷，不是数学问题。
2. `P3/Triple.lean` 里 `mem_fibre` 被写了两次（第一次在 B 组开头，第二次在 B2 组开头），
   已删去后者。

---

## 2026-12-06（第二轮）— Lean 加厚：纤维的精确结构与附录 C 的常数算术

核验顺序 4→2→1→3（可复现 → 形式化 → 自审 → 外部）中的**第 2 步**。
第 4 步（可复现）已在上一轮完成。

### 1. `P3/Triple.lean`：从「纤维 ≤ Ω_z(W)」升级为「纤维 = ω(W)」

**为什么**：原有 `card_fibre_le` 只给出**不等式** `|fibre z W| ≤ Ω_z(W)`，
但 `PAPER.md` §3.2 的表格（`q₁q₂q₃` / `q²r` / `q³` → `3` / `2` / `1`）
用的是**等式**。两者之间的差距正是 `e(N)`，也是审阅者最可能追问的一处。

**改了什么**（新增 6 条定理 + 2 条展开引理）：

| 定理 | 内容 |
|---|---|
| `mem_fibre` | 纤维成员的展开式 |
| `isRoughL_of_dvd` | `z`-rough 沿正除数传递 |
| `fibre_eq_image` | `fibre z W = (W.primeFactors.filter (z < ·)).image (q ↦ (W/q, q))`（**精确**，需 `IsRoughL z W`） |
| `card_fibre_eq` | 该像的基数 |
| `card_fibre_eq_primeFactors_card` | **`(fibre z W).card = ω(W)`** |
| `card_fibre_eq_three` / `_two` / `_one` | §3.2 三行 |

关键点：`q ↦ (W/q, q)` 是双射，因为 `q ∣ W` 强制 `m = W/q`，
且该 `m` 自动是 `z`-rough（`m` 的素因子都是 `W` 的素因子）。

**对结论的影响**：无。主定理只用 `card_fibre_le` 那条不等式；
新增的是把文档里已经成立的等式变成机器验证，并说明 `e(N)` 的来源
（非 `z`-rough 或带重复素因子的 `W`）。

### 2. `P3/Main.lean`：附录 C 的常数算术变成一行 `norm_num`

**为什么**：`density_bound` 把 `P3 * F52 ≤ 0.206248` 当作**假设**，
所以 `0.206248` 从哪来此前没有任何机械检查。这是常数链上唯一一处
「文档说算出来是这么多」的地方。

**改了什么**（新增 6 条）：

```
P3_upper := 1446572 / 10000000        -- 0.1446572，附录 C 的 P₃ 上界
eta0     := 1 / 3125                  -- 5⁻⁵，§6.2 的二阶筛误差
p3f52_inflated_le          : P3_upper * F52_upper / (1 - 2*eta0) <= 206248/1000000
p3f52_le_inflated_ceiling  : P3_upper * F52_upper <= (206248/1000000) * (1 - 2*eta0)
eta0_eq / eta0_lt_eps / final_constant_lt
```

**这一步的余量只有 3.26×10⁻⁸**：精确值是 `0.206247967376...`。
所以**除法必须在包围内部完成**——若先把 `P₃F(5/2)` 按六位小数向上取整再除以
`1−2η₀`，结论会**假**（`0.206116/0.99936 = 0.206248...` 已顶上天花板）。
这正是论文为什么把天花板写在**膨胀后**的量上；这条现在也写进了
`FORMALIZATION.md` §「Two caveats on `density_bound`」。

**对结论的影响**：无。主定理与 `0.206248 < 0.30` 未变。

### 3. `Combined.lean` 与文档同步

- `Combined.lean` 重建：`Basic` + `Density` + `Main` + `Triple` 拼接，
  末尾 **24 条** `#print axioms`（原 11 条）。`lake env lean P3/Combined.lean`
  → exit 0，24 条全部只含 `[propext, Classical.choice, Quot.sound]`
  （`pow_length_le_prod` 只含 `propext`）。
- `FORMALIZATION.md`：表格从 11 条扩到 24 条，按 A/B/C/D 四组重排。
- `VERIFICATION.md` §2.1：同样扩到 24 条，并单列第 21 条为什么值得看。

**证据**：`lake env lean P3/Combined.lean`（cwd `D:\goldbach\work\lean`）
exit 0，输出见提交说明；全仓 MathJax 4.1.3 检查 `total pieces: 3556 bad: 0`。

---

## 2026-12-06 — 结构重组、核验状态页、两处自查修正

### 1. 目录重组：`docs/` 拆成 `final/` 与 `archive/`

**为什么**：`docs/` 里 30 个文件混着「最终结论」与「历史稿、死路记录」，审阅者无法一眼判断该读哪个；
`scripts/` 里 177 个脚本只有 10 个被文档引用。

**改了什么**（全部用 `git mv`，历史保留）：

| 新位置 | 内容 | 数量 |
|---|---|---|
| `final/` | 最终文档包：状态、归约链、复现指南、定理与证明、三篇补篇、`N_0` 三篇 | 10 |
| `archive/` | 历史稿、被取代的版本、死路清单、方法论 | 21 |
| `scripts/` | 仍在用、且产出现行数值的脚本 | 13 |
| `scripts/archive/` | 一次性探索脚本 | 168 |

重命名：`final/24-PROOF-final-v4.md` → `final/24-PROOF-定理与证明.md`（去掉 `final-v4` 这种带版本号的旧名）；
`archive/00-old-index-superseded.md` → `archive/00-old-index.md`。

全仓 91 处交叉引用已自动改写（`D:\goldbach\tools\ghjs\rewrite_refs.py`）。

**对结论的影响**：无。纯结构。

### 2. 新增 `VERIFICATION.md`

**为什么**：此前「已经验证到什么程度」散落在 `FORMALIZATION.md`、`final/00-STATUS.md`、`PAPER.md` §10 三处，
且没有一处把「机器验证 / 数值验证 / 只有论证 / 外部输入」四级列清楚。

**改了什么**：新建一页纸，按四级列出全部条目，每条给脚本名与期望值。

**对结论的影响**：无。只是把已有事实集中。

### 3. 修正 `final/27` 的单调性论证（**真实数学错误**）

**原来的写法**：「$`\bigl(\frac45-a\bigr)\bigl(\frac15+a\bigr)`$ 的导数 $`=\frac35-2a\gt 0`$（因 $`a\le\frac25\lt\frac3{10}`$）」。

**错在哪**：$`\frac25=0.4`$，$`\frac3{10}=0.3`$，**`0.4 < 0.3` 是假的**。分母 $`D(a)`$ 在 $`[0,\frac25]`$ 上先增后减
（$`D(0)=0.16`$、$`D(\frac3{10})=0.25`$、$`D(\frac25)=0.24`$），"分母递增"这一步不成立。

**结论是否受影响**：**不影响**。$`g(a)=N/(3D)`$ 在 $`[0,\frac25]`$ 上仍严格递减：把区间切成
$`[0,\frac3{10}]`$（两项同号，直接得 $`g'\lt 0`$）与 $`[\frac3{10},\frac25]`$（$`\lvert N'D\rvert\ge0.8`$ 而
$`N\lvert D'\rvert\le0.0811`$，仍负），两段合起来即证严格递减。已把完整证明写进 `final/27` 的勘误块。

**证据**：`scripts/h20rigor5_iv.py` 里 `h3_strictly_decreasing()` 断言 `0.8 > 0.0811` 为真；
数值旁证：把 $`[0,\frac25]`$ 等分 $`4\times10^5`$ 份，相邻两点递增的个数为 `0`。

### 4. 修正「区间算术」的用词（**表述过度声称**）

**原来的写法**：`final/27` 开头与 `final/09` 复现指南都称 `h20rigor3.py` 用「**区间算术**」。

**实际做法**：`h20rigor3.py` 是「分段单调性 + 端点极值」的**解析**包围，再用 double 朴素累加求和，
既没有浮点误差记账，也不是区间算术。`n=2\times10^6` 时朴素累加最坏相对误差 $`n\varepsilon\approx4.4\times10^{-10}`$，
区间宽度 $`4.58\times10^{-7}`$，两者只差三个量级，称「严格区间算术」名不副实。

**改了什么**：新增两条名副其实的严格路线，都入库并写进 `VERIFICATION.md`：

| 脚本 | 方法 | $`P_3F(\frac52)`$ |
|---|---|---|
| `scripts/h20rigor4.py` | 单调性 + `math.fsum` 正确舍入 + 显式误差界 $`(n+4)2^{-52}\lvert S\rvert`$ | $`[0.206115626,0.206115761]`$ |
| `scripts/h20rigor5_iv.py` | `mpmath.iv` 真区间算术（dps=60） | $`[0.206114324,0.206117064]`$ |

**结论是否受影响**：不影响。三者区间互相包含，上界最大 $`0.2061171`$，仍远低于 $`0.30`$，余量 $`\ge1.45548`$。

**实现坑（已记入 `final/27` C.5 第 6 条）**：`mpmath.iv` 不接受 `mp.mpf` 直接转区间，
`mp.iv.exp(mp.mpf(x))` 会报 `can only create mpf from zero-width interval`，必须先构造宽度非零的 `mp.iv.mpf([lo,hi])`。

### 5. 新增 `scripts/chk_norm2.py`：归一化恒等式的独立核验

**为什么**：$`\Sigma_{k\le n}J_k(n)=n\omega(n)`$ 是整个 `P_3` 定义的基础，也是历史上出过错的地方
（旧版误用 `5e^{-\gamma}`，错值只移动常数 $`9\times10^{-6}`$，"small enough to be invisible in a sanity check"）。
必须有一条**不依赖任何降维闭式**的独立验证。

**做法**：直接对 $`J_k(n)=(1/k!)\int_{\mathcal D_k}\prod du_i/(u_i(1-\Sigma u_i))`$ 做 $`k`$ 维数值积分，
$`u`$ 倍 Buchstab 函数 $`u\omega(u)`$ 用延迟微分方程 $`w'(u)=w(u-1)/(u-1)`$ 数值积分。

**结果**：$`n=3,4,5`$ 全部吻合，相对差 $`\le1.8\times10^{-31}`$（dps=30 的有效数字全部对上）：
```
n = 5   Σ = 2.80727234134228364368162
        5ω = 2.80727234134228364368162
```

**对结论的影响**：加强。原先只有"引理 A.8 的解析证明 + 一处 21 位吻合"，现在有独立数值路径。

---

## 2026-12-05 — GitHub 数学渲染的三轮故障与修复

### 6. `$...$` 行内公式整段不渲染（**已修**）

**症状**：`$` 连同内部 LaTeX 原样显示为文本（用户 m14459 报告，判断正确）。

**根因（探针 A/B 定案）**：GitHub 只把**左 `$` 前面是空白**的 `$...$` 当行内公式，否则整段按普通文本处理。
表格单元格左边界没有空格，所以表格里的行内公式**全部**失败。

**修法**：全部改为官方明确支持的 `` $`...`$ `` 反引号形式（抗 markdown 冲突），共 **3170 处 / 15 文件**。
脚本 `D:\goldbach\tools\ghjs\fix_inline.py`。提交 `a0ce4d6`、`ddd0bb9`。

### 7. 公式竖排成一列（**已修**）

**根因**：`\tag{x}`。MathJax 4 遇到 `\tag` 会把公式包进 `mjx-mtable` 并给容器设 `width="full"`，
被 GitHub 的 CSS 压塌成窄列。

**修法**：`\tag{x}` → `\qquad(x)`，共 70 处。`\hfill` 是 MathJax 明确不支持的（`Unsupported use of \hfill`），不可替代。

### 8. `Extra open brace or missing close brace`（**已修**）

**根因**：`<` 出现在 `{...}` 花括号组内部（`>` 同理）。

**修法**：围栏内与行内公式里的 `<`/`>` 改为 `\lt`/`\gt`，共 155 + 128 处。提交 `3f3cdf0`。

### 9. `` ```math `` 围栏是唯一完全透明的定界符

**探针结论**：`$$` 块、`$...$` 都会先过 CommonMark，反斜杠被吃掉一层；`` $`...`$ `` 与
`` ```math `` 围栏则原样传输。全仓 261 个 `$$` 块已改为围栏。
**注意**：GitHub 用 **MathJax** 而非 KaTeX；`\lparen`、`\rparen`、`\char`、`\thickspace`、`\medspace`
在 MathJax 里**不存在**，`\Bigl\lbrace`、`\Bigl\lvert` 会报 `Missing or unrecognized delimiter for \Bigl`
（`\Bigl` 只接受字符型定界符）。曾有一轮修复（`9120389`）误用这些命令，**反而制造了错误**，已在事后撤回。

---

## 更早

`2026-12-01` 之前的工作（定理的建立、$`N_0`$ 调研、六条死路的排除）记录在 `archive/` 各文档的开头
与 `final/29`、`final/30`、`final/31` 里。本文件自 `2026-12-05` 起的改动开始逐条记录。

---

## 编辑约定

1. **核心文档只放最终结论**。任何"我们曾经写错过 X"都写到这里，不写进 `final/`。
2. 例外：如果错误本身有教学价值、且读者若不知道就会重犯，可在核心文档留一个简短的「勘误块」，
   但必须同时在本文件留一条完整记录。
3. 每条记录必须能回答：**改了什么、错在哪、结论是否受影响、证据在哪**。
4. 提交时若有实质改动而本文件未更新，视为流程违规。
