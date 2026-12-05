# Probe R — 渲染 A/B 对照（临时文件，用完即删）

**请你只看这张表，然后一句话告诉我哪些编号是坏的。**

“坏”指三种情况之一：**① 显示成红色报错文字**（例如 `Extra open brace or missing close brace`）、**② 被挤成很窄的竖条**（一个字一行）、**③ 根本没显示**。
正常的样子就是普通横排公式。

每组第一行是构造，第二行是它的“保守改写”，用来判断是不是某个命令引起的。

---

## 1 · 纯 `\tag`

```math
a=b \tag{1}
```

```math
a=b \qquad (1)
```

## 2 · `\bigl(` 与 `\bigr)`（3.2 那个报错块的片段）

```math
O\bigl((N/z)^{1/3}\bigr)
```

```math
O\left((N/z)^{1/3}\right)
```

## 3 · `\Bigl\lbrace` 与 `\lbrace`（5.1 那个报错块的片段）

```math
\mathcal D_k=\Bigl\lbrace(u_1):\ u_i\ge\tfrac15\Bigr\rbrace
```

```math
\mathcal D_k=\Bigl\{(u_1):\ u_i\ge\tfrac15\Bigr\}
```

## 4 · `\textstyle`

```math
a\ \textstyle\sum b
```

## 5 · `\substack{...\cr ...}`（7.1 里的）

```math
\sum_{\substack{d\mid\mathcal P(z)\cr d\le D}} x
```

```math
\sum_{\substack{d\mid\mathcal P(z)\\ d\le D}} x
```

## 6 · `\thinspace` 与 `\#\lbrace`

```math
x\thinspace y=z
```

```math
x\,y=z
```

## 7 · 真实公式 · (3.1) · PAPER.md:163

```math
|\mathcal A_N|=3N_3-e(N),\qquad |\mathcal A_N^{\ast}|=3T_N-e^{\ast}(N). \tag{3.1}
```

## 8 · 真实公式 · (3.2) · PAPER.md:195 · 用户报“5.1 类”报错

```math
e(N)\ \ll\ \sum_{z<q\le(2N/3z)^{1/2}}\frac{2N}{3q^2}+O\bigl((N/z)^{1/3}\bigr)\ \ll\ \frac Nz=N^{4/5}. \tag{3.2}
```

## 9 · 真实公式 · 5.1 · PAPER.md:244 · 用户报“5.1 类”报错

```math
\mathcal D_k=\Bigl\lbrace(u_1,\dots,u_{k-1}):\ u_i\ge\tfrac15,\ \textstyle\sum_{i<k}u_i\le\tfrac45\Bigr\rbrace
```

## 10 · 真实公式 · (6.1) · PAPER.md:397 · 用户报“7.1 类”竖排

```math
|\mathcal A_N^{\ast}|\ \le\ |\mathcal A_N|\thinspace V_1(z)\thinspace F(\tfrac52)\thinspace(1+o(1))\ \le\ 3N_3\thinspace V_1\thinspace F(\tfrac52)(1+o(1)). \tag{6.1}
```

## 11 · 真实公式 · (6.2) · PAPER.md:449 · 用户报“7.1 类”竖排

```math
|C_N|=|I_z|\thinspace V_1(z)\thinspace(1+\eta),\qquad |\eta|\le\eta_0\thinspace(1+O(\log L/L)),\qquad \eta_0:=5^{-5}=3.2\times10^{-4}. \tag{6.2}
```

## 12 · 真实公式 · (7.1) · PAPER.md:491 · 用户报竖排

```math
\sum_{\substack{d\mid\mathcal P(z)\cr d\le D}}\Bigl\vert\#\lbrace(m,n)\in\mathcal A_N:\ mn\equiv N\ (d)\rbrace-\frac{|\mathcal A_N|}{\varphi(d)}\Bigr\vert\ \ll\ \frac{N}{L^{A-1}} . \tag{7.1}
```

## 13 · 真实公式 · (7.2) · PAPER.md:507 · 用户报“7.1 类”竖排

```math
\sum_{\substack{q\le Q\cr(q,D)=1}}\max_{(a,q)=1}\bigl\vert\Delta_{\alpha,\beta}(M,N;q,a)\bigr\vert\ \ll\ \frac{X}{(\log X)^A}, \tag{7.2}
```

---

**怎么回**：直接写编号即可，例如「1、3、8、9、10、11、12、13 坏，其余正常」。
如果所有真实公式都坏、而 1–6 全正常，也请照样说，那同样是有用的信息。
