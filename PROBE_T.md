# Probe T — 最后确认 4 项

只回四个判断，谢谢。每组说「A 正常 / B 正常 / 都正常 / 都坏」即可。

---

## 1 · `\gt` 可用吗

A

```math
\sum_{i \gt k} u_i
```

B

```math
P^-(m) \gt z
```

---

## 2 · 花括号里用 `\gt`（带 `\substack` 的复杂情形）

A

```math
d \lt z^2
```

B

```math
\sum_{d\le D,\ \ell(d) \gt D_1} \sup_{y\le x}\max_{(a,d)=1} \Bigl\vert \Delta(y;d,a)\Bigr\vert
```

---

## 3 · `\qquad(编号)` 的排版观感

A · 编号紧贴公式末尾

```math
|\mathcal A_N|=3N_3-e(N),\qquad |\mathcal A_N^{\ast}|=3T_N-e^{\ast}(N). \qquad(3.1)
```

B · 编号用 `\hfill` 推到最右

```math
|\mathcal A_N|=3N_3-e(N),\qquad |\mathcal A_N^{\ast}|=3T_N-e^{\ast}(N). \hfill(3.1)
```

---

## 4 · 引用块里的公式（真实引用块，不是模拟）

下面两个在 `>` 引用块里，且已把 `<` 换成 `\lt`、`\tag` 换成 `\qquad`：

> ```math
> \sum_{z \lt q\le(2N/3z)^{1/2}}\frac{2N}{3q^2}+O\bigl((N/z)^{1/3}\bigr)\ \ll\ \frac Nz=N^{4/5}. \qquad(3.2)
> ```

> ```math
> \sum_{\substack{q\le Q\cr(q,D)=1}}\max_{(a,q)=1}\bigl\vert\Delta_{\alpha,\beta}(M,N;q,a)\bigr\vert\ \ll\ \frac{X}{(\log X)^A}, \qquad(7.2)
> ```
