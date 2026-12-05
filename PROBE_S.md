# Probe S — 第二轮 A/B（临时文件，用完即删）

**只看 A/B 对，告诉我坏的编号。**

---

## 组 A · `<` 是不是元凶

1

```math
a<b
```

2

```math
a < b
```

3

```math
a \lt b
```

4

```math
z<q\le X
```

5

```math
z \lt q\le X
```

6

```math
\sum_{i<k}u_i
```

7

```math
\sum_{i \lt k}u_i
```

---

## 组 B · (3.2) 整式拆解（原式含 `z<q`，报过 Extra open brace）

8 · 原式，去掉 `\tag`，`<` 保留

```math
e(N)\ \ll\ \sum_{z<q\le(2N/3z)^{1/2}}\frac{2N}{3q^2}+O\bigl((N/z)^{1/3}\bigr)\ \ll\ \frac Nz=N^{4/5}.
```

9 · 同样去 `\tag`，再把 `<` 换成 `\lt`

```math
e(N)\ \ll\ \sum_{z \lt q\le(2N/3z)^{1/2}}\frac{2N}{3q^2}+O\bigl((N/z)^{1/3}\bigr)\ \ll\ \frac Nz=N^{4/5}.
```

---

## 组 C · 5.1 整式（原式含 `\sum_{i<k}`，报过 Extra open brace）

10 · 原式，`<` 保留

```math
\mathcal D_k=\Bigl\lbrace(u_1,\dots,u_{k-1}):\ u_i\ge\tfrac15,\ \textstyle\sum_{i<k}u_i\le\tfrac45\Bigr\rbrace
```

11 · 同样把 `<` 换成 `\lt`

```math
\mathcal D_k=\Bigl\lbrace(u_1,\dots,u_{k-1}):\ u_i\ge\tfrac15,\ \textstyle\sum_{i \lt k}u_i\le\tfrac45\Bigr\rbrace
```

---

## 组 D · 把 `\tag` 换成 `\qquad(编号)` 之后，竖排是否消失

12 · (3.1)

```math
|\mathcal A_N|=3N_3-e(N),\qquad |\mathcal A_N^{\ast}|=3T_N-e^{\ast}(N). \qquad(3.1)
```

13 · (7.2)

```math
\sum_{\substack{q\le Q\cr(q,D)=1}}\max_{(a,q)=1}\bigl\vert\Delta_{\alpha,\beta}(M,N;q,a)\bigr\vert\ \ll\ \frac{X}{(\log X)^A}, \qquad(7.2)
```

14 · (7.1)

```math
\sum_{\substack{d\mid\mathcal P(z)\cr d\le D}}\Bigl\vert\#\lbrace(m,n)\in\mathcal A_N:\ mn\equiv N\ (d)\rbrace-\frac{|\mathcal A_N|}{\varphi(d)}\Bigr\vert\ \ll\ \frac{N}{L^{A-1}} . \qquad(7.1)
```

---

**预期**：如果我的判断对，应该是 1、2、4、6、8、10 坏，3、5、7、9、11 好，12、13、14 全是正常横排。
如果实际不是这样，也照实说，我按实际结果改。
