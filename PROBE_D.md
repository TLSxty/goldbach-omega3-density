# PROBE D

One candidate per block, so nothing can pair up.

**D01** single hash escaped
$$
\#\{x\}
$$

**D02** text mode with escaped hash
$$
\text{\#}\{x\}
$$

**D03** text mode with bare hash
$$
\text{#}\{x\}
$$

**D04** doubled backslash hash
$$
\\#\{x\}
$$

**D05** Bigl with escaped brace
$$
\Bigl\{ x \Bigr\}
$$

**D06** Bigl with doubled backslash brace
$$
\Bigl\\{ x \Bigr\\}
$$

**D07** Bigl with lbrace
$$
\Bigl\lbrace x \Bigr\rbrace
$$

**D08** Bigl with lparen
$$
\Bigl\lparen x \Bigr\rparen
$$

**D09** Bigl with plain paren
$$
\Bigl( x \Bigr)
$$

**D10** char command
$$
\char35\{x\}
$$

**D11** thin space single
$$
a\,b
$$

**D12** thin space doubled
$$
a\\,b
$$

**D13** semicolon space single
$$
a\;b
$$

**D14** thickspace
$$
a\thickspace b
$$

**D15** colon space
$$
a\:b
$$

**D16** mid
$$
a\mid b
$$

**D17** lVert
$$
\lVert x\rVert
$$

**D18** substack doubled backslash
$$
\sum_{\substack{a\\b}} x
$$

**D19** substack cr
$$
\sum_{\substack{a\cr b}} x
$$

**D20** cases doubled backslash
$$
\begin{cases} a & b\\ c & d \end{cases}
$$

**D21** cases cr
$$
\begin{cases} a & b\cr c & d \end{cases}
$$

**D22** tag
$$
x=1 \tag{1}
$$