# Probe E: code-delimited math vs plain-dollar math

A: plain `$$` block — hash and brace and comma are at risk.
$$
T_N=\#\{m\in C_N\},\qquad \{x\},\qquad a\,b,\qquad u\\v
$$

B: ```math fence — same content.
```math
T_N=\#\{m\in C_N\},\qquad \{x\},\qquad a\,b,\qquad u\\v
```

C: inline plain dollar.
C0 $T_N=\#\{m\}$ C1 $\{x\}$ C2 $a\,b$ END

D: inline backtick-dollar.
D0 $`T_N=\#\{m\}`$ D1 $`\{x\}`$ D2 $`a\,b`$ END

E: table with plain dollar in cells.
| col1 | col2 |
|---|---|
| $T_N=\#\{m\}$ | $\{x\}$ |

F: table with backtick-dollar in cells.
| col1 | col2 |
|---|---|
| $`T_N=\#\{m\}`$ | $`\{x\}`$ |

G: backslash-newline inside math fence.
```math
\begin{cases} a & b\\ c & d \end{cases}
```

H: subscript asterisk.
```math
|\mathcal A_N^{*}|=3T_N
```

I: Bigl with brace, plain dollar.
I0 $\Bigl\{x\Bigr\}$ END

J: Bigl with brace, backtick-dollar.
J0 $`\Bigl\{x\Bigr\}`$ END
