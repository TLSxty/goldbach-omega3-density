#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""GitHub Markdown 数学排版体检与修复。

## 为什么需要这个脚本

GitHub 渲染 Markdown 时，先跑 CommonMark，再把数学片段交给 KaTeX。
CommonMark 有一条规则：**反斜杠 + ASCII 标点 = 一个转义**。于是

    \#  ->  #        \{  ->  {        \,  ->  ,
    \}  ->  }        \|  ->  |        \;  ->  ;
    \\  ->  \        \%  ->  %        \!  ->  !

源码里的 LaTeX 到达 KaTeX 时已经少了一层反斜杠。症状正好是三类：

1. `\#` 塌成 `#`
   -> KaTeX: `You can't use 'macro parameter character #' in math mode`

2. `\{` 塌成 `{`，`\Bigl\{` 变成 `\Bigl{`
   -> KaTeX: `Missing or unrecognized delimiter for \Bigl`

3. `\\`（cases / aligned / substack 的行分隔符）塌成 `\`
   -> 行分隔符失效，GitHub 上整段塌成一行或逐字符堆叠

还有一类**不报错但静默出错**：`\,` `\;` `\!` `\|` `\%` 被吃掉后，
间距、范数符号、百分号全部变味。例如

    |\mathcal A_N^*|\ \le\ |\mathcal A_N|\,V_1(z)\,F(\tfrac52)

在 GitHub 上交付给 KaTeX 的其实是

    |A_N^*|\ \le\ |A_N|,V_1(z),F(\tfrac52)

——逗号不是排版噪声，是数学内容被改写了。

## 修法

把数学区域内**紧跟在标点前的反斜杠加倍**。KaTeX 收到的是
「CommonMark 吃一层之后」的文本，加倍正好抵消那一层。

## 为什么修法是幂等的

修复由「交付文本里有确定会让 KaTeX 报错的模式」驱动，而不是由
「源码长什么样」驱动。修好之后 `deliver(源码)` 就等于最初写下的
LaTeX，那些模式全部消失，于是再跑一次不会改动任何东西。
反复运行不会叠加反斜杠。

## 用法

    python scripts/lint_md_math.py            # 体检
    python scripts/lint_md_math.py --check    # 体检，有问题退出码 1（给 CI 用）
    python scripts/lint_md_math.py --fix      # 就地修复
"""

import glob
import os
import re
import sys

# CommonMark 规范里的 ASCII 标点：反斜杠 + 其中任一字符 = 一个转义
PUNCT = set("!\"#$%&'()*+,-./:;<=>?@[\\]^_`{|}~")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SKIP_DIRS = {".git", "node_modules", ".lake", "_build"}


def strip_code(text):
    """把围栏代码块与行内代码换成等长空白（保持偏移量不变）。

    这样代码块里的反斜杠不会被误伤，而后面算出的下标仍能直接回指原文。
    """
    out = list(text)
    for m in re.finditer(r"^```[^\n]*\n.*?^```[ \t]*$", text, re.S | re.M):
        for i in range(m.start(), m.end()):
            if out[i] != "\n":
                out[i] = " "
    for m in re.finditer(r"`[^`\n]+`", text):
        for i in range(m.start(), m.end()):
            out[i] = " "
    return "".join(out)


def math_spans(text):
    """所有数学片段的下标区间：`$...$` 与 `$$...$$` 都算。"""
    spans, i, n = [], 0, len(text)
    while i < n:
        if text.startswith("$$", i):
            j = text.find("$$", i + 2)
            if j < 0:
                break
            spans.append((i, j + 2))
            i = j + 2
            continue
        if text[i] == "$":
            j = text.find("$", i + 1)
            nl = text.find("\n", i)
            if j > 0 and (nl < 0 or j < nl) and j > i + 1:
                spans.append((i, j + 1))
                i = j + 1
                continue
        i += 1
    return spans


def deliver(seg):
    """模拟 CommonMark 的转义规则：`\\` + 标点 -> 标点。"""
    out, i, n = [], 0, len(seg)
    while i < n:
        if seg[i] == "\\" and i + 1 < n and seg[i + 1] in PUNCT:
            out.append(seg[i + 1])
            i += 2
        else:
            out.append(seg[i])
            i += 1
    return "".join(out)


def escape(seg):
    """把紧跟标点的反斜杠加倍，抵消 CommonMark 那一层转义。"""
    out, i, n = [], 0, len(seg)
    while i < n:
        if seg[i] == "\\" and i + 1 < n and seg[i + 1] in PUNCT:
            out.append("\\\\")
        else:
            out.append(seg[i])
        i += 1
    return "".join(out)


# 只放**确定会让 KaTeX 报错**的模式。
# 反斜杠 + 字母本来就不是 CommonMark 转义（\to \ge \in 都安全），不能拿来当判据。
FATAL = [
    (re.compile(r"(?<!\\)#"), "裸 #（KaTeX: macro parameter character #）"),
    (re.compile(r"\\(?:left|right|[Bb]ig[A-Za-z]*)\s*[{}]"), r"\Bigl/\left 缺分隔符"),
    (re.compile(r"(?<!\\)\\[0-9]"), r"行分隔符被压扁成 \+数字"),
    (re.compile(r"(?<!\\)\\[()\[\]]"), r"\+括号（被压扁的 \\( 或 \[）"),
]


def fatal_hits(delivered):
    """交付文本里所有确定会报错的位置。"""
    hits = []
    for rx, label in FATAL:
        for m in rx.finditer(delivered):
            hits.append((m.start(), label))
    return sorted(hits)


def iter_md_files():
    for path in glob.glob(os.path.join(ROOT, "**", "*.md"), recursive=True):
        rel = os.path.relpath(path, ROOT)
        if any(part in SKIP_DIRS for part in rel.split(os.sep)):
            continue
        yield path, rel


def fix_text(raw, max_rounds=8):
    """反复修到交付文本不再有致命模式。返回 (新文本, 改动片段数)。"""
    changed = 0
    for _ in range(max_rounds):
        stripped = strip_code(raw)
        pieces, prev, touched = [], 0, 0
        for a, b in math_spans(stripped):
            seg = raw[a:b]
            if not fatal_hits(deliver(seg)):
                continue
            pieces.append(raw[prev:a])
            pieces.append(escape(seg))
            prev = b
            touched += 1
        if not touched:
            return raw, changed
        pieces.append(raw[prev:])
        raw = "".join(pieces)
        changed += touched
    raise RuntimeError("修了 %d 轮还没收敛，片段里可能有互相抵消的写法" % max_rounds)


def main(argv):
    if "--fix" in argv:
        files = spans = 0
        for path, rel in sorted(iter_md_files()):
            raw = open(path, encoding="utf-8").read()
            new, n = fix_text(raw)
            if not n:
                continue
            assert len(new) >= len(raw), "长度不该变短：%s" % rel
            with open(path, "w", encoding="utf-8", newline="") as f:
                f.write(new)
            print("  %-44s 修复 %d 次片段改写" % (rel, n))
            files += 1
            spans += n
        print("\n共改写 %d 次，涉及 %d 个文件。" % (spans, files))
        print("现在再跑一次不带 --fix 的体检确认干净。")
        return 0

    total = hit = 0
    for path, rel in sorted(iter_md_files()):
        raw = open(path, encoding="utf-8").read()
        stripped = strip_code(raw)
        problems = []
        for a, b in math_spans(stripped):
            delivered = deliver(raw[a:b])
            base = raw[:a].count("\n") + 1
            for pos, label in fatal_hits(delivered):
                line = base + delivered[:pos].count("\n")
                ctx = delivered[max(0, pos - 45):pos + 45].replace("\n", " ")
                problems.append((label, line, ctx))
        if not problems:
            continue
        hit += 1
        total += len(problems)
        print("\n%s  (%d 处)" % (rel, len(problems)))
        seen = {}
        for label, line, ctx in problems:
            seen[label] = seen.get(label, 0) + 1
            if seen[label] <= 3:
                print("    L%-5d %-34s %s" % (line, label, ctx))

    print("\n" + "-" * 62)
    print("受影响文件 %d 个，问题 %d 处。" % (hit, total))
    if total == 0:
        print("数学排版干净。")
        return 0
    if "--check" in argv:
        return 1
    print("运行 `python scripts/lint_md_math.py --fix` 修复。")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
