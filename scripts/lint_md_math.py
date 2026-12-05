#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
lint_md_math.py — 让 Markdown 里的数学公式对 CommonMark 反斜杠转义免疫。

问题
====
GitHub 的渲染顺序是「先 CommonMark，再交给数学引擎」。CommonMark 有一条规则：

    反斜杠 + ASCII 标点  ==  一个转义字符

因此 ``\\#`` 到达数学引擎时已经是 ``#``，``\\{`` 变成 ``{``，``\\,`` 变成 ``,``。
三类后果：

  * 报错 ``You can't use 'macro parameter character #'``
  * 报错 ``Missing or unrecognized delimiter for \\Bigl``
  * 静默错误：``\\,`` 变 ``,``，公式能渲染但内容被改写（最难发现）
  * 塌行：``\\\\`` 变 ``\\``，cases / aligned / substack 的换行丢失

**加倍反斜杠并不稳妥。** 实测在 GitHub blob 页上，服务端交付给数学引擎的文本
已经是一层处理后的（看起来正确），但同一个公式若再按同一规则处理一遍，会精确
复现上述报错。层数不受我们控制（浏览器扩展、翻译插件、客户端二次渲染都会加
一层）。加倍只在「恰好一层」时正确，两层时反而坏得更彻底。

本脚本的立场
============
**让数学片段里根本不出现「反斜杠 + ASCII 标点」。** 不含标点的命令无论过几层
转义都原样通过，因此对客户端行为完全免疫。

替换表（左侧会被 CommonMark 吃掉；右侧实测 KaTeX 可渲染且不含标点）
===================================================================
    \\,          -> \\thinspace
    \\!          -> \\negthinspace
    \\;          -> \\thickspace
    \\\\  (换行)  -> \\cr            可带可选间距：\\\\\\\\[2pt] -> \\cr[2pt]
    \\{          -> \\lbrace
    \\}          -> \\rbrace
    \\|          -> \\lVert ... \\rVert（成对）/ \\mid（落单）
    \\#          -> \\char"23
    \\%          -> \\char"25
    *            -> \\ast            （裸星号会被当强调标记配对吃掉）

注意 ``\\char"23`` 里的 ``"`` 不在反斜杠之后，不会被转义，是安全的写法。

用法
====
    python scripts/lint_md_math.py            # 只体检
    python scripts/lint_md_math.py --check    # 有可修之处则退出码 1
    python scripts/lint_md_math.py --fix      # 就地修复
"""

from __future__ import annotations

import os
import re
import sys

#: CommonMark 认为可被反斜杠转义的 ASCII 标点。
PUNCT = set("!\"#$%&'()*+,-./:;<=>?@[\\]^_`{|}~")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT_FILES = ["README.md", "PAPER.md", "NOTICE.md", "FORMALIZATION.md", "LICENSING.md"]

#: 单反斜杠 + 标点 的替换表（键是标点字符本身）。
#:
#: 全部替换项都已在 MathJax（base+ams）下逐条验证：源码形态与「过一遍 CommonMark
#: 转义」后的形态都能正确渲染，且两者的 SVG 逐字节相同。见 docs/09 §7.3。
#:
#: 曾经的错误值（提交 9120389 引入，已废止）：
#:   ";" -> "\\thickspace"    MathJax 里没有 \thickspace
#:   "#" -> '\\char"23'        MathJax 里没有 \char
#:   "%" -> '\\char"25'        同上
SINGLE = {
    ",": "\\mspace{3mu}",      # \thinspace 亦可；\mspace{3mu} 与 \, 渲染逐字相同
    "!": "\\mspace{-3mu}",     # \negthinspace 亦可
    ";": "\\mspace{5mu}",      # 不要用 \thickspace（不存在）
    "{": "\\lbrace",
    "}": "\\rbrace",
    "#": "\\text{#}",          # 不要写 \text{\#}：会多画一个反斜杠
    "%": "\\text{%}",          # 同上
}


# --------------------------------------------------------------------------
# Markdown 结构
# --------------------------------------------------------------------------

def strip_code(text: str) -> str:
    """把围栏代码块与行内代码换成等长空白，保持偏移量。"""
    out = []
    i, n = 0, len(text)
    while i < n:
        if text.startswith("```", i):
            j = text.find("```", i + 3)
            if j < 0:
                out.append(" " * (n - i))
                break
            out.append(" " * (j + 3 - i))
            i = j + 3
        elif text[i] == "`":
            j = text.find("`", i + 1)
            nl = text.find("\n", i + 1)
            if j < 0 or (nl >= 0 and nl < j):
                out.append(text[i])
                i += 1
            else:
                out.append(" " * (j + 1 - i))
                i = j + 1
        else:
            out.append(text[i])
            i += 1
    return "".join(out)


def math_spans(text: str) -> list[tuple[str, int, int, str]]:
    """返回 (类型, 起点, 终点, 公式体)，类型为 'd' 或 'i'。"""
    masked = strip_code(text)
    spans = []
    i, n = 0, len(masked)
    while i < n:
        if masked.startswith("$$", i):
            j = masked.find("$$", i + 2)
            if j < 0:
                break
            spans.append(("d", i, j + 2, text[i + 2:j]))
            i = j + 2
        elif masked[i] == "$":
            j = masked.find("$", i + 1)
            if j < 0:
                break
            if "\n" in masked[i:j]:
                i += 1
                continue
            spans.append(("i", i, j + 1, text[i + 1:j]))
            i = j + 1
        else:
            i += 1
    return spans


# --------------------------------------------------------------------------
# 核心：按反斜杠游程解析
# --------------------------------------------------------------------------
# 游程长度 k 的含义（本仓库当前处于「已加倍一轮」的状态，两种都要吃得下）：
#   k >= 4  -> 一个换行符（``\\\\``），可能带 [2pt] 这种可选间距
#   k == 2  -> 「一个被转义的反斜杠 + 标点」，即 ``\\{`` 代表 ``\{``
#   k == 1  -> 普通的 ``\x``
# 只要紧跟的字符是标点，无论 k 是多少，最终都要换成一个不含标点的命令。

def _rewrite_run(k: int, c: str | None, nxt: str | None, out: list[str]) -> int:
    """处理一个反斜杠游程；返回需要一并吃掉的后继字符数。"""
    if k >= 4:
        # 换行
        out.append("\\cr")
        return 0
    if c is None:
        out.append("\\" * k)
        return 0
    if c in SINGLE:
        out.append(SINGLE[c])
        # 控制词后面紧跟字母会被粘成另一个控制词（\lbracen），补一个空格断开
        if nxt is not None and (nxt.isalpha() or nxt.isdigit()):
            out.append(" ")
        return 1
    if c == "|":
        # 注意：这里可能是 ``\|``（单反斜杠 + 竖线 = 绝对值/范数）,
        # 也可能是 ``\\|``（两个反斜杠 + 竖直 = 上一轮误加倍的结果）。
        # 两者语义相同，都要落成 \lVert / \rVert 的成对形态。
        out.append("\x00BAR\x00")
        return 1
    # 其余标点：保持单反斜杠形态（少数如 \& \$ \_ 在数学里本就少见）
    if c in PUNCT:
        out.append("\\" + c)
        return 1
    out.append("\\" * k)
    return 0


def fix_body(body: str) -> str:
    # 1) 裸星号一律变 \ast（片段内两个星号会被强调配对吞掉）
    s = re.sub(r"\^\{\*\}", "^{\\\\ast}", body)
    s = re.sub(r"\^\*", "^{\\\\ast}", s)
    s = s.replace("*", "\\ast ")

    # 2) 反斜杠游程
    out: list[str] = []
    i, n = 0, len(s)
    while i < n:
        if s[i] != "\\":
            out.append(s[i])
            i += 1
            continue
        k = 0
        while i + k < n and s[i + k] == "\\":
            k += 1
        j = i + k
        c = s[j] if j < n else None
        eaten = _rewrite_run(k, c, s[j + 1] if j + 1 < n else None, out)
        i = j + eaten
        # 换行带可选间距：\cr[2pt]
        if k >= 4 and c == "[":
            e = s.find("]", j)
            if e > 0 and e - j <= 12:
                out.append(s[j:e + 1])
                i = e + 1

    t = "".join(out)

    # 3) | 的成对处理：split 之后 parts 交替为「内容 / 两条竖线之间的文本」，
    #    奇数下标是内容（包进 \lVert…\rVert），偶数下标是竖线之间的原文（必须原样保留）。
    if "\x00BAR\x00" in t:
        parts = t.split("\x00BAR\x00")
        if len(parts) % 2 == 0:
            # 落单的竖线：保守起见退回 \mid，不吞任何内容
            t = "\\mid ".join(parts)
        else:
            buf = [parts[0]]
            for m in range(1, len(parts)):
                if m % 2 == 1:
                    buf.append("\\lVert" + parts[m])
                else:
                    buf.append("\\rVert" + parts[m])
            t = "".join(buf)

    # 4) 控制词后面紧跟字母或数字会被粘成另一个控制词（\lVertI -> \lVertI），补空格断开
    t = re.sub(
        r"\\(lbrace|rbrace|lVert|rVert|thinspace|negthinspace|thickspace|cr|mid)(?=[A-Za-z0-9])",
        r"\\\1 ",
        t,
    )
    return t


def residue(body: str) -> list[str]:
    """片段里仍然存在的、会被 CommonMark 吃掉的「反斜杠 + 标点」。"""
    bad = []
    for m in re.finditer(r"\\+(.)", body, re.S):
        if m.group(1) in PUNCT:
            bad.append(m.group(0))
    return bad


# --------------------------------------------------------------------------
# 遍历
# --------------------------------------------------------------------------

def targets() -> list[str]:
    files = []
    for name in ROOT_FILES:
        p = os.path.join(ROOT, name)
        if os.path.exists(p):
            files.append(p)
    docs = os.path.join(ROOT, "docs")
    if os.path.isdir(docs):
        for name in sorted(os.listdir(docs)):
            if name.endswith(".md"):
                files.append(os.path.join(docs, name))
    return files


def table_pipes(path: str, text: str) -> list[tuple[int, str, str]]:
    """表格单元格内的数学片段若含裸 ``|``，GFM 会在那里切断单元格。

    返回 ``(行号, 旧行, 新行)``。修复方式：单元格内的数学片段把裸竖线换成
    ``\\vert``，把成对的 ``\\|…\\|`` 换成 ``\\lvert…\\rvert``。这两种写法的
    渲染结果与裸竖线、``\\|`` 逐字节相同（见 docs/09 §7.3），但都不含
    「反斜杠 + ASCII 标点」，对 CommonMark 免疫。
    """
    out: list[tuple[int, str, str]] = []
    in_table = False
    for i, line in enumerate(text.split("\n"), 1):
        s = line.strip()
        if s.startswith("|") and s.endswith("|"):
            in_table = True
        elif not s:
            in_table = False
        if not (in_table and s.startswith("|")):
            continue

        def fix_cell(m: "re.Match[str]") -> str:
            body = m.group(0)
            if "|" not in body:
                return body
            body = re.sub(r"\\\|([^|]*?)\\\|", r"\\lvert \1\\rvert ", body)
            body = re.sub(r"(?<!\\)\|", r"\\vert ", body)
            return body

        new = re.sub(r"\$[^$\n]*\$", fix_cell, line)
        if new != line:
            out.append((i, line, new))
    return out



def process(path: str, do_fix: bool) -> tuple[int, int, list[str]]:
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    spans = math_spans(text)
    changed = 0
    left = 0
    samples: list[str] = []
    pieces = []
    last = 0
    for typ, a, b, body in spans:
        new_body = fix_body(body)
        r = residue(new_body)
        if r:
            left += 1
        if new_body != body:
            changed += 1
            if len(samples) < 3:
                samples.append("%s  ->  %s" % (body.strip()[:52], new_body.strip()[:52]))
            pieces.append(text[last:a])
            pieces.append(("$$" if typ == "d" else "$") + new_body + ("$$" if typ == "d" else "$"))
            last = b
    if changed:
        pieces.append(text[last:])
        text = "".join(pieces)
        if do_fix:
            with open(path, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(text)

    # 第二遍：表格单元格里的裸竖线会把单元格切断，规则与上面不同（换成 \vert）
    rows = table_pipes(path, text)
    if rows:
        lines = text.split("\n")
        for lineno, old, new in rows:
            lines[lineno - 1] = new
            if len(samples) < 6:
                samples.append("表格 L%d: %s  ->  %s" % (lineno, old.strip()[:46], new.strip()[:46]))
        text = "\n".join(lines)
        changed += len(rows)
        if do_fix:
            with open(path, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(text)

    return changed, left, samples


def main(argv: list[str]) -> int:
    do_fix = "--fix" in argv
    check = "--check" in argv

    total = 0
    left_total = 0
    files_touched = 0
    for path in targets():
        n, left, samples = process(path, do_fix)
        left_total += left
        if n:
            total += n
            files_touched += 1
            print("%-42s %3d 个片段" % (os.path.relpath(path, ROOT), n))
            for s in samples:
                print("      %s" % s)
    print("---")
    if total == 0:
        print("数学片段内已没有「反斜杠 + ASCII 标点」，对转义层数免疫。")
        print("表格单元格内也没有会切断单元格的裸竖线。")
    else:
        print("%s %d 个片段，涉及 %d 个文件" % ("已修复" if do_fix else "需修复", total, files_touched))
        if not do_fix:
            print("（未写入，加 --fix 才改）")
    if left_total:
        print("仍有 %d 个片段残留标点组合，需人工看。" % left_total)
        return 1
    return 0 if (do_fix or total == 0) else (1 if check else 0)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
