#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
fix_math_blocks.py — 修 display 公式的结构问题（与反斜杠无关的那一类）。

三个问题
========
1. 相邻的 ``$$...$$`` 之间没有空行。GitHub 的 math 解析器在块级结构里遇到
   ``$$`` 紧跟 ``$$`` 时会退化：有的版本把整组当行内文本原样吐出（就是
   「$$ 原样显示在正文里」那个现象）。两块之间必须隔一个空行。

2. ``\\tag{...}`` 出现在**行内**公式里。``\\tag`` 只在 display 模式合法，
   行内会报 ``\\tag works only in display equations``。

3. ``$$`` 与公式体写在同一行（``$$ x=1 $$``）。GitHub 要求 ``$$`` 独占一行，
   否则判定为行内公式，于是 ``\\tag`` 报错、``\\qquad`` 不生效、`\\substack`
   的换行也会塌。

做法
====
在 ``blockquote`` / 列表缩进下也能正确工作：所有插入的换行都带上同样的前缀。

用法
====
    python scripts/fix_math_blocks.py            # 体检
    python scripts/fix_math_blocks.py --fix      # 就地修
"""

from __future__ import annotations

import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT_FILES = ["README.md", "PAPER.md", "NOTICE.md", "FORMALIZATION.md", "LICENSING.md"]

PREFIX = re.compile(r"^([ \t]*(?:>[ \t]?)*)")


def prefixes(text: str) -> list[str]:
    """每一行的块级前缀（引用符号 + 缩进）。"""
    return [PREFIX.match(line).group(1) for line in text.split("\n")]


def strip_code(text: str) -> str:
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
        else:
            out.append(text[i])
            i += 1
    return "".join(out)


def fix_adjacent(lines: list[str], pre: list[str]) -> int:
    """在两个紧邻的 ``$$`` 块之间插入空行（引用块内同样处理）。"""
    added = 0
    i = 0
    n = len(lines)
    while i < n - 1:
        a = lines[i][len(pre[i]):].strip()
        b = lines[i + 1][len(pre[i + 1]):].strip()
        if a == "$$" and b == "$$":
            # 上一条是关闭、下一条是开启 -> 中间需要空行
            body = pre[i].rstrip()
            lines.insert(i + 1, body if body else "")
            pre.insert(i + 1, body)
            added += 1
            i += 2
            continue
        i += 1
    return added


def split_same_line(lines: list[str], pre: list[str]) -> int:
    """把 ``$$ x=1 $$`` 拆成三行。"""
    changed = 0
    i = 0
    while i < len(lines):
        line = lines[i]
        body = line[len(pre[i]):]
        if body.startswith("$$") and body.rstrip().endswith("$$") and len(body.strip()) > 4:
            inner = body[2:].rstrip()
            inner = inner[:-2].rstrip()
            if inner:
                p = pre[i].rstrip()
                lines[i:i + 1] = [p + "$$", p + inner, p + "$$"]
                pre[i:i + 1] = [p, p, p]
                changed += 1
                i += 3
                continue
        i += 1
    return changed


def main(argv: list[str]) -> int:
    do_fix = "--fix" in argv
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

    total_adj = 0
    total_same = 0
    for path in files:
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        lines = text.split("\n")
        pre = prefixes(text)
        a = fix_adjacent(lines, pre)
        b = split_same_line(lines, pre)
        if a or b:
            total_adj += a
            total_same += b
            print("%-44s 相邻 %d 处, 同行 %d 处" % (os.path.relpath(path, ROOT), a, b))
            if do_fix:
                with open(path, "w", encoding="utf-8", newline="\n") as fh:
                    fh.write("\n".join(lines))

    print("---")
    if not (total_adj or total_same):
        print("display 公式结构已合规。")
        return 0
    print("%s：相邻 %d 处，同行 %d 处" % ("已修复" if do_fix else "需修复", total_adj, total_same))
    if not do_fix:
        print("（未写入，加 --fix 才改）")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
