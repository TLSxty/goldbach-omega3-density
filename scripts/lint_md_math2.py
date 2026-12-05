# -*- coding: utf-8 -*-
"""GitHub 数学排版第二轮修复。

两类真问题：
1. 数学区里的裸 * （既不在 ^ 之后、也没被 {} 包住）——同一个片段里出现两个时
   CommonMark 会把它们当强调标记**配对吞掉**，于是 \\mathcal A_N^* 变成 A_N^_。
2. $$ 与公式内容写在同一行——GitHub 判为**行内**公式，\\tag 报
   "\\tag works only in display equations"。

用法：python lint_md_math2.py [--fix]
"""
import io, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SKIP = {".git", "node_modules", ".lake", "_build"}


def strip_code(s):
    """把围栏代码块与行内代码替换成等长空白，保持偏移量不变。"""
    out = list(s)
    for m in re.finditer(r"^```[^\n]*\n.*?^```[ \t]*$", s, re.S | re.M):
        for i in range(m.start(), m.end()):
            if out[i] != "\n":
                out[i] = " "
    for m in re.finditer(r"`[^`\n]+`", s):
        for i in range(m.start(), m.end()):
            out[i] = " "
    return "".join(out)


def spans(t):
    """返回 (start, end, is_display) 列表。"""
    out, i, n = [], 0, len(t)
    while i < n:
        if t.startswith("$$", i):
            j = t.find("$$", i + 2)
            if j < 0:
                break
            out.append((i, j + 2, True))
            i = j + 2
            continue
        if t[i] == "$":
            j = t.find("$", i + 1)
            nl = t.find("\n", i)
            if j > 0 and (nl < 0 or j < nl) and j > i + 1:
                out.append((i, j + 1, False))
                i = j + 1
                continue
        i += 1
    return out


def fix_star(body):
    """^* -> ^{*}；其余裸 * -> \\ast （绝不产生 ^**）。"""
    s = re.sub(r"\^(?!\{)\*", "^{*}", body)              # ^*  ->  ^{*}
    s = re.sub(r"(?<![\\^])\*(?!\})", r"\\ast ", s)      # 裸 * -> \ast
    return s


def fix_star_all(raw):
    t = strip_code(raw)
    pieces, last, n = [], 0, 0
    for a, b, disp in spans(t):
        off = 2 if disp else 1
        body = raw[a + off:b - off]
        nb = fix_star(body)
        pieces.append(raw[last:a])
        if nb != body:
            n += 1
            pieces.append(("$$" if disp else "$") + nb + ("$$" if disp else "$"))
        else:
            pieces.append(raw[a:b])
        last = b
    pieces.append(raw[last:])
    return "".join(pieces), n


def fix_display_lines(raw):
    """逐行拆分，尊重 > 引用前缀与列表缩进。"""
    mask = strip_code(raw)
    lines, mlines = raw.split("\n"), mask.split("\n")
    if len(lines) != len(mlines):
        return raw, 0
    out, n = [], 0
    for line, mline in zip(lines, mlines):
        b = mline.strip()
        if b in ("$$", "") or ("$$" not in b):
            out.append(line)
            continue
        m = re.match(r"^([ \t]*(?:>[ \t]?)*)", line)
        prefix = m.group(1)
        body = line[len(prefix):].strip()
        cnt = body.count("$$")
        if cnt == 1 and body.startswith("$$"):
            rest = body[2:].strip()
            if rest:
                out += [prefix + "$$", prefix + rest]
                n += 1
                continue
        elif cnt == 1 and body.endswith("$$"):
            rest = body[:-2].strip()
            if rest:
                out += [prefix + rest, prefix + "$$"]
                n += 1
                continue
        elif cnt == 2 and body.startswith("$$") and body.endswith("$$"):
            mid = body[2:-2].strip()
            if mid:
                out += [prefix + "$$", prefix + mid, prefix + "$$"]
                n += 1
                continue
        out.append(line)
    return "\n".join(out), n


def main():
    do_fix = "--fix" in sys.argv
    tot_s = tot_d = 0
    files = 0
    for dp, dirs, fs in os.walk(ROOT):
        dirs[:] = [d for d in dirs if d not in SKIP]
        for fn in sorted(fs):
            if not fn.endswith(".md"):
                continue
            p = os.path.join(dp, fn)
            rel = os.path.relpath(p, ROOT)
            raw = io.open(p, encoding="utf-8").read()
            new, ns = fix_star_all(raw)
            new, nd = fix_display_lines(new)
            if new != raw:
                tot_s += ns
                tot_d += nd
                files += 1
                print("  %-42s 星号 %2d  行内公式 %2d" % (rel, ns, nd))
                if do_fix:
                    io.open(p, "w", encoding="utf-8", newline="").write(new)
    print("---")
    print("含裸星号的数学片段: %d 个；$$ 未独占行: %d 处；文件 %d 个" % (tot_s, tot_d, files))
    if not do_fix:
        print("（未写入，加 --fix 才改）")


main()