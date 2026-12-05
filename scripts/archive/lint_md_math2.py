# -*- coding: utf-8 -*-
"""GitHub 数学排版第三轮修复：数学区里所有星号一律换成 \\ast。

实测结论（PROBE2/3/4，在 GitHub 线上 blob 页逐字节比对交付给 KaTeX 的文本）：
  - 一个片段里出现 **两个** 裸 '*' 时，CommonMark 把它们当强调标记配对，两个都吞掉；
  - 只有一个 '*' 时它落单、反而保留 —— 所以只有部分行坏，看起来像随机；
  - '*' 与 '^{*}' 都挡不住（花括号不在 CommonMark 强调规则的保护范围内）；
  - '\\ast' 完全安全：display / inline、一个 / 两个、与其它星号混用都可以。

同时把 $$ 定界符推到独占一行（否则 GitHub 判为行内公式，\\tag 报错）。
"""
import io, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SKIP = {".git", "node_modules", ".lake", "_build"}


def strip_code(s):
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
    out, i, n = [], 0, len(t)
    while i < n:
        if t.startswith("$$", i):
            j = t.find("$$", i + 2)
            if j < 0:
                break
            out.append((i, j + 2, True)); i = j + 2; continue
        if t[i] == "$":
            j = t.find("$", i + 1); nl = t.find("\n", i)
            if j > 0 and (nl < 0 or j < nl) and j > i + 1:
                out.append((i, j + 1, False)); i = j + 1; continue
        i += 1
    return out


def fix_star(body):
    s = re.sub(r"\^\{\*\}", r"^{\\ast}", body)
    s = re.sub(r"\^\*", r"^{\\ast}", s)
    s = re.sub(r"\*", r"\\ast ", s)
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
            q = "$$" if disp else "$"
            pieces.append(q + nb + q)
        else:
            pieces.append(raw[a:b])
        last = b
    pieces.append(raw[last:])
    return "".join(pieces), n


def fix_display_lines(raw):
    mask = strip_code(raw)
    lines, mlines = raw.split("\n"), mask.split("\n")
    if len(lines) != len(mlines):
        return raw, 0
    out, n = [], 0
    for line, mline in zip(lines, mlines):
        b = mline.strip()
        if b in ("$$", "") or ("$$" not in b):
            out.append(line); continue
        m = re.match(r"^([ \t]*(?:>[ \t]?)*)", line)
        prefix = m.group(1)
        body = line[len(prefix):].strip()
        cnt = body.count("$$")
        if cnt == 1 and body.startswith("$$"):
            rest = body[2:].strip()
            if rest:
                out += [prefix + "$$", prefix + rest]; n += 1; continue
        elif cnt == 1 and body.endswith("$$"):
            rest = body[:-2].strip()
            if rest:
                out += [prefix + rest, prefix + "$$"]; n += 1; continue
        elif cnt == 2 and body.startswith("$$") and body.endswith("$$"):
            mid = body[2:-2].strip()
            if mid:
                out += [prefix + "$$", prefix + mid, prefix + "$$"]; n += 1; continue
        out.append(line)
    return "\n".join(out), n


def main():
    do_fix = "--fix" in sys.argv
    tot_s = tot_d = files = 0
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
                tot_s += ns; tot_d += nd; files += 1
                print("  %-42s 星号 %2d  行内公式 %2d" % (rel, ns, nd))
                if do_fix:
                    io.open(p, "w", encoding="utf-8", newline="").write(new)
    print("---")
    print("需修星号的数学片段: %d 个；$$ 未独占行: %d 处；文件 %d 个" % (tot_s, tot_d, files))
    if not do_fix:
        print("（未写入，加 --fix 才改）")


main()