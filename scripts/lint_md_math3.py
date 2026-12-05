# -*- coding: utf-8 -*-
"""最小修复：只碰两类会被翻译插件破坏的构造。
  A. 定界符命令（\\Bigl \\Bigr \\bigl \\bigr \\Big \\big \\Bigg \\bigg \\left \\right）
     后紧跟 ASCII 定界符 ( ) [ ] | { } —— 改用 \\lparen \\rparen \\lbrack \\rbrack
     \\vert \\lbrace \\rbrace（这些控制序列不含 ASCII 标点，翻译插件不会动）。
  B. \\char"XY —— 十六进制的 ASCII 引号会被翻成全角引号，改成十进制 \\charNN。
其余一律不动。代码块与行内代码不进入。
"""
import io,os,re,sys

ROOT = r"D:\goldbach\publish\goldbach-omega3-density"
TARGETS = ["README.md","NOTICE.md","FORMALIZATION.md","PAPER.md","LICENSING.md"]

SIZERS = r"(Bigl|Bigr|bigl|bigr|Bigg|bigg|Big|big|left|right|middle)"
DELIMS = {"(":"lparen", ")":"rparen", "[":"lbrack", "]":"rbrack",
          "|":"vert", "{":"lbrace", "}":"rbrace"}
SIZER_RE = re.compile(r"\\"+SIZERS+r"(\s*)([()\[\]|{}])")
CHAR_RE  = re.compile(r'\\char"\s*([0-9A-Fa-f]+)')

def strip_code(t):
    out=[]; i=0; n=len(t)
    while i<n:
        if t.startswith("```",i):
            j=t.find("```",i+3); j=n if j<0 else j+3
            out.append(re.sub(r"[^\n]"," ",t[i:j])); i=j
        elif t[i]=="`":
            j=t.find("`",i+1)
            if j<0: out.append(" "); i+=1
            else: out.append(re.sub(r"[^\n]"," ",t[i:j+1])); i=j+1
        else: out.append(t[i]); i+=1
    return "".join(out)

def spans(t):
    m=strip_code(t); res=[]; i=0; n=len(t)
    while i<n:
        if m.startswith("$$",i):
            j=m.find("$$",i+2)
            if j<0: break
            res.append((i,j+2,True)); i=j+2
        elif m[i]=="$":
            j=i+1
            while j<n and not (m[j]=="$" and m[j-1]!="\\"):
                if m[j]=="\n" and j+1<n and m[j+1]=="\n": j=n; break
                j+=1
            if j>=n or m[j]!="$": i+=1; continue
            res.append((i,j+2,False)); i=j+2
        else: i+=1
    return res

def fix_body(s):
    s = CHAR_RE.sub(lambda m: "\\char"+str(int(m.group(1),16)), s)
    def _sz(m):
        cmd, sp, d = m.group(1), m.group(2), m.group(3)
        if cmd == "left" and d == ".":
            return m.group(0)
        return "\\"+cmd+"\\"+DELIMS[d]
    s = SIZER_RE.sub(_sz, s)
    s = re.sub(r"\\(lparen|rparen|lbrack|rbrack|vert|lbrace|rbrace)(?=[A-Za-z0-9])", r"\\\1 ", s)
    return s

def fix_text(t):
    offs=[]
    for a,b,disp in spans(t):
        k = 2 if disp else 1
        offs.append((a+k, b-k))
    if not offs: return t
    parts=[]; prev=0
    for a,b in offs:
        parts.append(t[prev:a]); parts.append(fix_body(t[a:b])); prev=b
    parts.append(t[prev:])
    return "".join(parts)

def targets():
    fs=[os.path.join(ROOT,f) for f in TARGETS if os.path.isfile(os.path.join(ROOT,f))]
    for d,_,files in os.walk(os.path.join(ROOT,"docs")):
        for f in files:
            if f.endswith(".md"): fs.append(os.path.join(d,f))
    return sorted(set(fs))

def audit():
    hits={}
    for p in targets():
        s=io.open(p,encoding="utf-8").read()
        for a,b,disp in spans(s):
            k=2 if disp else 1
            body=s[a+k:b-k]
            for m in SIZER_RE.finditer(body):
                hits.setdefault("定界符命令+标点",[]).append(os.path.relpath(p,ROOT)+":"+str(s[:a].count("\n")+1))
            for m in CHAR_RE.finditer(body):
                hits.setdefault('\\char"',[]).append(os.path.relpath(p,ROOT)+":"+str(s[:a].count("\n")+1))
    return hits

def main():
    if "--audit" in sys.argv:
        hits=audit()
        if not hits: print("审计通过：数学区内不存在会被翻译破坏的构造")
        for k,v in hits.items(): print("  残留 %s : %d 处，例 %s"%(k,len(v),sorted(set(v))[:6]))
        return
    do_fix="--fix" in sys.argv
    changed=0; total=0
    for p in targets():
        raw=io.open(p,encoding="utf-8").read()
        new=fix_text(raw); total+=1
        if new!=raw:
            changed+=1
            if do_fix:
                io.open(p,"w",encoding="utf-8",newline="\n").write(new)
                print("FIXED  "+os.path.relpath(p,ROOT))
    print(f"\n扫描 {total} 个文件，{'已修复' if do_fix else '需修复'} {changed} 个")

if __name__=="__main__": main()