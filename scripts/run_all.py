# -*- coding: utf-8 -*-
"""一键复现：跑完 scripts/ 下所有产出数值断言的脚本，把 stdout 落到 data/。

用法：
    python scripts/run_all.py            # 全部
    python scripts/run_all.py --fast     # 跳过 N=10^8 的那两项（约 11 分钟）

每个脚本的退出码与耗时都会打印；任何非零退出码会让本脚本最终以 1 退出。
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts"
DATA = ROOT / "data"

# (脚本名, 参数, 输出文件名, 是否属于 fast 集)
JOBS = [
    ("chk_norm2.py",    [],  "chk_norm2.out",    True),
    ("h20rigor5_iv.py", [],  "h20rigor5_iv.out", True),
    ("h20rigor4.py",    [],  "h20rigor4.out",    True),
    ("h20rigor3.py",    [],  "h20rigor3.out",    True),
    ("h17dyadic.py",    [],  "h17dyadic.out",    True),
    ("h21C1.py",        [],  "h21C1.out",        True),
    ("h22n0.py",        [],  "h22n0.out",        True),
    ("h23nstar.py",     [],  "h23nstar.out",     True),
    ("h15verify.py",    [],  "h15verify.out",    True),
    ("h8ledger.py",     ["7"], "h8ledger7.out",  True),
    ("h16v4.py",        ["7"], "h16v4_7.out",    True),
    ("h16v4.py",        ["8"], "h16v4_8.out",    False),   # ~11 min
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true", help="跳过慢任务")
    ap.add_argument("--only", default=None, help="只跑名字里含该子串的任务")
    args = ap.parse_args()

    DATA.mkdir(exist_ok=True)
    failed: list[str] = []
    t_all = time.time()

    for name, argv, out, fast in JOBS:
        if args.fast and not fast:
            print(f"  skip  {name} {' '.join(argv)}   (slow)")
            continue
        if args.only and args.only not in name:
            continue
        dst = DATA / out
        t0 = time.time()
        with dst.open("wb") as fh:
            p = subprocess.run(
                [sys.executable, str(SCRIPTS / name), *argv],
                stdout=fh, stderr=subprocess.STDOUT, cwd=str(ROOT),
            )
        dt = time.time() - t0
        flag = "OK  " if p.returncode == 0 else "FAIL"
        print(f"  {flag}  {name:18s} {' '.join(argv):4s}  {dt:7.1f}s  -> data/{out}")
        if p.returncode != 0:
            failed.append(f"{name} {' '.join(argv)} (exit {p.returncode})")

    print(f"\n总耗时 {time.time() - t_all:.1f}s")
    if failed:
        print("失败：")
        for f in failed:
            print("  -", f)
        return 1
    print("全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
