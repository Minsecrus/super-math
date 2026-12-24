#!/usr/bin/env python3
r"""
check_lean.py — 抽取第四卷全部 leancode 代码块并对 Mathlib 实际编译。

前置条件（一次性）：
  1) 安装 elan：设置 ELAN_HOME（本机为 D:\Software\elan）并把其 bin 加入 PATH；
  2) 准备一个带 Mathlib 预编译缓存的 Lake 工程（本机为 D:\Software\lean\mathcheck）：
       lake +<mathlib 的 lean-toolchain> new mathcheck math && cd mathcheck && lake exe cache get

用法：
  python volumes/vol04-algebra/tools/check_lean.py                 # 编译全部代码块
  python volumes/vol04-algebra/tools/check_lean.py 7 8             # 只编译第 7、8 章（含其习题全解）
  环境变量 SM_LEAN_PROJECT 可覆盖 Lake 工程路径。

每个代码块写成工程内 Vol3/<chNN|solNN>_b<k>.lean 后以 `lake env lean` 编译；
未写 `import` 的片段先按核心语言编译，失败时再补 `import Mathlib` 重试。退出码 0 表示全部无错误、无告警。
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

VOL = Path(__file__).resolve().parent.parent
CHAPTERS = VOL / "latex" / "chapters"
PROJECT = Path(os.environ.get("SM_LEAN_PROJECT", r"D:\Software\lean\mathcheck"))


def clean_comments(code: str) -> str:
    out = []
    for ln in code.splitlines():
        i = ln.find("--")
        if i >= 0:
            ln = ln[:i] + ln[i:].replace(r"\_", "_").replace(r"\%", "%").replace(r"\&", "&").replace(r"\#", "#")
        out.append(ln)
    return "\n".join(out)


def main() -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    want = {int(a) for a in sys.argv[1:] if a.isdigit()}
    lake = shutil.which("lake")
    if not lake or not (PROJECT / "lakefile.toml").exists() and not (PROJECT / "lakefile.lean").exists():
        print(f"[ERR] 需要 PATH 中的 lake 与 Mathlib 工程 {PROJECT}（见文件头说明）")
        return 2
    out_dir = PROJECT / "Vol3"
    out_dir.mkdir(exist_ok=True)
    files = sorted(CHAPTERS.glob("[0-2][0-9]_*.tex")) + sorted(CHAPTERS.glob("_sol_*.tex"))
    jobs = []
    for path in files:
        n = int(path.name[:2]) if path.name[0].isdigit() else int(path.name[5:7])
        if want and n not in want:
            continue
        tag = (f"ch{n:02d}" if path.name[0].isdigit() else f"sol{n:02d}")
        text = path.read_text(encoding="utf-8")
        for k, m in enumerate(re.finditer(r"\\begin\{leancode\}(?:\[[^\]]*\])?\n(.*?)\\end\{leancode\}", text, re.S), 1):
            code = clean_comments(m.group(1))
            line = text[: m.start()].count("\n") + 1
            target = out_dir / f"{tag}_b{k}.lean"
            target.write_text(code + "\n", encoding="utf-8", newline="\n")
            jobs.append((target, f"{path.name}:{line}"))
    def compile_one(target: Path):
        r = subprocess.run([lake, "env", "lean", str(target.relative_to(PROJECT))], cwd=PROJECT,
                           capture_output=True, text=True, encoding="utf-8", errors="replace")
        diag = [ln for ln in (r.stdout + r.stderr).splitlines() if re.search(r":\d+:\d+: (error|warning)", ln)]
        return r.returncode == 0 and not diag, diag

    bad = 0
    for target, src in jobs:
        ok, diag = compile_one(target)
        code = target.read_text(encoding="utf-8")
        if not ok and not re.search(r"^\s*import\s", code, re.M):
            # 无 import 的片段：先按核心语言编译；失败再视为 Mathlib 片段补 import 重试
            target.write_text("import Mathlib\n" + code, encoding="utf-8", newline="\n")
            ok2, diag2 = compile_one(target)
            if ok2:
                ok, diag = True, []
                src += "（补 import Mathlib）"
        bad += not ok
        print(f"[{'PASS' if ok else 'FAIL'}] {target.name:<14} <- {src}")
        for ln in diag[:12]:
            print("    " + ln)
    print(f"[DONE] {len(jobs) - bad}/{len(jobs)} 个 Lean 代码块编译无错误、无告警")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
