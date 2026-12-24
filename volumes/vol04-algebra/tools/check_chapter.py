#!/usr/bin/env python3
r"""
check_chapter.py — 第四卷《超级代数学》单章独立编译 + 6 项门禁 + 体例静态检查（可并行运行）。

用法（在仓库任意目录）：
  python volumes/vol04-algebra/tools/check_chapter.py 5          # 编译并检查第 5 章正文
  python volumes/vol04-algebra/tools/check_chapter.py 5 --sol    # 编译并检查第 5 章习题全解（须先跑正文检查）
  python volumes/vol04-algebra/tools/check_chapter.py 5 --lint   # 仅做体例静态检查，不编译
  python volumes/vol04-algebra/tools/check_chapter.py --app chapters/app_a_glossary.tex app   # 前言/附录/索引（front|app|back），借 main.aux 解析引用
  python volumes/vol04-algebra/tools/check_chapter.py --clean    # 清理全部 _chk* 中间文件

每章使用独立作业名 _chkNN / _chksolNN，互不干扰，可多章并行。
退出码：0 = 编译门禁与体例检查全部通过；非 0 = 存在需修复的问题。
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

VOL = Path(__file__).resolve().parent.parent
LATEX = VOL / "latex"
CHAPTERS = LATEX / "chapters"
REPO = VOL.parent.parent
GATE = REPO / "shared" / "tools" / "check_tex_log.py"

# 正文纯粹性：不得出现的原典作者 / 书名 / 元表述（概念专名中的人名除外，需人工确认）
FORBIDDEN_NAMES = [
    r"\bMilne\b", r"\bConrad\b", r"\bAxler\b", r"\bVakil\b", r"\bGathmann\b",
    r"\bEtingof\b", r"\bLoday\b", r"\bVallette\b", r"\bStein\b", r"\bFrenkel\b",
    r"\bAvigad\b", r"\bMassot\b", r"\bBelolipetsky\b", r"\bPaula\b",
    r"Crawley-Boevey", r"\bClark\b", r"\bSemenyakin\b", r"\bStacks\b",
    r"Rising Sea", r"Mathematics in Lean", r"Done Right",
]
FORBIDDEN_META = [
    "原典", "原著", "讲义", "溯源", "参考文献", "教材", "本书作者", "据某",
]
CODE_ENVS = ("leancode", "pythoncode")
LABEL_OK = re.compile(
    r"^(?:ch:\d+|(?:def|thm|prop|lem|cor|ex|rem|sec|subsec|eq|idx|fig|tab|alg):ch\d+-[A-Za-z0-9\-]+)$"
)


def find_chapter_file(n: int) -> Path:
    hits = sorted(CHAPTERS.glob(f"{n:02d}_*.tex"))
    if not hits:
        sys.exit(f"[ERR] 未找到第 {n} 章文件 chapters/{n:02d}_*.tex")
    return hits[0]


def run_xelatex(jobname: str, preamble_defs: str, wrapper: str) -> bool:
    cmd = [
        "xelatex", "-interaction=nonstopmode", "-halt-on-error",
        f"-jobname={jobname}",
        preamble_defs + r"\input{../tools/" + wrapper + "}",
    ]
    for p in (1, 2):
        r = subprocess.run(cmd, cwd=LATEX, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if r.returncode != 0:
            print(f"[FAIL] XeLaTeX 第 {p} 遍失败（作业 {jobname}），详见下方门禁报告与 latex/{jobname}.log")
            return False
    return True


def gate(jobname: str) -> int:
    log = LATEX / f"{jobname}.log"
    if not log.exists():
        print(f"[ERR] 缺少日志 {log}")
        return 2
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    r = subprocess.run([sys.executable, str(GATE), str(log)], capture_output=True, text=True,
                       encoding="utf-8", errors="replace", env=env)
    print(r.stdout.rstrip())
    return r.returncode


def strip_comments(line: str) -> str:
    out, i = [], 0
    while i < len(line):
        c = line[i]
        if c == "\\" and i + 1 < len(line):
            out.append(line[i:i + 2]); i += 2; continue
        if c == "%":
            break
        out.append(c); i += 1
    return "".join(out)


def lint(path: Path, expect_items: int | None, kind: str) -> int:
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines()
    problems, warnings = [], []

    in_code, code_lang = False, None
    for no, raw in enumerate(lines, 1):
        m_begin = re.match(r"\s*\\begin\{(leancode|pythoncode)\}", raw)
        m_end = re.match(r"\s*\\end\{(leancode|pythoncode)\}", raw)
        if m_begin:
            in_code, code_lang = True, m_begin.group(1)
            continue
        if m_end:
            in_code, code_lang = False, None
            continue
        if in_code:
            marker = "--" if code_lang == "leancode" else "#"
            idx = raw.find(marker)
            code_part = raw if idx < 0 else raw[:idx]
            comment = "" if idx < 0 else raw[idx + len(marker):]
            if any(ord(ch) > 127 for ch in code_part):
                problems.append(f"L{no}: 代码主体含非 ASCII 字符（注释外）: {raw.strip()[:90]}")
            if comment and re.search(r"(?<!\\)[_^#%&]", comment) and "$" not in comment:
                problems.append(f"L{no}: 代码注释含裸 _ ^ # % & 之一（texcl 会按 LaTeX 解析）: {raw.strip()[:90]}")
            if code_lang == "leancode" and "/-" in code_part:
                warnings.append(f"L{no}: Lean 块注释 /- -/ 不受 texcl 处理，注意内容须为纯 ASCII")
            continue

        body = strip_comments(raw)
        if re.search(r"\\(?:re)?newcommand|\\def\\|\\DeclareMathOperator|\\usepackage|\\providecommand", body):
            problems.append(f"L{no}: 章节文件内禁止定义宏或加载宏包: {raw.strip()[:90]}")
        for pat in FORBIDDEN_NAMES:
            if re.search(pat, body):
                problems.append(f"L{no}: 正文出现原典作者/书名 `{pat}`（概念专名请改写或确认）: {raw.strip()[:90]}")
        for w in FORBIDDEN_META:
            if w in body:
                problems.append(f"L{no}: 正文出现元表述 `{w}`: {raw.strip()[:90]}")
        for lab in re.findall(r"\\label\{([^}]*)\}", body):
            if not LABEL_OK.match(lab):
                warnings.append(f"L{no}: 标签 `{lab}` 不符合 kind:chN-slug 命名规范")
        for lab in re.findall(r"\\idxtarget\{([^}]*)\}", body):
            if not re.match(r"^idx:ch\d+-[a-z0-9\-]+$", lab):
                warnings.append(f"L{no}: 索引锚点 `{lab}` 应为 idx:chN-slug（小写连字符）")
        if re.search(r"\\mathbbm|\\boldsymbol\b|\\bm\{", body):
            problems.append(f"L{no}: 禁用记号（\\mathbbm / \\boldsymbol / \\bm）")

    if kind == "chapter":
        m = re.search(r"\\begin\{exercises\}(.*?)\\end\{exercises\}", text, re.S)
        n_items = len(re.findall(r"^\s*\\item\b", m.group(1), re.M)) if m else 0
        if expect_items is not None and n_items != expect_items:
            problems.append(f"本章习题数为 {n_items}，应为 {expect_items}")
        for env in ("intuition", "codemirror", "pitfall", "masterbox"):
            if f"\\begin{{{env}}}" not in text:
                problems.append(f"缺少教学盒环境 {env}")
        n_sec = len(re.findall(r"^\\section\{", text, re.M))
        if n_sec != 4:
            warnings.append(f"本章 \\section 数为 {n_sec}（蓝本要求 X.1--X.4 四节）")
        print(f"[INFO] 行数 = {len(lines)}；\\section = {n_sec}；习题 = {n_items}")
    else:
        n_sol = len(re.findall(r"\\begin\{solution\}", text))
        if expect_items is not None and n_sol != expect_items:
            problems.append(f"解答数为 {n_sol}，应为 {expect_items}")
        print(f"[INFO] 行数 = {len(lines)}；solution 环境 = {n_sol}")

    for w in warnings:
        print(f"  [LINT-WARN] {w}")
    for p in problems:
        print(f"  [LINT-ERR] {p}")
    print(f"[LINT] {path.name}: {len(problems)} 个错误, {len(warnings)} 个提醒")
    return 1 if problems else 0


def clean() -> None:
    n = 0
    for p in LATEX.glob("_chk*"):
        p.unlink(); n += 1
    print(f"[OK] 已清理 {n} 个 _chk* 中间文件")


def main() -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    args = sys.argv[1:]
    if "--clean" in args:
        clean(); return 0
    if "--app" in args:
        i = args.index("--app")
        rel, mode = args[i + 1], (args[i + 2] if len(args) > i + 2 else "app")
        path = LATEX / rel
        if not path.exists():
            sys.exit(f"[ERR] 未找到 {path}")
        text = path.read_text(encoding="utf-8")
        bad = [w for w in ("\\newcommand", "\\usepackage") if w in text]
        job = "_chkapp_" + path.stem
        defs = r"\def\catcompact{1}\def\chkmode{%s}\def\chkfile{%s}" % (mode, rel.replace(".tex", ""))
        ok = run_xelatex(job, defs, "chk_app.tex")
        rc_gate = gate(job)
        status = "PASS" if (ok and rc_gate == 0 and not bad) else "FAIL"
        if bad:
            print(f"  [LINT-ERR] 文件内禁止 {bad}")
        print(f"[{status}] {path.name}（main.aux {'已' if (LATEX / 'main.aux').exists() else '未'}找到）")
        return 0 if status == "PASS" else 1
    nums = [a for a in args if a.isdigit()]
    if not nums:
        print(__doc__); return 2
    n = int(nums[0])
    sol, lint_only = "--sol" in args, "--lint" in args
    if sol:
        path = CHAPTERS / f"_sol_{n:02d}.tex"
        if not path.exists():
            sys.exit(f"[ERR] 未找到 {path}")
        rc_lint = lint(path, 6, "solutions")
        if lint_only:
            return rc_lint
        aux = LATEX / f"_chk{n:02d}.aux"
        if not aux.exists():
            sys.exit(f"[ERR] 缺少 {aux.name}，请先运行正文检查：check_chapter.py {n}")
        job = f"_chksol{n:02d}"
        defs = r"\def\catcompact{1}\def\chkfile{chapters/_sol_%02d}\def\chkaux{_chk%02d}" % (n, n)
        ok = run_xelatex(job, defs, "chk_solutions.tex")
    else:
        path = find_chapter_file(n)
        rc_lint = lint(path, 6, "chapter")
        if lint_only:
            return rc_lint
        job = f"_chk{n:02d}"
        defs = r"\def\catcompact{1}\def\chknum{%d}\def\chkfile{chapters/%s}" % (n, path.stem)
        ok = run_xelatex(job, defs, "chk_chapter.tex")
    rc_gate = gate(job)
    status = "PASS" if (ok and rc_gate == 0 and rc_lint == 0) else "FAIL"
    print(f"[{status}] {path.name}")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
