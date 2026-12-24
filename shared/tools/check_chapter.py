#!/usr/bin/env python3
r"""check_chapter.py — 通用单章独立编译 + 6 项门禁 + 正文纯粹性与体例静态检查（支持卷五、卷六等）。

用法（在仓库任意目录）：
  python shared/tools/check_chapter.py --volume vol5 1          # 编译并检查卷五第 1 章正文
  python shared/tools/check_chapter.py --volume vol5 1 --sol    # 编译并检查卷五第 1 章习题全解（须先跑正文检查）
  python shared/tools/check_chapter.py --volume vol6 1 --lint   # 仅做静态体例与纯粹性检查，不编译
  python shared/tools/check_chapter.py --volume vol5 --app chapters/00_preface.tex front
  python shared/tools/check_chapter.py --volume vol5 --clean    # 清理临时 _chk* 文件
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
GATE = REPO / "shared" / "tools" / "check_tex_log.py"

VOLUME_DIRS = {
    "vol01": "vol01-category-theory",
    "vol02": "vol02-logic-foundations",
    "vol03": "vol03-analysis",
    "vol04": "vol04-algebra",
    "vol05": "vol05-geometry",
    "vol06": "vol06-number-theory",
    "vol07": "vol07-probability-statistics",
    "vol08": "vol08-mathematical-physics",
    "vol09": "vol09-computation-theory",
    "vol10": "vol10-computational-math",
    "vol4": "vol05-geometry",
    "vol5": "vol09-computation-theory",
    "vol6": "vol10-computational-math",
}

FORBIDDEN_META = [
    "原典", "原著", "讲义", "溯源", "参考文献", "教材", "本书作者", "据某",
]

# 正文纯粹性禁词表：仅拦截教材作者/书名归属，避免误伤标准数学定理专名
FORBIDDEN_NAMES_BY_VOL = {
    "vol5": [
        r"generatingfunctionology",
        r"Flajolet\s*(?:&|and|--|–)\s*Sedgewick",
        r"Analytic\s+Combinatorics",
        r"\bSedgewick\b",
        r"Richard\s+(?:P\.\s+)?Stanley",
        r"Enumerative\s+Combinatorics",
        r"Yufei\s+Zhao",
        r"Daniel\s+(?:A\.\s+)?Spielman",
        r"Spectral\s+and\s+Algebraic\s+Graph",
        r"\bHoory\b",
        r"Jeff\s+Erickson",
        r"\bSchrijver\b",
        r"\bWilliamson\b",
        r"\bShmoys\b",
        r"Noam\s+Nisan",
        r"Tim\s+Roughgarden",
        r"Open\s+Logic\s+Project",
        r"Peter\s+Smith",
        r"Boaz\s+Barak",
        r"Arora\s*(?:&|and|--|–)\s*Barak",
        r"Salil\s+(?:P\.\s+)?Vadhan",
        r"Ronald\s+de\s+Wolf",
        r"John\s+Watrous",
        r"Victor\s+Shoup",
        r"Atri\s+Rudra",
        r"Essential\s+Coding\s+Theory",
        r"Dan\s+Boneh",
        r"Applied\s+Cryptography",
        r"Justin\s+Thaler",
        r"Chris\s+Peikert",
        r"Oded\s+Regev",
        r"Ryan\s+O'Donnell",
        r"Oded\s+Goldreich",
        r"\bShpilka\b",
        r"\bYehudayoff\b",
        r"Daniel\s+Gottesman",
        r"\bKolesnikov\b",
        r"\bRosulek\b",
    ],
    "vol6": [
        r"Yousef\s+Saad",
        r"Iterative\s+Methods\s+for\s+Sparse",
        r"Mathieu\s+Blondel",
        r"Vincent\s+Roulet",
        r"Differentiable\s+Programming",
        r"\bBaydin\b",
        r"Per-Gunnar\s+Martinsson",
        r"Joel\s+(?:A\.\s+)?Tropp",
        r"\bKolda\b",
        r"\bBader\b",
        r"Jinchao\s+Xu",
        r"\bZikatanov\b",
        r"Lloyd\s+(?:N\.\s+)?Trefethen",
        r"Approximation\s+Theory\s+and\s+Approximation\s+Practice",
        r"\bLangtangen\b",
        r"Svein\s+Linge",
        r"Endre\s+S[uü]li",
        r"Anders\s+Logg",
        r"FEniCS\s+Book",
        r"Stephen\s+Boyd",
        r"\bVandenberghe\b",
        r"S[eé]bastien\s+Bubeck",
        r"Elad\s+Hazan",
        r"Nicolas\s+Boumal",
        r"\bGarrigos\b",
        r"Robert\s+(?:M\.\s+)?Gower",
        r"Roman\s+Vershynin",
        r"High-Dimensional\s+Probability",
        r"Terence\s+Tao",
        r"Levin\s*(?:,|&|and|--|–)\s*Peres",
        r"Sinho\s+Chewi",
        r"Gabriel\s+Peyr[eé]",
        r"Marco\s+Cuturi",
        r"Computational\s+Optimal\s+Transport",
        r"John\s+Duchi",
        r"Francis\s+Bach",
        r"Shalev-Shwartz",
        r"Ben-David",
        r"Art\s+(?:B\.\s+)?Owen",
        r"Michael\s+(?:B\.\s+)?Giles",
        r"S[aä]rkk[aä]",
        r"Lennart\s+Svensson",
        r"Carl\s+Edward\s+Rasmussen",
        r"Tor\s+Lattimore",
        r"Szepesv[aá]ri",
        r"Sutton\s*(?:&|and|--|–)\s*Barto",
        r"David\s+(?:M\.\s+)?Blei",
        r"\bKucukelbir\b",
        r"\bMcAuliffe\b",
        r"Yang\s+Song",
        r"Yaron\s+Lipman",
        r"Daniel\s+(?:A\.\s+)?Roberts",
        r"Boris\s+Hanin",
    ],
}

LABEL_OK = re.compile(
    r"^(?:ch:\d+|(?:def|thm|prop|lem|cor|ex|rem|sec|subsec|eq|idx|fig|tab|alg):ch\d+-[A-Za-z0-9\-]+)$"
)

CHK_CHAPTER_TEX = r"""\ifdefined\catcompact\else\def\catcompact{1}\fi
\ifnum\catcompact=1
  \documentclass[UTF8,fontset=none,twocolumn,openany]{ctexbook}
\else
  \documentclass[UTF8,fontset=none,oneside,openany,zihao=5]{ctexbook}
\fi
\input{preamble}
\begin{document}
\makeatletter
\@mainmattertrue
\makeatother
\pagenumbering{arabic}
\pagestyle{fancy}
\setcounter{chapter}{\numexpr\chknum-1\relax}
\input{\chkfile}
\end{document}
"""

CHK_SOLUTIONS_TEX = r"""\ifdefined\catcompact\else\def\catcompact{1}\fi
\ifnum\catcompact=1
  \documentclass[UTF8,fontset=none,twocolumn,openany]{ctexbook}
\else
  \documentclass[UTF8,fontset=none,oneside,openany,zihao=5]{ctexbook}
\fi
\usepackage{xr-hyper}
\input{preamble}
\externaldocument{\chkaux}
\begin{document}
\makeatletter
\@mainmattertrue
\pagenumbering{arabic}
\let\cat@orig@section\section
\renewcommand{\section}{\@ifstar\cat@sol@chap\cat@orig@section}
\newcommand{\cat@sol@chap}[1]{%
  \par\addvspace{9pt plus 3pt minus 2pt}%
  \needspace{4\baselineskip}%
  \phantomsection
  \addcontentsline{toc}{section}{#1 参考解答}%
  \markboth{#1 参考解答}{#1 参考解答}%
  {\centering\large\bfseries\color{PrimaryNavy} #1\quad 参考解答\par}%
  \nopagebreak\vspace{2pt}%
  \noindent{\color{RuleGray}\rule{\linewidth}{0.5pt}}\par\nopagebreak\vspace{4pt}%
}
\makeatother
\pagestyle{fancy}
\input{\chkfile}
\end{document}
"""

CHK_APP_TEX = r"""\ifdefined\catcompact\else\def\catcompact{1}\fi
\ifnum\catcompact=1
  \documentclass[UTF8,fontset=none,twocolumn,openany]{ctexbook}
\else
  \documentclass[UTF8,fontset=none,oneside,openany,zihao=5]{ctexbook}
\fi
\usepackage{xr-hyper}
\input{preamble}
\IfFileExists{main.aux}{\externaldocument{main}}{}
\begin{document}
\def\chkfront{front}\def\chkapp{app}\def\chkback{back}
\ifx\chkmode\chkfront
  \frontmatter\onecolumn\pagestyle{plain}
\fi
\ifx\chkmode\chkapp
  \onecolumn
  \appendix
  \ctexset{chapter = {name = {附录\texorpdfstring{\,}{ },}, number = \Alph{chapter}}}
  \pagestyle{fancy}
\fi
\ifx\chkmode\chkback
  \onecolumn\backmatter\pagestyle{fancy}
\fi
\input{\chkfile}
\end{document}
"""


def strip_comments(line: str) -> str:
    out, i = [], 0
    while i < len(line):
        c = line[i]
        if c == "\\" and i + 1 < len(line):
            out.append(line[i : i + 2])
            i += 2
            continue
        if c == "%":
            break
        out.append(c)
        i += 1
    return "".join(out)


def lint(path: Path, vol_key: str, kind: str) -> int:
    text = path.read_text(encoding="utf-8-sig")
    lines = text.splitlines()
    problems, warnings = [], []
    forbidden_names = FORBIDDEN_NAMES_BY_VOL.get(vol_key, [])

    code_lang = None
    for no, raw in enumerate(lines, 1):
        if m := re.match(r"\s*\\begin\{(python|rust|haskell|ts|lean)code\}", raw):
            code_lang = m.group(1)
            continue
        if code_lang and re.match(rf"\s*\\end\{{{code_lang}code\}}", raw):
            code_lang = None
            continue
        if code_lang:
            marker = "#" if code_lang == "python" else ("//" if code_lang in ("rust", "ts") else "--")
            idx = raw.find(marker)
            code_part = raw if idx < 0 else raw[:idx]
            comment = "" if idx < 0 else raw[idx + len(marker) :]
            if any(ord(ch) > 127 for ch in code_part):
                problems.append(f"L{no}: 代码主体含非 ASCII 字符: {raw.strip()[:90]}")
            if comment and re.search(r"(?<!\\)[_^#%&]", comment) and "$" not in comment:
                problems.append(f"L{no}: 代码注释含裸 _ ^ # % &（texcl 风险）: {raw.strip()[:90]}")
            continue

        body = strip_comments(raw)
        if re.search(r"\\(?:re)?newcommand|\\def\\|\\DeclareMathOperator|\\usepackage|\\providecommand", body):
            problems.append(f"L{no}: 章节文件内禁止定义宏或加载宏包: {raw.strip()[:90]}")
        for pat in forbidden_names:
            if re.search(pat, body):
                problems.append(f"L{no}: 正文出现原典作者/书名 `{pat}`: {raw.strip()[:90]}")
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
        if n_items != 6:
            problems.append(f"本章习题数为 {n_items}，应为 6")
        for env in ("intuition", "codemirror", "pitfall", "masterbox"):
            if f"\\begin{{{env}}}" not in text:
                problems.append(f"缺少教学盒环境 {env}")
        n_sec = len(re.findall(r"^\\section\{", text, re.M))
        n_thm = len(re.findall(r"\\begin\{(?:definition|theorem|proposition|lemma|corollary)\}", text))
        n_ex = len(re.findall(r"\\begin\{example\}", text))
        if n_sec != 4:
            warnings.append(f"本章 \\section 数为 {n_sec}（蓝本要求 X.1--X.4 四节）")
        if n_thm < 6:
            warnings.append(f"定义/定理类环境仅 {n_thm} 个（建议对齐卷二～四，每章 10--16 个）")
        if n_ex < 1:
            warnings.append("本章缺少 example 环境（建议每章 2--4 个具体算例/反例）")
        if len(lines) < 380:
            warnings.append(f"本章行数仅 {len(lines)} 行（目标深度 450--650 行）")
        print(f"[INFO] 行数={len(lines)}；\\section={n_sec}；def/thm={n_thm}；example={n_ex}；习题={n_items}")
    else:
        n_sol = len(re.findall(r"\\begin\{solution\}", text))
        if n_sol != 6:
            problems.append(f"解答数为 {n_sol}，应为 6")
        print(f"[INFO] 行数={len(lines)}；solution={n_sol}")

    for w in warnings:
        print(f"  [LINT-WARN] {w}")
    for p in problems:
        print(f"  [LINT-ERR] {p}")
    print(f"[LINT] {path.name}: {len(problems)} 个错误, {len(warnings)} 个提醒")
    return 1 if problems else 0


def run_xelatex(latex_dir: Path, jobname: str, wrapper_tex: str, preamble_defs: str) -> bool:
    wrapper = latex_dir / f"_chkwrap_{jobname}.tex"
    wrapper.write_text(wrapper_tex, encoding="utf-8")
    try:
        cmd = [
            "xelatex",
            "-interaction=nonstopmode",
            "-halt-on-error",
            f"-jobname={jobname}",
            preamble_defs + rf"\input{{{wrapper.name}}}",
        ]
        for p in (1, 2):
            r = subprocess.run(cmd, cwd=latex_dir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            if r.returncode != 0:
                print(f"[FAIL] XeLaTeX 第 {p} 遍失败（作业 {jobname}），请查 {latex_dir / (jobname + '.log')}")
                return False
        return True
    finally:
        if wrapper.exists():
            wrapper.unlink()


def run_gate(latex_dir: Path, jobname: str) -> int:
    log = latex_dir / f"{jobname}.log"
    if not log.exists():
        print(f"[ERR] 缺少日志 {log}")
        return 2
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    r = subprocess.run(
        [sys.executable, str(GATE), str(log)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        env=env,
    )
    print(r.stdout.rstrip())
    return r.returncode


def main() -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass

    parser = argparse.ArgumentParser(description="Single-chapter lint & 6-gate XeLaTeX checker.")
    parser.add_argument("--volume", required=True, choices=sorted(VOLUME_DIRS))
    parser.add_argument("chapter", nargs="?", type=int, help="Chapter number (1..20)")
    parser.add_argument("--sol", action="store_true", help="Check corresponding _sol_NN.tex")
    parser.add_argument("--lint", action="store_true", help="Run static lint only (skip XeLaTeX)")
    parser.add_argument("--app", nargs="+", metavar=("RELPATH", "MODE"), help="Check preface/appendix/index")
    parser.add_argument("--clean", action="store_true", help="Remove temporary _chk* files")
    args = parser.parse_args()

    latex_dir = REPO / "volumes" / VOLUME_DIRS[args.volume] / "latex"
    chapters_dir = latex_dir / "chapters"

    if args.clean:
        removed = 0
        for p in latex_dir.glob("_chk*"):
            p.unlink()
            removed += 1
        print(f"[OK] 已清理 {args.volume} 下 {removed} 个 _chk* 临时文件")
        return 0

    if args.app:
        rel = args.app[0]
        mode = args.app[1] if len(args.app) > 1 else "app"
        target = latex_dir / rel
        if not target.exists():
            sys.exit(f"[ERR] 未找到 {target}")
        job = f"_chkapp_{target.stem}"
        defs = rf"\def\catcompact{{1}}\def\chkmode{{{mode}}}\def\chkfile{{{rel.removesuffix('.tex')}}}"
        ok = run_xelatex(latex_dir, job, CHK_APP_TEX, defs)
        rc = run_gate(latex_dir, job)
        status = "PASS" if (ok and rc == 0) else "FAIL"
        print(f"[{status}] {args.volume}/{target.name}")
        return 0 if status == "PASS" else 1

    if args.chapter is None:
        parser.error("请指定章号，或使用 --app / --clean")

    n = args.chapter
    if args.sol:
        target = chapters_dir / f"_sol_{n:02d}.tex"
        if not target.exists():
            sys.exit(f"[ERR] 未找到 {target}")
        rc_lint = lint(target, args.volume, "solutions")
        if args.lint:
            return rc_lint
        aux = latex_dir / f"_chk{n:02d}.aux"
        if not aux.exists():
            sys.exit(f"[ERR] 缺少 {aux.name}，请先检查正文：check_chapter.py --volume {args.volume} {n}")
        job = f"_chksol{n:02d}"
        defs = rf"\def\catcompact{{1}}\def\chkfile{{chapters/_sol_{n:02d}}}\def\chkaux{{_chk{n:02d}}}"
        ok = run_xelatex(latex_dir, job, CHK_SOLUTIONS_TEX, defs)
    else:
        hits = sorted(chapters_dir.glob(f"{n:02d}_*.tex"))
        if not hits:
            sys.exit(f"[ERR] 未找到 {chapters_dir / f'{n:02d}_*.tex'}")
        target = hits[0]
        rc_lint = lint(target, args.volume, "chapter")
        if args.lint:
            return rc_lint
        job = f"_chk{n:02d}"
        defs = rf"\def\catcompact{{1}}\def\chknum{{{n}}}\def\chkfile{{chapters/{target.stem}}}"
        ok = run_xelatex(latex_dir, job, CHK_CHAPTER_TEX, defs)

    rc_gate = run_gate(latex_dir, job)
    status = "PASS" if (ok and rc_gate == 0 and rc_lint == 0) else "FAIL"
    print(f"[{status}] {args.volume}/{target.name}")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
