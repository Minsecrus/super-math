#!/usr/bin/env python3
r"""render_tikz_svgs.py — 将各卷 LaTeX 中的 tikzpicture 与 tikzcd 统一编译为矢量 SVG。

设计原则：
  1. 共享提取与规范化逻辑（供 computation_md.py 与各卷 tex_to_md.py 直接调用），
     保证 SVG 文件名（tikz-<sha1[:10]>.svg）与 Markdown 引用一一对应、零漂移。
  2. 按卷批量编译：单卷所有去重后的图合并进一份 standalone 多页 PDF，一次 xelatex +
     一次 dvisvgm --pdf --no-fonts --exact-bbox 导出全部矢量图，字体转路径零外部依赖。
  3. 增量缓存：已存在相同哈希的 SVG 默认跳过重编，--force 可强制全量重编；
     --prune 会清理当前卷不再引用的旧 tikz-*.svg。

用法：
  python shared/tools/render_tikz_svgs.py volumes/vol00-elementary-math
  python shared/tools/render_tikz_svgs.py --all --prune
"""

from __future__ import annotations

import argparse
import hashlib
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Callable, Dict, List, Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
SUPERMATH_CORE = REPO_ROOT / "shared" / "latex" / "supermath-core.tex"
COMMON_MACROS = REPO_ROOT / "shared" / "latex" / "macros-common.tex"

SVG_ALT = "矢量示意图"
DEFAULT_ZOOM = 1.18

_TIKZ_ENV_RE = re.compile(
    r"\\begin\{tikz(?:picture|cd)\}.*?\\end\{tikz(?:picture|cd)\}",
    re.S,
)
_DISPLAY_WRAP_RE = re.compile(
    r"\\\[(.*?)\\\]|\\begin\{center\}(.*?)\\end\{center\}",
    re.S,
)


def strip_tex_comments(raw: str) -> str:
    """去除 TeX 注释行与行内未转义 % 注释（保留 \\%）。"""
    out: List[str] = []
    for ln in raw.splitlines():
        if ln.lstrip().startswith("%"):
            continue
        out.append(re.sub(r"(?<!\\)%.*$", "", ln))
    return "\n".join(out)


def resolve_refs_in_tikz(snippet: str, labels: Dict[str, str] | None = None) -> str:
    """将 TikZ/tikzcd 节点标签内偶见的 \\eqref/\\ref/\\cref 替换为已解析编号。"""
    if not labels:
        return snippet

    def repl_eqref(m: re.Match) -> str:
        val = labels.get(m.group(1))
        return rf"(\text{{{val}}})" if val else m.group(0)

    def repl_ref(m: re.Match) -> str:
        val = labels.get(m.group(1))
        return rf"\text{{{val}}}" if val else m.group(0)

    out = re.sub(r"\\eqref\{([^}]+)\}", repl_eqref, snippet)
    out = re.sub(r"\\(?:c?ref)\{([^}]+)\}", repl_ref, out)
    return out


def normalize_tikz_snippet(snippet: str, labels: Dict[str, str] | None = None) -> str:
    """规范化 TikZ 片段（解析内部引用、去除首尾空白与行尾空格）。"""
    s = resolve_refs_in_tikz(snippet, labels)
    s = re.sub(r"\\begin\{adjustbox\}\{[^{}]*\}|\\end\{adjustbox\}", "", s)
    lines = [ln.rstrip() for ln in s.strip().splitlines()]
    return "\n".join(lines).strip()


def tikz_figure_id(normalized_snippet: str) -> str:
    """根据规范化 TikZ 源码计算稳定的内容寻址图号。"""
    digest = hashlib.sha1(normalized_snippet.encode("utf-8")).hexdigest()[:10]
    return f"tikz-{digest}"


def _is_pure_tikz_container(body: str) -> bool:
    """判断 \\[...\\] 或 center 容器内是否仅含 TikZ 图及其间的横向间距/连接箭头。"""
    if r"\begin{tikzpicture}" not in body and r"\begin{tikzcd}" not in body:
        return False
    rem = _TIKZ_ENV_RE.sub("", body)
    # 移除合法的横向间距、简单箭头连接符及空白
    rem = re.sub(r"\\(?:q?quad|hspace\*?\{[^{}]*\}|hfill|;|,|!|:|~)", "", rem)
    rem = re.sub(
        r"\$\s*\\(?:Longleftrightarrow|longleftrightarrow|Leftrightarrow|leftrightarrow|longrightarrow|rightarrow|xrightarrow(?:\[[^\]]*\])?\{[^{}]*\}|mapsto|implies|iff|=)\s*\$",
        "",
        rem,
    )
    rem = re.sub(r"\\(?:Longleftrightarrow|longleftrightarrow|Leftrightarrow|implies|iff)\b", "", rem)
    return not rem.strip()


def replace_tikz_blocks(
    text: str,
    on_block: Callable[[str, str], str],
    labels: Dict[str, str] | None = None,
) -> str:
    """将文本中所有 TikZ / tikzcd 块提取出来并交由 on_block(fig_id, normalized_tex) 替换。

    调用前应已去除 TeX 注释并移除 \\begin{adjustbox} / \\end{adjustbox}，但尚未移除
    \\begin{center} / \\end{center}，以便将并排摆放的多幅 tikzcd 合并为单张 SVG。
    """

    def handle_display(m: re.Match) -> str:
        body = m.group(1) if m.group(1) is not None else m.group(2)
        if not _is_pure_tikz_container(body):
            return m.group(0)
        norm = normalize_tikz_snippet(body, labels)
        fid = tikz_figure_id(norm)
        return on_block(fid, norm)

    out = _DISPLAY_WRAP_RE.sub(handle_display, text)

    def handle_bare(m: re.Match) -> str:
        norm = normalize_tikz_snippet(m.group(0), labels)
        fid = tikz_figure_id(norm)
        return on_block(fid, norm)

    out = _TIKZ_ENV_RE.sub(handle_bare, out)
    return out


def markdown_svg_link(fig_id: str, rel_dir: str = "./figures") -> str:
    return f"![{SVG_ALT}]({rel_dir}/{fig_id}.svg)"


def _extract_volume_macros(volume_dir: Path) -> str:
    preamble = volume_dir / "latex" / "preamble.tex"
    if not preamble.exists():
        return ""
    raw = preamble.read_text(encoding="utf-8-sig")
    raw = strip_tex_comments(raw)
    raw = re.sub(r"\\input\{[^{}]*\}", "", raw)
    raw = re.sub(r"\\hypersetup\{.*?\n\}", "", raw, flags=re.S)
    return raw.strip()


def _build_standalone_header(volume_dir: Path) -> str:
    common_macros_posix = COMMON_MACROS.resolve().as_posix()
    vol_macros = _extract_volume_macros(volume_dir)
    # 复用 supermath-core.tex 的完整字体、数学符号、配色与 TikZ/tikz-cd 配置
    return rf"""\documentclass[multi=smfig,border=5pt,10pt]{{standalone}}
\usepackage{{xeCJK}}
\usepackage{{fontspec}}
\setmainfont{{Libertinus Serif}}
\setsansfont{{Libertinus Sans}}
\setmonofont{{Libertinus Mono}}[Scale=0.90]
\setCJKmainfont{{Noto Serif CJK SC}}[
  BoldFont = Noto Serif CJK SC Bold,
  ItalicFont = LXGW WenKai,
  BoldItalicFont = Noto Serif CJK SC Bold
]
\setCJKsansfont{{Noto Sans CJK SC}}[BoldFont = Noto Sans CJK SC Bold]
\setCJKmonofont{{Noto Sans CJK SC}}[Scale=0.90]
\setCJKfamilyfont{{zhsong}}{{Noto Serif CJK SC}}[BoldFont = Noto Serif CJK SC Bold]
\setCJKfamilyfont{{zhhei}}{{Noto Sans CJK SC}}[BoldFont = Noto Sans CJK SC Bold]
\setCJKfamilyfont{{zhkai}}{{LXGW WenKai}}[BoldFont = LXGW WenKai Medium]
\providecommand{{\songti}}{{\CJKfamily{{zhsong}}}}
\providecommand{{\heiti}}{{\CJKfamily{{zhhei}}}}
\providecommand{{\kaishu}}{{\CJKfamily{{zhkai}}}}

\usepackage{{amsmath, amsthm, mathtools}}
\usepackage{{unicode-math}}
\setmathfont{{Libertinus Math}}
\IfFontExistsTF{{Cambria Math}}{{%
  \setmathfont{{Cambria Math}}[range={{"22D4}}]%
}}{{}}
\providecommand{{\bm}}[1]{{\symbf{{#1}}}}
\AtBeginDocument{{%
  \renewcommand{{\leq}}{{\leqslant}}%
  \renewcommand{{\geq}}{{\geqslant}}%
  \renewcommand{{\le}}{{\leqslant}}%
  \renewcommand{{\ge}}{{\geqslant}}%
  \renewcommand{{\emptyset}}{{\varnothing}}%
  \providecommand{{\square}}{{\mdlgwhtsquare}}%
  \renewcommand{{\Box}}{{\mdlgwhtsquare}}%
  \renewcommand{{\Diamond}}{{\mdlgwhtdiamond}}%
  \providecommand{{\blacksquare}}{{\mdlgblksquare}}%
  \providecommand{{\nleqslant}}{{\nleq}}%
  \providecommand{{\ngeqslant}}{{\ngeq}}%
  \providecommand{{\llbracket}}{{\lBrack}}%
  \providecommand{{\rrbracket}}{{\rBrack}}%
}}

\usepackage[dvipsnames, svgnames, x11names]{{xcolor}}
\definecolor{{PrimaryNavy}}{{RGB}}{{22, 52, 92}}
\definecolor{{AccentTeal}}{{RGB}}{{18, 108, 102}}
\definecolor{{AccentIndigo}}{{RGB}}{{62, 72, 138}}
\definecolor{{AccentAmber}}{{RGB}}{{168, 92, 18}}
\definecolor{{SoftNavyBg}}{{RGB}}{{246, 248, 252}}
\definecolor{{SoftTealBg}}{{RGB}}{{244, 250, 249}}
\definecolor{{SoftAmberBg}}{{RGB}}{{253, 249, 242}}
\definecolor{{SoftIndigoBg}}{{RGB}}{{247, 247, 252}}
\definecolor{{SoftGrayBg}}{{RGB}}{{248, 249, 250}}
\definecolor{{RuleGray}}{{RGB}}{{204, 212, 224}}
\definecolor{{MutedText}}{{RGB}}{{92, 104, 122}}
\colorlet{{catNavy}}{{PrimaryNavy}}
\colorlet{{catBlue}}{{PrimaryNavy!85!blue}}
\colorlet{{catTeal}}{{AccentTeal}}
\colorlet{{catAmber}}{{AccentAmber}}
\colorlet{{catPlum}}{{AccentIndigo}}
\colorlet{{catSlate}}{{PrimaryNavy!75!black}}
\colorlet{{catGray}}{{MutedText}}
\colorlet{{catBorder}}{{RuleGray}}
\colorlet{{catBgDef}}{{SoftNavyBg}}
\colorlet{{catBgThm}}{{SoftNavyBg}}
\colorlet{{catBgTeal}}{{SoftTealBg}}
\colorlet{{catBgAmber}}{{SoftAmberBg}}
\colorlet{{catBgPlum}}{{SoftIndigoBg}}
\colorlet{{catBgCode}}{{SoftGrayBg}}

\usepackage{{tikz}}
\usepackage{{tikz-cd}}
\usetikzlibrary{{
  arrows.meta,
  backgrounds,
  calc,
  decorations.markings,
  decorations.pathmorphing,
  decorations.pathreplacing,
  fit,
  matrix,
  positioning,
  shapes.geometric
}}
\tikzcdset{{
  arrow style=tikz,
  diagrams={{>={{Stealth[round,length=4.5pt,width=3.5pt]}}}},
  column sep=2.0em,
  row sep=1.8em
}}

\input{{{common_macros_posix}}}
{vol_macros}

\newenvironment{{smfig}}{{}}{{}}
"""


def render_diagrams_to_svg(
    volume_dir: Path,
    diagrams: Dict[str, str],
    *,
    force: bool = False,
    prune: bool = False,
    zoom: float = DEFAULT_ZOOM,
) -> Tuple[int, int]:
    """将 diagrams ({fig_id: normalized_tex}) 渲染至 volume_dir/markdown/figures/*.svg。

    返回 (newly_rendered, total_active)。
    """
    fig_dir = volume_dir / "markdown" / "figures"
    if not diagrams:
        if prune and fig_dir.exists():
            for old in fig_dir.glob("tikz-*.svg"):
                old.unlink()
        return 0, 0

    fig_dir.mkdir(parents=True, exist_ok=True)
    pending: List[Tuple[str, str]] = [
        (fid, code)
        for fid, code in diagrams.items()
        if force or not (fig_dir / f"{fid}.svg").exists()
    ]

    if pending:
        header = _build_standalone_header(volume_dir)
        pages = []
        for fid, code in pending:
            pages.append(f"% {fid}\n\\begin{{smfig}}\n{code}\n\\end{{smfig}}")
        doc_tex = header + "\n\\begin{document}\n" + "\n\n".join(pages) + "\n\\end{document}\n"

        with tempfile.TemporaryDirectory(prefix="sm_tikz_") as td:
            tdp = Path(td)
            tex_file = tdp / "batch.tex"
            tex_file.write_text(doc_tex, encoding="utf-8")

            r1 = subprocess.run(
                ["xelatex", "-interaction=nonstopmode", "-halt-on-error", "batch.tex"],
                cwd=tdp,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
            )
            if r1.returncode != 0:
                log = (tdp / "batch.log").read_text(encoding="utf-8", errors="replace") if (tdp / "batch.log").exists() else r1.stdout
                tail = "\n".join(log.splitlines()[-60:])
                raise RuntimeError(
                    f"XeLaTeX 批量编译 {volume_dir.name} 的 {len(pending)} 幅 TikZ 图失败:\n{tail}"
                )

            r2 = subprocess.run(
                [
                    "dvisvgm",
                    "--pdf",
                    "--page=1-",
                    "--no-fonts",
                    "--exact-bbox",
                    f"--zoom={zoom}",
                    "-o",
                    "fig-%p.svg",
                    "batch.pdf",
                ],
                cwd=tdp,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
            )
            if r2.returncode != 0:
                raise RuntimeError(
                    f"dvisvgm 导出 {volume_dir.name} SVG 失败:\n{r2.stderr}\n{r2.stdout}"
                )

            svgs = sorted(
                tdp.glob("fig-*.svg"),
                key=lambda p: int(re.search(r"(\d+)$", p.stem).group(1)),
            )
            if len(svgs) != len(pending):
                raise RuntimeError(
                    f"{volume_dir.name}: 预期导出 {len(pending)} 幅 SVG，实际得到 {len(svgs)} 幅"
                )

            for (fid, _), svg_path in zip(pending, svgs):
                data = svg_path.read_text(encoding="utf-8")
                if "<svg" not in data:
                    raise RuntimeError(f"{volume_dir.name}/{fid}: 输出文件不是有效 SVG")
                (fig_dir / f"{fid}.svg").write_text(data, encoding="utf-8", newline="\n")

    if prune:
        active = {f"{fid}.svg" for fid in diagrams}
        for old in fig_dir.glob("tikz-*.svg"):
            if old.name not in active:
                old.unlink()

    return len(pending), len(diagrams)


def _load_labels_for_volume(volume_dir: Path) -> Dict[str, str]:
    """优先从 main.aux / solutions.aux 解析方程编号，否则回退扫描章节。"""
    labels: Dict[str, str] = {}
    latex_dir = volume_dir / "latex"
    for aux_name in ("main.aux", "solutions.aux"):
        aux = latex_dir / aux_name
        if not aux.exists():
            continue
        txt = aux.read_text(encoding="utf-8", errors="replace")
        for m in re.finditer(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}", txt):
            lab, num = m.group(1), m.group(2).strip()
            if lab and num and "@" not in lab:
                labels[lab] = num
    return labels


def collect_volume_diagrams(volume_dir: Path, labels: Dict[str, str] | None = None) -> Dict[str, str]:
    """扫描一卷的全部章节与习题全解文件，收集全部去重 TikZ/tikzcd 片段。"""
    if labels is None:
        labels = _load_labels_for_volume(volume_dir)
    ch_dir = volume_dir / "latex" / "chapters"
    diagrams: Dict[str, str] = {}

    def record(fid: str, norm: str) -> str:
        diagrams.setdefault(fid, norm)
        return ""

    for tex in sorted(ch_dir.glob("*.tex")):
        raw = strip_tex_comments(tex.read_text(encoding="utf-8-sig"))
        raw = re.sub(r"\\begin\{adjustbox\}\{[^{}]*\}|\\end\{adjustbox\}", "", raw)
        replace_tikz_blocks(raw, record, labels)
    return diagrams


def main() -> int:
    parser = argparse.ArgumentParser(description="Render all TikZ/tikzcd figures to SVG.")
    parser.add_argument("volumes", nargs="*", type=Path, help="Volume directories")
    parser.add_argument("--all", action="store_true", help="Render all volumes under volumes/")
    parser.add_argument("--force", action="store_true", help="Force re-render existing SVGs")
    parser.add_argument("--prune", action="store_true", help="Delete unused tikz-*.svg files")
    parser.add_argument("--zoom", type=float, default=DEFAULT_ZOOM, help="dvisvgm zoom factor")
    args = parser.parse_args()

    targets = (
        sorted((REPO_ROOT / "volumes").glob("vol*"))
        if args.all
        else [v.resolve() for v in args.volumes]
    )
    if not targets:
        parser.error("请指定卷目录或传入 --all")

    total_new = 0
    total_all = 0
    for vol in targets:
        diags = collect_volume_diagrams(vol)
        newly, count = render_diagrams_to_svg(
            vol, diags, force=args.force, prune=args.prune, zoom=args.zoom
        )
        total_new += newly
        total_all += count
        print(f"[tikz-svg] {vol.name}: {count} figs ({newly} rendered)", flush=True)
    print(f"[DONE] 合计 {total_all} 幅矢量 SVG（本次新渲染 {total_new} 幅）", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
