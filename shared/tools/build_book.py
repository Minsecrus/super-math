#!/usr/bin/env python3
"""build_book.py — 构建整本《超级数学》合订本（主书 + 配套习题全解）引擎。

核心流程：
  1. 扫描十卷注册表，验证选定分卷及其构建入口（智能增量检查或强制重编；自动跳过尚无正文章节的空卷）。
  2. 编译全书卷首：
     - 主书合订本：总封面（shared/latex/cover.tex）+ 总前言（shared/latex/preface.tex）；
     - 习题全解合订本：配套册总封面（shared/latex/cover_solutions.tex）；
     并通过 shared/tools/check_tex_log.py 执行 6 项质量门禁。
  3. 基于 PyMuPDF 无损合订各卷完整矢量 PDF（保留各卷原样封面、前言、目录、正文、附录与索引）：
     - 将各卷内全部命名目标超链接（LINK_NAMED）转为带精确页偏移与精确坐标的 LINK_GOTO，彻底消除跨卷同名标签冲突；
     - 构建规范层级书签树（总封面 / 总前言 / 第一卷..第十卷 -> 前言、编、章、节、附录与索引），供跨卷快速导航；
     - 自动将各卷《习题全解》中的 xr-hyper 跨书引用升级为指向主书合订本精确页码与坐标的跳转链接
       （在 --include-solutions 单册模式下转为册内精确内部跳转）。
  4. 落盘后自动重新打开成品 PDF 执行页数、书签与全量链接完整性校验。

--toc-only 模式只抽取总封面与各卷封面、目录页，输出《超级数学_封面与目录.pdf》，不改动其他合订本。
--toc-text 模式只导出全部选定分卷的详细层级目录纯文本文件《超级数学_详细目录.txt》，不调用 XeLaTeX。
常规合订与 --toc-only 构建也会顺带刷新《超级数学_详细目录.txt》。
"""

from __future__ import annotations

import argparse
import dataclasses
import os
import pathlib
import re
import shutil
import subprocess
import sys
import time
from typing import Any

try:
    import pymupdf
except ImportError as exc:  # pragma: no cover
    print(
        "[ERR] 缺少依赖库 PyMuPDF（pymupdf）。请先执行：pip install pymupdf",
        file=sys.stderr,
    )
    raise SystemExit(1) from exc


REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
SHARED_LATEX_DIR = REPO_ROOT / "shared" / "latex"
CHECK_LOG_TOOL = REPO_ROOT / "shared" / "tools" / "check_tex_log.py"
TMP_BUILD_DIR = SHARED_LATEX_DIR / "_book_build"


@dataclasses.dataclass(frozen=True)
class VolumeSpec:
    key: str
    rel_dir: str
    num: str
    name: str
    subtitle: str

    @property
    def vol_dir(self) -> pathlib.Path:
        return REPO_ROOT / self.rel_dir

    @property
    def latex_dir(self) -> pathlib.Path:
        return self.vol_dir / "latex"

    @property
    def main_tex(self) -> pathlib.Path:
        return self.latex_dir / "main.tex"

    @property
    def sol_tex(self) -> pathlib.Path:
        return self.latex_dir / "solutions.tex"

    @property
    def build_ps1(self) -> pathlib.Path:
        return self.vol_dir / "build.ps1"

    def main_pdf(self, single_column: bool) -> pathlib.Path:
        suffix = "_单栏精读版.pdf" if single_column else ".pdf"
        return self.vol_dir / f"{self.name}{suffix}"

    def sol_pdf(self, single_column: bool) -> pathlib.Path:
        suffix = "_习题全解_单栏精读版.pdf" if single_column else "_习题全解.pdf"
        return self.vol_dir / f"{self.name}{suffix}"


VOLUMES: list[VolumeSpec] = [
    VolumeSpec("vol00", "volumes/vol00-elementary-math", "第零卷", "超级初等数学", "证明、代数、几何与微积分桥梁"),
    VolumeSpec("vol01", "volumes/vol01-category-theory", "第一卷", "超级范畴论", "结构、计算与高阶综合"),
    VolumeSpec("vol02", "volumes/vol02-logic-foundations", "第二卷", "超级逻辑与数学基础", "模型、集合、证明与形式化"),
    VolumeSpec("vol03", "volumes/vol03-analysis", "第三卷", "超级分析学", "正则性、对偶、算子与演化"),
    VolumeSpec("vol04", "volumes/vol04-algebra", "第四卷", "超级代数学", "对称、分类、几何对偶与同伦"),
    VolumeSpec("vol05", "volumes/vol05-geometry", "第五卷", "超级几何学", "流形、曲率、同伦与规范场"),
    VolumeSpec("vol06", "volumes/vol06-number-theory", "第六卷", "超级数论", "代数、几何、解析、算术与张量"),
    VolumeSpec("vol07", "volumes/vol07-probability-statistics", "第七卷", "超级概率统计", "测度、随机分析、高维与推断"),
    VolumeSpec("vol08", "volumes/vol08-mathematical-physics", "第八卷", "超级数学物理", "力学、流体、量子、场论与拓扑"),
    VolumeSpec("vol09", "volumes/vol09-computation-theory", "第九卷", "超级计算理论", "组合、复杂度、量子与现代密码"),
    VolumeSpec("vol10", "volumes/vol10-computational-math", "第十卷", "超级计算数学", "逼近、数值、优化与生成学习"),
]


@dataclasses.dataclass
class VolumeBundle:
    spec: VolumeSpec
    main_pdf: pathlib.Path
    sol_pdf: pathlib.Path | None = None


# ---------------------------------------------------------------------------
# 通用工具：书签清理、时间戳增量判断与子进程调用
# ---------------------------------------------------------------------------


def clean_title(text: str) -> str:
    s = re.sub(r"\s+", " ", text).strip()
    s = re.sub(r"^(第[一二三四五六七八九十]+编)\s+", r"\1　", s)
    s = re.sub(r"^第\s*(\d+)\s*章\s+", r"第 \1 章　", s)
    s = re.sub(r"^附录\s*([A-Z])\s+", r"附录 \1　", s)
    s = re.sub(r"\s+（", "（", s)
    return s


def latest_source_mtime(vol: VolumeSpec) -> float:
    mtimes: list[float] = []
    for shared_file in (
        SHARED_LATEX_DIR / "supermath-core.tex",
        SHARED_LATEX_DIR / "macros-common.tex",
    ):
        if shared_file.exists():
            mtimes.append(shared_file.stat().st_mtime)
    if vol.latex_dir.exists():
        for p in vol.latex_dir.rglob("*.tex"):
            mtimes.append(p.stat().st_mtime)
    return max(mtimes) if mtimes else 0.0


def is_volume_stale(vol: VolumeSpec, single_column: bool, need_solutions: bool) -> bool:
    main_pdf = vol.main_pdf(single_column)
    if not main_pdf.exists():
        return True
    src_mtime = latest_source_mtime(vol)
    if main_pdf.stat().st_mtime < src_mtime:
        return True
    if need_solutions and vol.sol_tex.exists():
        sol_pdf = vol.sol_pdf(single_column)
        if not sol_pdf.exists() or sol_pdf.stat().st_mtime < src_mtime:
            return True
    return False


def run_cmd(cmd: list[str], cwd: pathlib.Path, quiet: bool = False) -> None:
    if quiet:
        proc = subprocess.run(
            cmd,
            cwd=str(cwd),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        if proc.returncode != 0:
            tail = "\n".join(proc.stdout.splitlines()[-40:])
            raise RuntimeError(f"命令执行失败 ({proc.returncode}): {' '.join(cmd)}\n{tail}")
    else:
        proc = subprocess.run(cmd, cwd=str(cwd))
        if proc.returncode != 0:
            raise RuntimeError(f"命令执行失败 ({proc.returncode}): {' '.join(cmd)}")


def build_single_volume(
    vol: VolumeSpec,
    single_column: bool,
    soft_gate: bool,
) -> None:
    print(f"\n[BUILD] 正在构建分卷：{vol.num}《{vol.name}》({vol.key})")
    ps_exe = shutil.which("pwsh") or shutil.which("powershell")
    if os.name == "nt" and ps_exe and vol.build_ps1.exists():
        cmd = [
            ps_exe,
            "-NoProfile",
            "-ExecutionPolicy",
            "Bypass",
            "-File",
            str(vol.build_ps1),
        ]
        if single_column:
            cmd.append("-SingleColumn")
        if soft_gate:
            cmd.append("-SoftGate")
        run_cmd(cmd, cwd=vol.vol_dir)
        return

    # 跨平台回退（Linux/macOS 直接调用 XeLaTeX + check_tex_log.py）
    compact_flag = 0 if single_column else 1
    for job, tex_file, dst_pdf in [
        ("main", "main.tex", vol.main_pdf(single_column)),
        ("solutions", "solutions.tex", vol.sol_pdf(single_column)),
    ]:
        if not (vol.latex_dir / tex_file).exists():
            continue
        tex_input = rf"\def\catcompact{{{compact_flag}}}\input{{{tex_file}}}"
        for _ in range(3 if job == "main" else 2):
            run_cmd(
                [
                    "xelatex",
                    "-interaction=nonstopmode",
                    "-halt-on-error",
                    f"-jobname={job}",
                    tex_input,
                ],
                cwd=vol.latex_dir,
                quiet=True,
            )
        shutil.copy2(vol.latex_dir / f"{job}.pdf", dst_pdf)
        gate_proc = subprocess.run(
            [sys.executable, str(CHECK_LOG_TOOL), str(vol.latex_dir / f"{job}.log")],
            cwd=str(REPO_ROOT),
        )
        if gate_proc.returncode != 0 and not soft_gate:
            raise RuntimeError(f"{vol.num}《{vol.name}》({job}) 质量门禁未通过")


# ---------------------------------------------------------------------------
# 全书卷首编译（主书：总封面 + 总前言；配套册：总封面）
# ---------------------------------------------------------------------------


def compile_frontmatter(
    job_name: str,
    tex_source: str,
    build_dir: pathlib.Path,
    soft_gate: bool,
) -> pathlib.Path:
    build_dir.mkdir(parents=True, exist_ok=True)
    tex_path = build_dir / f"{job_name}.tex"
    pdf_path = build_dir / f"{job_name}.pdf"
    log_path = build_dir / f"{job_name}.log"

    tex_path.write_text(tex_source, encoding="utf-8")
    for _ in range(2):
        run_cmd(
            [
                "xelatex",
                "-interaction=nonstopmode",
                "-halt-on-error",
                f"-jobname={job_name}",
                tex_path.name,
            ],
            cwd=build_dir,
            quiet=True,
        )

    gate = subprocess.run(
        [sys.executable, str(CHECK_LOG_TOOL), str(log_path)],
        cwd=str(REPO_ROOT),
    )
    if gate.returncode != 0 and not soft_gate:
        raise RuntimeError(f"合订本卷首 {job_name} 未通过 6 项质量门禁（可加 --soft-gate 忽略轻度告警）")
    return pdf_path


def render_main_frontmatter_tex(single_column: bool, include_preface: bool = True) -> str:
    compact_flag = 0 if single_column else 1
    preface = (
        r"""
% 2. 统领全书总前言
\clearpage
\pagestyle{plain}
\input{../preface.tex}
"""
        if include_preface
        else ""
    )
    doc_cls = (
        r"\documentclass[UTF8,fontset=none,twocolumn,openany]{ctexbook}"
        if not single_column
        else r"\documentclass[UTF8,fontset=none,oneside,openany,zihao=5]{ctexbook}"
    )
    return rf"""% Auto-generated by shared/tools/build_book.py — DO NOT EDIT MANUALLY
\def\catcompact{{{compact_flag}}}
{doc_cls}

\input{{../supermath-core.tex}}
\input{{../macros-common.tex}}

\hypersetup{{
  pdftitle={{超级数学（Super Math）合订本}},
  pdfauthor={{汇集诸家原著综合编订}},
  pdfsubject={{超级数学, 范畴论, 逻辑与数学基础, 分析学, 代数学, 几何学, 数论, 概率统计, 数学物理, 计算理论, 计算数学}}
}}

\begin{{document}}
\frontmatter
\onecolumn

% 1. 全十卷总封面
\input{{../cover.tex}}
{preface}
\end{{document}}
"""


def render_solutions_frontmatter_tex(single_column: bool) -> str:
    compact_flag = 0 if single_column else 1
    doc_cls = (
        r"\documentclass[UTF8,fontset=none,twocolumn,openany]{ctexbook}"
        if not single_column
        else r"\documentclass[UTF8,fontset=none,oneside,openany,zihao=5]{ctexbook}"
    )
    return rf"""% Auto-generated by shared/tools/build_book.py — DO NOT EDIT MANUALLY
\def\catcompact{{{compact_flag}}}
{doc_cls}

\input{{../supermath-core.tex}}
\input{{../macros-common.tex}}

\hypersetup{{
  pdftitle={{超级数学·习题全解合订本}},
  pdfauthor={{汇集诸家原著综合编订}},
  pdfsubject={{超级数学, 习题全解, 完整证明, 代码镜像}}
}}

\begin{{document}}
\frontmatter
\onecolumn

% 全书配套习题全解总封面
\input{{../cover_solutions.tex}}

\end{{document}}
"""


# ---------------------------------------------------------------------------
# PyMuPDF 矢量合订、无冲突链接重写与层级书签装配
# ---------------------------------------------------------------------------


def _dest_point_for_mupdf(
    kind: int,
    raw_to: Any,
    target_page_height: float,
) -> pymupdf.Point:
    """将来源链接/书签中的目标点统一转换为 PyMuPDF insert_link / set_toc 期望的 top-down 坐标。

    实测 PyMuPDF 行为：
      - LINK_NAMED (kind=4) 与 resolve_names() 返回的 to.y 为 PDF bottom-up 坐标，需用 (page_h - y) 翻转；
      - LINK_GOTO (kind=1) 返回的 to.y 已为 MuPDF top-down 坐标，直接使用。
    """
    if raw_to is None:
        return pymupdf.Point(0.0, 0.0)
    x = float(raw_to[0] if isinstance(raw_to, (tuple, list)) else raw_to.x)
    y = float(raw_to[1] if isinstance(raw_to, (tuple, list)) else raw_to.y)
    if kind == pymupdf.LINK_NAMED:
        y = max(0.0, min(target_page_height, target_page_height - y))
    return pymupdf.Point(x, y)


def copy_links_with_offset(
    src_doc: pymupdf.Document,
    dst_doc: pymupdf.Document,
    page_offset: int,
    *,
    xr_main_names: dict[str, dict[str, Any]] | None = None,
    xr_main_offset: int = 0,
    xr_main_heights: list[float] | None = None,
    xr_external_file: str | None = None,
    skip_rects_by_page: dict[int, list[pymupdf.Rect]] | None = None,
) -> tuple[int, int]:
    """将 src_doc 全部超链接无损写入 dst_doc 对应页，返回 (internal_links, external_links)。"""
    internal_cnt = 0
    external_cnt = 0
    src_heights = [p.rect.height for p in src_doc]

    for src_page in src_doc:
        dst_page = dst_doc[page_offset + src_page.number]
        skip_rects = skip_rects_by_page.get(src_page.number, ()) if skip_rects_by_page else ()
        for lk in src_page.get_links():
            kind = lk.get("kind")
            rect = lk.get("from")
            if rect is None:
                continue
            if skip_rects and any(rect.intersects(sr) for sr in skip_rects):
                continue

            if kind == pymupdf.LINK_URI:
                uri = lk.get("uri", "")
                if uri:
                    dst_page.insert_link(
                        {
                            "kind": pymupdf.LINK_URI,
                            "from": rect,
                            "uri": uri,
                        }
                    )
                    external_cnt += 1

            elif kind in (pymupdf.LINK_GOTO, pymupdf.LINK_NAMED):
                dest_p = lk.get("page", -1)
                if 0 <= dest_p < len(src_doc):
                    pt = _dest_point_for_mupdf(kind, lk.get("to"), src_heights[dest_p])
                    dst_page.insert_link(
                        {
                            "kind": pymupdf.LINK_GOTO,
                            "from": rect,
                            "page": page_offset + dest_p,
                            "to": pt,
                            "zoom": 0.0,
                        }
                    )
                    internal_cnt += 1

            elif kind in (pymupdf.LINK_LAUNCH, pymupdf.LINK_GOTOR):
                file_ref = lk.get("file", "")
                if "#nameddest=" in file_ref and xr_main_names is not None:
                    dest_name = file_ref.split("#nameddest=", 1)[1]
                    info = xr_main_names.get(dest_name)
                    if info is None or info.get("page", -1) < 0:
                        raise ValueError(f"主书缺少习题引用目标 {dest_name}")
                    mp = int(info["page"])
                    raw_to = info.get("to")
                    if xr_external_file is None:
                        mh = (
                            xr_main_heights[mp]
                            if xr_main_heights and mp < len(xr_main_heights)
                            else 841.89
                        )
                        pt = _dest_point_for_mupdf(pymupdf.LINK_NAMED, raw_to, mh)
                        dst_page.insert_link(
                            {
                                "kind": pymupdf.LINK_GOTO,
                                "from": rect,
                                "page": xr_main_offset + mp,
                                "to": pt,
                                "zoom": 0.0,
                            }
                        )
                        internal_cnt += 1
                    else:
                        if raw_to is not None:
                            x = float(raw_to[0] if isinstance(raw_to, (tuple, list)) else raw_to.x)
                            y = float(raw_to[1] if isinstance(raw_to, (tuple, list)) else raw_to.y)
                            pt = pymupdf.Point(x, y)
                        else:
                            pt = pymupdf.Point(0.0, 0.0)
                        dst_page.insert_link(
                            {
                                "kind": pymupdf.LINK_GOTOR,
                                "from": rect,
                                "file": xr_external_file,
                                "page": xr_main_offset + mp,
                                "to": pt,
                            }
                        )
                        external_cnt += 1

    return internal_cnt, external_cnt


def exercise_heading(page: pymupdf.Page) -> pymupdf.Rect:
    """Use the heading's own text run. A phrase search may return a nearby exercise."""
    flags = pymupdf.TEXTFLAGS_DICT & ~pymupdf.TEXT_PRESERVE_IMAGES
    boxes = [pymupdf.Rect(span["bbox"])
             for block in page.get_text("dict", flags=flags)["blocks"]
             for line in block.get("lines", [])
             for span in line["spans"]
             if "".join(span["text"].split()) == "本章习题"]
    if len(boxes) != 1:
        raise ValueError(f"{page.parent.name} p.{page.number + 1}: 习题标题匹配数为 {len(boxes)}")
    return boxes[0]


def _chapter_exercise_bookmarks(source: pymupdf.Document) -> list[tuple[int, list[Any]]]:
    """Return (chapter_number, toc_item) for every 本章习题 bookmark in source."""
    toc = source.get_toc(False)
    cur_ch: int | None = None
    out: list[tuple[int, list[Any]]] = []
    for item in toc:
        title = item[1].strip()
        if m := re.search(r"第\s*(\d+)\s*章", title):
            cur_ch = int(m.group(1))
        elif title == "本章习题" and cur_ch is not None:
            out.append((cur_ch, item))
    return out


def collect_exercise_boxes(
    source: pymupdf.Document,
) -> dict[tuple[int, int], tuple[int, pymupdf.Rect]]:
    """Locate the exact printed page and bounding box of every exercise C.K in a volume PDF."""
    flags = pymupdf.TEXTFLAGS_DICT & ~pymupdf.TEXT_PRESERVE_IMAGES
    toc = source.get_toc(False)
    ex_tocs = _chapter_exercise_bookmarks(source)
    boxes: dict[tuple[int, int], tuple[int, pymupdf.Rect]] = {}
    for ch, item in ex_tocs:
        p_start = item[2] - 1
        next_pages = [t[2] - 1 for t in toc if t[0] <= 2 and t[2] > item[2]]
        p_end = min(next_pages) if next_pages else len(source) - 1
        pat = re.compile(rf"{ch}\.([1-6])")
        for pno in range(p_start, min(p_end + 1, len(source))):
            tag_rects: list[pymupdf.Rect] = []
            cand_spans: list[tuple[int, pymupdf.Rect]] = []
            for blk in source[pno].get_text("dict", flags=flags)["blocks"]:
                for ln in blk.get("lines", []):
                    spans = ln.get("spans", [])
                    line_txt = "".join(s["text"] for s in spans)
                    has_tag = any(tag in line_txt for tag in ("[基础]", "[进阶]", "[挑战]", "[编程]"))
                    if has_tag:
                        tag_rects.append(pymupdf.Rect(ln["bbox"]))
                    for sp in spans:
                        m = pat.fullmatch(sp["text"].strip())
                        if not m:
                            continue
                        is_bold = bool(sp["flags"] & 16) or any(
                            tok in sp.get("font", "") for tok in ("Bold", "BX", "Hei")
                        )
                        if not is_bold:
                            continue
                        rect = pymupdf.Rect(sp["bbox"])
                        if has_tag:
                            boxes.setdefault((ch, int(m.group(1))), (pno, rect))
                        else:
                            cand_spans.append((int(m.group(1)), rect))
            for k, rect in cand_spans:
                if (ch, k) in boxes:
                    continue
                yc = (rect.y0 + rect.y1) * 0.5
                if any(
                    abs(yc - (tr.y0 + tr.y1) * 0.5) < 4.5 and -2.0 <= tr.x0 - rect.x1 <= 28.0
                    for tr in tag_rects
                ):
                    boxes[(ch, k)] = (pno, rect)
    return boxes


def collect_solution_boxes(
    answer: pymupdf.Document,
) -> dict[tuple[int, int], tuple[int, pymupdf.Rect]]:
    """Locate the exact printed page and bounding box of every solution C.K in a solutions PDF."""
    flags = pymupdf.TEXTFLAGS_DICT & ~pymupdf.TEXT_PRESERVE_IMAGES
    toc = answer.get_toc(False)
    sol_tocs = [x for x in toc if re.search(r"第\s*\d+\s*章", x[1])]
    boxes: dict[tuple[int, int], tuple[int, pymupdf.Rect]] = {}
    for idx, item in enumerate(sol_tocs):
        ch = int(re.search(r"第\s*(\d+)\s*章", item[1])[1])
        p_start = item[2] - 1
        p_end = (sol_tocs[idx + 1][2] - 1) if idx + 1 < len(sol_tocs) else len(answer) - 1
        pat = re.compile(rf"{ch}\.([1-6])")
        for pno in range(p_start, min(p_end + 1, len(answer))):
            for blk in answer[pno].get_text("dict", flags=flags)["blocks"]:
                for ln in blk.get("lines", []):
                    non_empty = [s for s in ln.get("spans", []) if s["text"].strip()]
                    if not non_empty:
                        continue
                    sp = non_empty[0]
                    m = pat.fullmatch(sp["text"].strip())
                    if m and sp.get("color", 0) != 0:
                        boxes.setdefault((ch, int(m.group(1))), (pno, pymupdf.Rect(sp["bbox"])))
    return boxes


def _group_boxes_by_page(
    boxes: dict[tuple[int, int], tuple[int, pymupdf.Rect]],
) -> dict[int, list[pymupdf.Rect]]:
    grouped: dict[int, list[pymupdf.Rect]] = {}
    for pg, rect in boxes.values():
        grouped.setdefault(pg, []).append(rect)
    return grouped


def link_chapters(doc, volumes, solutions):
    """Link volume-qualified chapter/environment references, plus exercises in the combined edition."""
    targets = {}
    item_targets = {}
    for bundle, base, source in volumes:
        vol_cn = bundle.spec.num[1]
        for label, info in source.resolve_names().items():
            page = info["page"]
            if match := re.fullmatch(r"chapter\.(\d+)", label):
                point = _dest_point_for_mupdf(pymupdf.LINK_NAMED, info.get("to"), source[page].rect.height)
                targets[vol_cn, int(match[1])] = (base + page, point)
            elif match := re.fullmatch(r"catitem\.(\d+\.\d+)", label):
                point = _dest_point_for_mupdf(pymupdf.LINK_NAMED, info.get("to"), source[page].rect.height)
                item_targets[vol_cn, match[1]] = (base + page, point)

    # Extract actual glyph boxes inside each single-column vertical run of a block,
    # allowing cross-line matches while never merging adjacent columns.
    ch_pattern = re.compile(
        r"卷([一二三四五六七八九十])·?(?:第|Ch\.)(\d{1,2}(?:(?:[、,，/—–-]|[与和及]第)\d{1,2})*)(?!\d)"
    )
    env_pattern = re.compile(
        r"卷([一二三四五六七八九十])·?(定理|引理|命题|推论|定义|例|注|习题)(\d{1,2})\.(\d{1,2})(?!\d)"
    )

    def insert_span_link(page, glyphs, start, stop, dest):
        by_line: dict[int, pymupdf.Rect] = {}
        for line_idx, glyph in glyphs[start:stop]:
            rect = pymupdf.Rect(glyph["bbox"])
            by_line[line_idx] = rect if line_idx not in by_line else (by_line[line_idx] | rect)
        for rect in by_line.values():
            page.insert_link({"kind": pymupdf.LINK_GOTO, "from": rect,
                              "page": dest[0], "to": dest[1]})

    count = 0
    last = solutions[0][1] if solutions else len(doc)
    for page_no in range(1, last):
        page = doc[page_no]
        flags = pymupdf.TEXTFLAGS_RAWDICT & ~pymupdf.TEXT_PRESERVE_IMAGES
        for block in page.get_text("rawdict", flags=flags)["blocks"]:
            lines = block.get("lines", [])
            if not lines:
                continue
            runs: list[list[tuple[int, dict[str, Any]]]] = []
            cur_run: list[tuple[int, dict[str, Any]]] = []
            prev_y0: float | None = None
            prev_y1: float | None = None
            for line_idx, line in enumerate(lines):
                line_glyphs = [c for s in line["spans"] for c in s["chars"] if not c["c"].isspace()]
                if not line_glyphs:
                    continue
                ly0 = float(line["bbox"][1])
                ly1 = float(line["bbox"][3])
                if cur_run and prev_y0 is not None and prev_y1 is not None:
                    if ly0 < prev_y0 - 4.0 or (ly0 - prev_y1) > 24.0:
                        runs.append(cur_run)
                        cur_run = []
                cur_run.extend((line_idx, c) for c in line_glyphs)
                prev_y0, prev_y1 = ly0, ly1
            if cur_run:
                runs.append(cur_run)

            for glyphs in runs:
                text = "".join(c["c"] for _, c in glyphs)
                if "卷" not in text:
                    continue
                for m in ch_pattern.finditer(text):
                    if "第" in m[0] and not text[m.end():].startswith(("章", "节", ".")):
                        continue
                    for number in re.finditer(r"\d+", m[2]):
                        start = m.start(2) + number.start()
                        stop = m.start(2) + number.end()
                        dest = targets.get((m[1], int(number[0])))
                        if not dest:
                            continue  # A partial volume build may omit this target.
                        if start == m.start(2):
                            start = m.start()
                        insert_span_link(page, glyphs, start, stop, dest)
                        count += 1
                for m in env_pattern.finditer(text):
                    vol_cn, env_kind, ch_s, sub_s = m[1], m[2], m[3], m[4]
                    dest = (
                        item_targets.get((vol_cn, f"{int(ch_s)}.{int(sub_s)}"))
                        if env_kind != "习题"
                        else None
                    )
                    dest = dest or targets.get((vol_cn, int(ch_s)))
                    if not dest:
                        continue
                    insert_span_link(page, glyphs, m.start(), m.end(), dest)
                    count += 1
    print(f"[LINK] 跨卷章号与定理跳转 {count} 处")

    # Only embed jumps to answers that actually reside in this very PDF.
    answer_map = {b.spec.key: (base, source) for b, base, source in solutions}
    linked = 0
    pair_linked = 0
    for bundle, base, source in volumes:
        if bundle.spec.key not in answer_map:
            continue
        offset, answer = answer_map[bundle.spec.key]
        items_by_ch = dict(_chapter_exercise_bookmarks(source))
        keys_by_ch = {
            int(m[1]): x for x in answer.get_toc(False)
            if (m := re.search(r"第\s*(\d+)\s*章", x[1]))
        }
        if sorted(items_by_ch) != sorted(keys_by_ch):
            raise ValueError(
                f"{bundle.spec.name} 习题与全解章节不一致：{sorted(items_by_ch)} vs {sorted(keys_by_ch)}"
            )
        for chapter in sorted(items_by_ch):
            item = items_by_ch[chapter]
            key = keys_by_ch[chapter]
            page = doc[base + item[2] - 1]
            pt = _dest_point_for_mupdf(key[3]["kind"], key[3]["to"], answer[key[2]-1].rect.height)
            page.insert_link({"kind": pymupdf.LINK_GOTO, "from": exercise_heading(page),
                              "page": offset + key[2] - 1, "to": pt})
            linked += 1
        ex_boxes = collect_exercise_boxes(source)
        sol_boxes = collect_solution_boxes(answer)
        if set(ex_boxes) != set(sol_boxes):
            raise ValueError(
                f"{bundle.spec.name} 逐题习题/全解集合不一致：仅题={sorted(set(ex_boxes)-set(sol_boxes))}, 仅解={sorted(set(sol_boxes)-set(ex_boxes))}"
            )
        for ck, (ex_pg, ex_rect) in sorted(ex_boxes.items()):
            sol_pg, sol_rect = sol_boxes[ck]
            ex_page = doc[base + ex_pg]
            sol_page = doc[offset + sol_pg]
            ex_page.insert_link({
                "kind": pymupdf.LINK_GOTO,
                "from": ex_rect,
                "page": offset + sol_pg,
                "to": pymupdf.Point(sol_rect.x0, max(0.0, sol_rect.y0 - 6.0)),
                "zoom": 0.0,
            })
            sol_page.insert_link({
                "kind": pymupdf.LINK_GOTO,
                "from": sol_rect,
                "page": base + ex_pg,
                "to": pymupdf.Point(ex_rect.x0, max(0.0, ex_rect.y0 - 6.0)),
                "zoom": 0.0,
            })
            pair_linked += 1
    if linked:
        print(f"[LINK] 习题标题直达各章全解 {linked} 处；逐题双向跳转 {pair_linked} 对")


def append_shifted_bookmarks(
    toc_out: list[list[Any]],
    src_doc: pymupdf.Document,
    page_offset: int,
    *,
    base_level: int = 1,
    promote_backmatter: bool = True,
) -> None:
    """将分卷 PDF 的详细书签移入合订本，保持合法层级与精确纵坐标。"""
    src_heights = [p.rect.height for p in src_doc]
    in_backmatter = False
    prev_lvl = base_level

    for item in src_doc.get_toc(simple=False):
        lvl, raw_title, pg_1 = item[0], item[1], item[2]
        dest = item[3] if len(item) > 3 and isinstance(item[3], dict) else {}
        title = clean_title(raw_title)

        if promote_backmatter and lvl == 2 and (title.startswith("附录") or title.startswith("名词索引")):
            in_backmatter = True
            new_lvl = base_level + 1
        elif promote_backmatter and in_backmatter and lvl >= 3:
            new_lvl = base_level + (lvl - 1)
        else:
            if lvl == 1:
                in_backmatter = False
            new_lvl = base_level + lvl

        new_lvl = max(1, min(new_lvl, prev_lvl + 1))
        prev_lvl = new_lvl

        target_0 = max(0, min(len(src_doc) - 1, pg_1 - 1))
        kind = dest.get("kind", pymupdf.LINK_NAMED)
        pt = _dest_point_for_mupdf(kind, dest.get("to"), src_heights[target_0])

        toc_out.append(
            [
                new_lvl,
                title,
                page_offset + target_0 + 1,
                {
                    "kind": pymupdf.LINK_GOTO,
                    "page": page_offset + target_0,
                    "to": pt,
                    "zoom": 0.0,
                },
            ]
        )


def verify_assembled_pdf(pdf_path: pathlib.Path, expected_pages: int) -> None:
    with pymupdf.open(pdf_path) as doc:
        actual_pages = len(doc)
        if actual_pages != expected_pages:
            raise AssertionError(
                f"页数校验失败：{pdf_path.name} 实际 {actual_pages} 页 != 预期 {expected_pages} 页"
            )

        toc = doc.get_toc()
        bad_toc = [t for t in toc if not (1 <= t[2] <= actual_pages)]
        if bad_toc:
            raise AssertionError(f"发现越界书签 {len(bad_toc)} 条：{bad_toc[:3]}")

        internal_cnt = 0
        external_cnt = 0
        out_of_range = 0
        for p in doc:
            for lk in p.get_links():
                k = lk.get("kind")
                if k == pymupdf.LINK_GOTO:
                    internal_cnt += 1
                    if not (0 <= lk.get("page", -1) < actual_pages):
                        out_of_range += 1
                elif k in (pymupdf.LINK_URI, pymupdf.LINK_GOTOR, pymupdf.LINK_LAUNCH):
                    external_cnt += 1

        if out_of_range > 0:
            raise AssertionError(f"发现越界内部链接 {out_of_range} 条")

        size_mb = pdf_path.stat().st_size / (1024 * 1024)
        print(
            f"[VERIFY] OK: {pdf_path.name} | Pages={actual_pages} | Bookmarks={len(toc)} | "
            f"InternalLinks={internal_cnt} | ExternalLinks={external_cnt} | Size={size_mb:.2f} MB"
        )


def assemble_main_omnibus(
    bundles: list[VolumeBundle],
    output_pdf: pathlib.Path,
    *,
    single_column: bool,
    soft_gate: bool,
    include_solutions: bool,
    build_dir: pathlib.Path,
) -> dict[str, tuple[int, dict[str, dict[str, Any]], list[float], dict[tuple[int, int], tuple[int, pymupdf.Rect]]]]:
    """构建主书合订本《超级数学.pdf》，返回各卷主书在合订本中的页偏移、命名目标与精确习题位置索引。"""
    print(f"\n=== 正在编译主书合订本卷首（总封面 + 总前言，catcompact={0 if single_column else 1}） ===")
    fm_pdf = compile_frontmatter(
        "series_frontmatter",
        render_main_frontmatter_tex(single_column),
        build_dir,
        soft_gate,
    )

    out_doc = pymupdf.open()
    vol_main_index: dict[str, tuple[int, dict[str, dict[str, Any]], list[float], dict[tuple[int, int], tuple[int, pymupdf.Rect]]]] = {}
    opened_vols: list[tuple[VolumeBundle, int, pymupdf.Document]] = []
    opened_sols: list[tuple[VolumeBundle, int, pymupdf.Document]] = []

    fm_doc = pymupdf.open(fm_pdf)
    try:
        out_doc.insert_pdf(fm_doc, links=False, annots=False)
        cursor = len(fm_doc)

        for b in bundles:
            vdoc = pymupdf.open(b.main_pdf)
            out_doc.insert_pdf(vdoc, links=False, annots=False)
            vol_main_index[b.spec.key] = (
                cursor,
                vdoc.resolve_names(),
                [p.rect.height for p in vdoc],
                collect_exercise_boxes(vdoc),
            )
            opened_vols.append((b, cursor, vdoc))
            cursor += len(vdoc)

        sol_root_offset: int | None = None
        if include_solutions:
            for b in bundles:
                if b.sol_pdf is None:
                    continue
                if sol_root_offset is None:
                    sol_root_offset = cursor
                sdoc = pymupdf.open(b.sol_pdf)
                out_doc.insert_pdf(sdoc, links=False, annots=False)
                opened_sols.append((b, cursor, sdoc))
                cursor += len(sdoc)

        expected_pages = cursor

        copy_links_with_offset(fm_doc, out_doc, 0)
        for b, offset, vdoc in opened_vols:
            copy_links_with_offset(vdoc, out_doc, offset)
        for b, offset, sdoc in opened_sols:
            m_off, m_names, m_heights, _ = vol_main_index[b.spec.key]
            sol_boxes = collect_solution_boxes(sdoc)
            copy_links_with_offset(
                sdoc,
                out_doc,
                offset,
                xr_main_names=m_names,
                xr_main_offset=m_off,
                xr_main_heights=m_heights,
                xr_external_file=None,
                skip_rects_by_page=_group_boxes_by_page(sol_boxes),
            )

        toc_out: list[list[Any]] = [
            [
                1,
                "总封面",
                1,
                {"kind": pymupdf.LINK_GOTO, "page": 0, "to": pymupdf.Point(0.0, 0.0), "zoom": 0.0},
            ],
            [
                1,
                "总前言",
                2,
                {"kind": pymupdf.LINK_GOTO, "page": 1, "to": pymupdf.Point(0.0, 0.0), "zoom": 0.0},
            ],
        ]

        for b, offset, vdoc in opened_vols:
            toc_out.append(
                [
                    1,
                    f"{b.spec.num}《{b.spec.name}》",
                    offset + 1,
                    {
                        "kind": pymupdf.LINK_GOTO,
                        "page": offset,
                        "to": pymupdf.Point(0.0, 0.0),
                        "zoom": 0.0,
                    },
                ]
            )
            append_shifted_bookmarks(toc_out, vdoc, offset, base_level=1, promote_backmatter=True)

        if opened_sols and sol_root_offset is not None:
            toc_out.append(
                [
                    1,
                    "附册：全书习题全解",
                    sol_root_offset + 1,
                    {
                        "kind": pymupdf.LINK_GOTO,
                        "page": sol_root_offset,
                        "to": pymupdf.Point(0.0, 0.0),
                        "zoom": 0.0,
                    },
                ]
            )
            for b, offset, sdoc in opened_sols:
                toc_out.append(
                    [
                        2,
                        f"{b.spec.num}《{b.spec.name}》习题全解",
                        offset + 1,
                        {
                            "kind": pymupdf.LINK_GOTO,
                            "page": offset,
                            "to": pymupdf.Point(0.0, 0.0),
                            "zoom": 0.0,
                        },
                    ]
                )
                append_shifted_bookmarks(toc_out, sdoc, offset, base_level=2, promote_backmatter=False)

        link_chapters(out_doc, opened_vols, opened_sols)
        out_doc.set_toc(toc_out, collapse=2)
        out_doc.set_metadata(
            {
                "title": (
                    "超级数学（Super Math）合订本（单栏精读版）"
                    if single_column
                    else "超级数学（Super Math）合订本"
                ),
                "author": "汇集诸家原著综合编订",
                "subject": "超级数学全卷合订本：" + "、".join(f"{b.spec.num}《{b.spec.name}》" for b in bundles),
                "keywords": "超级数学, Super Math, " + ", ".join(b.spec.name for b in bundles),
                "creator": "XeLaTeX + supermath-core.tex + shared/tools/build_book.py",
            }
        )

        output_pdf.parent.mkdir(parents=True, exist_ok=True)
        out_doc.save(str(output_pdf), garbage=3, deflate=True)
    finally:
        fm_doc.close()
        for _, _, vdoc in opened_vols:
            vdoc.close()
        for _, _, sdoc in opened_sols:
            sdoc.close()
        out_doc.close()

    verify_assembled_pdf(output_pdf, expected_pages)
    print(f"[OK] 主书合订本已输出至：{output_pdf}")
    return vol_main_index


def assemble_solutions_omnibus(
    bundles: list[VolumeBundle],
    output_pdf: pathlib.Path,
    main_pdf_name: str,
    vol_main_index: dict[str, tuple[int, dict[str, dict[str, Any]], list[float], dict[tuple[int, int], tuple[int, pymupdf.Rect]]]],
    *,
    single_column: bool,
    soft_gate: bool,
    build_dir: pathlib.Path,
) -> None:
    sol_bundles = [b for b in bundles if b.sol_pdf is not None]
    if not sol_bundles:
        print("[SKIP] 当前没有可用的分卷《习题全解》PDF，跳过配套册合订。")
        return

    print(
        f"\n=== 正在编译配套册《习题全解》总封面（catcompact={0 if single_column else 1}） ==="
    )
    fm_pdf = compile_frontmatter(
        "series_solutions_cover",
        render_solutions_frontmatter_tex(single_column),
        build_dir,
        soft_gate,
    )

    out_doc = pymupdf.open()
    opened_sols: list[tuple[VolumeBundle, int, pymupdf.Document]] = []
    fm_doc = pymupdf.open(fm_pdf)
    try:
        out_doc.insert_pdf(fm_doc, links=False, annots=False)
        cursor = len(fm_doc)

        for b in sol_bundles:
            assert b.sol_pdf is not None
            sdoc = pymupdf.open(b.sol_pdf)
            out_doc.insert_pdf(sdoc, links=False, annots=False)
            opened_sols.append((b, cursor, sdoc))
            cursor += len(sdoc)

        expected_pages = cursor

        copy_links_with_offset(fm_doc, out_doc, 0)
        back_linked = 0
        for b, offset, sdoc in opened_sols:
            m_off, m_names, m_heights, ex_boxes = vol_main_index.get(b.spec.key, (0, {}, [], {}))
            sol_boxes = collect_solution_boxes(sdoc) if ex_boxes else {}
            copy_links_with_offset(
                sdoc,
                out_doc,
                offset,
                xr_main_names=m_names if m_names else None,
                xr_main_offset=m_off,
                xr_main_heights=m_heights,
                xr_external_file=main_pdf_name,
                skip_rects_by_page=_group_boxes_by_page(sol_boxes) if sol_boxes else None,
            )
            if ex_boxes:
                if set(ex_boxes) != set(sol_boxes):
                    raise ValueError(
                        f"{b.spec.name} 逐题习题/全解集合不一致：仅题={sorted(set(ex_boxes)-set(sol_boxes))}, 仅解={sorted(set(sol_boxes)-set(ex_boxes))}"
                    )
                for ck, (sol_pg, sol_rect) in sorted(sol_boxes.items()):
                    ex_pg, ex_rect = ex_boxes[ck]
                    dst_page = out_doc[offset + sol_pg]
                    dst_page.insert_link({
                        "kind": pymupdf.LINK_GOTOR,
                        "from": sol_rect,
                        "file": main_pdf_name,
                        "page": m_off + ex_pg,
                        "to": pymupdf.Point(ex_rect.x0, max(0.0, ex_rect.y0 - 6.0)),
                    })
                    back_linked += 1
        if back_linked:
            print(f"[LINK] 习题全解合订本逐题精确回链主书 {back_linked} 处")

        toc_out: list[list[Any]] = [
            [
                1,
                "总封面",
                1,
                {"kind": pymupdf.LINK_GOTO, "page": 0, "to": pymupdf.Point(0.0, 0.0), "zoom": 0.0},
            ],
        ]
        for b, offset, sdoc in opened_sols:
            toc_out.append(
                [
                    1,
                    f"{b.spec.num}《{b.spec.name}》习题全解",
                    offset + 1,
                    {
                        "kind": pymupdf.LINK_GOTO,
                        "page": offset,
                        "to": pymupdf.Point(0.0, 0.0),
                        "zoom": 0.0,
                    },
                ]
            )
            append_shifted_bookmarks(toc_out, sdoc, offset, base_level=1, promote_backmatter=False)

        out_doc.set_toc(toc_out, collapse=2)
        out_doc.set_metadata(
            {
                "title": (
                    "超级数学·习题全解合订本（单栏精读版）"
                    if single_column
                    else "超级数学·习题全解合订本"
                ),
                "author": "汇集诸家原著综合编订",
                "subject": "超级数学全卷习题全解合订本：" + "、".join(f"{b.spec.num}《{b.spec.name}》" for b in sol_bundles),
                "keywords": "超级数学, 习题全解, Super Math Solutions",
                "creator": "XeLaTeX + supermath-core.tex + shared/tools/build_book.py",
            }
        )

        output_pdf.parent.mkdir(parents=True, exist_ok=True)
        out_doc.save(str(output_pdf), garbage=3, deflate=True)
    finally:
        fm_doc.close()
        for _, _, sdoc in opened_sols:
            sdoc.close()
        out_doc.close()

    verify_assembled_pdf(output_pdf, expected_pages)
    print(f"[OK] 习题全解合订本已输出至：{output_pdf}")


def find_toc_pages(doc: pymupdf.Document) -> tuple[int, int]:
    """返回分卷目录的首末页（0 起，含末页）。

    目录本身没有书签，且卷一末页的页码标签已切到正文编号，故以页首“目录”标题定起点，
    以前言之后第一个书签（第一编）的前一页定终点。
    """
    body = next((t[2] - 1 for t in doc.get_toc() if t[1].strip() != "前言"), None)
    if body is None:
        raise ValueError(f"{doc.name}: 缺少正文书签，无法确定目录终点")
    for pno in range(1, body):
        first_line = doc[pno].get_text().strip().partition("\n")[0]
        if "".join(first_line.split()) == "目录":
            return pno, body - 1
    raise ValueError(f"{doc.name}: 正文之前未找到目录页")


def assemble_toc_omnibus(
    bundles: list[VolumeBundle],
    output_pdf: pathlib.Path,
    *,
    single_column: bool,
    soft_gate: bool,
    build_dir: pathlib.Path,
) -> None:
    """构建只含总封面与各卷封面、目录的《超级数学_封面与目录.pdf》。

    目录条目指向的正文不在本册内，因此不复制原有链接，仅以书签导航。
    """
    print(f"\n=== 正在编译总封面（catcompact={0 if single_column else 1}） ===")
    cover_pdf = compile_frontmatter(
        "series_cover",
        render_main_frontmatter_tex(single_column, include_preface=False),
        build_dir,
        soft_gate,
    )

    title = "超级数学（Super Math）封面与目录" + ("（单栏精读版）" if single_column else "")
    with pymupdf.open() as out_doc:
        with pymupdf.open(cover_pdf) as cover_doc:
            out_doc.insert_pdf(cover_doc, links=False, annots=False)
        toc_out: list[list[Any]] = [[1, "总封面", 1]]

        for b in bundles:
            with pymupdf.open(b.main_pdf) as vdoc:
                first, last = find_toc_pages(vdoc)
                cover_page = len(out_doc) + 1
                out_doc.insert_pdf(vdoc, from_page=0, to_page=0, links=False, annots=False)
                out_doc.insert_pdf(vdoc, from_page=first, to_page=last, links=False, annots=False)
            toc_out.append([1, f"{b.spec.num}《{b.spec.name}》", cover_page])
            toc_out.append([2, "目录", cover_page + 1])
            print(f"[TOC] {b.spec.num}《{b.spec.name}》封面 1 页 + 目录 {last - first + 1} 页")

        expected_pages = len(out_doc)
        out_doc.set_toc(toc_out)
        out_doc.set_metadata(
            {
                "title": title,
                "author": "汇集诸家原著综合编订",
                "subject": "超级数学封面与目录：" + "、".join(f"{b.spec.num}《{b.spec.name}》" for b in bundles),
                "keywords": "超级数学, Super Math, 目录",
                "creator": "XeLaTeX + supermath-core.tex + shared/tools/build_book.py",
            }
        )
        output_pdf.parent.mkdir(parents=True, exist_ok=True)
        out_doc.save(str(output_pdf), garbage=4, deflate=True)

    verify_assembled_pdf(output_pdf, expected_pages)
    print(f"[OK] 封面与目录已输出至：{output_pdf}")


def _format_toc_title(raw_title: str) -> str:
    title = re.sub(r"\s+", " ", raw_title).strip()
    title = re.sub(r"^第\s*(\d+)\s*章\s*", r"第 \1 章 ", title)
    return title


def write_detailed_toc_txt(
    bundles: list[VolumeBundle],
    output_txt: pathlib.Path,
    *,
    single_column: bool,
    front_pages: int = 2,
) -> int:
    """从各卷成品 PDF 书签树导出纯文本详细目录（含编、章、节、小节、附录与索引）。"""
    edition = "单栏精读版" if single_column else "双栏紧凑版"
    vol_entries: list[tuple[VolumeBundle, int, list[list[Any]]]] = []
    chapter_count = 0
    total_vol_pages = 0

    for b in bundles:
        with pymupdf.open(b.main_pdf) as vdoc:
            pages = len(vdoc)
            toc = vdoc.get_toc()
        vol_entries.append((b, pages, toc))
        total_vol_pages += pages
        chapter_count += sum(
            1 for level, title, _ in toc if level == 2 and re.match(r"^第\s*\d+\s*章", title.strip())
        )

    total_pages = front_pages + total_vol_pages
    lines: list[str] = [
        f"《超级数学》详细目录（{edition}）",
        f"共 {len(bundles)} 卷 · {chapter_count} 章 · 主书 {total_pages} 页",
        "",
    ]

    cursor = front_pages
    for b, pages, toc in vol_entries:
        start_pg = cursor + 1
        end_pg = cursor + pages
        lines.append(f"{b.spec.num}《{b.spec.name}》（第 {start_pg}–{end_pg} 页，共 {pages} 页）")
        for level, raw_title, vol_page in toc:
            title = _format_toc_title(raw_title)
            if not title:
                continue
            indent = "  " * max(1, int(level))
            global_pg = cursor + int(vol_page)
            lines.append(f"{indent}{title}  (p. {global_pg})")
        lines.append("")
        cursor = end_pg

    output_txt.parent.mkdir(parents=True, exist_ok=True)
    output_txt.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
    print(f"[OK] 纯文本详细目录已输出至：{output_txt}（{len(bundles)} 卷，{chapter_count} 章，{len(lines)} 行）")
    return len(lines)


# ---------------------------------------------------------------------------
# CLI 入口
# ---------------------------------------------------------------------------


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="构建整本《超级数学》合订本（总封面 + 总前言 + 全完稿分卷 + 配套习题全解）"
    )
    parser.add_argument(
        "--volumes",
        default="all",
        help="要纳入合订的分卷列表，逗号分隔（如 vol01,vol02），默认 all（自动收录全部有正文章节的分卷）",
    )
    parser.add_argument(
        "--single-column",
        action="store_true",
        help="构建单栏精读版（超级数学_单栏精读版.pdf）",
    )
    parser.add_argument(
        "--rebuild-volumes",
        action="store_true",
        help="强制先重编所有目标分卷 PDF，再执行合订",
    )
    parser.add_argument(
        "--skip-volume-build",
        action="store_true",
        help="跳过分卷新鲜度检查与重编，直接复用现有分卷 PDF 快速合订",
    )
    parser.add_argument(
        "--main-only",
        action="store_true",
        help="仅输出主书《超级数学.pdf》，不单独构建《超级数学_习题全解.pdf》",
    )
    parser.add_argument(
        "--include-solutions",
        action="store_true",
        help="将各卷《习题全解》直接合订进《超级数学_含习题全解.pdf》（支持册内精确跳转）",
    )
    parser.add_argument(
        "--toc-only",
        action="store_true",
        help="仅输出总封面与各卷封面、目录（超级数学_封面与目录.pdf），不构建其他合订本",
    )
    parser.add_argument(
        "--toc-text",
        action="store_true",
        help="仅输出纯文本详细目录（超级数学_详细目录.txt），跳过 XeLaTeX 编译与 PDF 合订",
    )
    parser.add_argument(
        "--soft-gate",
        action="store_true",
        help="忽略轻度 XeLaTeX 日志告警继续执行",
    )
    parser.add_argument(
        "--output-dir",
        type=pathlib.Path,
        default=REPO_ROOT,
        help="成品合订本 PDF 输出目录（默认仓库根目录）",
    )
    parser.add_argument(
        "--keep-temp",
        action="store_true",
        help="保留临时编译目录 shared/latex/_book_build/ 以便排查",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)
    t0 = time.perf_counter()
    args = parse_args(argv)

    if args.rebuild_volumes and args.skip_volume_build:
        print("[ERR] --rebuild-volumes 与 --skip-volume-build 不能同时指定。", file=sys.stderr)
        return 2
    if args.toc_only and args.include_solutions:
        print("[ERR] --toc-only 与 --include-solutions 不能同时指定。", file=sys.stderr)
        return 2
    if args.toc_text and (args.toc_only or args.include_solutions):
        print("[ERR] --toc-text 不能与 --toc-only 或 --include-solutions 同时指定。", file=sys.stderr)
        return 2

    spec_by_key = {v.key: v for v in VOLUMES}
    if args.volumes.strip().lower() == "all":
        selected_specs = list(VOLUMES)
    else:
        keys = [k.strip().lower() for k in args.volumes.split(",") if k.strip()]
        unknown = [k for k in keys if k not in spec_by_key]
        if unknown:
            print(
                f"[ERR] 未知分卷代号：{', '.join(unknown)}（可选：{', '.join(spec_by_key)}）",
                file=sys.stderr,
            )
            return 2
        selected_specs = [spec_by_key[k] for k in keys]

    need_solutions = (
        not args.toc_only and not args.toc_text and (not args.main_only or args.include_solutions)
    )
    ready_specs: list[VolumeSpec] = []

    for v in selected_specs:
        has_chapters = any((v.latex_dir / "chapters").glob("01_*.tex"))
        if v.main_tex.exists() and has_chapters:
            ready_specs.append(v)
        elif args.volumes.strip().lower() == "all" and v.main_tex.exists() and not has_chapters:
            print(f"[SKIP] {v.num}《{v.name}》({v.key}) 暂无正文章节，暂不纳入合订")
        else:
            raise FileNotFoundError(f"缺少分卷主稿或正文章节：{v.main_tex}")

    if not ready_specs:
        print("[ERR] 未找到任何可构建的完稿分卷（缺少 latex/main.tex）。", file=sys.stderr)
        return 1

    # 1. 按需构建或增量更新分卷 PDF
    for v in ready_specs:
        if args.skip_volume_build:
            print(f"[REUSE] 复用现有分卷 PDF：{v.num}《{v.name}》")
            continue
        if args.rebuild_volumes or is_volume_stale(v, args.single_column, need_solutions):
            build_single_volume(v, args.single_column, args.soft_gate)
        else:
            print(f"[UP-TO-DATE] {v.num}《{v.name}》成品 PDF 已最新，直接纳入合订")

    # 2. 收集分卷 PDF 路径
    bundles: list[VolumeBundle] = []
    for v in ready_specs:
        main_pdf = v.main_pdf(args.single_column)
        if not main_pdf.exists():
            raise FileNotFoundError(
                f"未找到 {v.num}《{v.name}》成品 PDF：{main_pdf}（请去掉 --skip-volume-build 自动编译）"
            )
        sol_pdf = v.sol_pdf(args.single_column) if need_solutions else None
        if sol_pdf is not None and not sol_pdf.exists():
            raise FileNotFoundError(f"缺少配套习题全解：{sol_pdf}")
        bundles.append(VolumeBundle(spec=v, main_pdf=main_pdf, sol_pdf=sol_pdf))

    main_pdf_name = "超级数学_单栏精读版.pdf" if args.single_column else "超级数学.pdf"
    sol_pdf_name = "超级数学_习题全解_单栏精读版.pdf" if args.single_column else "超级数学_习题全解.pdf"
    if args.include_solutions:
        main_pdf_name = main_pdf_name.replace("超级数学", "超级数学_含习题全解")
    main_out = args.output_dir / main_pdf_name
    sol_out = args.output_dir / sol_pdf_name
    toc_out = args.output_dir / (
        "超级数学_封面与目录_单栏精读版.pdf" if args.single_column else "超级数学_封面与目录.pdf"
    )
    toc_txt_out = args.output_dir / (
        "超级数学_详细目录_单栏精读版.txt" if args.single_column else "超级数学_详细目录.txt"
    )

    if args.toc_text:
        front_pages = 2
        if args.volumes.strip().lower() == "all" and main_out.exists():
            vol_sum = 0
            for b in bundles:
                with pymupdf.open(b.main_pdf) as vdoc:
                    vol_sum += len(vdoc)
            with pymupdf.open(main_out) as mdoc:
                if len(mdoc) > vol_sum:
                    front_pages = len(mdoc) - vol_sum
        write_detailed_toc_txt(
            bundles,
            toc_txt_out,
            single_column=args.single_column,
            front_pages=front_pages,
        )
        elapsed = time.perf_counter() - t0
        print(f"\n[DONE] 《超级数学》纯文本详细目录导出完成！（收录 {len(bundles)} 卷，耗时 {elapsed:.1f}s）")
        return 0

    # 3. 编译卷首并合订输出
    if TMP_BUILD_DIR.exists():
        shutil.rmtree(TMP_BUILD_DIR)
    try:
        if args.toc_only:
            assemble_toc_omnibus(
                bundles,
                toc_out,
                single_column=args.single_column,
                soft_gate=args.soft_gate,
                build_dir=TMP_BUILD_DIR,
            )
            write_detailed_toc_txt(bundles, toc_txt_out, single_column=args.single_column)
        else:
            vol_main_index = assemble_main_omnibus(
                bundles,
                main_out,
                single_column=args.single_column,
                soft_gate=args.soft_gate,
                include_solutions=args.include_solutions,
                build_dir=TMP_BUILD_DIR,
            )
            write_detailed_toc_txt(bundles, toc_txt_out, single_column=args.single_column)

            if not args.main_only and not args.include_solutions:
                assemble_solutions_omnibus(
                    bundles,
                    sol_out,
                    main_pdf_name,
                    vol_main_index,
                    single_column=args.single_column,
                    soft_gate=args.soft_gate,
                    build_dir=TMP_BUILD_DIR,
                )
    finally:
        if not args.keep_temp and TMP_BUILD_DIR.exists():
            shutil.rmtree(TMP_BUILD_DIR, ignore_errors=True)

    elapsed = time.perf_counter() - t0
    label = "《超级数学》封面与目录" if args.toc_only else "整本《超级数学》合订"
    print(f"\n[DONE] {label}构建完成！（收录 {len(bundles)} 卷，耗时 {elapsed:.1f}s）")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
