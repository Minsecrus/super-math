"""Generate ROADMAP.md directly from repo state (main.tex, chapters, PDFs, series metadata).

Single sources of truth:
  - Volume order, labels, names, langs: shared/series_preface.json
  - Cross-volume Mermaid edges:         shared/series_sources.json
  - Part/chapter structure & titles:    volumes/vol*/latex/main.tex + chapters/*.tex
  - Completion & exercise pair counts:  reused from shared/tools/sync_preface.py
  - PDF page counts (when built):       scanned via pymupdf

Usage:
  python shared/tools/sync_roadmap.py          # write ROADMAP.md
  python shared/tools/sync_roadmap.py --check  # exit 1 if ROADMAP.md is out of sync
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sync_preface  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[2]
PREFACE_DATA = REPO_ROOT / "shared" / "series_preface.json"
SOURCES_DATA = REPO_ROOT / "shared" / "series_sources.json"
ROADMAP_OUT = REPO_ROOT / "ROADMAP.md"


def _extract_brace_arg(s: str, open_idx: int) -> tuple[str, int] | None:
    """Given index of '{', return (inner_text, index_after_matching_brace)."""
    if open_idx >= len(s) or s[open_idx] != "{":
        return None
    depth = 0
    for i in range(open_idx, len(s)):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return s[open_idx + 1 : i], i + 1
    return None


def _strip_texorpdfstring(s: str) -> str:
    """Replace \\texorpdfstring{tex}{pdf} with tex."""
    while r"\texorpdfstring{" in s:
        idx = s.index(r"\texorpdfstring{")
        first = _extract_brace_arg(s, idx + len(r"\texorpdfstring"))
        if not first:
            break
        second = _extract_brace_arg(s, first[1])
        if not second:
            break
        s = s[:idx] + first[0] + s[second[1]:]
    return s


def tex_title_to_md(raw: str) -> str:
    s = raw.strip()
    s = re.sub(r"\\label\{[^}]*\}", "", s)
    s = _strip_texorpdfstring(s)
    # Remove trailing % comments if any
    s = s.replace("~", " ")
    s = s.replace(r"\&", "&")
    s = s.replace(r"\_", "_")
    s = s.replace(r"\L{}o\'s", "Łoś")
    s = s.replace(r"\L{}", "Ł")
    s = s.replace(r"\"o", "ö").replace(r"\"u", "ü").replace(r"\"a", "ä")
    s = s.replace(r"\'e", "é").replace(r"\'a", "á").replace(r"\'o", "ó")
    s = s.replace(r"\`e", "è").replace(r"\`a", "à")
    s = s.replace(r"\^o", "ô")
    s = s.replace(r"\c{C}", "Ç")
    s = s.replace(r"\cVP", r"\mathsf{VP}").replace(r"\cVNP", r"\mathsf{VNP}")
    s = s.replace("--", "–")
    s = re.sub(r"\s+", " ", s).strip()
    return s


def parse_parts_and_chapters(vol_dir: Path) -> list[tuple[str, list[dict]]]:
    main_path = vol_dir / "latex" / "main.tex"
    ch_dir = vol_dir / "latex" / "chapters"
    if not main_path.exists():
        return []
    text = main_path.read_text(encoding="utf-8")

    # Parse \partpage{title} and \input{chapters/XX_...} in document order
    pattern = re.compile(
        r"\\partpage\{((?:[^{}]|\{[^{}]*\})*)\}|\\input\{chapters/([0-9][0-9]_[^.\s}]+)(?:\.tex)?\}"
    )
    parts: list[tuple[str, list[dict]]] = []
    current_part = "正文"
    current_chs: list[dict] = []
    seen: set[str] = set()
    ch_num = 0

    for m in pattern.finditer(text):
        part_raw, ch_stem = m.group(1), m.group(2)
        if part_raw is not None:
            if current_chs:
                parts.append((current_part, current_chs))
                current_chs = []
            current_part = tex_title_to_md(part_raw)
        elif ch_stem and not ch_stem.startswith("00_") and ch_stem not in seen:
            seen.add(ch_stem)
            ch_num += 1
            ch_path = ch_dir / f"{ch_stem}.tex"
            if not ch_path.exists():
                continue
            ch_text = ch_path.read_text(encoding="utf-8", errors="replace")
            n_lines = len(ch_text.splitlines())
            is_skeleton = n_lines < 100 and ("TODO" in ch_text or "骨架" in ch_text[:400])
            cm = re.search(r"\\chapter\{", ch_text)
            parsed = _extract_brace_arg(ch_text, cm.end() - 1) if cm else None
            title = tex_title_to_md(parsed[0]) if parsed else ch_stem
            ex_blocks = re.findall(r"\\begin\{exercises\}(.*?)\\end\{exercises\}", ch_text, re.S)
            n_ex = 0
            if ex_blocks:
                n_ex = len(re.findall(
                    r"\\item\s*(?:\\label\{[^}]+\})?\s*\\(?:easy|med|hard|codeex)\b",
                    ex_blocks[0],
                ))
            current_chs.append({
                "num": ch_num,
                "stem": ch_stem,
                "title": title,
                "done": not is_skeleton,
                "n_ex": n_ex,
            })

    if current_chs:
        parts.append((current_part, current_chs))
    return parts


def get_pdf_pages(vol_dir: Path) -> tuple[int | None, int | None]:
    pdfs = sorted(vol_dir.glob("*.pdf"))
    if not pdfs:
        return None, None
    try:
        import pymupdf  # type: ignore
    except ImportError:
        return None, None

    main_pages = None
    sol_pages = None
    for p in pdfs:
        if "合订" in p.name or "单栏" in p.name:
            continue
        with pymupdf.open(p) as doc:
            if "习题" in p.name:
                sol_pages = len(doc)
            else:
                main_pages = len(doc)
    return main_pages, sol_pages


def short_vol_key(vol_id: str) -> str:
    return vol_id.split("-")[0]


def render_roadmap(preface_data: dict, sources_data: dict) -> str:
    vols = preface_data["volumes"]
    stats_map = {}
    parts_map = {}
    pages_map = {}

    for v in vols:
        vid = v["id"]
        vdir = REPO_ROOT / "volumes" / vid
        stats_map[vid] = sync_preface.count_volume_stats(vdir)
        parts_map[vid] = parse_parts_and_chapters(vdir)
        pages_map[vid] = get_pdf_pages(vdir)

    total_vols = len(vols)
    active_vols = sum(1 for s in stats_map.values() if s.done_ch > 0)
    total_ch = sum(s.total_ch for s in stats_map.values())
    done_ch = sum(s.done_ch for s in stats_map.values())
    todo_ch = sum(s.todo_ch for s in stats_map.values())
    total_pairs = sum(s.ex_pairs for s in stats_map.values())
    total_main_p = sum(p[0] for p in pages_map.values() if p[0] is not None)
    total_sol_p = sum(p[1] for p in pages_map.values() if p[1] is not None)

    lines = [
        "<!-- Auto-generated by shared/tools/sync_roadmap.py from main.tex, chapters, PDFs & shared/series_*.json — DO NOT EDIT MANUALLY -->",
        "",
        "# 《超级数学》全系列知识点蓝图与进度总表（ROADMAP · ADR-0001 v2）",
        "",
        "> **出版体例与架构**：采用瑞士网格双栏 XeLaTeX 排版（`6pt / \\linespread{1.08}`，见 [`docs/adr/0001-ten-volume-v2-and-compact-typography.md`](./docs/adr/0001-ten-volume-v2-and-compact-typography.md)），"
        + (
            f"十卷本核心配第零卷桥梁册，共 **{total_vols} 个分卷**，共 **{total_ch} 章、{total_pairs} 道习题与完整解答**（全系列已完稿）。"
            if todo_ch == 0
            else f"十卷本核心配第零卷桥梁册，共 **{total_vols} 个分卷**（{active_vols} 卷已有完稿正文），规划 **{total_ch} 章**（已完稿 **{done_ch} 章、{total_pairs} 道习题与完整解答**，余 **{todo_ch} 章**为 TODO 蓝图骨架）。"
        )
        + f"当前已构建分卷 PDF 合计主书 **{total_main_p} 页** + 配套《习题全解》**{total_sol_p} 页**。"
        "全书统一采用 **5 种配套语言**（Haskell / TypeScript / Lean 4 / Rust / Python）。",
        "",
        "---",
        "",
        "## 分卷总览表",
        "",
        "| 卷次 | 书名 | 编 / 章进度 | 双栏版篇幅 | 配套代码实现与形式化 | 目录 |",
        "| :---: | :--- | :---: | :---: | :--- | :--- |",
    ]

    for v in vols:
        vid = v["id"]
        st = stats_map[vid]
        n_parts = len(parts_map[vid])
        mp, sp = pages_map[vid]
        if st.done_ch == 0:
            prog = f"{n_parts} 编 {st.total_ch} 章（骨架待写）"
        elif st.todo_ch == 0:
            tag = "桥梁册，完稿" if v.get("is_bridge") else "已完稿"
            prog = f"{n_parts} 编 {st.total_ch} 章（{tag}，{st.ex_pairs} 题）"
        else:
            prog = f"{n_parts} 编 {st.done_ch}/{st.total_ch} 章（{st.ex_pairs} 题，余 {st.todo_ch} 骨架）"
        if mp is not None and sp is not None:
            pg = f"{mp} 页 + {sp} 页全解"
        elif mp is not None:
            pg = f"{mp} 页"
        else:
            pg = "待构建"
        langs = v["langs"].replace("（", " (").replace("）", ")")
        lines.append(
            f"| **{v['label']}** | 《{v['name']}》 | {prog} | {pg} | {langs} | [`volumes/{vid}/`](./volumes/{vid}/) |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 跨卷依赖与知识骨架图",
        "",
        "```mermaid",
        "flowchart TB",
    ])
    for v in vols:
        vid = v["id"]
        key = short_vol_key(vid).upper()
        st = stats_map[vid]
        if st.done_ch == 0:
            st_lbl = f"{st.total_ch} 章骨架"
        elif st.todo_ch == 0:
            st_lbl = f"{st.total_ch} 章完稿"
        else:
            st_lbl = f"{st.done_ch}/{st.total_ch} 章完稿"
        lines.append(f'  {key}["{v["label"]}《{v["name"]}》<br/>{st_lbl}"]')

    for edge in sources_data.get("mermaid_edges", []):
        src = edge["from"].upper()
        dst = edge["to"].upper()
        lbl = edge["label"]
        lines.append(f'  {src} -->|"{lbl}"| {dst}')
    lines.extend(["```", "", "---", ""])

    # Detailed part & chapter breakdown per volume
    for v in vols:
        vid = v["id"]
        st = stats_map[vid]
        parts = parts_map[vid]
        mp, sp = pages_map[vid]
        pg_note = f"{mp} 页 + {sp} 页全解 · " if (mp is not None and sp is not None) else ""
        if st.done_ch == 0:
            status = "骨架待写"
        elif st.todo_ch == 0:
            status = "桥梁册完稿" if v.get("is_bridge") else "已完稿"
        else:
            status = f"完稿 {st.done_ch}/{st.total_ch} 章"

        lines.append(f"## {v['label']}：《{v['name']}》（{status} · {pg_note}{len(parts)} 编 {st.total_ch} 章）")
        lines.append("")
        lines.append(f"> 配套代码：**{v['langs']}** · 入口：[`volumes/{vid}/README.md`](./volumes/{vid}/README.md) · 原典：[`volumes/{vid}/sources/MANIFEST.md`](./volumes/{vid}/sources/MANIFEST.md)")
        lines.append("")
        for p_title, chs in parts:
            part_done = sum(1 for c in chs if c["done"])
            if part_done == len(chs):
                p_badge = ""
            elif part_done == 0:
                p_badge = "（骨架待写）"
            else:
                p_badge = f"（已完稿 {part_done}/{len(chs)}）"
            lines.append(f"- **{p_title}**{p_badge}")
            for c in chs:
                if c["done"]:
                    ex_note = f"（{c['n_ex']} 题）" if c["n_ex"] else ""
                    md_path = REPO_ROOT / "volumes" / vid / "markdown" / f"{c['stem'].replace('_', '-')}.md"
                    if md_path.exists():
                        rel = f"./volumes/{vid}/markdown/{md_path.name}"
                        ch_label = f"[第 {c['num']} 章 {c['title']}]({rel})"
                    else:
                        ch_label = f"第 {c['num']} 章 {c['title']}"
                    lines.append(f"  - {ch_label}{ex_note}")
                else:
                    lines.append(f"  - 第 {c['num']} 章 {c['title']}（TODO 骨架）")
        lines.append("")

    return "\n".join(lines).rstrip() + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate ROADMAP.md from live repo state")
    parser.add_argument("--check", action="store_true", help="Exit 1 if ROADMAP.md is out of date")
    args = parser.parse_args()

    preface_data = json.loads(PREFACE_DATA.read_text(encoding="utf-8"))
    sources_data = json.loads(SOURCES_DATA.read_text(encoding="utf-8"))
    rendered = render_roadmap(preface_data, sources_data)

    if args.check:
        current = ROADMAP_OUT.read_text(encoding="utf-8") if ROADMAP_OUT.exists() else ""
        if current != rendered:
            print("[STALE] Out of sync: ROADMAP.md", file=sys.stderr)
            return 1
        print("[OK] ROADMAP.md is in sync.")
        return 0

    changed = sync_preface.write_if_changed(ROADMAP_OUT, rendered)
    print(f"Wrote: ROADMAP.md={'updated' if changed else 'unchanged'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
