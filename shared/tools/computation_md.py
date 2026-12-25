#!/usr/bin/env python3
r"""computation_md.py — 将第五、六卷 LaTeX 源码高质量转换为语义化 Markdown 电子书。

兼容既有简版章稿与卷二～卷四同规格深度章稿，特性包括：
  1. 动态解析 main.tex 中的 \partpage 与章节输入顺序，无硬编码章表。
  2. 两遍扫描：完整建立 \label -> 中文编号映射，解析 \ref/\eqref/\cref 与习题编号。
  3. 宏自动展开：加载 shared/latex/macros-common.tex 与本卷 preamble.tex 的无参宏（仅在数学环境内展开）。
  4. 完整环境转换：definition/theorem/proposition/lemma/corollary/example/remark/proof/solution，
     intuition/pitfall/masterbox/codemirror，itemize/enumerate/exercises（支持嵌套），
     tabular/tabularx/booktabs，tikzcd -> Mermaid，瑞士网格前言与英中索引。
  5. 代码块还原：支持 rust/python/haskell/typescript/lean/verbatim，还原 texcl=true 注释转义。
  6. 严格静态校验：拒绝任何残留 LaTeX 结构命令或未还原占位符。
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
COMMON_MACROS_PATH = REPO_ROOT / "shared" / "latex" / "macros-common.tex"

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from render_tikz_svgs import markdown_svg_link, render_diagrams_to_svg, replace_tikz_blocks

ENV_CN_NAMES = {
    "definition": "定义",
    "theorem": "定理",
    "proposition": "命题",
    "lemma": "引理",
    "corollary": "推论",
    "example": "例",
    "remark": "注",
}


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8-sig")


def load_math_macros(volume: Path) -> List[Tuple[str, str]]:
    """解析共享宏与本卷 preamble 中的无参 \\newcommand，按名称长度降序排列。"""
    table: Dict[str, str] = {}
    pat = re.compile(r"^\\(?:re)?newcommand\{\\([A-Za-z]+)\}\{(.*)\}\s*$")
    for macro_file in (COMMON_MACROS_PATH, volume / "latex" / "preamble.tex"):
        if not macro_file.exists():
            continue
        for ln in read(macro_file).splitlines():
            m = pat.match(ln.strip())
            if not m or "#" in m.group(2):
                continue
            body = m.group(2).replace("\\'e", "é")
            table[m.group(1)] = body
    items = sorted(table.items(), key=lambda kv: -len(kv[0]))
    return [(r"\\" + name + r"(?![A-Za-z])", body.replace("\\", "\\\\")) for name, body in items]


def read_balanced_braces(text: str, pos: int) -> Tuple[str, int]:
    if pos >= len(text) or text[pos] != "{":
        return "", pos
    depth = 0
    start = pos + 1
    i = pos
    while i < len(text):
        ch = text[i]
        if ch == "\\" and i + 1 < len(text):
            i += 2
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return text[start:i], i + 1
        i += 1
    return text[start:], len(text)


def replace_cmd_1arg(text: str, cmd: str, fn) -> str:
    out: List[str] = []
    i = 0
    needle = f"\\{cmd}{{"
    n = len(text)
    while i < n:
        idx = text.find(needle, i)
        if idx == -1:
            out.append(text[i:])
            break
        out.append(text[i:idx])
        arg, end_pos = read_balanced_braces(text, idx + len(cmd) + 1)
        out.append(fn(arg))
        i = end_pos
    return "".join(out)


def split_top_level(text: str, sep: str) -> List[str]:
    parts: List[str] = []
    buf: List[str] = []
    depth_brace = 0
    depth_bracket = 0
    in_quotes = False
    i = 0
    n = len(text)
    sep_len = len(sep)
    while i < n:
        ch = text[i]
        if ch == '"' and (i == 0 or text[i - 1] != "\\"):
            in_quotes = not in_quotes
        if not in_quotes:
            if ch == "{":
                depth_brace += 1
            elif ch == "}":
                depth_brace = max(0, depth_brace - 1)
            elif ch == "[":
                depth_bracket += 1
            elif ch == "]":
                depth_bracket = max(0, depth_bracket - 1)
            elif depth_brace == 0 and depth_bracket == 0 and text[i : i + sep_len] == sep:
                parts.append("".join(buf))
                buf = []
                i += sep_len
                continue
        buf.append(ch)
        i += 1
    parts.append("".join(buf))
    return parts


def expand_math_macros(
    expr: str,
    math_macros: List[Tuple[str, str]],
    labels: Dict[str, str] | None = None,
) -> str:
    expr = re.sub(r"\\cat\{([^{}]+)\}", r"\\mathcal{\1}", expr)
    expr = re.sub(r"\\(?:bm|symbf)\{([^{}]+)\}", r"\\mathbf{\1}", expr)
    expr = expr.replace(r"\allowbreak", "").replace(r"\qedhere", "")
    expr = re.sub(r"\\term\{([^{}]*)\}", r"\1", expr)
    if labels:
        def repl_math_ref(m: re.Match) -> str:
            key = m.group(1)
            val = labels.get(key, key)
            return re.sub(r"^(?:定义|定理|命题|引理|推论|例|注|表|图|习题)\s*", "", val)

        expr = re.sub(r"\\[Cc]?ref\{([^{}]+)\}", repl_math_ref, expr)
        expr = re.sub(r"\\eqref\{([^{}]+)\}", lambda m: f"({repl_math_ref(m)})", expr)
    for pat, rep in math_macros:
        expr = re.sub(pat, rep, expr)
    expr = expr.replace(r"\begin{psmallmatrix}", r"\left(\begin{smallmatrix}").replace(
        r"\end{psmallmatrix}", r"\end{smallmatrix}\right)"
    )
    expr = expr.replace(r"\begin{bsmallmatrix}", r"\left[\begin{smallmatrix}").replace(
        r"\end{bsmallmatrix}", r"\end{smallmatrix}\right]"
    )
    expr = expr.replace(r"\llbracket", r"[\![").replace(r"\rrbracket", r"]\!]")
    return expr


def math_to_mermaid_label(raw: str, math_macros: List[Tuple[str, str]]) -> str:
    s = expand_math_macros(raw.strip(), math_macros).strip("$").strip()
    replacements = [
        (r"\\mathbf\{([^{}]+)\}", r"\1"),
        (r"\\mathcal\{([^{}]+)\}", r"\1"),
        (r"\\mathrm\{([^{}]+)\}", r"\1"),
        (r"\\mathsf\{([^{}]+)\}", r"\1"),
        (r"\\operatorname\*?\{([^{}]+)\}", r"\1"),
        (r"\\mathbb\{([^{}]+)\}", r"\1"),
        (r"\\text\{([^{}]+)\}", r"\1"),
        (r"\\times", "×"),
        (r"\\otimes", "⊗"),
        (r"\\oplus", "⊕"),
        (r"\\circ", "∘"),
        (r"\\cong", "≅"),
        (r"\\simeq", "≃"),
        (r"\\dashv", "⊣"),
        (r"\\forall", "∀"),
        (r"\\exists", "∃"),
        (r"\\to", "→"),
        (r"\\mapsto", "↦"),
        (r"\\Rightarrow", "⇒"),
        (r"\\Leftrightarrow", "⇔"),
        (r"\\alpha", "α"),
        (r"\\beta", "β"),
        (r"\\gamma", "γ"),
        (r"\\delta", "δ"),
        (r"\\varepsilon", "ε"),
        (r"\\epsilon", "ε"),
        (r"\\lambda", "λ"),
        (r"\\mu", "μ"),
        (r"\\pi", "π"),
        (r"\\sigma", "σ"),
        (r"\\phi", "φ"),
        (r"\\varphi", "φ"),
        (r"\\psi", "ψ"),
        (r"\\omega", "ω"),
        (r"\\Omega", "Ω"),
        (r"\\Delta", "Δ"),
        (r"\\Sigma", "Σ"),
        (r"\\Gamma", "Γ"),
        (r"\\Lambda", "Λ"),
        (r"\\infty", "∞"),
        (r"\\le", "≤"),
        (r"\\ge", "≥"),
        (r"\\neq", "≠"),
        (r"\\cdot", "·"),
        (r"\\;", " "),
        (r"\\,", " "),
        (r"\\ ", " "),
    ]
    for pat, rep in replacements:
        s = re.sub(pat, rep, s)
    for _ in range(2):
        s = re.sub(r"\{([^{}]+)\}", r"\1", s)
    return s.replace('"', "'").replace("\n", " ").strip()


def convert_tikzcd_to_mermaid(body: str, math_macros: List[Tuple[str, str]]) -> str:
    body = body.strip()
    if body.startswith("["):
        depth = 0
        for idx, ch in enumerate(body):
            if ch == "[":
                depth += 1
            elif ch == "]":
                depth -= 1
                if depth == 0:
                    body = body[idx + 1 :].strip()
                    break

    body = re.sub(r"\\\\\s*\[[^\]]*\]", r"\\\\", body)
    raw_rows = split_top_level(body, r"\\")

    nodes: Dict[Tuple[int, int], str] = {}
    edges: List[Tuple[Tuple[int, int], Tuple[int, int], str, str]] = []
    ar_pattern = re.compile(r"\\(?:arrow|ar)\s*\[([^\]]*)\]")

    for r_idx, raw_row in enumerate(raw_rows):
        if not raw_row.strip():
            continue
        cells = split_top_level(raw_row, "&")
        for c_idx, cell in enumerate(cells):
            arrows = list(ar_pattern.finditer(cell))
            node_text = ar_pattern.sub("", cell).strip()
            if node_text:
                nodes[(r_idx, c_idx)] = math_to_mermaid_label(node_text, math_macros)
            for m in arrows:
                opts = [o.strip() for o in split_top_level(m.group(1), ",") if o.strip()]
                if not opts:
                    continue
                dr, dc = 0, 0
                direction = ""
                style = "-->"
                label = ""
                for o in opts:
                    if re.fullmatch(r"[lrud]+", o):
                        direction = o
                        dr = o.count("d") - o.count("u")
                        dc = o.count("r") - o.count("l")
                    elif o in ("dashed", "dotted"):
                        style = "-.->"
                    elif o.startswith("Rightarrow"):
                        style = "==>"
                    elif o in ("equal", "equals", "no head"):
                        style = "---"
                    elif '"' in o:
                        qm = re.search(r'"([^"]*)"', o)
                        if qm:
                            lbl = math_to_mermaid_label(qm.group(1), math_macros)
                            label = f"{label} {lbl}".strip() if label else lbl
                if direction:
                    edges.append(((r_idx, c_idx), (r_idx + dr, c_idx + dc), style, label))

    if not nodes:
        return ""

    lines = ["```mermaid", "flowchart LR"]
    for src, dst, _, _ in edges:
        nodes.setdefault(src, "·")
        nodes.setdefault(dst, "·")
    for (r, c), lbl in sorted(nodes.items()):
        lines.append(f'    n{r}_{c}["{lbl or "·"}"]')
    for (sr, sc), (tr, tc), style, lbl in edges:
        s_id, t_id = f"n{sr}_{sc}", f"n{tr}_{tc}"
        if lbl:
            lines.append(f'    {s_id} {style}|"{lbl}"| {t_id}')
        else:
            lines.append(f"    {s_id} {style} {t_id}")
    lines.append("```")
    return "\n".join(lines)


def clean_texcl_comments(code: str, lang: str) -> str:
    marker = "#" if lang == "python" else ("--" if lang in ("haskell", "lean") else "//")
    out_lines = []
    for ln in code.splitlines():
        if marker in ln:
            idx = ln.find(marker)
            before, after = ln[:idx], ln[idx:]
            if before.count('"') % 2 == 0 and before.count("'") % 2 == 0:
                after = (
                    after.replace(r"\_", "_")
                    .replace(r"\%", "%")
                    .replace(r"\&", "&")
                    .replace(r"\#", "#")
                    .replace(r"\^{}", "^")
                )
                ln = before + after
        out_lines.append(ln)
    return "\n".join(out_lines)


def blockquote_lines(text: str, header: str) -> str:
    lines = text.strip().splitlines()
    out = [f"> {header}"]
    for ln in lines:
        out.append(">" if ln.strip() == "" else f"> {ln}")
    return "\n".join(out)


def parse_main_structure(volume: Path):
    """解析 main.tex，返回 (entries, part_map)：
    entries = [(stem, kind, ch_num, part_title_before), ...]
      kind in ('preface', 'chapter', 'appendix', 'index')
    """
    main_tex = read(volume / "latex" / "main.tex")
    entries = []
    pending_part = None
    ch_num = 0
    app_idx = 0
    for line in main_tex.splitlines():
        stripped = line.strip()
        if stripped.startswith("%"):
            continue
        if m := re.match(r"\\partpage\{([^}]+)\}", stripped):
            pending_part = m.group(1)
            continue
        if not (m := re.match(r"(?:\\IfFileExists\{[^}]*\}\{)?\\input\{chapters/([^}]+)\}", stripped)):
            continue
        stem = m.group(1).removesuffix(".tex")
        if stem.startswith("00"):
            entries.append((stem, "preface", None, pending_part))
            pending_part = None
        elif stem.startswith("app_d"):
            entries.append((stem, "index", None, pending_part))
            pending_part = None
        elif stem.startswith("app_"):
            app_letter = chr(ord("A") + app_idx)
            app_idx += 1
            entries.append((stem, "appendix", app_letter, pending_part))
            pending_part = None
        else:
            ch_num += 1
            if int(stem[:2]) != ch_num:
                raise ValueError(f"Chapter out of order: {stem} (expected {ch_num:02d})")
            entries.append((stem, "chapter", ch_num, pending_part))
            pending_part = None
    return entries, ch_num


LABEL_KEY_ENV_PREFIXES = (
    ("def:", "定义"),
    ("thm:", "定理"),
    ("prop:", "命题"),
    ("lem:", "引理"),
    ("cor:", "推论"),
    ("ex:", "例"),
    ("rem:", "注"),
)
EQ_NUM_RE = re.compile(r"^(?:[A-Za-z]+|\d+)\.\d+$")


def _is_eq_num(val: str) -> bool:
    return bool(EQ_NUM_RE.fullmatch(val.strip()))


def _clean_aux_num(raw_num: str) -> str:
    s = raw_num.strip()
    while True:
        prev = s
        s = re.sub(r"\\(?:textbf|text|mathrm|mathbf)\s*\{([^{}]*)\}", r"\1", s).strip()
        if s.startswith("{") and s.endswith("}"):
            inner, end = read_balanced_braces(s, 0)
            if end == len(s):
                s = inner.strip()
        if s == prev:
            break
    return re.sub(r"\s+", " ", s).strip()


def _extract_ref_num(val: str) -> str:
    m = re.search(r"(?:第\s*|附录\s*)([A-Za-z0-9]+(?:\.[0-9]+)*)\s*小?[章节]?", val)
    if m:
        return m.group(1)
    return re.sub(r"^(?:定义|定理|命题|引理|推论|例|注|表|图|习题)\s*", "", val).strip()


def _split_math_rows(body: str) -> List[str]:
    rows: List[str] = []
    buf: List[str] = []
    env_depth = 0
    i = 0
    n = len(body)
    while i < n:
        if body.startswith(r"\begin{", i):
            env_depth += 1
            buf.append(r"\begin{")
            i += 7
            continue
        if body.startswith(r"\end{", i):
            env_depth = max(0, env_depth - 1)
            buf.append(r"\end{")
            i += 5
            continue
        if env_depth == 0 and body[i : i + 2] == r"\\":
            rows.append("".join(buf))
            buf = []
            i += 2
            m_opt = re.match(r"\s*\[[^\]]*\]", body[i:])
            if m_opt:
                i += m_opt.end()
            continue
        buf.append(body[i])
        i += 1
    rows.append("".join(buf))
    return rows


def load_aux_labels(latex_dir: Path, base_labels: Dict[str, str]) -> Dict[str, str]:
    """从 main.aux / solutions.aux 解析 XeLaTeX 真值编号，精准覆盖/补全 pass-1 映射。"""
    labels = dict(base_labels)
    seen: set[str] = set()
    for aux_name in ("main.aux", "solutions.aux"):
        aux_path = latex_dir / aux_name
        if not aux_path.exists():
            continue
        txt = aux_path.read_text(encoding="utf-8", errors="replace")
        i = 0
        needle = r"\newlabel{"
        while True:
            idx = txt.find(needle, i)
            if idx == -1:
                break
            key, p1 = read_balanced_braces(txt, idx + len(needle) - 1)
            grp, p2 = read_balanced_braces(txt, p1)
            i = p2
            if not key or key in seen:
                continue
            parts: List[str] = []
            j = 0
            while j < len(grp) and len(parts) < 5:
                while j < len(grp) and grp[j].isspace():
                    j += 1
                if j < len(grp) and grp[j] == "{":
                    val, j = read_balanced_braces(grp, j)
                    parts.append(val)
                else:
                    break
            if len(parts) < 4:
                continue
            num = _clean_aux_num(parts[0])
            anchor = parts[3].strip()
            if not num or not anchor:
                continue
            if anchor.startswith("equation."):
                labels[key] = num
                seen.add(key)
            elif anchor.startswith("table."):
                labels[key] = f"表 {num}"
                seen.add(key)
            elif anchor.startswith("figure."):
                labels[key] = f"图 {num}"
                seen.add(key)
            elif anchor.startswith(("section.", "subsection.", "subsubsection.")):
                labels[key] = f"第 {num} 节"
                seen.add(key)
            elif anchor.startswith("appendix."):
                labels[key] = f"附录 {num}"
                seen.add(key)
            elif anchor.startswith("chapter."):
                labels[key] = f"附录 {num}" if re.fullmatch(r"[A-Za-z]+", num) else f"第 {num} 章"
                seen.add(key)
            elif anchor.startswith("Item.") and re.fullmatch(r"ex:ch\d+-\d+", key):
                labels[key] = num
                seen.add(key)
            elif anchor.startswith("catitem."):
                prev = labels.get(key, "")
                pm = re.match(r"^(定义|定理|命题|引理|推论|例|注)\s+", prev)
                if pm:
                    labels[key] = f"{pm.group(1)} {num}"
                else:
                    cn = next((v for p, v in LABEL_KEY_ENV_PREFIXES if key.startswith(p)), "")
                    labels[key] = f"{cn} {num}" if cn else num
                seen.add(key)
    return labels


def extract_labels_pass1(src_dir: Path, entries) -> Dict[str, str]:
    labels: Dict[str, str] = {}
    token_pat = re.compile(
        r"\\begin\{(equation|multline|align|gather)\}(.*?)\\end\{\1\}|"
        r"\\begin\{(table|figure)\*?\}(?:\[[^\]]*\])?(.*?)\\end\{\3\*?\}|"
        r"\\begin\{exercises\}(.*?)\\end\{exercises\}|"
        r"\\chapter\*?\{|\\section\*?\{|\\subsection\*?\{|"
        r"\\begin\{(definition|theorem|proposition|lemma|corollary|example|remark)\}|"
        r"\\label\{([^{}]+)\}",
        flags=re.S,
    )
    code_pat = re.compile(
        r"\\begin\{(pythoncode|rustcode|haskellcode|tscode|leancode|verbatim)\}(?:\[[^\]]*\])?.*?\\end\{\1\}",
        flags=re.S,
    )

    def scan_file(path: Path, ch_num) -> None:
        if not path.exists():
            return
        content = code_pat.sub("", read(path))
        clean = "\n".join(
            re.sub(r"(?<!\\)%.*$", "", ln)
            for ln in content.splitlines()
            if not ln.lstrip().startswith("%")
        )
        sec_cnt = 0
        sub_cnt = 0
        thm_cnt = 0
        eq_cnt = 0
        tab_cnt = 0
        fig_cnt = 0
        eq_ch = ch_num if ch_num is not None else 0
        current_ref = f"第 {ch_num} 章" if isinstance(ch_num, int) else (f"附录 {ch_num}" if ch_num else "前言")
        for m in token_pat.finditer(clean):
            tok = m.group(0)
            if m.group(1):
                env, body = m.group(1), m.group(2)
                if env in ("equation", "multline"):
                    eq_cnt += 1
                    eq_num = f"{eq_ch}.{eq_cnt}"
                    for lab in re.findall(r"\\label\{([^{}]+)\}", body):
                        labels[lab] = eq_num
                else:
                    pending: List[str] = []
                    for row in _split_math_rows(body):
                        row_labs = re.findall(r"\\label\{([^{}]+)\}", row)
                        if re.search(r"\\(?:nonumber|notag)\b", row):
                            pending.extend(row_labs)
                        else:
                            eq_cnt += 1
                            eq_num = f"{eq_ch}.{eq_cnt}"
                            for lab in pending + row_labs:
                                labels[lab] = eq_num
                            pending = []
                    if pending:
                        eq_num = f"{eq_ch}.{eq_cnt}" if eq_cnt else f"{eq_ch}.1"
                        for lab in pending:
                            labels[lab] = eq_num
            elif m.group(3):
                flt, body = m.group(3), m.group(4)
                if re.search(r"\\caption\{", body):
                    if flt == "table":
                        tab_cnt += 1
                        val = f"表 {ch_num}.{tab_cnt}" if ch_num is not None else f"表 {tab_cnt}"
                    else:
                        fig_cnt += 1
                        val = f"图 {ch_num}.{fig_cnt}" if ch_num is not None else f"图 {fig_cnt}"
                    for lab in re.findall(r"\\label\{([^{}]+)\}", body):
                        labels[lab] = val
            elif m.group(5) is not None:
                ex_body = m.group(5)
                items = [it for it in re.split(r"\\item(?:\[[^\]]*\])?", ex_body)[1:]]
                for idx, it in enumerate(items, 1):
                    for lab in re.findall(r"\\label\{([^{}]+)\}", it):
                        ex_m = re.fullmatch(r"ex:ch(\d+)-(\d+)", lab)
                        if ex_m:
                            labels[lab] = f"{ex_m.group(1)}.{ex_m.group(2)}"
                        elif ch_num is not None:
                            labels[lab] = f"{ch_num}.{idx}"
                        else:
                            labels[lab] = str(idx)
            elif tok.startswith(r"\chapter"):
                if isinstance(ch_num, int):
                    current_ref = f"第 {ch_num} 章"
                elif ch_num is not None:
                    current_ref = f"附录 {ch_num}"
                else:
                    current_ref = "前言"
            elif tok.startswith(r"\section{"):
                sec_cnt += 1
                sub_cnt = 0
                current_ref = f"第 {ch_num}.{sec_cnt} 节" if ch_num is not None else f"第 {sec_cnt} 节"
            elif tok.startswith(r"\subsection{"):
                sub_cnt += 1
                current_ref = f"第 {ch_num}.{sec_cnt}.{sub_cnt} 节" if ch_num is not None else f"第 {sec_cnt}.{sub_cnt} 节"
            elif m.group(6):
                env = m.group(6)
                thm_cnt += 1
                prefix = f"{ch_num}.{thm_cnt}" if ch_num is not None else str(thm_cnt)
                current_ref = f"{ENV_CN_NAMES[env]} {prefix}"
            elif m.group(7):
                labels[m.group(7)] = current_ref

    for stem, kind, ch_num, _ in entries:
        scan_file(src_dir / f"{stem}.tex", ch_num)
        if kind == "chapter" and isinstance(ch_num, int):
            scan_file(src_dir / f"_sol_{ch_num:02d}.tex", None)
    return load_aux_labels(src_dir.parent, labels)


def convert_inline_text(
    text: str,
    labels: Dict[str, str],
    math_macros: List[Tuple[str, str]],
) -> str:
    math_slots: List[str] = []

    def protect_display(m: re.Match) -> str:
        expanded = expand_math_macros(m.group(1), math_macros, labels)
        math_slots.append(f"$${expanded}$$")
        return f"@@MATH{len(math_slots) - 1}@@"

    def protect_inline(m: re.Match) -> str:
        expanded = expand_math_macros(m.group(1), math_macros, labels)
        math_slots.append(f"${expanded}$")
        return f"@@MATH{len(math_slots) - 1}@@"

    s = re.sub(r"\$\$(.*?)\$\$", protect_display, text, flags=re.S)
    s = s.replace(r"\$", "@@DOLLAR@@")
    s = re.sub(r"\$([^$\n]+?)\$", protect_inline, s)

    accent_map = [
        (r"\\`a", "à"), (r"\\'e", "é"), (r"\\'E", "É"), (r"\\`e", "è"),
        (r"\\^a", "â"), (r"\\^o", "ô"), (r"\\^i", "î"),
        (r'\\"o', "ö"), (r'\\"u', "ü"), (r'\\"a', "ä"),
        (r"\\v\{C\}", "Č"), (r"\\v\{c\}", "č"), (r"\\v\{S\}", "Š"), (r"\\v\{s\}", "š"),
        (r"\\c\{c\}", "ç"), (r"\\aa(?![A-Za-z])", "å"), (r"\\AA(?![A-Za-z])", "Å"),
        (r"\\l(?![A-Za-z])", "ł"), (r"\\L(?![A-Za-z])", "Ł"),
    ]
    for pat, rep in accent_map:
        s = re.sub(pat, rep, s)

    s = re.sub(r"\\label\{[^{}]+\}", "", s)
    s = re.sub(r"\\idxtarget\{[^{}]+\}", "", s)
    s = re.sub(r"\\texorpdfstring\{[^{}]*\}\{([^{}]*)\}", r"\1", s)
    s = re.sub(r"\\addcontentsline\{[^{}]+\}\{[^{}]+\}\{[^{}]+\}", "", s)
    s = re.sub(r"\\markboth\{[^{}]+\}\{[^{}]+\}", "", s)
    s = re.sub(r"\\par\b", "\n", s)
    s = re.sub(r"\\quad (?=[第读A-Z])", "　", s)
    s = re.sub(
        r"\\(clearpage|newpage|noindent|centering|small|normalsize|footnotesize|scriptsize|"
        r"bigskip|medskip|smallskip|quad|qquad|allowbreak|enskip|phantomsection|qedhere|newline)\b",
        " ",
        s,
    )
    s = re.sub(r"\\vspace\*?\{[^{}]+\}", "", s)
    s = re.sub(r"\\hspace\*?\{[^{}]+\}", " ", s)

    s = s.replace(r"\easy{}", "**[基础]** ").replace(r"\easy", "**[基础]** ")
    s = s.replace(r"\med{}", "**[进阶]** ").replace(r"\med", "**[进阶]** ")
    s = s.replace(r"\hard{}", "**[挑战]** ").replace(r"\hard", "**[挑战]** ")
    s = s.replace(r"\codeex{}", "**[编程]** ").replace(r"\codeex", "**[编程]** ")
    s = s.replace(r"\LaTeX{}", "LaTeX").replace(r"\LaTeX", "LaTeX")

    def repl_cn_range_ref(m: re.Match) -> str:
        a = _extract_ref_num(labels.get(m.group(1), m.group(1)))
        b = _extract_ref_num(labels.get(m.group(2), m.group(2)))
        return f"第 {a}–{b} {m.group(3)}"

    s = re.sub(
        r"第[~ ]*\\[Cc]?ref\{([^{}]+)\}[~ ]*(?:--+|–|—|-)[~ ]*\\[Cc]?ref\{([^{}]+)\}[~ ]*(小?[章节])",
        repl_cn_range_ref,
        s,
    )

    def repl_cn_sec_ref(m: re.Match) -> str:
        val = labels.get(m.group(1), m.group(1))
        unit = m.group(2)
        if val.startswith("第 "):
            return f"第 {_extract_ref_num(val)} {unit}"
        return val

    s = re.sub(r"第[~ ]*\\[Cc]?ref\{([^{}]+)\}[~ ]*(小?[章节])", repl_cn_sec_ref, s)

    def repl_ref(m: re.Match) -> str:
        prefix = m.group(1) or ""
        key = m.group(2)
        val = labels.get(key, key)
        if prefix and val.startswith(prefix):
            return val
        return f"{prefix} {val}" if prefix else val

    s = re.sub(r"(定义|定理|命题|引理|推论|例|注|表|图|习题|附录)?[~ ]*\\[Cc]?ref\{([^{}]+)\}", repl_ref, s)
    s = re.sub(
        r"\\eqref\{([^{}]+)\}",
        lambda m: f"({_extract_ref_num(labels.get(m.group(1), m.group(1)))})",
        s,
    )

    for _ in range(3):
        s = replace_cmd_1arg(s, "textbf", lambda a: f"**{a}**")
        s = replace_cmd_1arg(s, "term", lambda a: f"**{a}**")
        s = replace_cmd_1arg(s, "emph", lambda a: f"*{a}*")
        s = replace_cmd_1arg(s, "textit", lambda a: f"*{a}*")
        s = replace_cmd_1arg(s, "textsc", lambda a: a)
        s = replace_cmd_1arg(s, "texttt", lambda a: f"`{a}`")
        s = replace_cmd_1arg(s, "code", lambda a: f"`{a}`")
        s = replace_cmd_1arg(s, "url", lambda a: f"<{a}>")
        s = replace_cmd_1arg(s, "footnote", lambda a: f"（注：{a}）")

    s = re.sub(r"\\href\{([^{}]+)\}\{([^{}]+)\}", r"[\2](\1)", s)
    s = s.replace("---", "——").replace("--", "–")
    s = s.replace("~", " ")
    s = s.replace(r"\%", "%").replace(r"\&", "&").replace(r"\_", "_").replace(r"\#", "#")
    s = s.replace(r"\{", "{").replace(r"\}", "}")
    s = s.replace("``", "“").replace("''", "”")
    s = s.replace("@@DOLLAR@@", r"\$")

    for idx, val in enumerate(math_slots):
        s = s.replace(f"@@MATH{idx}@@", val)
    return s


def convert_tabular_to_md(
    body: str,
    labels: Dict[str, str],
    math_macros: List[Tuple[str, str]],
) -> str:
    s = body.strip()
    if s.startswith("{"):
        _, pos = read_balanced_braces(s, 0)
        s = s[pos:].strip()
        if s.startswith("{"):
            _, pos2 = read_balanced_braces(s, 0)
            s = s[pos2:].strip()

    s = re.sub(r"\\(toprule|midrule|bottomrule|hline|centering|small|footnotesize)\b", "", s)
    raw_rows = [r.strip() for r in split_top_level(s, r"\\") if r.strip()]
    if not raw_rows:
        return ""

    md_rows: List[List[str]] = []
    for row in raw_rows:
        cells = [
            re.sub(
                r"\s+",
                " ",
                convert_inline_text(c.strip().replace("\n", " "), labels, math_macros),
            )
            .strip()
            .replace("|", r"\|")
            for c in split_top_level(row, "&")
        ]
        md_rows.append(cells)

    ncols = max(len(r) for r in md_rows)
    header = md_rows[0] + [""] * (ncols - len(md_rows[0]))
    out = [
        "| " + " | ".join(header) + " |",
        "| " + " | ".join(["---"] * ncols) + " |",
    ]
    for row in md_rows[1:]:
        padded = row + [""] * (ncols - len(row))
        out.append("| " + " | ".join(padded) + " |")
    return "\n".join(out)


def convert_tex(
    raw: str,
    ch_num,
    labels: Dict[str, str],
    math_macros: List[Tuple[str, str]],
    *,
    kind: str = "chapter",
    collected_tikz: Dict[str, str] | None = None,
) -> str:
    # 1. 抽离全部代码块
    md_diagram_slots: List[str] = []
    code_slots: List[str] = []

    def stash_code(lang: str):
        def _inner(m: re.Match) -> str:
            code = clean_texcl_comments(m.group(1).strip("\n"), lang)
            code_slots.append(f"```{lang}\n{code}\n```")
            return f"\n@@CODE{len(code_slots) - 1}@@\n"

        return _inner

    for env_name, lang in (
        ("pythoncode", "python"),
        ("rustcode", "rust"),
        ("haskellcode", "haskell"),
        ("tscode", "typescript"),
        ("leancode", "lean"),
        ("verbatim", "text"),
    ):
        raw = re.sub(
            rf"\\begin\{{{env_name}\}}(?:\[[^\]]*\])?(.*?)\\end\{{{env_name}\}}",
            stash_code(lang),
            raw,
            flags=re.S,
        )

    # 2. 去注释并提前抽离原始 TikZ / tikzcd（保留完整配色与排版宏，编译为矢量 SVG）
    cleaned_lines = []
    for ln in raw.splitlines():
        if ln.lstrip().startswith("%"):
            continue
        cleaned_lines.append(re.sub(r"(?<!\\)%.*$", "", ln))
    text = "\n".join(cleaned_lines)

    text = re.sub(r"\\begin\{adjustbox\}\{[^{}]*\}", "", text)
    text = text.replace(r"\end{adjustbox}", "")

    diagram_slots: List[str] = []

    def stash_tikz(fid: str, norm: str) -> str:
        if collected_tikz is not None:
            collected_tikz.setdefault(fid, norm)
        diagram_slots.append(markdown_svg_link(fid))
        return f"\n@@DIAG{len(diagram_slots) - 1}@@\n"

    text = replace_tikz_blocks(text, stash_tikz, labels=labels)

    # 3. 保护带花括号的可选参数（如 \begin{theorem}[{... [x] ...}]）
    def protect_braced_optarg(src: str) -> str:
        out, i = [], 0
        pat = re.compile(r"\\begin\{[A-Za-z*]+\}\[\{")
        while True:
            m = pat.search(src, i)
            if not m:
                out.append(src[i:])
                return "".join(out)
            inner, end = read_balanced_braces(src, m.end() - 1)
            if end < len(src) and src[end] == "]":
                out.append(
                    src[i : m.end() - 2]
                    + "["
                    + inner.replace("[", "@@LB@@").replace("]", "@@RB@@")
                    + "]"
                )
                i = end + 1
            else:
                out.append(src[i : m.end()])
                i = m.end()

    text = protect_braced_optarg(text)

    # 4. 清理瑞士网格前言与版式修饰命令
    text = re.sub(r"\\noindent\{\\color\{[^{}]+\}\\rule\{[^{}]+\}\{[^{}]+\}\}\\par", "", text)
    if kind == "preface":
        text = re.sub(
            r"\\noindent\{\\heiti\\fontsize\{[^{}]+\}\{[^{}]+\}\\selectfont\\bfseries\\color\{[^{}]+\}\s*前\\kern[^{}]*言\}.*?\\par",
            "",
            text,
            flags=re.S,
        )
        text = re.sub(
            r"\\noindent\{\\normalsize\\bfseries\\color\{[^{}]+\}\s*([^{}]+)\}\\par",
            r"\n### \1\n",
            text,
        )

    text = re.sub(r"\\begin\{adjustbox\}\{[^{}]*\}", "", text)
    text = text.replace(r"\end{adjustbox}", "")
    text = re.sub(r"\\begin\{center\}", "", text)
    text = text.replace(r"\end{center}", "")
    text = re.sub(r"(?m)^[ \t]*(?:\\ifnum\\catcompact=[01]\b|\\fi\b)[ \t]*\n?", "", text)
    text = re.sub(r"(?m)^[ \t]*\\begin\{multicols\}\{[^{}]*\}(?:\[[^\]]*\])?[ \t]*\n?", "", text)
    text = re.sub(r"(?m)^[ \t]*\\end\{multicols\}[ \t]*\n?", "", text)
    text = re.sub(r"\\begingroup|\\endgroup|\\raggedright|\\columnbreak|\\hfill", "", text)
    text = re.sub(r"\\begin\{tcolorbox\}(?:\[[^\]]*\])?\s*(?:\\noindent\s*)?", "\n> ", text)
    text = re.sub(r"\s*\\end\{tcolorbox\}", "\n", text)
    text = re.sub(r"\\rule\{[^{}]+\}\{[^{}]+\}", "", text)
    text = re.sub(r"\\color\{[^{}]+\}", "", text)
    text = re.sub(r"\\fontsize\{[^{}]+\}\{[^{}]+\}\\selectfont", "", text)
    text = re.sub(r"\\kern[0-9.]+(?:em|pt|ex)", "", text)
    text = re.sub(r"\\(?:heiti|songti|kaishu|sffamily|bfseries)\b", "", text)

    # 5. 索引宏处理
    text = re.sub(
        r"\\providecommand\{\\catindex(?:head|item)\}.*?(?=\\setlength|\\begin\{multicols\}|\\catindexhead|\Z)",
        "",
        text,
        flags=re.S,
    )
    text = re.sub(r"\\setlength\{[^{}]+\}\{[^{}]+\}", "", text)
    text = re.sub(r"\\catindexhead\{([^{}]+)\}", r"\n## \1\n", text)

    def replace_catindexitem(src: str) -> str:
        out = []
        i = 0
        pat = re.compile(r"\\catindexitem(?:\[[^\]]*\])?\{")
        while i < len(src):
            m = pat.search(src, i)
            if not m:
                out.append(src[i:])
                break
            out.append(src[i : m.start()])
            en, p1 = read_balanced_braces(src, m.end() - 1)
            while p1 < len(src) and src[p1].isspace():
                p1 += 1
            cn, p2 = read_balanced_braces(src, p1)
            out.append(f"- **{en}** — {cn}")
            i = p2
        return "".join(out)

    text = replace_catindexitem(text)

    # 6. 清理剩余 center 包装器（TikZ / tikzcd 已在步骤 2 转为 SVG 槽位）
    text = re.sub(r"\\(?:begin|end)\{center\}", "\n", text)

    # 7. \texorpdfstring 展开（保留数学形式）
    def strip_texorpdfstring(src: str) -> str:
        out, i, needle = [], 0, r"\texorpdfstring{"
        while i < len(src):
            idx = src.find(needle, i)
            if idx == -1:
                out.append(src[i:])
                break
            out.append(src[i:idx])
            a, p1 = read_balanced_braces(src, idx + len(needle) - 1)
            _, p2 = read_balanced_braces(src, p1)
            out.append(a)
            i = p2
        return "".join(out)

    text = strip_texorpdfstring(text)

    # 8. 块级数学环境（自动注入 KaTeX 兼容 \tag{X.Y}）
    def repl_align(m: re.Match) -> str:
        env, star, body = m.group(1), m.group(2), m.group(3).strip()
        eq_labs = [
            (k, labels[k])
            for k in re.findall(r"\\label\{([^{}]+)\}", body)
            if _is_eq_num(labels.get(k, ""))
        ]
        inner_env = "aligned" if env == "align" else "gathered"
        if not star and len(eq_labs) >= 2 and r"\tag" not in body:
            tagged = re.sub(
                r"\\label\{([^{}]+)\}",
                lambda lm: f"\\tag{{{labels[lm.group(1)]}}}" if _is_eq_num(labels.get(lm.group(1), "")) else "",
                body,
            )
            inner = expand_math_macros(tagged, math_macros, labels)
            return f"\n$$\n\\begin{{{env}*}}\n{inner}\n\\end{{{env}*}}\n$$\n"
        tag_suffix = f" \\tag{{{eq_labs[0][1]}}}" if (not star and len(eq_labs) == 1 and r"\tag" not in body) else ""
        cleaned = re.sub(r"\\label\{[^{}]+\}|\\(?:nonumber|notag)\b", "", body).strip()
        inner = expand_math_macros(cleaned, math_macros, labels)
        return f"\n$$\n\\begin{{{inner_env}}}\n{inner}\n\\end{{{inner_env}}}{tag_suffix}\n$$\n"

    text = re.sub(r"\\begin\{(align|gather)(\*?)\}(.*?)\\end\{\1\2\}", repl_align, text, flags=re.S)

    def repl_multline(m: re.Match) -> str:
        star, body = m.group(1), m.group(2).strip()
        eq_labs = [
            labels[k]
            for k in re.findall(r"\\label\{([^{}]+)\}", body)
            if _is_eq_num(labels.get(k, ""))
        ]
        tag_suffix = f" \\tag{{{eq_labs[0]}}}" if (not star and eq_labs and r"\tag" not in body) else ""
        cleaned = re.sub(r"\\label\{[^{}]+\}|\\(?:nonumber|notag)\b", "", body).strip()
        inner = expand_math_macros(cleaned, math_macros, labels)
        return f"\n$$\n\\begin{{gathered}}\n{inner}\n\\end{{gathered}}{tag_suffix}\n$$\n"

    text = re.sub(r"\\begin\{multline(\*?)\}(.*?)\\end\{multline\1\}", repl_multline, text, flags=re.S)

    def repl_eq(m: re.Match) -> str:
        star, body = m.group(1), m.group(2).strip()
        eq_labs = [
            labels[k]
            for k in re.findall(r"\\label\{([^{}]+)\}", body)
            if _is_eq_num(labels.get(k, ""))
        ]
        tag_suffix = f" \\tag{{{eq_labs[0]}}}" if (not star and eq_labs and r"\tag" not in body) else ""
        cleaned = re.sub(r"\\label\{[^{}]+\}|\\(?:nonumber|notag)\b", "", body).strip()
        inner = expand_math_macros(cleaned, math_macros, labels)
        return f"\n$$\n{inner}{tag_suffix}\n$$\n"

    text = re.sub(r"\\begin\{equation(\*?)\}(.*?)\\end\{equation\1\}", repl_eq, text, flags=re.S)

    def repl_display(m: re.Match) -> str:
        inner = expand_math_macros(m.group(1).strip(), math_macros, labels)
        return f"\n$$\n{inner}\n$$\n"

    text = re.sub(r"(?<!\\)\\\[(.*?)(?<!\\)\\\]", repl_display, text, flags=re.S)

    # 9. 表格（自动按章或 .aux 编号表题，支持嵌套花括号）
    table_slots: List[str] = []
    tab_cnt = 0

    def replace_caption_balanced(src: str, tbl_prefix: str) -> str:
        out_c: List[str] = []
        ci = 0
        cpat = re.compile(r"\\caption(\*?)\{")
        while ci < len(src):
            cm = cpat.search(src, ci)
            if not cm:
                out_c.append(src[ci:])
                break
            out_c.append(src[ci : cm.start()])
            arg, end_pos = read_balanced_braces(src, cm.end() - 1)
            cap_md = convert_inline_text(arg, labels, math_macros)
            prefix_use = "表" if cm.group(1) == "*" else tbl_prefix
            out_c.append(f"\n**{prefix_use}：{cap_md}**\n")
            ci = end_pos
        return "".join(out_c)

    def repl_table_block(m: re.Match) -> str:
        nonlocal tab_cnt
        body = m.group(1)
        if re.search(r"\\caption\{", body):
            tab_cnt += 1
            aux_tbl = next(
                (labels[lab] for lab in re.findall(r"\\label\{([^{}]+)\}", body) if labels.get(lab, "").startswith("表 ")),
                None,
            )
            tbl_prefix = aux_tbl or (f"表 {ch_num}.{tab_cnt}" if ch_num is not None else "表")
            body = replace_caption_balanced(body, tbl_prefix)
        return re.sub(r"\\label\{[^{}]+\}", "", body)

    def stash_table(m: re.Match) -> str:
        table_slots.append(convert_tabular_to_md(m.group(1), labels, math_macros))
        return f"\n@@TBL{len(table_slots) - 1}@@\n"

    text = re.sub(r"\\begin\{table\*?\}(?:\[[^\]]*\])?(.*?)\\end\{table\*?\}", repl_table_block, text, flags=re.S)
    text = replace_caption_balanced(text, "表")
    text = re.sub(r"\\begin\{tabularx?\}(.*?)\\end\{tabularx?\}", stash_table, text, flags=re.S)

    # 10. 标题单遍处理
    sec_cnt = 0
    sub_cnt = 0
    saw_chapter_heading = False

    def handle_chapter(starred: bool, raw_title: str) -> str:
        nonlocal saw_chapter_heading
        saw_chapter_heading = True
        title = convert_inline_text(raw_title, labels, math_macros).strip()
        if starred:
            return f"# {title}\n"
        if isinstance(ch_num, int):
            return f"# 第 {ch_num} 章 {title}\n"
        if ch_num is not None:
            return f"# 附录 {ch_num} {title}\n"
        return f"# {title}\n"

    def handle_section(starred: bool, raw_title: str) -> str:
        nonlocal sec_cnt, sub_cnt
        title = convert_inline_text(raw_title, labels, math_macros).strip()
        if starred:
            return f"\n## {title}\n"
        sec_cnt += 1
        sub_cnt = 0
        prefix = f"{ch_num}.{sec_cnt} " if isinstance(ch_num, int) else ""
        return f"\n## {prefix}{title}\n"

    def handle_subsection(starred: bool, raw_title: str) -> str:
        nonlocal sub_cnt
        title = convert_inline_text(raw_title, labels, math_macros).strip()
        if starred:
            return f"\n### {title}\n"
        sub_cnt += 1
        prefix = f"{ch_num}.{sec_cnt}.{sub_cnt} " if isinstance(ch_num, int) else ""
        return f"\n### {prefix}{title}\n"

    heading_handlers = {
        "chapter": handle_chapter,
        "section": handle_section,
        "subsection": handle_subsection,
        "subsubsection": lambda _s, t: f"\n#### {convert_inline_text(t, labels, math_macros).strip()}\n",
    }
    out_parts, pos = [], 0
    head_pat = re.compile(r"\\(chapter|section|subsection|subsubsection)(\*?)\{")
    while True:
        m = head_pat.search(text, pos)
        if not m:
            out_parts.append(text[pos:])
            break
        out_parts.append(text[pos : m.start()])
        arg, end_pos = read_balanced_braces(text, m.end() - 1)
        out_parts.append(heading_handlers[m.group(1)](m.group(2) == "*", arg))
        pos = end_pos
    text = "".join(out_parts)

    # 11. 列表与习题环境
    def convert_list(m: re.Match) -> str:
        list_kind, body = m.group(1), m.group(2)
        items = [it.strip() for it in re.split(r"\\item(?:\[[^\]]*\])?\s*", body) if it.strip()]
        out = []
        if list_kind == "exercises":
            out.append("\n## 本章习题\n")
            for idx, it in enumerate(items, 1):
                prefix = f"**{ch_num}.{idx}** " if isinstance(ch_num, int) else f"{idx}. "
                it = re.sub(
                    r"(?m)^(\d+)\. (?!\*\*\[)",
                    lambda sm: "   (" + chr(96 + int(sm[1])) + ") " if int(sm[1]) <= 26 else sm[0],
                    it,
                )
                out.append(f"{idx}. {prefix}{it}")
        elif list_kind == "enumerate":
            for idx, it in enumerate(items, 1):
                out.append(f"{idx}. {it}")
        else:
            for it in items:
                out.append(f"- {it}")
        return "\n" + "\n".join(out) + "\n"

    for _ in range(3):
        text = re.sub(
            r"\\begin\{(itemize|enumerate|exercises)\}(?:\[[^\]]*\])?"
            r"((?:(?!\\begin\{(?:itemize|enumerate|exercises)\}).)*?)\\end\{\1\}",
            convert_list,
            text,
            flags=re.S,
        )

    # 12. 数学定理类环境
    thm_cnt = 0

    def repl_thm_env(m: re.Match) -> str:
        nonlocal thm_cnt
        env, opt = m.group(1), m.group(2)
        body = convert_inline_text(m.group(3).strip(), labels, math_macros)
        thm_cnt += 1
        num = f"{ch_num}.{thm_cnt}" if ch_num is not None else str(thm_cnt)
        cn = ENV_CN_NAMES[env]
        title_suffix = f"（{convert_inline_text(opt, labels, math_macros)}）" if opt else ""
        if env == "definition":
            return "\n" + blockquote_lines(body, f"[!NOTE] {cn} {num}{title_suffix}") + "\n"
        if env in ("theorem", "proposition", "lemma", "corollary"):
            return "\n" + blockquote_lines(body, f"[!IMPORTANT] {cn} {num}{title_suffix}") + "\n"
        if env == "example":
            return f"\n#### {cn} {num}{title_suffix}\n\n{body}\n"
        return f"\n> **{cn} {num}{title_suffix}**：{body}\n"

    text = re.sub(
        r"\\begin\{(definition|theorem|proposition|lemma|corollary|example|remark)\}"
        r"(?:\[([^\]]*)\])?(.*?)\\end\{\1\}",
        repl_thm_env,
        text,
        flags=re.S,
    )

    # 13. 证明、解答与引用块
    def repl_proof(m: re.Match) -> str:
        opt = m.group(1)
        body = convert_inline_text(m.group(2).strip(), labels, math_macros)
        hdr = f"**{convert_inline_text(opt, labels, math_macros)}.**" if opt else "**证明.**"
        return f"\n{hdr} {body} $\\blacksquare$\n"

    text = re.sub(r"\\begin\{proof\}(?:\[([^\]]*)\])?(.*?)\\end\{proof\}", repl_proof, text, flags=re.S)

    def repl_solution(m: re.Match) -> str:
        opt = (m.group(1) or "").strip()
        opt_resolved = convert_inline_text(opt, labels, math_macros).strip()
        body = convert_inline_text(m.group(2).strip(), labels, math_macros)
        if re.fullmatch(r"\d+\.\d+", opt_resolved):
            return f"\n### {opt_resolved}\n\n{body}\n"
        hdr = f"**{opt_resolved}.**" if opt_resolved else "**解.**"
        return f"\n{hdr} {body}\n"

    text = re.sub(r"\\begin\{solution\}(?:\[([^\]]*)\])?(.*?)\\end\{solution\}", repl_solution, text, flags=re.S)

    def repl_quote(m: re.Match) -> str:
        lines = convert_inline_text(m.group(1).strip(), labels, math_macros).strip().splitlines()
        return "\n" + "\n".join(f"> {ln}" if ln.strip() else ">" for ln in lines) + "\n"

    text = re.sub(r"\\begin\{quote\}\s*(?:\\small\s*)?(.*?)\\end\{quote\}", repl_quote, text, flags=re.S)

    # 14. 四大教学盒
    def repl_box(m: re.Match) -> str:
        env, opt = m.group(1), m.group(2)
        body = convert_inline_text(m.group(3).strip(), labels, math_macros)
        opt_md = convert_inline_text(opt, labels, math_macros).strip() if opt else ""
        if env == "intuition":
            return "\n" + blockquote_lines(body, f"[!TIP] {opt_md}" if opt_md else "[!TIP] 直觉") + "\n"
        if env == "pitfall":
            return "\n" + blockquote_lines(body, f"[!WARNING] {opt_md}" if opt_md else "[!WARNING] 误区") + "\n"
        if env == "masterbox":
            return "\n" + blockquote_lines(body, f"[!NOTE] {opt_md}" if opt_md else "[!NOTE] 前后联系") + "\n"
        heading = f"### {opt_md}" if opt_md else "### 代码"
        return f"\n{heading}\n\n{body}\n"

    text = re.sub(
        r"\\begin\{(intuition|codemirror|pitfall|masterbox)\}(?:\[([^\]]*)\])?(.*?)\\end\{\1\}",
        repl_box,
        text,
        flags=re.S,
    )

    # 15. 剩余行内文本转换与槽位回填
    text = convert_inline_text(text, labels, math_macros)
    for idx, val in enumerate(table_slots):
        text = text.replace(f"@@TBL{idx}@@", val)
    for idx, val in enumerate(diagram_slots):
        text = text.replace(f"@@DIAG{idx}@@", val)
    for idx, val in enumerate(md_diagram_slots):
        text = text.replace(f"@@MDDIAG{idx}@@", val)
    for idx, val in enumerate(code_slots):
        text = text.replace(f"@@CODE{idx}@@", val)

    text = text.replace("@@LB@@", "[").replace("@@RB@@", "]")
    if kind == "preface" and not saw_chapter_heading:
        text = "# 前言\n\n" + text.lstrip()

    text = re.sub(r"\n{3,}", "\n\n", text.strip()) + "\n"
    text = re.sub(r"(?m)[ \t]+$", "", text)
    return text


def validate_and_write(path: Path, content: str) -> None:
    prose = re.sub(r"```.*?```", "", content, flags=re.S)
    prose = re.sub(r"`[^`\n]+`", "", prose)
    prose = re.sub(r"\$\$.*?\$\$", "", prose, flags=re.S)
    prose = re.sub(r"(?<!\\)\$[^$\n]+?(?<!\\)\$", "", prose)
    prose = re.sub(r"\\(?:begin|end)\{(?:[pbv]?matrix|aligned|gathered|align\*?|gather\*?|cases)\}", "", prose)
    bad_cmds = re.findall(
        r"\\(?:begin|end|section|subsection|chapter|textbf|emph|textit|texttt|"
        r"cref|ref|label|item|input|idxtarget|ar|arrow)\b",
        prose,
    )
    if bad_cmds:
        raise ValueError(f"Unconverted structural markup in {path}: {sorted(set(bad_cmds))}")
    if re.search(r"@@(?:CODE|DIAG|MDDIAG|TBL|MATH)\d+@@", content):
        raise ValueError(f"Unrestored placeholder in {path}")
    try:
        if path.exists() and path.read_text(encoding="utf-8") == content:
            return
    except OSError:
        pass
    import time as _time
    for _attempt in range(8):
        try:
            path.write_text(content, encoding="utf-8", newline="\n")
            return
        except OSError:
            if _attempt == 7:
                raise
            _time.sleep(0.25 * (_attempt + 1))


def main() -> None:
    parser = argparse.ArgumentParser(description="Convert LaTeX chapters to Markdown.")
    parser.add_argument("volume", type=Path, help="Path to volume directory (e.g. volumes/vol09-computation-theory)")
    parser.add_argument("--out", type=Path, default=None, help="Optional output directory (defaults to <volume>/markdown)")
    args = parser.parse_args()

    volume = args.volume.resolve()
    src = volume / "latex" / "chapters"
    out = args.out.resolve() if args.out else (volume / "markdown")
    out.mkdir(parents=True, exist_ok=True)

    title = read(volume / "README.md").split("《", 1)[1].split("》", 1)[0]
    math_macros = load_math_macros(volume)
    entries, chapter_count = parse_main_structure(volume)
    labels = extract_labels_pass1(src, entries)

    summary = [f"# 《{title}》目录", ""]
    total_sols = 0
    answers = [f"# 配套习题全解（第 1–{chapter_count} 章）"]
    added_appendix_group = False
    collected_tikz: Dict[str, str] = {}

    for stem, kind, ch_num, part_title in entries:
        if part_title:
            summary.extend(["", "## " + part_title, ""])
        if kind in ("appendix", "index") and not added_appendix_group:
            summary.extend(["", "## 附录与索引", ""])
            added_appendix_group = True

        tex_path = src / f"{stem}.tex"
        raw = read(tex_path)
        slug = stem.replace("_", "-") + ".md"
        if kind == "appendix" and stem == "app_c_reading_guide":
            slug = "app-b-reading-guide.md"

        md_text = convert_tex(raw, ch_num, labels, math_macros, kind=kind, collected_tikz=collected_tikz)
        first_h1 = re.search(r"^#\s+(.+)$", md_text, re.M)
        display_title = first_h1.group(1).strip() if first_h1 else stem

        validate_and_write(out / slug, md_text)
        summary.append(f"- [{display_title}](./{slug})")

        if kind == "chapter":
            sol_path = src / f"_sol_{ch_num:02d}.tex"
            if sol_path.exists():
                sol_md = convert_tex(
                    read(sol_path), ch_num, labels, math_macros, kind="solutions", collected_tikz=collected_tikz
                )
                found_sols = re.findall(r"^(?:### |\*\*)(\d+\.\d+)(?:\.\*\*|$)", sol_md, re.M)
                expected_n = len(re.findall(r"^\d+\.\s+\*\*(?:\d+\.\d+\*\*\s+\*\*)?\[?(?:基础|进阶|挑战|编程)", md_text, re.M))
                total_sols += len(found_sols)
                if found_sols:
                    answers.append(sol_md.strip())

    newly_svg, total_svg = render_diagrams_to_svg(volume, collected_tikz, prune=True)
    summary.extend(["", "## 独立配套册", "", "- [配套习题全解](./solutions.md)"])
    validate_and_write(out / "SUMMARY.md", "\n".join(summary) + "\n")
    validate_and_write(out / "solutions.md", "\n\n".join(answers) + "\n")
    print(f"{title} · {chapter_count} chapters, {total_sols} solutions, {total_svg} SVGs ({newly_svg} new), {len(labels)} labels -> {out}")


if __name__ == "__main__":
    main()
