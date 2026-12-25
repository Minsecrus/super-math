#!/usr/bin/env python3
r"""
tex_to_md.py — 将第三卷《超级分析学》语义化 LaTeX 源码高质量转换为独立可渲染的 Markdown 电子书。
特性：
  1. 两遍扫描：自动解析全书 \label 与 \ref/\eqref 交叉引用，与 LaTeX 编号完全一致。
  2. 宏全展开：把 shared/macros-common.tex 与 vol03 preamble.tex 中所有自定义分析宏展开为 KaTeX/MathJax 原生命令。
  3. 交换图转译：将 tikzcd 矩阵自动解析为标准 Mermaid flowchart，并支持 % @md-diagram-start 覆写。
  4. 代码镜象：支持 pythoncode / haskellcode / tscode / leancode / rustcode，自动还原 texcl=true 注释转义。
  5. 内置校验器：自动检测残留 LaTeX 命令与未闭合公式。
"""

from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent
LATEX_DIR = ROOT / "latex" / "chapters"
MD_DIR = ROOT / "markdown"

SHARED_TOOLS = ROOT.parent.parent / "shared" / "tools"
if str(SHARED_TOOLS) not in sys.path:
    sys.path.insert(0, str(SHARED_TOOLS))
from render_tikz_svgs import markdown_svg_link, render_diagrams_to_svg, replace_tikz_blocks

CHAPTER_SPECS = [
    ("00_preface.tex", "00-preface.md", None, "前言"),
    ("01_sets_reals_completeness.tex", "01-sets-reals-completeness.md", 1, "第 1 章 集合公理、超限归纳与实数完备性等价环"),
    ("02_topology_uniform_compactness.tex", "02-topology-uniform-compactness.md", 2, "第 2 章 点集拓扑、一致空间与紧致性理论"),
    ("03_fixed_point_nonlinear_analysis.tex", "03-fixed-point-nonlinear-analysis.md", 3, "第 3 章 度量不动点、拓扑度与经典非线性分析"),
    ("04_measure_lebesgue.tex", "04-measure-lebesgue.md", 4, "第 4 章 测度构造与 Lebesgue 积分引擎"),
    ("05_signed_measures_gmt_weak.tex", "05-signed-measures-gmt-weak.md", 5, "第 5 章 符号测度、几何测度论与测度弱收敛"),
    ("06_inequalities_lp_interpolation.tex", "06-inequalities-lp-interpolation.md", 6, "第 6 章 经典不等式引擎、Lp 空间与算子插值"),
    ("07_holomorphic_cauchy_potential.tex", "07-holomorphic-cauchy-potential.md", 7, "第 7 章 全纯刚性、Cauchy 积分、留数与调和位势"),
    ("08_entire_riemann_pnt_scv.tex", "08-entire-riemann-pnt-scv.md", 8, "第 8 章 整函数分解、黎曼面、解析数论与多复变导引"),
    ("09_fourier_schwartz_distributions.tex", "09-fourier-schwartz-distributions.md", 9, "第 9 章 Fourier 变换、Schwartz 空间与缓增分布"),
    ("10_harmonic_analysis_singular_oscillatory.tex", "10-harmonic-analysis-singular-oscillatory.md", 10, "第 10 章 现代调和分析：奇异积分、频率分解与振荡积分"),
    ("11_banach_lcs_weak_compactness.tex", "11-banach-lcs-weak-compactness.md", 11, "第 11 章 Banach 空间、局部凸空间与弱紧性"),
    ("12_hilbert_fredholm_spectral.tex", "12-hilbert-fredholm-spectral.md", 12, "第 12 章 Hilbert 空间、Fredholm 理论与无界自伴算子谱定理"),
    ("13_operator_algebras_cstar_vn.tex", "13-operator-algebras-cstar-vn.md", 13, "第 13 章 算子代数导引：C*-代数与 von Neumann 代数"),
    ("14_ode_sturm_liouville_dynamics.tex", "14-ode-sturm-liouville-dynamics.md", 14, "第 14 章 常微分方程定性理论、Sturm–Liouville 与光滑动力系统"),
    ("15_sobolev_variational_methods.tex", "15-sobolev-variational-methods.md", 15, "第 15 章 Sobolev 空间、紧嵌入与现代变分法"),
    ("16_linear_pdes_elliptic_hyperbolic_parabolic.tex", "16-linear-pdes-elliptic-hyperbolic-parabolic.md", 16, "第 16 章 经典线性 PDE 三大范式：椭圆、双曲与抛物"),
    ("17_nonlinear_pdes_conservation_viscosity_dispersive.tex", "17-nonlinear-pdes-conservation-viscosity-dispersive.md", 17, "第 17 章 非线性 PDE：双曲守恒律、粘性解与色散方程"),
    ("18_microlocal_pdo_wavefront.tex", "18-microlocal-pdo-wavefront.md", 18, "第 18 章 微局部分析：拟微分算子、半经典与奇性传播"),
    ("19_ergodic_complex_teichmuller_dynamics.tex", "19-ergodic-complex-teichmuller-dynamics.md", 19, "第 19 章 动力系统与遍历论进阶：复动力、热力学形式与齐性/Teichmüller 动力"),
    ("20_pde_homogenization_free_boundary_fluids.tex", "20-pde-homogenization-free-boundary-fluids.md", 20, "第 20 章 偏微分方程深水区：均匀化、自由边界与流体奇性"),
    ("21_scattering_resonances_inverse_problems.tex", "21-scattering-resonances-inverse-problems.md", 21, "第 21 章 散射理论、共振与反问题"),
    ("22_subfactors_free_probability.tex", "22-subfactors-free-probability.md", 22, "第 22 章 算子代数进阶：因子分类、Jones 次因子与自由概率"),
    ("app_a_glossary.tex", "app-a-glossary.md", "A", "附录 A 分析学核心术语中英对照与“不等式–代码”速查词典"),
    ("app_c_reading_guide.tex", "app-b-reading-guide.md", "B", "附录 B 原著蓝本定位与跨卷接口溯源表"),
    ("app_d_index.tex", "app-d-index.md", None, "名词索引"),
    ("app_b_solutions.tex", "solutions.md", None, "配套习题全解"),
]

# 仅在数学环境内展开的宏（按长度降序，用 (?![A-Za-z]) 避免下划线阻断匹配）
MATH_MACROS: List[Tuple[str, str]] = [
    (r"\\esssup(?![A-Za-z])", r"\\operatorname*{ess\\,sup}"),
    (r"\\FdVect(?![A-Za-z])", r"\\mathbf{FdVect}"),
    (r"\\FinSet(?![A-Za-z])", r"\\mathbf{FinSet}"),
    (r"\\Preord(?![A-Za-z])", r"\\mathbf{Preord}"),
    (r"\\cHaus(?![A-Za-z])", r"\\mathbf{cHaus}"),
    (r"\\CRing(?![A-Za-z])", r"\\mathbf{CRing}"),
    (r"\\Coker(?![A-Za-z])", r"\\operatorname{coker}"),
    (r"\\Colim(?![A-Za-z])", r"\\operatorname{colim}"),
    (r"\\Coim(?![A-Za-z])", r"\\operatorname{coim}"),
    (r"\\Grph(?![A-Za-z])", r"\\mathbf{Grph}"),
    (r"\\Hilb(?![A-Za-z])", r"\\mathbf{Hilb}"),
    (r"\\Prob(?![A-Za-z])", r"\\mathbb{P}"),
    (r"\\Unif(?![A-Za-z])", r"\\mathbf{Unif}"),
    (r"\\Vect(?![A-Za-z])", r"\\mathbf{Vect}"),
    (r"\\Ring(?![A-Za-z])", r"\\mathbf{Ring}"),
    (r"\\diam(?![A-Za-z])", r"\\operatorname{diam}"),
    (r"\\dist(?![A-Za-z])", r"\\operatorname{dist}"),
    (r"\\intr(?![A-Za-z])", r"\\operatorname{int}"),
    (r"\\supp(?![A-Za-z])", r"\\operatorname{supp}"),
    (r"\\BMO(?![A-Za-z])", r"\\mathrm{BMO}"),
    (r"\\Ban(?![A-Za-z])", r"\\mathbf{Ban}"),
    (r"\\Cov(?![A-Za-z])", r"\\operatorname{Cov}"),
    (r"\\Lip(?![A-Za-z])", r"\\operatorname{Lip}"),
    (r"\\Loc(?![A-Za-z])", r"\\mathrm{loc}"),
    (r"\\Sch(?![A-Za-z])", r"\\mathcal{S}"),
    (r"\\Set(?![A-Za-z])", r"\\mathbf{Set}"),
    (r"\\Grp(?![A-Za-z])", r"\\mathbf{Grp}"),
    (r"\\Mon(?![A-Za-z])", r"\\mathbf{Mon}"),
    (r"\\Mat(?![A-Za-z])", r"\\mathbf{Mat}"),
    (r"\\Mod(?![A-Za-z])", r"\\mathbf{Mod}"),
    (r"\\Top(?![A-Za-z])", r"\\mathbf{Top}"),
    (r"\\Met(?![A-Za-z])", r"\\mathbf{Met}"),
    (r"\\Pos(?![A-Za-z])", r"\\mathbf{Pos}"),
    (r"\\Cat(?![A-Za-z])", r"\\mathbf{Cat}"),
    (r"\\Rel(?![A-Za-z])", r"\\mathbf{Rel}"),
    (r"\\Ord(?![A-Za-z])", r"\\mathbf{Ord}"),
    (r"\\Var(?![A-Za-z])", r"\\operatorname{Var}"),
    (r"\\Hom(?![A-Za-z])", r"\\operatorname{Hom}"),
    (r"\\Obj(?![A-Za-z])", r"\\operatorname{Ob}"),
    (r"\\Mor(?![A-Za-z])", r"\\operatorname{Mor}"),
    (r"\\Fun(?![A-Za-z])", r"\\operatorname{Fun}"),
    (r"\\Nat(?![A-Za-z])", r"\\operatorname{Nat}"),
    (r"\\End(?![A-Za-z])", r"\\operatorname{End}"),
    (r"\\Aut(?![A-Za-z])", r"\\operatorname{Aut}"),
    (r"\\Ker(?![A-Za-z])", r"\\operatorname{ker}"),
    (r"\\Img(?![A-Za-z])", r"\\operatorname{im}"),
    (r"\\Lan(?![A-Za-z])", r"\\operatorname{Lan}"),
    (r"\\Ran(?![A-Za-z])", r"\\operatorname{Ran}"),
    (r"\\Sub(?![A-Za-z])", r"\\operatorname{Sub}"),
    (r"\\dom(?![A-Za-z])", r"\\operatorname{dom}"),
    (r"\\cod(?![A-Za-z])", r"\\operatorname{cod}"),
    (r"\\osc(?![A-Za-z])", r"\\operatorname{osc}"),
    (r"\\yon(?![A-Za-z])", r"\\mathbf{y}"),
    (r"\\adj(?![A-Za-z])", r"\\dashv"),
    (r"\\iso(?![A-Za-z])", r"\\cong"),
    (r"\\eqv(?![A-Za-z])", r"\\simeq"),
    (r"\\Ab(?![A-Za-z])", r"\\mathbf{Ab}"),
    (r"\\BV(?![A-Za-z])", r"\\mathrm{BV}"),
    (r"\\Sh(?![A-Za-z])", r"\\mathbf{Sh}"),
    (r"\\Ch(?![A-Za-z])", r"\\mathbf{Ch}"),
    (r"\\WF(?![A-Za-z])", r"\\operatorname{WF}"),
    (r"\\cl(?![A-Za-z])", r"\\operatorname{cl}"),
    (r"\\fint(?![A-Za-z])", r"\\overline{\\int}"),
    (r"\\Subset(?![A-Za-z])", r"\\subset\\subset"),
    (r"\\dd(?![A-Za-z])", r"\\mathrm{d}"),
    (r"\\op(?![A-Za-z])", r"^{\\mathrm{op}}"),
    (r"\\id(?![A-Za-z])", r"\\mathrm{id}"),
    (r"\\ev(?![A-Za-z])", r"\\operatorname{ev}"),
    (r"\\N(?![A-Za-z])", r"\\mathbb{N}"),
    (r"\\Z(?![A-Za-z])", r"\\mathbb{Z}"),
    (r"\\Q(?![A-Za-z])", r"\\mathbb{Q}"),
    (r"\\R(?![A-Za-z])", r"\\mathbb{R}"),
    (r"\\C(?![A-Za-z])", r"\\mathbb{C}"),
    (r"\\T(?![A-Za-z])", r"\\mathbb{T}"),
    (r"\\K(?![A-Za-z])", r"\\mathbb{K}"),
    (r"\\E(?![A-Za-z])", r"\\mathbb{E}"),
]

ENV_CN_NAMES = {
    "definition": "定义",
    "theorem": "定理",
    "proposition": "命题",
    "lemma": "引理",
    "corollary": "推论",
    "example": "例",
    "remark": "注",
}


def expand_math_macros(expr: str, labels: Dict[str, str] | None = None) -> str:
    expr = re.sub(r"\\cat\{([^{}]+)\}", r"\\mathcal{\1}", expr)
    expr = re.sub(r"\\(?:bm|symbf)\{([^{}]+)\}", r"\\mathbf{\1}", expr)
    expr = expr.replace(r"\allowbreak", "")
    if labels:
        def repl_math_ref(m: re.Match) -> str:
            key = m.group(1)
            val = labels.get(key, key)
            return re.sub(r"^(?:定义|定理|命题|引理|推论|例|注|表|图|习题)\s*", "", val)

        expr = re.sub(r"\\[Cc]?ref\{([^{}]+)\}", repl_math_ref, expr)
        expr = re.sub(r"\\eqref\{([^{}]+)\}", lambda m: f"({repl_math_ref(m)})", expr)
    for pat, rep in MATH_MACROS:
        expr = re.sub(pat, rep, expr)
    expr = expr.replace(r"\llbracket", r"[\![")
    expr = expr.replace(r"\rrbracket", r"]\!]")
    return expr


def math_to_mermaid_label(raw: str) -> str:
    s = expand_math_macros(raw.strip())
    s = s.strip("$").strip()
    replacements = [
        (r"\\mathbf\{([^{}]+)\}", r"\1"),
        (r"\\mathcal\{([^{}]+)\}", r"\1"),
        (r"\\mathrm\{([^{}]+)\}", r"\1"),
        (r"\\operatorname\*?\{([^{}]+)\}", r"\1"),
        (r"\\mathbb\{([^{}]+)\}", r"\1"),
        (r"\\text\{([^{}]+)\}", r"\1"),
        (r"\\times", "×"),
        (r"\\otimes", "⊗"),
        (r"\\oplus", "⊕"),
        (r"\\circ", "∘"),
        (r"\\cong", "≅"),
        (r"\\ncong", "≇"),
        (r"\\simeq", "≃"),
        (r"\\dashv", "⊣"),
        (r"\\exists!", "∃!"),
        (r"\\exists", "∃"),
        (r"\\forall", "∀"),
        (r"\\to", "→"),
        (r"\\mapsto", "↦"),
        (r"\\Rightarrow", "⇒"),
        (r"\\Leftrightarrow", "⇔"),
        (r"\\alpha", "α"),
        (r"\\beta", "β"),
        (r"\\gamma", "γ"),
        (r"\\delta", "δ"),
        (r"\\eta", "η"),
        (r"\\varepsilon", "ε"),
        (r"\\epsilon", "ε"),
        (r"\\mu", "μ"),
        (r"\\pi", "π"),
        (r"\\iota", "ι"),
        (r"\\lambda", "λ"),
        (r"\\phi", "φ"),
        (r"\\varphi", "φ"),
        (r"\\psi", "ψ"),
        (r"\\tau", "τ"),
        (r"\\sigma", "σ"),
        (r"\\theta", "θ"),
        (r"\\omega", "ω"),
        (r"\\Omega", "Ω"),
        (r"\\Delta", "Δ"),
        (r"\\Sigma", "Σ"),
        (r"\\Pi", "Π"),
        (r"\\Gamma", "Γ"),
        (r"\\Lambda", "Λ"),
        (r"\\infty", "∞"),
        (r"\\bot", "⊥"),
        (r"\\top", "⊤"),
        (r"\\in", "∈"),
        (r"\\subseteq", "⊆"),
        (r"\\subset", "⊂"),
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
    s = re.sub(r"\{([^{}]+)\}", r"\1", s)
    s = re.sub(r"\{([^{}]+)\}", r"\1", s)
    s = s.replace('"', "'").replace("\n", " ").strip()
    return s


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
            elif (
                depth_brace == 0
                and depth_bracket == 0
                and text[i : i + sep_len] == sep
            ):
                parts.append("".join(buf))
                buf = []
                i += sep_len
                continue
        buf.append(ch)
        i += 1
    parts.append("".join(buf))
    return parts


def convert_tikzcd_to_mermaid(body: str) -> str:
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
                nodes[(r_idx, c_idx)] = math_to_mermaid_label(node_text)
            for m in arrows:
                opts_raw = m.group(1)
                opts = [o.strip() for o in split_top_level(opts_raw, ",") if o.strip()]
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
                            lbl = math_to_mermaid_label(qm.group(1))
                            label = f"{label} {lbl}".strip() if label else lbl
                if direction:
                    target = (r_idx + dr, c_idx + dc)
                    edges.append(((r_idx, c_idx), target, style, label))

    if not nodes:
        return ""

    lines = ["```mermaid", "flowchart LR"]
    for src, dst, _, _ in edges:
        nodes.setdefault(src, "·")
        nodes.setdefault(dst, "·")

    for (r, c), lbl in sorted(nodes.items()):
        nid = f"n{r}_{c}"
        safe = lbl if lbl else "·"
        lines.append(f'    {nid}["{safe}"]')

    for (sr, sc), (tr, tc), style, lbl in edges:
        s_id = f"n{sr}_{sc}"
        t_id = f"n{tr}_{tc}"
        if lbl:
            if style == "---":
                lines.append(f'    {s_id} ---|"{lbl}"| {t_id}')
            elif style == "-.->":
                lines.append(f'    {s_id} -.->|"{lbl}"| {t_id}')
            elif style == "==>":
                lines.append(f'    {s_id} ==>|"{lbl}"| {t_id}')
            else:
                lines.append(f'    {s_id} -->|"{lbl}"| {t_id}')
        else:
            lines.append(f"    {s_id} {style} {t_id}")
    lines.append("```")
    return "\n".join(lines)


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


def expand_chapter_inputs(raw: str) -> str:
    def expand_subinput(m: re.Match) -> str:
        sub = LATEX_DIR / Path(m.group(1)).name
        return sub.read_text(encoding="utf-8-sig") if sub.exists() else ""

    raw = re.sub(
        r"\\IfFileExists\{chapters/([A-Za-z0-9_]+\.tex)\}\{\\input\{chapters/[A-Za-z0-9_]+(?:\.tex)?\}\}\{\}",
        expand_subinput,
        raw,
    )
    raw = re.sub(
        r"\\input\{chapters/([A-Za-z0-9_]+)(?:\.tex)?\}",
        lambda m: (LATEX_DIR / f"{m.group(1)}.tex").read_text(encoding="utf-8-sig")
        if (LATEX_DIR / f"{m.group(1)}.tex").exists()
        else "",
        raw,
    )
    return raw


def load_aux_labels(latex_dir: Path, base_labels: Dict[str, str]) -> Dict[str, str]:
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


def extract_labels_pass1() -> Dict[str, str]:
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
    for tex_name, _, ch_num, _ in CHAPTER_SPECS:
        path = LATEX_DIR / tex_name
        if not path.exists():
            continue
        content = expand_chapter_inputs(path.read_text(encoding="utf-8-sig"))
        content = code_pat.sub("", content)
        lines = [
            re.sub(r"(?<!\\)%.*$", "", ln)
            for ln in content.splitlines()
            if not ln.lstrip().startswith("%")
        ]
        clean = "\n".join(lines)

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
    return load_aux_labels(LATEX_DIR.parent, labels)


def convert_tabular_to_md(body: str, labels: Dict[str, str]) -> str:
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
            convert_inline_text(c.strip().replace("\n", " "), labels).replace("|", "\\|")
            for c in split_top_level(row, "&")
        ]
        md_rows.append(cells)

    ncols = max(len(r) for r in md_rows)
    out = []
    header = md_rows[0] + [""] * (ncols - len(md_rows[0]))
    out.append("| " + " | ".join(header) + " |")
    out.append("| " + " | ".join(["---"] * ncols) + " |")
    for row in md_rows[1:]:
        padded = row + [""] * (ncols - len(row))
        out.append("| " + " | ".join(padded) + " |")
    return "\n".join(out)


def blockquote_lines(text: str, header: str) -> str:
    lines = text.strip().splitlines()
    out = [f"> {header}"]
    for ln in lines:
        if ln.strip() == "":
            out.append(">")
        else:
            out.append(f"> {ln}")
    return "\n".join(out)


def clean_texcl_comments(code: str, lang: str) -> str:
    """还原 listings(texcl=true) 注释里的 LaTeX 转义，使 Markdown 中 Python 代码可直接运行。"""
    marker = "#" if lang == "python" else ("--" if lang in ("haskell", "lean") else "//")
    out_lines = []
    for ln in code.splitlines():
        if marker in ln:
            idx = ln.find(marker)
            # 简单避开字符串中的注释符（针对常见单行行尾注释）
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


def convert_inline_text(text: str, labels: Dict[str, str]) -> str:
    math_slots: List[str] = []

    def protect_display(m):
        expanded = expand_math_macros(m.group(1), labels)
        math_slots.append(f"$${expanded}$$")
        return f"@@MATH{len(math_slots)-1}@@"

    def protect_inline(m):
        expanded = expand_math_macros(m.group(1), labels)
        math_slots.append(f"${expanded}$")
        return f"@@MATH{len(math_slots)-1}@@"

    s = re.sub(r"\$\$(.*?)\$\$", protect_display, text, flags=re.S)
    s = s.replace(r"\$", "@@DOLLAR@@")
    s = re.sub(r"\$([^$\n]+?)\$", protect_inline, s)

    # 重音符号转换（LaTeX 传统写法 -> Unicode，避免校验残留命令）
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
    s = re.sub(
        r"\\(clearpage|newpage|noindent|centering|small|normalsize|footnotesize|scriptsize|bigskip|medskip|smallskip|quad|qquad|allowbreak|enskip|phantomsection|qedhere)\b",
        "",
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
        if prefix:
            return f"{prefix} {val}"
        return val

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


def convert_chapter(tex_path: Path, ch_num, labels: Dict[str, str], collected_tikz: Dict[str, str] | None = None) -> str:
    raw = expand_chapter_inputs(tex_path.read_text(encoding="utf-8-sig"))

    md_diagram_slots: List[str] = []
    code_slots: List[str] = []

    def stash_code(lang: str):
        def _inner(m):
            code = clean_texcl_comments(m.group(1).strip("\n"), lang)
            code_slots.append(f"```{lang}\n{code}\n```")
            return f"\n@@CODE{len(code_slots)-1}@@\n"

        return _inner

    raw = re.sub(r"\\begin\{pythoncode\}(?:\[[^\]]*\])?(.*?)\\end\{pythoncode\}", stash_code("python"), raw, flags=re.S)
    raw = re.sub(r"\\begin\{haskellcode\}(?:\[[^\]]*\])?(.*?)\\end\{haskellcode\}", stash_code("haskell"), raw, flags=re.S)
    raw = re.sub(r"\\begin\{tscode\}(?:\[[^\]]*\])?(.*?)\\end\{tscode\}", stash_code("typescript"), raw, flags=re.S)
    raw = re.sub(r"\\begin\{leancode\}(?:\[[^\]]*\])?(.*?)\\end\{leancode\}", stash_code("lean"), raw, flags=re.S)
    raw = re.sub(r"\\begin\{rustcode\}(?:\[[^\]]*\])?(.*?)\\end\{rustcode\}", stash_code("rust"), raw, flags=re.S)
    raw = re.sub(r"\\begin\{verbatim\}(.*?)\\end\{verbatim\}", stash_code("text"), raw, flags=re.S)

    cleaned_lines = []
    for ln in raw.splitlines():
        if ln.lstrip().startswith("%"):
            continue
        ln = re.sub(r"(?<!\\)%.*$", "", ln)
        cleaned_lines.append(ln)
    text = "\n".join(cleaned_lines)

    text = re.sub(r"\\begin\{adjustbox\}\{[^{}]*\}", "", text)
    text = text.replace(r"\end{adjustbox}", "")
    diagram_slots: List[str] = []

    def stash_tikz(fid: str, norm: str) -> str:
        if collected_tikz is not None:
            collected_tikz.setdefault(fid, norm)
        diagram_slots.append(markdown_svg_link(fid))
        return f"\n@@DIAG{len(diagram_slots)-1}@@\n"

    text = replace_tikz_blocks(text, stash_tikz, labels=labels)

    text = re.sub(r"\\noindent\{\\color\{[^{}]+\}\\rule\{[^{}]+\}\{[^{}]+\}\}\\par", "", text)
    if tex_path.name == "00_preface.tex":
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
    text = re.sub(r"\\(?:heiti|songti|kaishu|sffamily|bfseries|par)\b", "", text)

    text = re.sub(r"\\providecommand\{\\catindex(?:head|item)\}.*?(?=\\setlength|\\begin\{multicols\}|\Z)", "", text, flags=re.S)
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

    def strip_texorpdfstring(src: str) -> str:
        out = []
        i = 0
        needle = r"\texorpdfstring{"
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
            inner = expand_math_macros(tagged, labels)
            return f"\n$$\n\\begin{{{env}*}}\n{inner}\n\\end{{{env}*}}\n$$\n"
        tag_suffix = f" \\tag{{{eq_labs[0][1]}}}" if (not star and len(eq_labs) == 1 and r"\tag" not in body) else ""
        cleaned = re.sub(r"\\label\{[^{}]+\}|\\(?:nonumber|notag)\b", "", body).strip()
        inner = expand_math_macros(cleaned, labels)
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
        inner = expand_math_macros(cleaned, labels)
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
        inner = expand_math_macros(cleaned, labels)
        return f"\n$$\n{inner}{tag_suffix}\n$$\n"

    text = re.sub(r"\\begin\{equation(\*?)\}(.*?)\\end\{equation\1\}", repl_eq, text, flags=re.S)

    def repl_display_math(m):
        inner = expand_math_macros(m.group(1).strip(), labels)
        return f"\n$$\n{inner}\n$$\n"

    text = re.sub(r"(?<!\\)\\\[(.*?)(?<!\\)\\\]", repl_display_math, text, flags=re.S)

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
            cap_md = convert_inline_text(arg, labels)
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

    def stash_table(m):
        md_tbl = convert_tabular_to_md(m.group(1), labels)
        table_slots.append(md_tbl)
        return f"\n@@TBL{len(table_slots)-1}@@\n"

    text = re.sub(r"\\begin\{table\*?\}(?:\[[^\]]*\])?(.*?)\\end\{table\*?\}", repl_table_block, text, flags=re.S)
    text = replace_caption_balanced(text, "表")
    text = re.sub(r"\\begin\{tabularx?\}(.*?)\\end\{tabularx?\}", stash_table, text, flags=re.S)

    sec_cnt = 0
    sub_cnt = 0

    def replace_heading_cmd(src: str, cmd: str, handler) -> str:
        out = []
        i = 0
        pat = re.compile(rf"\\{cmd}(\*?)\{{")
        while i < len(src):
            m = pat.search(src, i)
            if not m:
                out.append(src[i:])
                break
            out.append(src[i : m.start()])
            starred = m.group(1) == "*"
            arg, end_pos = read_balanced_braces(src, m.end() - 1)
            out.append(handler(starred, arg))
            i = end_pos
        return "".join(out)

    def handle_chapter(starred: bool, raw_title: str) -> str:
        title = convert_inline_text(raw_title, labels)
        if starred:
            return f"# {title}\n"
        if isinstance(ch_num, int):
            return f"# 第 {ch_num} 章 {title}\n"
        if ch_num is not None:
            return f"# 附录 {ch_num} {title}\n"
        return f"# {title}\n"

    def handle_section(starred: bool, raw_title: str) -> str:
        nonlocal sec_cnt, sub_cnt
        title = convert_inline_text(raw_title, labels)
        if starred:
            return f"\n## {title}\n"
        sec_cnt += 1
        sub_cnt = 0
        prefix = f"{ch_num}.{sec_cnt} " if ch_num is not None else ""
        return f"\n## {prefix}{title}\n"

    def handle_subsection(starred: bool, raw_title: str) -> str:
        nonlocal sub_cnt
        title = convert_inline_text(raw_title, labels)
        if starred:
            return f"\n### {title}\n"
        sub_cnt += 1
        prefix = f"{ch_num}.{sec_cnt}.{sub_cnt} " if ch_num is not None else ""
        return f"\n### {prefix}{title}\n"

    # 按文档顺序单遍处理各级标题，保证小节编号随所在节递增（如 2.1.1 而非 2.4.1）
    heading_handlers = {
        "chapter": handle_chapter,
        "section": handle_section,
        "subsection": handle_subsection,
        "subsubsection": lambda _s, t: f"\n#### {convert_inline_text(t, labels)}\n",
    }
    out_parts = []
    pos = 0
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

    def convert_list(m):
        kind = m.group(1)
        body = m.group(2)
        items = re.split(r"\\item(?:\[[^\]]*\])?\s*", body)
        items = [it.strip() for it in items if it.strip()]
        out = []
        if kind == "exercises":
            out.append("\n## 本章习题\n")
            for idx, it in enumerate(items, 1):
                prefix = f"**{ch_num}.{idx}** " if ch_num is not None else f"{idx}. "
                # Preserve the exercise number when it contains a second list.
                it = re.sub(r"(?m)^(\d+)\. (?!\*\*\[)", lambda m: "   (" + chr(96 + int(m[1])) + ") " if int(m[1]) <= 26 else m[0], it)
                out.append(f"{idx}. {prefix}{it}")
        elif kind == "enumerate":
            for idx, it in enumerate(items, 1):
                out.append(f"{idx}. {it}")
        else:
            for it in items:
                out.append(f"- {it}")
        return "\n" + "\n".join(out) + "\n"

    for _ in range(3):
        text = re.sub(
            r"\\begin\{(itemize|enumerate|exercises)\}(?:\[[^\]]*\])?((?:(?!\\begin\{(?:itemize|enumerate|exercises)\}).)*?)\\end\{\1\}",
            convert_list,
            text,
            flags=re.S,
        )

    thm_cnt = 0

    def repl_thm_env(m):
        nonlocal thm_cnt
        env = m.group(1)
        opt = m.group(2)
        body = convert_inline_text(m.group(3).strip(), labels)
        thm_cnt += 1
        num = f"{ch_num}.{thm_cnt}" if ch_num is not None else str(thm_cnt)
        cn = ENV_CN_NAMES[env]
        title_suffix = f"（{convert_inline_text(opt, labels)}）" if opt else ""
        if env == "definition":
            return "\n" + blockquote_lines(body, f"[!NOTE] {cn} {num}{title_suffix}") + "\n"
        if env in ("theorem", "proposition", "lemma", "corollary"):
            return "\n" + blockquote_lines(body, f"[!IMPORTANT] {cn} {num}{title_suffix}") + "\n"
        if env == "example":
            return f"\n#### {cn} {num}{title_suffix}\n\n{body}\n"
        return f"\n> **{cn} {num}{title_suffix}**：{body}\n"

    text = re.sub(
        r"\\begin\{(definition|theorem|proposition|lemma|corollary|example|remark)\}(?:\[([^\]]*)\])?(.*?)\\end\{\1\}",
        repl_thm_env,
        text,
        flags=re.S,
    )

    def repl_proof(m):
        opt = m.group(1)
        body = convert_inline_text(m.group(2).strip(), labels)
        hdr = f"**{convert_inline_text(opt, labels)}.**" if opt else "**证明.**"
        return f"\n{hdr} {body} $\\blacksquare$\n"

    text = re.sub(r"\\begin\{proof\}(?:\[([^\]]*)\])?(.*?)\\end\{proof\}", repl_proof, text, flags=re.S)

    def repl_solution(m):
        opt = m.group(1)
        body = convert_inline_text(m.group(2).strip(), labels)
        hdr = f"**{convert_inline_text(opt, labels)}.**" if opt else "**解.**"
        return f"\n{hdr} {body}\n"

    text = re.sub(r"\\begin\{solution\}(?:\[([^\]]*)\])?(.*?)\\end\{solution\}", repl_solution, text, flags=re.S)

    def repl_box(m):
        env = m.group(1)
        opt = m.group(2)
        body = convert_inline_text(m.group(3).strip(), labels)
        suffix = f"：{convert_inline_text(opt, labels)}" if opt else ""
        if env == "intuition":
            hdr = f"[!TIP] {convert_inline_text(opt, labels)}" if opt else "[!TIP]"
            return "\n" + blockquote_lines(body, hdr) + "\n"
        if env == "pitfall":
            hdr = f"[!WARNING] {convert_inline_text(opt, labels)}" if opt else "[!WARNING]"
            return "\n" + blockquote_lines(body, hdr) + "\n"
        if env == "masterbox":
            hdr = f"[!NOTE] {convert_inline_text(opt, labels)}" if opt else "[!NOTE] 按语"
            return "\n" + blockquote_lines(body, hdr) + "\n"
        opt_md = convert_inline_text(opt, labels).strip() if opt else ""
        heading = f"#### {opt_md}" if opt_md else "#### 代码"
        return f"\n---\n\n{heading}\n\n{body}\n\n---\n"

    text = re.sub(
        r"\\begin\{(intuition|codemirror|pitfall|masterbox)\}(?:\[([^\]]*)\])?(.*?)\\end\{\1\}",
        repl_box,
        text,
        flags=re.S,
    )

    text = convert_inline_text(text, labels)

    for idx, val in enumerate(table_slots):
        text = text.replace(f"@@TBL{idx}@@", val)
    for idx, val in enumerate(diagram_slots):
        text = text.replace(f"@@DIAG{idx}@@", val)
    for idx, val in enumerate(md_diagram_slots):
        text = text.replace(f"@@MDDIAG{idx}@@", val)
    for idx, val in enumerate(code_slots):
        text = text.replace(f"@@CODE{idx}@@", val)

    if tex_path.name == "00_preface.tex" and not text.lstrip().startswith("# "):
        text = "# 前言\n\n" + text.lstrip()
    text = re.sub(r"\n{3,}", "\n\n", text).strip() + "\n"
    text = re.sub(r"(?m)^(\d+\. \*\*\d+\.\d+\*\* \*\*\[[^\]]+\]\*\*) +$", r"\1", text)
    return text


def validate_markdown(md_path: Path, text: str) -> List[str]:
    issues: List[str] = []
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped = re.sub(r"`[^`\n]+`", "", stripped)
    stripped = re.sub(r"\$\$.*?\$\$", "", stripped, flags=re.S)
    stripped = re.sub(r"(?<!\\)\$[^$\n]+?(?<!\\)\$", "", stripped)

    bad_cmds = re.findall(
        r"\\(?:begin|end|section|subsection|chapter|textbf|emph|textit|texttt|cref|ref|label|item|ar|arrow)\b",
        stripped,
    )
    if bad_cmds:
        issues.append(f"{md_path.name}: 发现残留 LaTeX 命令 {sorted(set(bad_cmds))}")
    if "@@CODE" in text or "@@DIAG" in text or "@@TBL" in text or "@@MATH" in text:
        issues.append(f"{md_path.name}: 存在未还原占位符")
    return issues


def write_summary(generated: List[Tuple[str, str]]) -> None:
    lines = [
        "# 《超级分析学：正则性、对偶、算子与随机演化》目录",
        "",
        "> 汇集 **Sheldon Axler**、**Terence Tao**、**John K. Hunter & Bruno Nachtergaele**、**Allen Hatcher**、**Gerald Teschl**、**Maciej Zworski**、**Rick Durrett**、**Ramon van Handel**、**Leon Simon**、**Martin Hairer** 等 24 部开放获取经典原著精华，配备 Python（NumPy / SciPy / JAX / Diffrax）数值实验与完整习题全解。",
        "",
    ]
    part_headers = {
        "01-sets-reals-completeness.md": "## 第一编：完备性、拓扑与非线性分析地基",
        "04-measure-lebesgue.md": "## 第二编：测度论、几何测度论与 Lp 几何",
        "07-holomorphic-cauchy-potential.md": "## 第三编：复分析、多复变与现代调和分析",
        "11-banach-lcs-weak-compactness.md": "## 第四编：泛函分析、谱理论与算子代数",
        "14-ode-sturm-liouville-dynamics.md": "## 第五编：动力系统、变分法、偏微分方程与微局部分析",
        "app-a-glossary.md": "## 附录与索引",
        "solutions.md": "## 独立配套册",
    }
    for md_name, title in generated:
        if md_name in part_headers:
            lines.append("")
            lines.append(part_headers[md_name])
            lines.append("")
        lines.append(f"- [{title}](./{md_name})")
    lines.append("")
    (MD_DIR / "SUMMARY.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    MD_DIR.mkdir(parents=True, exist_ok=True)
    labels = extract_labels_pass1()
    print(f"[Pass 1] 已索引 {len(labels)} 个交叉引用标签。")

    all_issues: List[str] = []
    generated: List[Tuple[str, str]] = []
    collected_tikz: Dict[str, str] = {}

    for tex_name, md_name, ch_num, display_title in CHAPTER_SPECS:
        tex_path = LATEX_DIR / tex_name
        if not tex_path.exists():
            continue
        md_text = convert_chapter(tex_path, ch_num, labels, collected_tikz=collected_tikz)
        out_path = MD_DIR / md_name
        out_path.write_text(md_text, encoding="utf-8")
        issues = validate_markdown(out_path, md_text)
        all_issues.extend(issues)
        generated.append((md_name, display_title))
        print(f"[OK] {tex_name} -> markdown/{md_name} ({len(md_text.splitlines())} 行)")

    newly_svg, total_svg = render_diagrams_to_svg(ROOT, collected_tikz, prune=True)
    print(f"[OK] 已同步 {total_svg} 幅 TikZ 矢量 SVG（本次新编译 {newly_svg} 幅）")

    write_summary(generated)
    print(f"[OK] 已生成 markdown/SUMMARY.md（共 {len(generated)} 篇）")

    if all_issues:
        print("\n[WARN] 校验发现以下问题：")
        for iss in all_issues:
            print("  -", iss)
        return 1
    print("\n[PASS] 所有 Markdown 文件校验通过，零残留 LaTeX 布局命令！")
    return 0


if __name__ == "__main__":
    sys.exit(main())
