#!/usr/bin/env python3
"""fix_tex_issues.py — 自动扫描并修复 tikzcd 标签未括逗号、目录书签数学公式、代码块注释特殊字符。"""
import pathlib
import re
import sys

DEFAULT_CH_DIR = (
    pathlib.Path(__file__).resolve().parent.parent.parent
    / "volumes"
    / "vol1-category-theory"
    / "latex"
    / "chapters"
)


def fix_tikzcd_commas(text: str) -> tuple[str, int]:
    count = 0

    def fix_block(m: re.Match) -> str:
        nonlocal count
        blk = m.group(0)

        def fix_arrow(ma: re.Match) -> str:
            nonlocal count
            opts = ma.group(1)

            def fix_quote(mq: re.Match) -> str:
                nonlocal count
                lbl = mq.group(1)
                if "," in lbl and not (lbl.startswith("{") and lbl.endswith("}")):
                    count += 1
                    return '"{' + lbl + '}"'
                return mq.group(0)

            new_opts = re.sub(r'"([^"]*)"', fix_quote, opts)
            return ma.group(0)[: ma.start(1) - ma.start(0)] + new_opts + "]"

        return re.sub(r"\\(?:ar|arrow)\[([^\]]*)\]", fix_arrow, blk)

    new_text = re.sub(r"\\begin\{tikzcd\}.*?\\end\{tikzcd\}", fix_block, text, flags=re.S)
    return new_text, count


def math_to_plain_bookmark(expr: str) -> str:
    s = expr.strip("$")
    repls = [
        (r"\\cat\{([^{}]+)\}", r"\1"),
        (r"\\Set\b", "Set"),
        (r"\\Grp\b", "Grp"),
        (r"\\Ab\b", "Ab"),
        (r"\\Mon\b", "Mon"),
        (r"\\Ring\b", "Ring"),
        (r"\\CRing\b", "CRing"),
        (r"\\Vect\b", "Vect"),
        (r"\\FdVect\b", "FdVect"),
        (r"\\Top\b", "Top"),
        (r"\\Pos\b", "Pos"),
        (r"\\Cat\b", "Cat"),
        (r"\\Hask\b", "Hask"),
        (r"\\Sh\b", "Sh"),
        (r"\\Hom\b", "Hom"),
        (r"\\Lan\b", "Lan"),
        (r"\\Ran\b", "Ran"),
        (r"\\op\b", "^op"),
        (r"\\adj\b", " ⊣ "),
        (r"\\iso\b", " ≅ "),
        (r"\\eqv\b", " ≃ "),
        (r"\\mathbf\{([^{}]+)\}", r"\1"),
        (r"\\mathcal\{([^{}]+)\}", r"\1"),
        (r"\\mathrm\{([^{}]+)\}", r"\1"),
        (r"\\operatorname\{([^{}]+)\}", r"\1"),
        (r"\\lambda", "λ"),
        (r"\\infty", "∞"),
        (r"\\Omega", "Ω"),
        (r"\\times", "×"),
        (r"\\otimes", "⊗"),
        (r"\\to", "→"),
        (r"\\Rightarrow", "⇒"),
        (r"\\_", "_"),
    ]
    for p, r in repls:
        s = re.sub(p, r, s)
    s = re.sub(r"[{}]", "", s)
    return s.strip()


def fix_heading_math(text: str) -> tuple[str, int]:
    count = 0
    out_lines = []
    for ln in text.splitlines():
        m = re.match(r"^(\s*\\(?:chapter|section|subsection)\*?\{)(.*)(\}\s*)$", ln)
        if m and "$" in m.group(2) and "texorpdfstring" not in m.group(2):
            prefix, title, suffix = m.group(1), m.group(2), m.group(3)

            def repl_math(mm: re.Match) -> str:
                nonlocal count
                count += 1
                plain = math_to_plain_bookmark(mm.group(0))
                return f"\\texorpdfstring{{{mm.group(0)}}}{{{plain}}}"

            new_title = re.sub(r"\$[^$]+\$", repl_math, title)
            out_lines.append(prefix + new_title + suffix)
        else:
            out_lines.append(ln)
    return "\n".join(out_lines) + "\n", count


def fix_code_comments(text: str) -> tuple[str, int]:
    """因 listings 开启 texcl=true 以便中文注释排版，将注释里的裸 _ / ^ / # / % / & / $ 转为安全纯文本写法。"""
    count = 0
    lines = text.splitlines()
    in_code = False
    out = []
    code_envs = r"haskellcode|tscode|pythoncode|juliacode|leancode|rustcode"
    for ln in lines:
        if re.search(rf"\\begin\{{({code_envs})\}}", ln):
            in_code = True
            out.append(ln)
            continue
        if re.search(rf"\\end\{{({code_envs})\}}", ln):
            in_code = False
            out.append(ln)
            continue
        if in_code:
            mc = re.search(r"(--|//|#)(.*)$", ln)
            if mc:
                before = ln[: mc.start()]
                marker = mc.group(1)
                comment = mc.group(2)
                # 如果注释中没有 $，把裸 _ ^ # % & 转义；如果有成对 $...$，仅保护数学外的 _
                if "$" not in comment:
                    new_c = comment
                    new_c = re.sub(r"(?<!\\)_", r"\\_", new_c)
                    new_c = re.sub(r"(?<!\\)#", r"\\#", new_c)
                    new_c = re.sub(r"(?<!\\)%", r"\\%", new_c)
                    new_c = re.sub(r"(?<!\\)&", r"\\&", new_c)
                    new_c = re.sub(r"(?<!\\)\^", r"\\^{}", new_c)
                    if new_c != comment:
                        count += 1
                        ln = before + marker + new_c
                else:
                    # 偶数个 $ 保留数学，奇数个 $ 说明是 Haskell 的 $ 运算符！转义为 \$
                    if len(re.findall(r"(?<!\\)\$", comment)) % 2 != 0:
                        new_c = re.sub(r"(?<!\\)\$", r"\\$", comment)
                        new_c = re.sub(r"(?<!\\)_", r"\\_", new_c)
                        count += 1
                        ln = before + marker + new_c
        out.append(ln)
    return "\n".join(out) + "\n", count


def main() -> None:
    ch_dir = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_CH_DIR
    if not ch_dir.exists():
        print(f"[ERR] Chapters directory not found: {ch_dir}")
        sys.exit(1)
    for p in sorted(ch_dir.glob("*.tex")):
        s = p.read_text(encoding="utf-8")
        s, n1 = fix_tikzcd_commas(s)
        s, n2 = fix_heading_math(s)
        s, n3 = fix_code_comments(s)
        if n1 or n2 or n3:
            p.write_text(s, encoding="utf-8")
            print(f"{p.name:<40} tikzcd_commas={n1} heading_math={n2} code_comments={n3}")


if __name__ == "__main__":
    main()
