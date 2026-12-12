"""Build the reading edition of volumes 5 and 6 from their TeX source."""
import re
import sys
from pathlib import Path


def read(path):
    return path.read_text(encoding="utf-8-sig")


def write(path, content):
    text = re.sub(r"\n{3,}", "\n\n", content.strip()) + "\n"
    text = re.sub(r"(?m)[ \t]+$", "", text)
    prose = re.sub(r"\x60{3}.*?\x60{3}", "", text, flags=re.S)
    prose = re.sub(r"\\(?:begin|end)\{(?:[pbv]?matrix|aligned|cases)\}", "", prose)
    if re.search(r"\\(?:begin|end|section|item|label|ref|input|idxtarget)\b", prose):
        raise ValueError(f"Unconverted structural markup in {path}")
    path.write_text(text, encoding="utf-8", newline="\n")


def inline(text):
    text = re.sub(r"\\(?:label|idxtarget)\{[^}]*\}", "", text)
    text = re.sub(r"\\ref\{ch:(\d+)\}", r"\1", text)
    text = re.sub(r"\\textbf\{([^{}]*)\}", r"**\1**", text)
    text = re.sub(r"\\([RCNZQ])\b", r"\\mathbb{\1}", text)
    text = re.sub(r"\\par\b", "\n", text.replace(r"\noindent", ""))
    text = re.sub(r"\\quad (?=[第读A-Z])", "　", text)
    text = text.replace(r"\&", "&").replace("~\\ref", " \\ref")
    return re.sub(r"~(?=\d|章)", " ", text.strip())


def quote(head, body):
    return "\n> " + head + "\n" + "\n".join("> " + line for line in body.strip().splitlines()) + "\n"


def convert(source, number):
    """Handle the shared math boxes before converting the surrounding prose."""
    slots = []

    def code(m):
        fence = chr(96) * 3
        slots.append(f"{fence}{m[1]}\n{m[2].strip()}\n{fence}")
        return f"\n@@CODE{len(slots)-1}@@\n"

    source = re.sub(r"\\begin\{(rust|python)code\}(.*?)\\end\{\1code\}", code, source, flags=re.S)
    source = re.sub(r"\\(?:label|idxtarget)\{(?!ex:)[^}]*\}", "", source)
    source = re.sub(r"\\(?:markboth|addcontentsline).*", "", source)
    source = source.replace(r"\phantomsection", "")
    source = re.sub(r"\\section\*?\{([^{}]+)\}", r"\n## \1", source)
    source = re.sub(r"\\subsection\*?\{([^{}]+)\}", r"\n### \1", source)
    names = {"definition": "定义", "theorem": "定理", "example": "例", "proposition": "命题", "lemma": "引理"}
    count = 0

    # Math on its own line needs fence markers both in prose and inside quotes.
    source = re.sub(r"\\\[(.*?)\\\]", lambda m: "\n\n$$\n" + m[1].strip() + "\n$$\n\n", source, flags=re.S)

    def box(m):
        nonlocal count
        kind, title, body = m[1], m[2] or "", m[3].strip()
        if kind in names:
            count += 1
            level = "IMPORTANT" if kind != "definition" else "NOTE"
            return quote(f"[!{level}] {names[kind]} {number}.{count}　{title}", body)
        if kind == "proof":
            return "\n**证明**　" + body + r" $\blacksquare$" + "\n"
        if kind == "codemirror":
            return "\n### " + title + "\n\n" + body + "\n"
        tag, caption = {"intuition": ("TIP", "直觉"), "pitfall": ("WARNING", "误区"),
                        "masterbox": ("NOTE", "前后联系")}[kind]
        return quote(f"[!{tag}] " + (title or caption), body)

    source = re.sub(r"\\begin\{(intuition|definition|theorem|example|proposition|lemma|proof|codemirror|pitfall|masterbox)\}"
                    r"(?:\[([^\]]*)\])?(.*?)\\end\{\1\}", box, source, flags=re.S)

    def exercises(m):
        levels = {"easy": "基础", "med": "进阶", "hard": "挑战", "codeex": "编程"}
        items = re.findall(r"\\item\s*\\label\{ex:ch(\d+)-(\d+)\}\\(\w+)\s+(.*?)(?=\\item|\Z)", m[1], re.S)
        if [(int(n), int(i)) for n, i, *_ in items] != [(number, i) for i in range(1, 7)]:
            raise ValueError(f"Exercise numbers in chapter {number}")
        return "\n## 本章习题\n\n" + "\n".join(
            f"{i}. **{n}.{i}** **[{levels[level]}]** {body.strip()}" for n, i, level, body in items)

    source = re.sub(r"\\begin\{exercises\}(.*?)\\end\{exercises\}", exercises, source, flags=re.S)
    source = re.sub(r"\\begin\{solution\}\[\\ref\{ex:ch(\d+)-(\d+)\}\]\s*\\textbf\{(.*?)\}\s*\n\n",
                    lambda m: f"\n### {m[1]}.{m[2]}\n\n**{m[3].strip()}**\n\n", source, flags=re.S)
    source = inline(source.replace(r"\end{solution}", ""))
    for i, block in enumerate(slots):
        source = source.replace(f"@@CODE{i}@@", block)
    return source


def main(volume):
    src = volume / "latex" / "chapters"
    out = volume / "markdown"
    out.mkdir(exist_ok=True)
    title = read(volume / "README.md").split("《", 1)[1].split("》", 1)[0]
    summary = [f"# 《{title}》目录", ""]
    answers = ["# 配套习题全解（第 1–20 章全 120 题）"]
    num = 0
    for line in read(src.parent / "main.tex").splitlines():
        if m := re.match(r"\\partpage\{([^}]+)\}", line):
            summary.extend(["", "## " + m[1], ""])
        if not (m := re.match(r"(?:\\IfFileExists\{[^}]*\}\{)?\\input\{chapters/([^}]+)\}", line)):
            continue
        stem = m[1]
        content = read(src / (stem + ".tex"))
        slug = stem.replace("_", "-") + ".md"
        heading = re.search(r"\\chapter\*?\{([^}]+)\}", content)
        chapter = heading[1]
        if stem.startswith("app_d"):
            items = re.findall(r"\\catindexitem\[.*?\]\{([^{}]+)\}\{([^{}]+)\}", content)
            body = "\n".join(f"- **{en}** — {zh}" for en, zh in items)
        else:
            if stem.startswith("app_"):
                chapter = "附录 " + stem[4].upper() + " " + chapter
                if stem[4] == "a":
                    summary.extend(["", "## 附录与索引", ""])
            elif not stem.startswith("00"):
                num += 1
                if int(stem[:2]) != num:
                    raise ValueError(f"Chapter out of order: {stem}")
                chapter = f"第 {num} 章 " + chapter
                solution = convert(read(src / f"_sol_{num:02}.tex"), num)
                if re.findall(r"^### (\d+\.\d+)", solution, re.M) != [f"{num}.{i}" for i in range(1, 7)]:
                    raise ValueError(f"Solution numbers in chapter {num}")
                answers.append(solution)
            body = convert(content[heading.end():], num)
        write(out / slug, f"# {chapter}\n\n{body}")
        summary.append(f"- [{chapter}](./{slug})")
    if num != 20:
        raise ValueError("Expected 20 chapters")
    summary.extend(["", "## 独立配套册", "", "- [配套习题全解](./solutions.md)"])
    write(out / "SUMMARY.md", "\n".join(summary))
    write(out / "solutions.md", "\n\n".join(answers))
    print(f"{title} · {num} chapters, {num*6} solutions")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
