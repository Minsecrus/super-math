"""Audit the six TeX/Markdown pairs, term anchors, and published PDFs.

Run after building the volumes. Does not execute code from the manuscripts.
"""
import argparse
from collections import Counter
from pathlib import Path
import re
from urllib.parse import unquote

import pymupdf as pdf

if __package__:
    from .build_book import exercise_heading
else:
    from build_book import exercise_heading

ROOT = Path(__file__).resolve().parents[2]
COUNTS = (18, 21, 20, 20, 20, 20)
CROSS = re.compile(r"卷([一二三四五六])·?\s*(?:第|Ch\.)[~\s]*(\d+(?:(?:、|--|–)\d+)*)")
ORDINAL = "〇一二三四五六"


def read(path):
    return path.read_text(encoding="utf-8-sig")


def require(test, message):
    if not test:
        raise ValueError(message)


def audit_text(volume, count, chapters):
    src = volume / "latex" / "chapters"
    md = volume / "markdown"
    corpus = "\n".join(read(file) for file in sorted(src.glob("*.tex")))
    corpus = re.sub(r"(?m)(?<!\\)%.*$", "", corpus)
    labels = re.findall(r"\\(?:label|idxtarget)\{([^}]+)\}", corpus)
    refs = re.findall(r"\\(?:eqref|ref|pageref|cref)\{([^}#]+)\}", corpus)
    index = re.findall(r"\\catindexitem\[([^\]]+)\]", corpus)
    anchors = re.findall(r"\\idxtarget\{([^}]+)\}", corpus)
    missing = set(refs) - set(labels)
    require(not missing, f"{volume.name} undefined TeX references {missing}")
    require(len(labels) == len(set(labels)), f"{volume.name} duplicate labels")
    require(Counter(anchors) == Counter(index), f"{volume.name} index targets differ")
    expected = [f"{i}.{j}" for i in range(1, count+1) for j in range(1, 7)]
    tex_solutions = re.findall(r"\\begin\{solution\}\[([^\]]*)\]", corpus)
    numbers = [re.sub(r"\\ref\{ex:ch(\d+)-(\d+)\}", r"\1.\2", x) for x in tex_solutions]
    require(Counter(numbers) == Counter(expected), f"{volume.name} answer numbering")
    html_source = read(md / "solutions.md")
    solutions = re.findall(r"^(?:### |\*\*)(\d+\.\d+)(?:\.\*\*|$)", html_source, re.M)
    require(solutions == expected, f"{volume.name} Markdown answers out of order")
    require(r"\IfFileExists" not in html_source, f"{volume.name} unexpanded conditional")
    for i in range(1, count+1):
        source, = src.glob(f"{i:02}_*.tex")
        page, = md.glob(f"{i:02}-*.md")
        text = read(source)
        require(f"\\label{{ch:{i}}}" in text, f"{source.name} missing chapter label")
        exercises, = re.findall(r"\\begin\{exercises\}(.*?)\\end\{exercises\}", text, re.S)
        questions = re.findall(r"\\item\s*(?:\\label\{[^}]+\})?\s*\\(?:easy|med|hard|codeex)\b", exercises)
        require(len(questions) == 6, f"{source.name} expected six exercises")
        # The two new volumes repeat each prompt verbatim above its solution.
        if volume.name.startswith(("vol5-", "vol6-")):
            prompts = re.findall(r"\\(?:easy|med|hard|codeex)\s+(.+?)(?=\\item|\Z)", exercises, re.S)
            answer_source = read(src / f"_sol_{i:02}.tex")
            repeated = re.findall(r"\\textbf\{(.*?)\}\s*\n\n", answer_source, re.S)
            def normalize(items):
                return [re.sub(r"\s+", "", text) for text in items]
            require(normalize(prompts) == normalize(repeated), f"{source.name} problem text differs")
        printed = re.findall(r"^\d+\. \*\*(\d+\.\d+)\*\*", read(page), re.M)
        require(printed == expected[(i-1)*6:i*6], f"{page.name} misplaced exercise numbers")
        require(f"./{page.name}" in read(md/"SUMMARY.md"), f"Missing summary link: {page}")
    for roman, group in CROSS.findall(corpus):
        for chapter in re.findall(r"\d+", group):
            require((roman, int(chapter)) in chapters, f"{volume.name} missing chapter {roman}.{chapter}")
    print(f"{volume.name}: {count} chapters, {len(expected)} pairs, {len(refs)} refs, "
          f"{len(index)} terms, {len(CROSS.findall(corpus))} chapter references")
    return len(refs), len(index), len(CROSS.findall(corpus))


def check_links(doc, target=None):
    """Check both named links produced by XeTeX and destinations remapped by PyMuPDF."""
    names = target.resolve_names() if target else {}
    links = Counter()
    bookmarks = doc.get_toc()
    for _, title, page in bookmarks:
        require(1 <= page <= len(doc), f"{doc.name} bookmark outside book: {title}")
    for page in doc:
        for link in page.get_links():
            kind = link["kind"]
            context = f"{doc.name} p.{page.number+1} {link}"
            if kind in (pdf.LINK_GOTO, pdf.LINK_NAMED):
                require(0 <= link.get("page", -1) < len(doc), context)
                links["internal"] += 1
            elif kind in (pdf.LINK_GOTOR, pdf.LINK_LAUNCH):
                file, _, dest = unquote(link.get("file", "")).partition("#nameddest=")
                require(target and Path(file).name == Path(target.name).name, context)
                if dest:
                    require(dest in names and 0 <= names[dest]["page"] < len(target), context)
                else:
                    require(0 <= link.get("page", -1) < len(target), context)
                links["remote"] += 1
            elif kind == pdf.LINK_URI:
                require(link.get("uri"), context)
                links["web"] += 1
            else:
                raise ValueError(context)
    links["bookmarks"] += len(bookmarks)
    return links


def audit_pdf(volume, count):
    main, = [f for f in volume.glob("*.pdf") if "_" not in f.name]
    sol = volume / (main.stem + "_习题全解.pdf")
    with pdf.open(main) as book, pdf.open(sol) as answers:
        labels = book.resolve_names()
        exercises = [x for x in book.get_toc(False) if x[1].strip() == "本章习题"]
        require(len(exercises) == count, f"{main}: exercise bookmarks")
        for i, item in enumerate(exercises, 1):
            require(f"chapter.{i}" in labels, f"{main} missing chapter {i}")
            page = book[item[2]-1]
            exercise_heading(page)
            require(item[3].get("nameddest", "").startswith("section*."), f"{main} stale anchor {i}")
        keys = [int(m[1]) for _, title, _ in answers.get_toc()
                if (m := re.search(r"第\s*(\d+)\s*章", title))]
        require(keys == list(range(1, count+1)), f"{sol} chapter sequence")
        status = check_links(book) + check_links(answers, book)
        print(f"{volume.name} PDF {len(book)}+{len(answers)} {dict(status)}")
        return len(book), len(answers), status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--text-only", action="store_true")
    parser.add_argument("--combined", type=Path, help="Also inspect an edition with answers appended")
    args = parser.parse_args()
    chapters = {(ORDINAL[v], i) for v, n in enumerate(COUNTS, 1) for i in range(1, n+1)}
    volumes = [next((ROOT/"volumes").glob(f"vol{i}-*")) for i in range(1, 7)]
    stats = [audit_text(d, n, chapters) for d, n in zip(volumes, COUNTS)]
    print("Series totals (refs, terms, chapter references):", *map(sum, zip(*stats)))
    if args.text_only:
        return
    results = [audit_pdf(d, n) for d, n in zip(volumes, COUNTS)]
    main_pages, sol_pages, counters = zip(*results)
    with pdf.open(ROOT/"超级数学.pdf") as book, pdf.open(ROOT/"超级数学_习题全解.pdf") as answers:
        front = len(book) - sum(main_pages)
        require(front >= 2 and len(answers) == 1 + sum(sol_pages), "Omnibus page counts")
        roots = [page for level, title, page in book.get_toc() if level == 1 and "卷《" in title]
        expected = [front + sum(main_pages[:i]) + 1 for i in range(6)]
        require(roots == expected, f"Volume bookmarks {roots} vs {expected}")
        status = check_links(book) + check_links(answers, book)
        require(status["remote"] == sum(c["remote"] for c in counters), "Lost answer links")
        print(f"Omnibus {len(book)}+{len(answers)} {dict(status)}")
        if args.combined:
            with pdf.open(args.combined) as combined:
                require(len(combined) == len(book) + sum(sol_pages), "Combined page count")
                merged = check_links(combined)
                require(not merged["remote"], "External answer links remain")
                # Several answers can start on the same page. Check the column and
                # vertical coordinate of each link against the corresponding bookmark.
                contents = combined.get_toc(False)
                exercises = [x for x in contents if x[1].strip() == "本章习题"]
                keys = [x for x in contents if x[0] == 3 and x[2] > len(book)]
                require(len(keys) == len(exercises) == sum(COUNTS), "Missing exercise navigation")
                for item, key in zip(exercises, keys):
                    page = combined[item[2]-1]
                    box = exercise_heading(page)
                    matches = [link for link in page.get_links()
                               if link["kind"] == pdf.LINK_GOTO and link["page"] == key[2]-1
                               and link["from"].intersects(box)]
                    require(len(matches) == 1 and abs(matches[0]["to"] - key[3]["to"]) < 0.5,
                            f"Wrong answer link p.{item[2]} → {key[1]} p.{key[2]}")
                require(merged["internal"] == status["internal"] + status["remote"] + len(keys),
                        "Link count changed when combining editions")
                print(f"Combined {len(combined)} {dict(merged)} · {len(keys)} exercise links")


if __name__ == "__main__":
    main()
