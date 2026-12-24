"""Audit the ten-volume TeX/Markdown pairs, term anchors, and published PDFs.

Run after building the volumes. Does not execute code from the manuscripts.
"""
import argparse
from collections import Counter
from pathlib import Path
import re
from urllib.parse import unquote

import pymupdf as pdf

if __package__:
    from .build_book import (
        _chapter_exercise_bookmarks,
        collect_exercise_boxes,
        collect_solution_boxes,
        exercise_heading,
    )
else:
    from build_book import (
        _chapter_exercise_bookmarks,
        collect_exercise_boxes,
        collect_solution_boxes,
        exercise_heading,
    )

ROOT = Path(__file__).resolve().parents[2]
CROSS = re.compile(r"卷([零〇一二三四五六七八九十])·?\s*(?:第|Ch\.)[~\s]*(\d+(?:(?:、|--|–)\d+)*)")
ORDINAL = "〇一二三四五六七八九十"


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
    expected = []
    ex_chapters = 0
    for i in range(1, count + 1):
        source, = src.glob(f"{i:02}_*.tex")
        text = read(source)
        require(f"\\label{{ch:{i}}}" in text, f"{source.name} missing chapter label")
        ex_blocks = re.findall(r"\\begin\{exercises\}(.*?)\\end\{exercises\}", text, re.S)
        require(len(ex_blocks) <= 1, f"{source.name} multiple exercises blocks")
        ch_expected = []
        if ex_blocks:
            questions = re.findall(
                r"\\item\s*(?:\\label\{[^}]+\})?\s*\\(?:easy|med|hard|codeex)\b",
                ex_blocks[0],
            )
            ch_expected = [f"{i}.{j}" for j in range(1, len(questions) + 1)]
            if ch_expected:
                ex_chapters += 1
        expected.extend(ch_expected)
        if md.exists():
            matches = list(md.glob(f"{i:02}-*.md"))
            if matches:
                page, = matches
                printed = re.findall(r"^\d+\. \*\*(\d+\.\d+)\*\*", read(page), re.M)
                require(
                    printed == ch_expected,
                    f"{page.name} misplaced exercise numbers: {printed} vs {ch_expected}",
                )
                require(f"./{page.name}" in read(md / "SUMMARY.md"), f"Missing summary link: {page}")
    tex_solutions = re.findall(r"\\begin\{solution\}\[([^\]]*)\]", corpus)
    numbers = [re.sub(r"\\ref\{ex:ch(\d+)-(\d+)\}", r"\1.\2", x) for x in tex_solutions]
    require(
        Counter(numbers) == Counter(expected),
        f"{volume.name} answer numbering: {Counter(numbers) - Counter(expected)} / {Counter(expected) - Counter(numbers)}",
    )
    if (md / "solutions.md").exists():
        html_source = read(md / "solutions.md")
        solutions = re.findall(r"^(?:### |\*\*)(\d+\.\d+)(?:\.\*\*|$)", html_source, re.M)
        require(
            solutions == expected,
            f"{volume.name} Markdown answers out of order: {solutions} vs {expected}",
        )
        require(r"\IfFileExists" not in html_source, f"{volume.name} unexpanded conditional")
    for roman, group in CROSS.findall(corpus):
        roman_key = "〇" if roman == "零" else roman
        for chapter in re.findall(r"\d+", group):
            require((roman_key, int(chapter)) in chapters, f"{volume.name} missing chapter {roman}.{chapter}")
    print(
        f"{volume.name}: {count} chapters, {len(expected)} pairs ({ex_chapters} ex-ch), "
        f"{len(refs)} refs, {len(index)} terms, {len(CROSS.findall(corpus))} chapter references"
    )
    return len(refs), len(index), len(CROSS.findall(corpus)), len(expected), ex_chapters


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
            context = f"{doc.name} p.{page.number + 1} {link}"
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
        for i in range(1, count + 1):
            require(f"chapter.{i}" in labels, f"{main} missing chapter {i}")
        exercises = _chapter_exercise_bookmarks(book)
        ex_chs = []
        for ch, item in exercises:
            page = book[item[2] - 1]
            exercise_heading(page)
            require(item[3].get("nameddest", "").startswith("section*."), f"{main} stale anchor {ch}")
            ex_chs.append(ch)
        keys = [
            int(m[1]) for _, title, _ in answers.get_toc()
            if (m := re.search(r"第\s*(\d+)\s*章", title))
        ]
        require(keys == ex_chs, f"{sol} chapter sequence {keys} vs {ex_chs}")
        status = check_links(book) + check_links(answers, book)
        print(f"{volume.name} PDF {len(book)}+{len(answers)} {dict(status)}")
        return len(book), len(answers), status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--text-only", action="store_true")
    parser.add_argument("--combined", type=Path, help="Also inspect an edition with answers appended")
    args = parser.parse_args()
    all_vols = [next((ROOT / "volumes").glob(f"vol{i:02d}-*")) for i in range(0, 11)]
    active = []
    for v_idx, d in enumerate(all_vols, 0):
        ch_files = sorted(
            f for f in (d / "latex" / "chapters").glob("[0-9][0-9]_*.tex")
            if not f.name.startswith("00_")
        )
        if ch_files:
            active.append((v_idx, d, len(ch_files)))
    chapters = {(ORDINAL[v_idx], i) for v_idx, _, n in active for i in range(1, n + 1)}
    volumes = [d for _, d, _ in active]
    counts = [n for _, _, n in active]
    stats = [audit_text(d, n, chapters) for d, n in zip(volumes, counts)]
    total_refs, total_terms, total_cross, total_expected_pairs, total_ex_chs = map(sum, zip(*stats))
    print(
        f"Series totals: {len(volumes)} active vols, {sum(counts)} chapters, "
        f"{total_expected_pairs} pairs ({total_ex_chs} ex-ch), "
        f"{total_refs} refs, {total_terms} terms, {total_cross} chapter references"
    )
    if args.text_only:
        return
    results = [audit_pdf(d, n) for d, n in zip(volumes, counts)]
    main_pages, sol_pages, counters = zip(*results)
    with pdf.open(ROOT / "超级数学.pdf") as book, pdf.open(ROOT / "超级数学_习题全解.pdf") as answers:
        front = len(book) - sum(main_pages)
        require(front >= 2 and len(answers) == 1 + sum(sol_pages), "Omnibus page counts")
        roots = [page for level, title, page in book.get_toc() if level == 1 and "卷《" in title]
        expected = [front + sum(main_pages[:i]) + 1 for i in range(len(volumes))]
        require(roots == expected, f"Volume bookmarks {roots} vs {expected}")
        status = check_links(book) + check_links(answers, book)
        require(status["remote"] >= sum(c["remote"] for c in counters), "Lost answer links")
        vol_ex_boxes = []
        vol_sol_boxes = []
        for d in volumes:
            m_pdf, = [f for f in d.glob("*.pdf") if "_" not in f.name]
            s_pdf = d / (m_pdf.stem + "_习题全解.pdf")
            with pdf.open(m_pdf) as md, pdf.open(s_pdf) as sd:
                vol_ex_boxes.append(collect_exercise_boxes(md))
                vol_sol_boxes.append(collect_solution_boxes(sd))
        total_pairs = sum(len(b) for b in vol_ex_boxes)
        require(
            total_pairs == total_expected_pairs,
            f"Expected {total_expected_pairs} exercise boxes, got {total_pairs}",
        )
        for vi, (ex_b, sol_b) in enumerate(zip(vol_ex_boxes, vol_sol_boxes)):
            require(set(ex_b) == set(sol_b), f"Box parity mismatch {volumes[vi].name}")
            m_off = front + sum(main_pages[:vi])
            s_off = 1 + sum(sol_pages[:vi])
            for ck, (sol_pg, sol_rect) in sol_b.items():
                ex_pg, _ = ex_b[ck]
                matches = [
                    lk for lk in answers[s_off + sol_pg].get_links()
                    if lk["kind"] == pdf.LINK_GOTOR
                    and lk["page"] == m_off + ex_pg
                    and lk["from"].intersects(sol_rect)
                ]
                require(len(matches) == 1, f"Solutions omnibus back-link mismatch {volumes[vi].name} {ck}")
        print(f"Omnibus {len(book)}+{len(answers)} {dict(status)} · {total_pairs} exact back-links")
        if args.combined:
            with pdf.open(args.combined) as combined:
                require(len(combined) == len(book) + sum(sol_pages), "Combined page count")
                merged = check_links(combined)
                require(not merged["remote"], "External answer links remain")
                contents = combined.get_toc(False)
                exercises = [x for x in contents if x[1].strip() == "本章习题"]
                keys = [x for x in contents if x[0] == 3 and x[2] > len(book)]
                require(
                    len(keys) == len(exercises) == total_ex_chs,
                    f"Missing exercise navigation: {len(keys)}/{len(exercises)}/{total_ex_chs}",
                )
                for item, key in zip(exercises, keys):
                    page = combined[item[2] - 1]
                    box = exercise_heading(page)
                    matches = [
                        link for link in page.get_links()
                        if link["kind"] == pdf.LINK_GOTO
                        and link["page"] == key[2] - 1
                        and link["from"].intersects(box)
                    ]
                    require(
                        len(matches) == 1 and abs(matches[0]["to"] - key[3]["to"]) < 0.5,
                        f"Wrong answer link p.{item[2]} → {key[1]} p.{key[2]}",
                    )
                for vi, (ex_b, sol_b) in enumerate(zip(vol_ex_boxes, vol_sol_boxes)):
                    m_off = front + sum(main_pages[:vi])
                    s_off = len(book) + sum(sol_pages[:vi])
                    for ck, (ex_pg, ex_rect) in ex_b.items():
                        sol_pg, sol_rect = sol_b[ck]
                        fwd = [
                            lk for lk in combined[m_off + ex_pg].get_links()
                            if lk["kind"] == pdf.LINK_GOTO
                            and lk["page"] == s_off + sol_pg
                            and lk["from"].intersects(ex_rect)
                        ]
                        bwd = [
                            lk for lk in combined[s_off + sol_pg].get_links()
                            if lk["kind"] == pdf.LINK_GOTO
                            and lk["page"] == m_off + ex_pg
                            and lk["from"].intersects(sol_rect)
                        ]
                        require(
                            len(fwd) == 1 and len(bwd) == 1,
                            f"Combined bidirectional exercise link mismatch {volumes[vi].name} {ck}",
                        )
                require(
                    merged["internal"] == status["internal"] + status["remote"] + len(keys) + total_pairs,
                    "Link count changed when combining editions",
                )
                print(
                    f"Combined {len(combined)} {dict(merged)} · "
                    f"{len(keys)} chapter + {total_pairs} bidirectional exercise links"
                )


if __name__ == "__main__":
    main()
