#!/usr/bin/env python3
"""check_tex_log.py — 解析 XeLaTeX main.log 并输出 6 项质量门禁体检报告。"""
import pathlib
import re
import sys

log_path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parent.parent / "latex" / "main.log"
log = log_path.read_text(encoding="utf-8", errors="replace")

errors = re.findall(r"^! .*", log, re.M)
undef_ref = re.findall(r"Reference `.*?` on page .*? undefined|Citation `.*?` .*? undefined", log)
mult_lbl = re.findall(r"Label `.*?` multiply defined", log)
missing_ch = re.findall(r"Missing character:.*", log)
pkg_warn = re.findall(r"Package (?:fancyhdr|hyperref|amsthm) Warning:.*", log)
overfull = []
for m in re.finditer(r"Overfull \\hbox \(([0-9.]+)pt too wide\).*", log):
    pt = float(m.group(1))
    if pt >= 20.0:
        # 向前找最近的源文件上下文
        ctx = log[max(0, m.start() - 350) : m.end() + 180]
        src_files = re.findall(r"\((chapters/[A-Za-z0-9_]+\.tex)", ctx)
        src = src_files[-1] if src_files else "?"
        overfull.append((pt, src, m.group(0)))

pages = re.findall(r"Output written on .*?\((\d+) pages?", log)
pstr = pages[-1] if pages else "FAIL"
print(
    f"Pages={pstr} | Errors={len(errors)} | UndefRef={len(undef_ref)} | "
    f"MultLbl={len(mult_lbl)} | MissingChar={len(missing_ch)} | "
    f"PkgWarn={len(pkg_warn)} | Overfull>=20pt={len(overfull)}"
)
for name, arr in [
    ("ERR", errors),
    ("UNDEF", undef_ref),
    ("MULT", mult_lbl),
    ("MISS", missing_ch),
    ("WARN", pkg_warn),
]:
    for x in arr[:20]:
        print(f"  [{name}] {x}")
for pt, src, line in sorted(overfull, reverse=True)[:30]:
    print(f"  [OVER {pt:.1f}pt @ {src}] {line}")

if errors:
    print("\n--- LOG TAIL (last 35 lines) ---")
    print("\n".join(log.splitlines()[-35:]))

sys.exit(2 if any([errors, undef_ref, mult_lbl, missing_ch, pkg_warn, overfull]) else 0)
