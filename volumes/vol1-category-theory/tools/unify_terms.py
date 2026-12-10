#!/usr/bin/env python3
"""unify_terms.py — 全书 \ncong 符号修复与中文范畴论术语大一统脚本。"""
import pathlib

CH_DIR = pathlib.Path(__file__).resolve().parent.parent / "latex" / "chapters"
FILES = [p for p in sorted(CH_DIR.glob("*.tex")) if p.name != "app_d_index.tex"]

REPLS = [
    (r"\not\iso", r"\ncong"),
    (r"\not\cong", r"\ncong"),
    ("余函子 / 跨函子（profunctor）", "副函子（profunctor）"),
    ("余函子 / profunctor", "副函子 / profunctor"),
    ("余函子（Profunctor）", "副函子（Profunctor）"),
    ("两个余函子", "两个副函子"),
    ("跨函子", "副函子"),
    ("余么半群", "余幺半群"),
    ("么半群", "幺半群"),
    ("么半范畴", "幺半范畴"),
    ("万有性质", "泛性质"),
    ("万有唯一性", "泛唯一性"),
    ("万有箭头", "泛箭头"),
    ("万有元素", "泛元素"),
    ("共变", "协变"),
    ("反变", "逆变"),
    ("忘却函子", "遗忘函子"),
    ("薄范畴", "瘦范畴"),
    ("触须运算", "须饰运算"),
    ("右触须", "右须饰"),
    ("左触须", "左须饰"),
    ("反射同构", "反映同构"),
    ("反射（reflect）", "反映（reflect）"),
    ("反射并（", "反映并（"),
    ("保持/反射/创造", "保持/反映/创造"),
    ("“邪恶”与等价不变性", "“恶”与等价不变性"),
    ("邪恶（evil）", "“恶（evil）”"),
    ("交换律 / Interchange Law", "互换律 / Interchange Law"),
    ("通过交换律", "通过互换律"),
    ("横向复合与交换律", "横向复合与互换律"),
    ("中四交错律", "中四互换律"),
    ("双函子交错律", "双函子互换律"),
    ("严格 2-范畴与交错律", "严格 2-范畴与互换律"),
    ("2-范畴交错律", "2-范畴互换律"),
    ("、交错律", "、互换律"),
]

total = 0
for p in FILES:
    s = p.read_text(encoding="utf-8")
    orig = s
    cnt = 0
    for old, new in REPLS:
        n = s.count(old)
        if n:
            s = s.replace(old, new)
            cnt += n
    if s != orig:
        p.write_text(s, encoding="utf-8")
        total += cnt
        print(f"{p.name:<42} unified {cnt:3d} occurrences")
print(f"TOTAL UNIFIED: {total}")
