#!/usr/bin/env python3
"""tex_accents.py — 将 LaTeX 文本重音命令转换为 Unicode 字母（各 Markdown 转换脚本共用）。"""

from __future__ import annotations

import re
import unicodedata

_COMBINING = {
    "`": "\u0300", "'": "\u0301", "^": "\u0302", "~": "\u0303", '"': "\u0308",
    "u": "\u0306", "v": "\u030c", "H": "\u030b", "c": "\u0327", "k": "\u0328",
}
_LETTERS = {"aa": "å", "AA": "Å", "l": "ł", "L": "Ł"}

_ACCENT_RE = re.compile(
    r"""\\(?:([`'^"~])(?:\{(\\i|[A-Za-z])\}|(\\i(?![A-Za-z])|[A-Za-z]))"""
    r"""|([uvHck])\{(\\i|[A-Za-z])\})"""
)
_LETTER_RE = re.compile(r"\\(aa|AA|l|L)(?![A-Za-z])")


def _compose(m: re.Match) -> str:
    base = (m.group(2) or m.group(3) or m.group(5)).replace("\\i", "i")
    ch = unicodedata.normalize("NFC", base + _COMBINING[m.group(1) or m.group(4)])
    return ch if len(ch) == 1 else m.group(0)


def convert_accents(text: str) -> str:
    """合成 \\'e、\\H{o}、\\v{C} 等重音命令；没有对应 Unicode 字母的保持原样。"""
    text = _ACCENT_RE.sub(_compose, text)
    return _LETTER_RE.sub(lambda m: _LETTERS[m.group(1)], text)
