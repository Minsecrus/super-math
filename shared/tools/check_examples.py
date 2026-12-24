"""Run the exact code blocks printed in volumes 5 and 6 (trusted source only)."""
import argparse
import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]


def run(volume: int, temp: Path, chapter: int | None = None) -> int:
    base = next((ROOT / "volumes").glob(f"vol{volume:02d}-*/latex/chapters"))
    if chapter is not None:
        chapters = [chapter]
    else:
        chapters = sorted(int(p.name[:2]) for p in base.glob("[0-9][0-9]_*.tex") if not p.name.startswith("00_"))
    count = 0
    for i in chapters:
        sol = base / f"_sol_{i:02d}.tex"
        files = [next(base.glob(f"{i:02d}_*.tex"))] + ([sol] if sol.exists() else [])
        for file in files:
            source = file.read_text(encoding="utf-8")
            blocks = re.findall(r"\\begin\{(python|rust)code\}(?:\[[^\]]*\])?\s*\n(.*?)\\end\{\1code\}", source, re.S)
            if len(blocks) < 1:
                raise ValueError(f"Expected at least 1 runnable code block in {file}, found {len(blocks)}")
            for idx, (lang, code) in enumerate(blocks, 1):
                print(f"{file.name} #{idx} · {lang}", flush=True)
                if lang == "rust":
                    rust = temp / "example.rs"
                    rust.write_text(code, "utf-8")
                    target = temp / ("example.exe" if sys.platform == "win32" else "example")
                    subprocess.run(
                        ["rustc", "--edition=2021", rust, "-o", target],
                        cwd=temp,
                        check=True,
                        timeout=90,
                    )
                    cmd = [target]
                else:
                    cmd = [sys.executable, "-I", "-c", code]
                subprocess.run(cmd, cwd=temp, check=True, timeout=120)
                count += 1
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--volume", type=int, choices=(2, 6, 7, 8, 9, 10), help="Run only one volume")
    parser.add_argument("--chapter", type=int, choices=range(1, 21), metavar="N", help="Run only chapter N (1..20)")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        volumes = [args.volume] if args.volume else [2, 6, 7, 8, 9, 10]
        passed = sum(run(v, Path(tmp), args.chapter) for v in volumes)
    print(f"{passed} examples passed")
