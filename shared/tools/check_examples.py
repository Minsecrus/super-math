"""Run the exact code blocks printed in volumes 5 and 6 (trusted source only)."""
import argparse
import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]


def run(volume, temp):
    base = next((ROOT / "volumes").glob(f"vol{volume}-*/latex/chapters"))
    count = 0
    for i in range(1, 21):
        for file in (next(base.glob(f"{i:02}_*.tex")), base / f"_sol_{i:02}.tex"):
            source = file.read_text(encoding="utf-8")
            blocks = re.findall(r"\\begin\{(python|rust)code\}\s*\n(.*?)\\end\{\1code\}", source, re.S)
            expected = 1 if file.name.startswith("_sol_") else 2
            if len(blocks) != expected:
                raise ValueError(f"Expected {expected} examples in {file}")
            for lang, code in blocks:
                print(f"{file.name} · {lang}", flush=True)
                if lang == "rust":
                    rust = temp / "example.rs"
                    rust.write_text(code, "utf-8")
                    target = temp / ("example.exe" if sys.platform == "win32" else "example")
                    subprocess.run(["rustc", "--edition=2021", rust, "-o", target],
                                   cwd=temp, check=True, timeout=90)
                    cmd = [target]
                else:
                    cmd = [sys.executable, "-I", "-c", code]
                subprocess.run(cmd, cwd=temp, check=True, timeout=120)
                count += 1
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--volume", type=int, choices=(5, 6))
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        volumes = [args.volume] if args.volume else [5, 6]
        passed = sum(run(v, Path(tmp)) for v in volumes)
    print(f"{passed} examples passed")
