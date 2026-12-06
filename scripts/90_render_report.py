#!/usr/bin/env python3
"""Execute the `# %%` scripts in notebooks/ and render them as shareable single-file HTML.

    uv run python scripts/90_render_report.py                    # all of them
    uv run python scripts/90_render_report.py 01_explore_controls  # just one

Why not just tell people to run jupytext/nbconvert themselves:
  - execution order and timeouts must be fixed, or the two of us get incomparable reports
  - figures must be inlined as base64 in a single file, so nothing is missing when shared
  - output goes to a fixed reports/ directory, excluded from version control (inlined images are
  large)
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import jupytext
import nbformat
from nbconvert import HTMLExporter
from nbconvert.preprocessors import ExecutePreprocessor

REPO_ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK_DIR = REPO_ROOT / "notebooks"
OUTPUT_DIR = REPO_ROOT / "reports"
TIMEOUT_SEC = 1800


def render(src: Path, keep_ipynb: bool = False) -> Path:
    print(f"→ {src.relative_to(REPO_ROOT)}")
    nb = jupytext.read(src)

    started = time.time()
    ExecutePreprocessor(timeout=TIMEOUT_SEC, kernel_name="python3").preprocess(
        nb, {"metadata": {"path": str(REPO_ROOT)}}
    )
    print(f"  finished in {time.time() - started:.0f}s")

    OUTPUT_DIR.mkdir(exist_ok=True)
    if keep_ipynb:
        ipynb = OUTPUT_DIR / f"{src.stem}.ipynb"
        nbformat.write(nb, ipynb)
        print(f"  {ipynb.relative_to(REPO_ROOT)}")

    exporter = HTMLExporter()
    exporter.exclude_input_prompt = True
    exporter.exclude_output_prompt = True
    body, _ = exporter.from_notebook_node(nb)

    out = OUTPUT_DIR / f"{src.stem}.html"
    out.write_text(body, encoding="utf-8")
    print(f"  {out.relative_to(REPO_ROOT)}  ({out.stat().st_size / 1e6:.1f} MB)")
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "names", nargs="*", help="notebook filenames (without .py); all of them if omitted"
    )
    ap.add_argument("--keep-ipynb", action="store_true", help="also keep the .ipynb")
    args = ap.parse_args()

    sources = (
        [NOTEBOOK_DIR / f"{n}.py" for n in args.names]
        if args.names
        else sorted(NOTEBOOK_DIR.glob("*.py"))
    )
    missing = [s for s in sources if not s.exists()]
    if missing:
        print("not found:", ", ".join(str(m) for m in missing), file=sys.stderr)
        return 1
    if not sources:
        print("no .py files in notebooks/", file=sys.stderr)
        return 1

    for src in sources:
        render(src, keep_ipynb=args.keep_ipynb)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
