#!/usr/bin/env python3
"""把 notebooks/ 裡的 `# %%` 腳本執行後輸出成可分享的單檔 HTML。

    uv run python scripts/90_render_report.py                    # 全部
    uv run python scripts/90_render_report.py 01_explore_controls  # 指定一支

為什麼不直接叫使用者跑 jupytext/nbconvert:
  - 執行順序與逾時要固定, 兩人跑出來的報告才可比
  - 圖表要 base64 內嵌成單檔, 傳給別人不會缺圖
  - 產生物固定放 reports/ 並排除在版控外 (HTML 內嵌圖片會很大)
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
    print(f"  執行完成 {time.time() - started:.0f}s")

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
    ap.add_argument("names", nargs="*", help="notebook 檔名 (不含 .py)，省略則全部")
    ap.add_argument("--keep-ipynb", action="store_true", help="同時保留 .ipynb")
    args = ap.parse_args()

    sources = (
        [NOTEBOOK_DIR / f"{n}.py" for n in args.names]
        if args.names
        else sorted(NOTEBOOK_DIR.glob("*.py"))
    )
    missing = [s for s in sources if not s.exists()]
    if missing:
        print("找不到:", ", ".join(str(m) for m in missing), file=sys.stderr)
        return 1
    if not sources:
        print("notebooks/ 裡沒有 .py", file=sys.stderr)
        return 1

    for src in sources:
        render(src, keep_ipynb=args.keep_ipynb)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
