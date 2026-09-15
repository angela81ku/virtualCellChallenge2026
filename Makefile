# 所有常用指令的唯一入口。兩人跑同樣的指令, 結果才可比。
.PHONY: help install test lint fmt check inspect report clean

help:  ## 顯示這份說明
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) \
		| awk 'BEGIN{FS=":.*?## "};{printf "  \033[36m%-12s\033[0m %s\n",$$1,$$2}'

install:  ## 建環境 (照 uv.lock 裝, 與 CI 完全一致)
	uv sync --all-extras

test:  ## 跑測試 (不需要 631 MB 的 h5ad)
	uv run pytest tests/ -q

lint:  ## 檢查格式與型別
	uv run ruff check .
	uv run ruff format --check .
	uv run mypy src/ --ignore-missing-imports

fmt:  ## 自動修正格式
	uv run ruff check . --fix
	uv run ruff format .

check: lint test  ## lint + test, 等同 CI 跑的東西

inspect:  ## 盤點官方對照資料 (需要 data/controls/)
	uv run python scripts/00_inspect_controls.py

report:  ## 執行 notebooks/ 並產出可分享的 HTML 到 reports/
	uv run python scripts/90_render_report.py

clean:  ## 清掉快取與產生物
	rm -rf .pytest_cache .ruff_cache .mypy_cache reports/*.html reports/*.ipynb
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
