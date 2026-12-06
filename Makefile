# The single entry point for every common command. Both of us run the same commands so results compare.
.PHONY: help install test lint fmt check inspect report clean

help:  ## Show this help
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) \
		| awk 'BEGIN{FS=":.*?## "};{printf "  \033[36m%-12s\033[0m %s\n",$$1,$$2}'

install:  ## Build the environment (installs from uv.lock, exactly matching CI)
	uv sync --all-extras

test:  ## Run the tests (does not need the 631 MB h5ad)
	uv run pytest tests/ -q

lint:  ## Check formatting and types
	uv run ruff check .
	uv run ruff format --check .
	uv run mypy src/ --ignore-missing-imports

fmt:  ## Auto-fix formatting
	uv run ruff check . --fix
	uv run ruff format .

check: lint test  ## lint + test, the same thing CI runs

inspect:  ## Inventory the official control data (needs data/controls/)
	uv run python scripts/00_inspect_controls.py

report:  ## Execute notebooks/ and render shareable HTML into reports/
	uv run python scripts/90_render_report.py

clean:  ## Remove caches and generated artefacts
	rm -rf .pytest_cache .ruff_cache .mypy_cache reports/*.html reports/*.ipynb
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
