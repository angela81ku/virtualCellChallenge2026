## What this does

<!-- One or two sentences. Why, not just what. -->

## Checks

- [ ] `uv run pytest tests/ -q` passes
- [ ] `uv run ruff check .` passes
- [ ] No `data/controls/` or any `.h5ad` added to version control
- [ ] Paths use `pathlib` and work on both macOS and Windows
- [ ] If `contracts.py` changed -> **the other person has reviewed it**
- [ ] If this is a major decision -> it is written up in `docs/decisions.md`

## Score impact

<!-- Paste scores if you ran a local evaluation. Remember 0 = the context mean profile, not "zero marks". -->
