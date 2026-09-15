## 做了什麼

<!-- 一兩句。為什麼做，不只是做了什麼 -->

## 檢查

- [ ] `uv run pytest tests/ -q` 通過
- [ ] `uv run ruff check .` 通過
- [ ] 沒有把 `data/controls/` 或任何 `.h5ad` 加進版控
- [ ] 路徑用 `pathlib`，在 macOS 與 Windows 都能跑
- [ ] 如果改了 `contracts.py` → **另一人已 review**
- [ ] 如果是重大決定 → 已寫進 `docs/decisions.md`

## 分數影響

<!-- 有跑本地評估的話貼分數。記得 0 = context 平均譜, 不是「零分」 -->
