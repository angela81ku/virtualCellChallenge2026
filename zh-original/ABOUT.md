# zh-original — Chinese-language originals / 中文原始檔備份

This repository was written in Traditional Chinese and later translated to
English. This folder keeps a **copy of every file that contained Chinese text**,
at the state it had immediately before the translation (commit `32c7d23`,
branch `main`) -- apart from the redactions listed below.

本專案原本以繁體中文撰寫，後來整份翻成英文。這個資料夾保留**所有含中文的
檔案的副本**，內容是翻譯前的狀態（commit `32c7d23`、分支 `main`），但下列遮蔽處除外。

## What is in here / 內容

- The directory layout mirrors the repository root, so
  `zh-original/docs/results.md` is the Chinese original of `docs/results.md`.
  目錄結構與專案根目錄一致，`zh-original/docs/results.md` 就是
  `docs/results.md` 的中文原檔。
- 60 files: the root documents, everything under `docs/`, and the Chinese
  docstrings/comments inside `src/`, `scripts/`, `notebooks/`, `tests/` and
  the configuration files.
  共 60 個檔案：根目錄文件、`docs/` 全部，以及 `src/`、`scripts/`、
  `notebooks/`、`tests/` 與設定檔裡的中文 docstring 與註解。

## Rules / 使用規則

- **Reference only — this folder is not part of the project.** Nothing here
  is imported, collected by `pytest`, linted by `ruff`, or executed.
  **只供查閱，不是專案的一部分**：這裡的檔案不會被 import、不會被 `pytest`
  收集、不會被 `ruff` 檢查，也不會被執行。
- **Do not edit these files**, with the single exception recorded below. If the
  English text is wrong, fix the English file; the Chinese copy stays as the
  record of what was originally meant.
  **不要修改這些檔案**（唯一的例外記錄於下）。英文有錯就改英文檔，中文副本保持原樣，
  作為「原本想表達什麼」的依據。

## Redactions / 遮蔽紀錄

2026-12-06, before the repository was considered for public release: a small set
of sentences describing the two authors personally -- their level of deep-learning
experience, that the challenge was entered while job hunting, and their individual
career directions -- were removed from **both** the English files and these Chinese
copies. Nothing technical was changed: no result, number, decision or piece of
reasoning was touched, and the surrounding argument reads the same without them.

2026-12-06，在考慮將 repo 轉為公開之前：少數描述兩位作者個人情況的句子
（深度學習經驗程度、參賽動機與求職有關、各自的職涯方向）已從**英文檔與這份中文副本
兩邊**移除。技術內容完全沒有更動 —— 沒有任何結果、數字、決策或推理被改動，
拿掉之後論證本身讀起來一樣完整。

Note that git history still contains the original wording. The redaction removes
it from the files a reader sees, not from the repository's past.
注意：git 歷史裡仍保有原本的措辭。這次遮蔽移除的是「讀者打開檔案會看到的內容」，
不是 repo 的過去。
- The authoritative, maintained version of every document is the English one
  outside this folder.
  每份文件的正本都是這個資料夾外面的英文版。
