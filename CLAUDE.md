# xrdlive: notes for coding agents

- Every behaviour change must update `CONTRACT.md` (what the program promises) and add a dated entry at the top of `JOURNAL.md` (decision, reason, test results). Bump `xrdlive/__init__.py` `__version__` when the contract changes.
- Before committing, run `python tests/test_core.py` and, if real data is available, `python tools/smoke_test.py <scan.zip>`, `python tools/live_test.py <scan.zip>`, `python tools/compare_test.py <folder with ≥ 2 scans>` and (refinement changes) `python tools/refine_gui_test.py <scan.zip> <CeO2.xye> [frame]`.
- Keep the GUI thread free of file I/O: discovery and loading belong in `Backend` (worker thread).
- Data files (`*.zip`, `*.xye`, `*.h5`) never go into the repository.
