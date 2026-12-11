# Replay receipt (release 0.1.0-candidate)

The approved candidate was packed into a ZIP, extracted fresh and run from the package root on 2026-12-11T22:56:33Z (ended 2026-12-11T22:58:01Z):

    shasum -a 256 -c SHA256SUMS
    env OMP_NUM_THREADS=1 uv run --no-project --python 3.12 python -B checks/reproduce.py
    uv run --no-project --python 3.12 python -B checks/calculator_test.py

- Interpreter: CPython 3.12.11 (Homebrew, selected by uv), standard library only, assertions enabled, one thread, macOS arm64. Node.js v25.2.1 for the calculator test.
- `SHA256SUMS`: every file verified.
- `checks/reproduce.py`: exit 0; all 19 supplied checks printed `same True` (output byte-identical to `checks/logs/`); 86.2 s, at most 29 MB of memory.
- `checks/calculator_test.py`: exit 0, `Passed 70 rational level and subset checks.`; 1.4 s.
- The package files were unchanged by the run.
- Negative controls, each in its own fresh extraction: one digit of a recorded output (`checks/logs/checkconst.txt`) changed made `reproduce.py` report `same False` and stop; the claimed upper enclosure 0.638 of C∞(0.05, 0.01) lowered to 0.637 in `checks/checkconst.py` made the exact rational enclosure fail; the calculator's weighted-bound factor (h + 1)/(h + 2) changed to (h + 1)/(h + 3) in `tool/weighted-simes.html` made `calculator_test.py` fail against exact arithmetic; `python -O checks/reproduce.py` was refused.
- Not rerun at release: the independent checks in `checks/independent/` and the three-stratum search in `checks/extension/` (run for this candidate; outputs in their `logs/` and `family_search.log`, times in README.md).
- After the replay only the version and DOI line on the title page of manuscript.tex, the rebuilt manuscript.pdf (53 pages; text unchanged apart from that line), the DOI line in README.md, AI_INDEX.md, SHA256SUMS and these release records changed; no check script, recorded output or calculator code changed.
- GitHub CI (Linux, CPython 3.12, Node.js 22) runs `sha256sum -c SHA256SUMS` and the two Python commands above (with plain `python`) on every push and requires 19 `same True` lines and the calculator's pass line; the per-check timings that `reproduce.py` prints are not compared.
