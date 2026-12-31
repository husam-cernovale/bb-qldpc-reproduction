# BB erasure profiles · v1.0

Read [the manuscript](MANUSCRIPT.md) or [the Arabic briefing](SUMMARY.ar.md). The ZIP is self-contained. Run from this directory with Python 3.10+ and, for the second full enumeration, Node.js 18+. No third-party packages or network are required.

```sh
python3 replay.py --node
```

Without Node.js use `python3 replay.py`. It reconstructs all five data files in a fresh temporary directory, compares bytes, and runs three test groups. To keep new outputs use `python3 profile_bb.py fresh` with an unused directory and optionally `node audit.mjs fresh`. Check file integrity with `sha256sum -c SHA256SUMS` on Linux. Tested with Python 3.12.16 and Node.js 24.24.0.

- `core/bb/model.py` is the binary matrix component from the companion reproduction. `profile_bb.py` computes all minimum supports, merges X and Z locations and counts extensions.
- `audit.mjs` runs an all-site enumeration and an independent extension-count calculation. It shares the mathematical branching argument. The recorded run is in `replay.log`.
- Each support file gives zero-based physical index lists by direction. In `results/results.json`, X and Z count minimum supports by number of left sites. Under each weight, index i in counts or risks denotes i left erasures. Uniform fractions condition on total weight only.
- `tests.py` contains independent restricted-rank controls and block-only witnesses. The published distances set search caps. A missing witness or shorter distance aborts the computation.

Project lead · Husam . M . A . Omari. [Rights and citation](../RIGHTS.md).
