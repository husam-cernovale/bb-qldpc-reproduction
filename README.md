# Bivariate bicycle quantum codes

**Project lead** · Husam . M . A . Omari · المهندس حسام محمد العمري

[Research note](erasure-study/MANUSCRIPT.md) · [الملخص العربي](erasure-study/SUMMARY.ar.md) · [Reproduction guide](reproduction/README.md) · [دليل التحقق](reproduction/README.ar.md) · [Rights and citation](RIGHTS.md)

## Where the lost qubits are matters

Two published quantum codes encode eight logical qubits with distance ten. For the 108-site code, losing any eleven sites within a single data block still allows perfect recovery under ideal erasure assumptions. For the 90-site code, some sets of ten losses inside a single block already prevent perfect recovery.

The table counts distinct sets of lost data qubits for which recovering every encoded state is impossible. The calculation assumes known erasure locations and noiseless remaining qubits. The blocks are algebraic and need not correspond to physical regions on a device.

| Data qubits | Code distance d | Uncorrectable sets of size d | At size d+1 | First failure within one block |
|---:|---:|---:|---:|---:|
| 72 | 6 | 156 | 10,296 | 6 |
| 90 | 10 | 1,116 | 89,280 | 10 |
| 108 | 10 | 108 | 10,584 | 12 |
| 144 | 12 | 3,756 | 495,792 | 12 |

[Study v1.0](erasure-study/README.md) includes the argument, all minimum support lists, exact conditional probabilities and an independent enumeration without translation reduction. The two programs share a mathematical completeness argument. These results concern four fixed examples. No hardware threshold, priority or patent claim is made.

## Reproduce the calculations

Use Python 3.10+ and optionally Node.js 18+. Run each command from the repository root. Omit `--node` for the Python checks alone. Neither run downloads data or requires third-party packages.

```sh
python3 erasure-study/replay.py --node
python3 reproduction/run_checks.py --node
```

[Reproduction v1.1](reproduction/README.md) verifies ranks, dimensions and distances for the 72-, 90- and 144-site examples. [Three witness pairs](reproduction/check_pairs.py) provide a short upper-bound check.

## Original note and sources

The [original three-page note](BB.pdf) recovers the encoded dimensions of three examples and verifies distance six for the 72-data-qubit code. Its full syndrome measurement uses an additional 72 ancillas, giving 144 physical qubits. The 144-site row above counts data qubits alone. The note is preserved unchanged. The accompanying implementation in this repository is a separate reproduction.

- Bravyi et al., [High-threshold and low-overhead fault-tolerant quantum memory](https://doi.org/10.1038/s41586-024-07107-7), Nature (2024).
- [Manuscript v2, Section 4 and Table 3](https://arxiv.org/html/2308.07915v2).
- [Study methods, limitations and references](erasure-study/MANUSCRIPT.md).

## Attribution and rights

This is an AI-assisted research project. The notes have not undergone independent peer review. See the [contribution statement](erasure-study/MANUSCRIPT.md#contributions-and-disclosure).

© 2026 Husam . M . A . Omari, for his protected original contributions. All rights reserved. See [RIGHTS.md](RIGHTS.md) for scope, exceptions and citation guidance.
