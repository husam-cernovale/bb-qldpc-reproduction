# Reproducing three bivariate bicycle quantum codes

[Arabic guide](README.ar.md) · [Why the searches are complete](METHODS.md) · [Computed results](results/reference.json) · [Local test run](results/run.txt)

This standalone, AI-assisted reproduction checks the three examples in the [research note](https://github.com/husam-cernovale/bb-qldpc-reproduction/blob/main/BB.pdf). It also checks the two larger distances from [Bravyi et al., arXiv:2308.07915v2, Table 3](https://arxiv.org/html/2308.07915v2). No original private scripts, data downloads, solvers or service accounts are needed.

| Data qubits | Grid | Rank X | Rank Z | Encoded qubits | dX | dZ | Scope of the note |
|---:|---:|---:|---:|---:|---:|---:|---|
| 72 | 6 × 6 | 30 | 30 | 12 | 6 | 6 | Dimension and distance |
| 90 | 15 × 3 | 41 | 41 | 8 | 10 | 10 | Dimension |
| 144 | 12 × 6 | 66 | 66 | 12 | 12 | 12 | Dimension |

The 72-data-qubit example uses another 72 ancillas under the paper's full measurement scheme. That total of 144 physical qubits is distinct from the third row, which counts data alone. All distances here are code distances. Circuit distance, decoding performance, thresholds, noise and hardware behavior are outside this calculation.

## Changes in 1.1

The mathematical inputs, search programs and reference JSON are unchanged. The new standalone parity check in [check_pairs.py](check_pairs.py) verifies upper bounds without reading the reference. The JavaScript verifier now checks the record structure, site order and Python traversal counts. Previously, a negative visit count and invented extra enumeration fields could pass the JS check. Python's full comparison already rejected these edits. The Node-enabled test run now checks 18 altered records.

## Run offline

Extract the folder, open a terminal inside it and run the following with Python 3.10 or newer. Only the standard library is used. The tested versions were Python 3.12.16 and Node.js 24.24.0 on Linux.

```sh
python3 run_checks.py
```

This recomputes the results, compares the complete JSON byte for byte, checks three explicit anticommuting pairs, runs 19 unit tests and checks that a deliberately altered result fails. To include a separate JavaScript implementation, use Node.js 18+ and run the following instead.

```sh
python3 run_checks.py --node
```

To generate results from scratch without reading the reference, choose a path that does not exist. The second command verifies the new file. The last command is optional.

```sh
python3 reproduce.py --output fresh.json
python3 reproduce.py --check fresh.json
node verify.mjs fresh.json
```

For a short upper-bound check, run `python3 check_pairs.py` by itself. It needs no other files and does not establish a lower bound.

A nonzero exit status signals a failure. Python compares exact bytes. Node.js expects the two-space JSON encoding emitted by the driver, with LF endings and one final newline. Its round trip rejects repeated object keys. For metadata, Node.js compares Python visit counts to six fixed regression values. It computes its own lower bounds separately. Python remains the authoritative byte comparison. Only the computed JSON is designed for byte-for-byte replay. Test times and paths in the log vary. To check the extracted files on Linux, use `sha256sum -c SHA256SUMS` before making changes.

## Review the evidence

- `bb/model.py` implements the periodic shifts, binary rank, orthogonality, degree checks and a second dimension formula.
- `bb/halves.py` enumerates all nonempty undetected supports up to weight six for 72 sites. Both directions yield 62,269 halves, 61,165 groups, 1,200 pairs and no overlaps. All 120 distinct outputs have weight six. Each occurs ten times. Exactly 36 are stabilizers and 84 are logical representatives per direction.
- `bb/anchored.py` computes both directional minima on all three grids. The distance caps are search limits from Table 3. Equality requires a validated witness and exhaustive exclusion below it.
- `verify.mjs` builds the matrices by composing permutations, checks their fingerprints, reclassifies the 72-site supports, validates six witnesses and excludes shorter logicals without using grid symmetry.
- `tests/test_reproduction.py` checks the published witness pair, matrix mutations, small exhaustive examples and the regression record. `results/reference.json` contains every 72-site output through weight six, one search witness per direction and grid, and deterministic counts. Site indices start at zero. The first entry in `by_weight` counts weight one.

## Provenance and review boundary

Inputs come from S. Bravyi et al., *High-threshold and low-overhead fault-tolerant quantum memory*, [v2, Sec. 4, Eqs. (1)–(3), Table 3](https://arxiv.org/html/2308.07915v2), [Nature 627, 778–782 (2024)](https://doi.org/10.1038/s41586-024-07107-7). The [repository](https://github.com/husam-cernovale/bb-qldpc-reproduction) supplied the numerical controls in BB.pdf, Git blob `40cc76db2c7d093ba17ec9c8a66f4dfddc888a1e`. The [original project note](../BB.pdf) is preserved in the repository root.

This package is a fresh implementation for review. The two programs share published inputs and some mathematical arguments. Agreement cannot exclude a shared transcription or reasoning error. No peer review or new discovery is claimed.

[Rights and citation](../RIGHTS.md)
