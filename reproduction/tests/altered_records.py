"""Negative controls for the separate Node.js verifier."""
from copy import deepcopy
import json
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def cases(original):
    ref = json.loads(original)
    w = ref[0]["X"]["witness"]
    e = ref[0]["X"]["enumeration"]
    for label, path, value in [
        ("negative visits", (0, "X", "nodes"), -3),
        ("positive wrong visits", (2, "Z", "nodes"), 100),
        ("unsupported enumeration", (1, "Z", "enumeration"), {"logical_count": 999}),
        ("unknown metadata", (2, "extra"), 1),
        ("reversed witness", (0, "X", "witness"), w[::-1]),
        ("duplicate site", (0, "X", "witness", 0), w[1]),
        ("site outside grid", (2, "Z", "witness", -1), 144),
        ("stabilizer as witness", (0, "X", "witness"), e["stabilizers"][0]),
        ("nonzero syndrome", (0, "X", "witness", 0), 1),
        ("wrong rank", (0, "rank_X"), 31),
        ("wrong digest", (0, "hx_sha256"), "0" * 64),
        ("wrong cap", (0, "X", "cap"), 5),
        ("wrong lower bound", (0, "X", "lower_bound"), 7),
        ("wrong distance", (0, "X", "distance"), 4),
        ("invented multiplicity", (0, "X", "enumeration", "multiplicities"), [9]),
        ("repeated logical", (0, "X", "enumeration", "logicals", 1), e["logicals"][0]),
        ("wrong overlap count", (0, "X", "enumeration", "overlapping_pairs"), 1),
    ]:
        trial = deepcopy(ref)
        obj = trial
        for key in path[:-1]:
            obj = obj[key]
        obj[path[-1]] = value
        yield label, json.dumps(trial, indent=2, sort_keys=True) + "\n"
    yield "duplicate key", original.replace('"k": 12', '"k": 1, "k": 12', 1)


def main():
    original = (ROOT / "results/reference.json").read_text(encoding="ascii")
    count = 0
    with tempfile.TemporaryDirectory() as folder:
        target = Path(folder) / "record.json"
        for label, text in cases(original):
            if text == original:
                raise RuntimeError("ineffective mutation: " + label)
            target.write_bytes(text.encode("ascii"))
            result = subprocess.run(["node", "verify.mjs", target], cwd=ROOT,
                                    capture_output=True, timeout=60)
            if result.returncode != 1 or b"ERR_ASSERTION" not in result.stderr:
                raise RuntimeError(f"{label}: expected assertion failure, got {result!r}")
            count += 1
            print("REJECTED", label)
    print(f"PASS: rejected {count} altered records")


if __name__ == "__main__":
    main()
