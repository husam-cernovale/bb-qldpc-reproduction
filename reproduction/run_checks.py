"""Recompute, compare, test, and optionally cross-check in Node.js."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def run(*args, reject=False):
    display = list(args)
    if display[0] == sys.executable:
        display[0] = "python3"
    if reject:
        display[-1] = "<temporary>/altered.json"
    print("+", *display, flush=True)
    proc = subprocess.run(args, cwd=ROOT, capture_output=reject)
    if reject:
        if not proc.returncode or b"computed JSON differs" not in proc.stderr:
            raise SystemExit("Reference corruption control failed")
        print("PASS: modified reference rejected")
    else:
        proc.check_returncode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--node", action="store_true", help="also run verify.mjs")
    args = parser.parse_args()
    py = sys.executable
    run(py, "-B", "reproduce.py", "--check", "results/reference.json")
    run(py, "-B", "check_pairs.py")
    run(py, "-B", "-m", "unittest", "discover", "-s", "tests", "-v")
    with tempfile.TemporaryDirectory() as folder:
        invalid = Path(folder) / "altered.json"
        original = (ROOT / "results/reference.json").read_bytes()
        invalid.write_bytes(original.replace(b'"k": 12', b'"k": 11', 1))
        run(py, "-B", "reproduce.py", "--check", invalid, reject=True)
    if args.node:
        run("node", "verify.mjs")
        run(py, "-B", "tests/altered_records.py")
    print("All requested checks passed.")


if __name__ == "__main__":
    main()
