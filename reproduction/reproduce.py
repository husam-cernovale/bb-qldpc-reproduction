"""Run the offline reproduction. No stored results are read to compute answers."""

import argparse
import hashlib
import json
from pathlib import Path

from bb.anchored import search
from bb.halves import enumerate_small
from bb.model import EXAMPLES, basis, construct, parameters, sites, syndrome


def digest(rows):
    data = json.dumps([sites(row) for row in rows], separators=(",", ":"))
    return hashlib.sha256(data.encode("ascii")).hexdigest()


def reproduce():
    records = []
    for ex, cap in zip(EXAMPLES, (6, 10, 12), strict=True):
        hx, hz = construct(ex)
        record = parameters(ex)
        record.update(grid=[ex.ell, ex.m], hx_sha256=digest(hx), hz_sha256=digest(hz))
        distances = []
        for direction, same, opposite in (("X", hx, hz), ("Z", hz, hx)):
            result = search(ex, direction, cap)
            if result["distance"] is None:
                raise ArithmeticError(f"No {direction} witness through {cap}, only a lower bound")
            word = sum(1 << i for i in result["witness"])
            if (word.bit_count() != result["distance"] or syndrome(opposite, word)
                    or len(basis(same + (word,))) != len(basis(same)) + 1):
                raise ArithmeticError("invalid witness")
            distances.append(result["distance"])
            record[direction] = result
            if record["n"] == 72:
                small = enumerate_small(record["n"], same, opposite)
                if (small["distance"] != result["distance"]
                        or result["witness"] not in small["logicals"]):
                    raise ArithmeticError("searches disagree")
                result["enumeration"] = small
        record["d"] = min(distances)
        records.append(record)
    return records


def render(records):
    return (json.dumps(records, indent=2, sort_keys=True) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--output", type=Path, help="write the computed JSON to a new path")
    mode.add_argument("--check", type=Path, help="require a byte-identical reference JSON")
    args = parser.parse_args()
    records = reproduce()
    for r in records:
        print("n={n}  ranks=({rank_X},{rank_Z})  k={k}  dX={X[distance]}  "
              "dZ={Z[distance]}  d={d}".format(**r))
        for axis in "XZ":
            if "enumeration" in r[axis]:
                print(f"  {axis}  " + ("{halves} halves, {groups} groups, {pairs} pairs, "
                      "{stabilizer_count} stabilizers, {logical_count} logical supports"
                      ).format(**r[axis]["enumeration"]))
    if args.output:
        with args.output.open("xb") as out:
            out.write(render(records))
    if args.check:
        if args.check.read_bytes() != render(records):
            raise SystemExit("FAIL: computed JSON differs from reference")
        print("PASS: byte-identical recomputation")


if __name__ == "__main__":
    main()
