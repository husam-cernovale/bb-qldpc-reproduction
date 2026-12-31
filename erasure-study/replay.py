"""Rebuild in a temporary directory. Pass --node for all-site enumeration."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess
import sys

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--node',action='store_true')
args=parser.parse_args()
with TemporaryDirectory() as tmp:
    dest = Path(tmp)/'new'
    subprocess.run([sys.executable,'-B','profile_bb.py',dest],cwd=here,check=True)
    expected={p.name:p.read_bytes() for p in (here/'results').iterdir()}
    observed={p.name:p.read_bytes() for p in dest.iterdir()}
    if observed!=expected:
        raise SystemExit('FAIL: different files or results')
    print('PASS: recomputation byte-identical',flush=True)
    subprocess.run([sys.executable,'-B','tests.py'],cwd=here,check=True)
    if args.node:
        subprocess.run(['node','audit.mjs',dest],cwd=here,check=True)
