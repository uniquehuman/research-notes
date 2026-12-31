#!/usr/bin/env python3
"""Run the quick checks of all notes. Nothing in the repository is changed."""
import pathlib, subprocess, sys, tempfile, time

ROOT = pathlib.Path(__file__).resolve().parent
CHECKS = [
    ("mathematics/random-lattice-and-dual/anc", ["verify.py"]),
    ("mathematics/lattice-dual-cutoff", ["check_cutoff.py"]),
    ("mathematics/localized-shift-perturbation", ["check_v3.py"]),
    ("mathematics/quantum-walk-geometry", ["check_geometry.py"]),
    ("cosmology/cycle-memory", ["relic.py", "--out", "{tmp}"]),
    ("astronomy/white-dwarf-radio-candidates", ["check.py"]),
    ("cosmology/torus-memory", ["torus_memory.py", "--out", "{tmp}"]),
]

failed = 0
for folder, command in CHECKS:
    start = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        args = [a.replace("{tmp}", tmp) for a in command]
        run = subprocess.run([sys.executable, "-B", *args], cwd=ROOT / folder,
                             capture_output=True, text=True)
    ok = run.returncode == 0
    failed += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {time.time() - start:5.1f} s  {folder}/{command[0]}")
    if not ok:
        print(run.stdout[-1500:], run.stderr[-1500:], sep="\n")
sys.exit(1 if failed else 0)
