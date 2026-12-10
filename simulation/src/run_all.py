"""Rebuild everything in Person 1's part, in order, and stop if validation fails.

Run:  python simulation/src/run_all.py
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = [
    ("simulate.py", "6 Markov-chain datasets + diagnostics"),
    ("make_q42_data.py", "Q4.2 datasets, N = 5/10/25/100 obligors, two versions"),
    ("validate.py", "validation (must pass before anything is used)"),
    ("plot_diagnostics.py", "Q3 diagnostic figures"),
]

for script, what in STEPS:
    print(f"\n=== {script}: {what}")
    if subprocess.run([sys.executable, str(HERE / script)], cwd=HERE).returncode != 0:
        sys.exit(f"{script} failed - stopping.")
print("\nAll steps finished.")
