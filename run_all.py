"""Reproduce the simulation and estimation components from repository root."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def run(script):
    subprocess.run([sys.executable, str(ROOT / script)], check=True, cwd=ROOT)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--validate-only", action="store_true",
                        help="Validate saved inputs and results without refitting.")
    args = parser.parse_args()
    if not args.validate_only:
        run("simulation/src/run_all.py")
    else:
        run("simulation/src/validate.py")
    run("estimation/src/reproduce_continuous.py")
    if not args.validate_only:
        run("estimation/src/run.py")
    run("estimation/src/validate.py")
    run("estimation/src/tables.py")
    run("estimation/src/compare_methods.py")
    run("estimation/src/finite_comparison.py")
    run("audit/assignment_tables.py")

if __name__ == "__main__":
    main()
