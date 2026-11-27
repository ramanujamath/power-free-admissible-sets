"""Run every verification script and print a one-line summary for each."""
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "check_constants.py",
    "check_covers.py",
    "check_small_cases.py",
    "check_deletion.py",
    "check_random_sieve.py",
    "check_analytic_inputs.py",
    "check_cutoff_simulation.py",
]

failed = []
for name in SCRIPTS:
    t0 = time.time()
    proc = subprocess.run([sys.executable, str(HERE / name)], cwd=HERE, capture_output=True, text=True)
    last = [l for l in proc.stdout.splitlines() if l.startswith("[")]
    summary = last[-1] if last else proc.stdout.strip().splitlines()[-1:] or ["(no output)"]
    print(f"{name:32s} {time.time() - t0:6.1f}s  {summary}")
    if proc.returncode != 0 or not last or not last[-1].startswith("[PASS]"):
        failed.append(name)
        print(proc.stdout[-2000:], proc.stderr[-2000:])

print("ALL PASSED" if not failed else f"FAILED: {failed}")
sys.exit(1 if failed else 0)
