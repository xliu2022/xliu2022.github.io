"""Run the certificate checks and the additional checks on the supplied data."""

from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
STEPS = (
    ("Main calculations", "Stars/verify_all.py"),
    ("Additional checks", "Stars_audit/recheck.py"),
    ("Small orders in Theorem 1.3", "verify_induced.py"),
)


def main():
    for description, filename in STEPS:
        print(f"\n--- {description} ---", flush=True)
        # The separate interpreters ignore user settings and have assertions enabled.
        run = subprocess.run(
            [sys.executable, "-IB", "-u", filename],
            cwd=ROOT,
        )
        if run.returncode:
            print(f"\n{filename} failed with code {run.returncode}.", file=sys.stderr)
            return 1
    print("\nAll finite checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
