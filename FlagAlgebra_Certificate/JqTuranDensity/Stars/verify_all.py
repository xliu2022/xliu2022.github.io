"""Run the computational checks of the accompanying paper without a solver.

Usage: python -I verify_all.py
       python -I verify_all.py q2 q3
"""
from pathlib import Path
import argparse
import subprocess
import sys

BASE = Path(__file__).resolve().parent
TESTS = {
    "q2": ("verify_all.py",),
    "q3": ("verify_all.py",),
    "q45": ("check_both.py",),
    "q6": ("verify.py", "crosscheck.py"),
    "q7": ("verify_q7.py", "crosscheck_q7.py"),
    "q8plus": ("verify.py",),
}


def verify(case):
    folder = BASE / "Flag" / case
    for script in TESTS[case]:
        print(f"\n== Flag/{case}/{script} ==", flush=True)
        out = subprocess.run(
            [sys.executable, "-I", "-B", "-u", script],
            cwd=folder, check=True,
            stdout=subprocess.PIPE if case == "q8plus" else None,
        )
        if case == "q8plus":
            txt = out.stdout.decode("ascii").strip().splitlines()
            if txt != (folder / "certificate.txt").read_text(encoding="utf8").strip().splitlines():
                raise ArithmeticError("The comparison table differs from certificate.txt.")
            print("\n".join(txt), flush=True)
    print(f"PASS {case}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", help="Optional subset of q2 q3 q45 q6 q7 q8plus")
    cases = parser.parse_args().cases or list(TESTS)
    if set(cases)-TESTS.keys():
        parser.error("Unknown case. Available cases: " + " ".join(TESTS))
    if sys.version_info < (3,10):
        parser.error("Python 3.10 or newer is required.")
    for case in cases:
        verify(case)
    print("\nAll requested computational checks passed.")
