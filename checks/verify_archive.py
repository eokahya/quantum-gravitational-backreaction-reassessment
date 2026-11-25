"""Replay the documented Python regressions using saved inputs and reference outputs.

Run from a checkout with SymPy and mpmath: python -B checks/verify_archive.py.
The full quadratures and Wolfram calculations have separate reproduction commands.
"""

import difflib
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

import mpmath
import sympy


ROOT = Path(__file__).resolve().parents[1]
# Entries are (program plus arguments, expected stdout).
STDOUT_CHECKS = [
    (("antigravity/ward/verify_ward_ytw26_v1.py",), "antigravity/ward/verified-output.txt"),
    (("antigravity/calculation/step1_final_verify.py",), "checks/antigravity-suite-output.txt"),
    (("checks/compare_kernels.py",), "checks/kernel-output.txt"),
    (("checks/compare_transcriptions.py",), "checks/transcriptions-output.txt"),
    (("checks/flat_limit.py",), "checks/flat-limit-output.txt"),
    (("direct/recompute.py",), "checks/direct-output.txt"),
    (("claude/diag2a/exact_check.py",), "checks/claude-exact-output.txt"),
    (("claude/ghost_direct/ghost_numeric_check.py", "claude/ghost_direct/ghost_pointwise_coeffs.txt"),
     "checks/claude-ghost-output.txt"),
    (("checks/coverage.py",), "checks/coverage-output.txt"),
    (("checks/coverage_strict.py",), "checks/coverage-strict-output.txt"),
    (("direct/time-sample/review/refit.py", "u2"), "direct/time-sample/refit-u2-reference.txt"),
    (("direct/time-sample/review/refit.py", "u3"), "direct/time-sample/refit-u3-reference.txt"),
]


def run(arguments):
    """Propagate failures even if a script has already printed some results."""
    result = subprocess.run([sys.executable, "-B", *arguments], cwd=ROOT,
                            capture_output=True, check=False)
    if result.returncode:
        sys.stderr.buffer.write(result.stdout + result.stderr)
        raise SystemExit(f"FAIL {' '.join(map(str, arguments))} exited {result.returncode}")
    return result.stdout


def compare(label, actual, reference):
    expected = (ROOT / reference).read_bytes()
    if actual != expected:
        diff = difflib.unified_diff(expected.decode().splitlines(True), actual.decode().splitlines(True),
                                    fromfile=reference, tofile=label)
        sys.stderr.writelines(diff)
        raise SystemExit(f"FAIL {label} differs from {reference}")
    print(f"PASS {label} matches {reference}", flush=True)


def main():
    print(f"Python {platform.python_version()}, SymPy {sympy.__version__}, "
          f"mpmath {mpmath.__version__}", flush=True)
    for arguments, expected in STDOUT_CHECKS:
        compare(" ".join(arguments), run(arguments), expected)
    # This helper compares the full diagram (2f) output after normalizing
    # only its five wall-clock timings on the two sides.
    run(("direct/check_2f.py",))
    print("PASS direct/direct_2f.py matches direct/diagram-2f-reference.txt after timing normalization",
          flush=True)
    with tempfile.TemporaryDirectory() as work:
        output = Path(work) / "numeric_multilog.json"
        run(("claude/twolog_num/final3.py", str(output)))
        compare("claude/twolog_num/final3.py", output.read_bytes(),
                "claude/twolog_num/numeric_multilog.json")
    print(f"{len(STDOUT_CHECKS) + 2} Python regressions passed.")


if __name__ == "__main__":
    main()
