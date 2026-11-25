"""Compare the diagram (2f) calculation with its archived output."""
import difflib
from pathlib import Path
import re
import subprocess
import sys

DIRECTORY = Path(__file__).resolve().parent
ELAPSED_SECONDS = re.compile(r"(?<!\w)\d+\.\d{2}s\b")


def normalized_lines(output):
    normalized, count = ELAPSED_SECONDS.subn("<elapsed>", output)
    if count != 5:
        raise ValueError(f"Expected five elapsed-time fields, found {count}")
    return normalized.splitlines(keepends=True)


def main():
    reference = (DIRECTORY / "diagram-2f-reference.txt").read_text()
    result = subprocess.run(
        [sys.executable, "-B", str(DIRECTORY / "direct_2f.py")],
        check=True, capture_output=True, text=True,
    )
    changes = list(difflib.unified_diff(
        normalized_lines(reference), normalized_lines(result.stdout),
        fromfile="archived", tofile="calculated",
    ))
    if changes:
        sys.stderr.writelines(changes)
        return 1
    print("Diagram (2f) matches the archived output after masking five elapsed times.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
