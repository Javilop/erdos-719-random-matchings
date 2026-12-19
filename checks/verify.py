"""Reproduce the record with exact integer and rational operations."""
import contextlib
import io
from pathlib import Path
import bounds
import examples
import paths


def run():
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        bounds.verify()
        paths.verify()
        examples.verify()
    return output.getvalue()


if __name__ == "__main__":
    actual = run()
    print(actual, end="")
    if actual != Path(__file__).with_name("counts.txt").read_text(encoding="utf-8"):
        raise ArithmeticError("Output differs from the published record")
    print("All checks match the record.")
