#!/usr/bin/env python3
"""Re-run the existing foldbench compare golden tests under an isolated Python.

Usage:
    python -I -B projects/foldbench/docs/protein-report/rerun_existing_compare_tests.py

This only *runs* ``tests/test_compare.py`` (requires pytest in the interpreter);
it does not modify the test file, fixtures or any golden value.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FOLDBENCH_ROOT = HERE.parents[1]  # docs/protein-report -> docs -> foldbench
SRC = FOLDBENCH_ROOT / "src"
TEST = FOLDBENCH_ROOT / "tests" / "test_compare.py"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import pytest  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(pytest.main(["-q", "-p", "no:cacheprovider", str(TEST)]))
