"""Expose the binding tests beside pyzams.py to discovery from python/tests."""

from pathlib import Path
import unittest


def load_tests(loader, tests, pattern):
    # Use a new discovery root so the existing tests can import pyzams directly.
    root = Path(__file__).resolve().parents[1]
    return unittest.TestLoader().discover(str(root), pattern=pattern or "test_*.py")
