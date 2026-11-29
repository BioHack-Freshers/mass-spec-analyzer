"""One friendly check that an input the user named actually exists.

The judges run this pipeline on a fresh checkout, where `data/` is absent
until they put it there. Without this, a mistyped or missing path surfaces
as a FileNotFoundError traceback out of the image loader, which reads as a
broken pipeline rather than a missing folder.
"""

from __future__ import annotations

import sys
from pathlib import Path

DATA_NOTE = (
    "The challenge data is not in git. Download the template and unpack it so "
    "the repository contains data/spectra_images/, data/ms_database/, "
    "data/proteins/ and data/candidates/."
)


def require(path: str | Path, what: str, *, note: str | None = None) -> Path:
    """Return the path, or exit 1 with a message naming what was expected."""
    p = Path(path)
    if p.exists():
        return p
    print(f"error: {what} not found at {p}", file=sys.stderr)
    if note:
        print(note, file=sys.stderr)
    raise SystemExit(1)
