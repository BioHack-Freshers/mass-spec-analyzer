"""Run the pipeline without installing the package first.

`uv run python -m biohack ...` is the documented way in. This file is the
fallback for a machine where `uv` cannot be installed: after
`python -m pip install -r requirements-reader.txt`, every command works as
`python run.py <stage> ...` instead.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from biohack.__main__ import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
