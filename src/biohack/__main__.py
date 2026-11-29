"""`uv run python -m biohack` — the whole pipeline, or one stage of it.

    python -m biohack extract    data/spectra_images -o submission_files/spectra.mgf
    python -m biohack identify
    python -m biohack refine
    python -m biohack bind
    python -m biohack audit
    python -m biohack check
    python -m biohack debug      data/spectra_images/0101.png
    python -m biohack all
"""

from __future__ import annotations

import sys


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    stage = argv[0] if argv else "all"
    rest = argv[1:]

    if stage == "extract":
        from .cli_extract import main as run

        return run(rest or ["data/spectra_images"])
    if stage == "identify":
        from .cli_identify import main as run

        return run(rest)
    if stage == "refine":
        from .cli_refine import main as run

        return run(rest)
    if stage == "bind":
        from .cli_bind import main as run

        return run(rest)
    if stage == "audit":
        from .cli_audit import main as run

        return run(rest)
    if stage == "report":
        from .cli_report import main as run

        return run(rest)
    if stage == "check":
        from .cli_check import main as run

        return run(rest)
    if stage == "debug":
        from .cli_debug import main as run

        return run(rest)
    if stage == "all":
        from .cli_bind import main as bind
        from .cli_extract import main as extract
        from .cli_identify import main as identify
        from .cli_refine import main as refine
        from .cli_report import main as report

        for step in (
            lambda: extract(["data/spectra_images"]),
            lambda: identify([]),
            lambda: refine([]),
            lambda: bind([]),
            lambda: report([]),
        ):
            code = step()
            if code:
                return code
        return 0

    print(__doc__)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
