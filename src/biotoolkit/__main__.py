"""Allow python -m biotoolkit to start the REPL or CLI."""

from __future__ import annotations

import sys

if __name__ == "__main__":
    if len(sys.argv) > 1:
        from .cli import main

        raise SystemExit(main())
    else:
        from .repl import main

        raise SystemExit(main())
