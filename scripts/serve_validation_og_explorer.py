#!/usr/bin/env python3
"""Open the run-backed validation explorer; see docs/validation-og-explorer.md."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "pipeline"), str(ROOT / "asp-core")]

from validation_og_explorer.server import main  # noqa: E402

if __name__ == "__main__":
    main()
