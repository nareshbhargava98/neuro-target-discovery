"""Convenience entry point: ``python main.py demo``.

Equivalent to the installed console script ``neuro-target``. Running without
arguments prints the full demo report over the bundled synthetic data.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from neuro_target_discovery.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:] or ["demo"]))
