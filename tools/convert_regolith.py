#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Source-checkout equivalent of `grain models convert` (run on a compute node)."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from grain_dem.cli import main

if __name__ == "__main__":
    sys.exit(main(["models", "convert", *sys.argv[1:]]))
