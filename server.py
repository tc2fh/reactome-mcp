"""Compatibility shim for running the Reactome MCP server from a source checkout.

Prefer the packaged entry point:

    uv run reactome-mcp

This file remains so existing instructions such as `uv run python server.py`
continue to launch the same server implementation.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from reactome_mcp.server import main


if __name__ == "__main__":
    main()
