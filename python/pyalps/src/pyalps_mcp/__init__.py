# Copyright (C) 2026 by the ALPS collaboration
# SPDX-License-Identifier: MIT

"""alps-mcp: an MCP server for AI assistants, run on the user's own computer."""


def main():
    try:
        from .server import mcp
    except ImportError as error:
        if getattr(error, "name", "") == "mcp" or "mcp" in str(error):
            raise SystemExit("alps-mcp needs the MCP SDK: pip install 'pyalps[mcp]'") from None
        raise
    mcp.run()
