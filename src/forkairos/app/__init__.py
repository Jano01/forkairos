"""forkairos app: choose a basin and a provider, download, see the map and the series.

Start it with ``forkairos-app`` (needs ``pip install "forkairos[app]"``). The logic
lives in :mod:`forkairos.app.core` (no user interface, tested); each download runs
in its own process (:mod:`forkairos.app.runner`).
"""
from __future__ import annotations

import sys
from pathlib import Path


def main(argv: list[str] | None = None) -> None:
    """Entry point of ``forkairos-app``: ``streamlit run`` on the app script."""
    from streamlit.web import cli as stcli

    script = Path(__file__).with_name("ui.py")
    args = list(sys.argv[1:] if argv is None else argv)
    if not any(a.startswith("--server.address") for a in args):
        # the app launches downloads and reads paths on this computer: not for the network
        args = ["--server.address", "localhost", *args]
    sys.argv = ["streamlit", "run", str(script), "--browser.gatherUsageStats", "false", *args]
    sys.exit(stcli.main())
