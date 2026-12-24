"""Open the forkairos app in its own window, starting it first if it is not running.

    forkairos-window                      # installed
    pythonw path/to/forkairos/app/window.py   # from the repository, e.g. from a desktop shortcut

The window is Chrome (or Edge, or Chromium) in *app mode*: no tabs and no address bar.
The app itself is the same Streamlit server as ``forkairos-app``, on ``localhost``
only, started in the background without a console. It keeps running after the window
is closed, so downloads go on; reopening the shortcut reuses it.

Only the standard library is imported here, so this file also runs as a plain script
when forkairos is not installed (the server is then started with ``src`` on the path).

Options: ``--port`` (8501), ``--dir`` (working folder; default the current one: the app
writes ``outputs/app`` and the download caches there), ``--browser`` (path to the
browser executable; or the ``FORKAIROS_BROWSER`` environment variable).
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import time
import urllib.request
import webbrowser
from pathlib import Path

HERE = Path(__file__).resolve().parent            # .../forkairos/app
SRC = HERE.parents[1]                             # .../src when run from the repository


def is_up(port: int) -> bool:
    try:
        with urllib.request.urlopen(f"http://localhost:{port}/_stcore/health", timeout=2) as r:
            return r.status == 200
    except OSError:
        return False


def find_browser(explicit: str | None = None) -> str | None:
    """A Chromium-family browser that supports ``--app``: Chrome first, then Edge."""
    cands = [explicit, os.environ.get("FORKAIROS_BROWSER")]
    roots = [os.environ.get(k) for k in ("PROGRAMFILES", "PROGRAMFILES(X86)", "LOCALAPPDATA")]
    for root in filter(None, roots):
        cands += [str(Path(root) / "Google/Chrome/Application/chrome.exe"),
                  str(Path(root) / "Microsoft/Edge/Application/msedge.exe")]
    cands += [shutil.which(n) for n in ("google-chrome", "chrome", "chromium", "chromium-browser",
                                        "msedge", "microsoft-edge")]
    cands.append("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
    return next((c for c in cands if c and Path(c).exists()), None)


def console_python() -> str:
    """python.exe next to pythonw.exe (the server needs a normal interpreter)."""
    exe = Path(sys.executable)
    if exe.name.lower() == "pythonw.exe" and exe.with_name("python.exe").exists():
        return str(exe.with_name("python.exe"))
    return str(exe)


def start_server(port: int, workdir: Path) -> subprocess.Popen:
    log_dir = workdir / "outputs" / "app"
    log_dir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    env["PYTHONPATH"] = str(SRC) + os.pathsep + env.get("PYTHONPATH", "")
    cmd = [console_python(), "-m", "streamlit", "run", str(HERE / "ui.py"),
           "--server.headless", "true", "--server.address", "localhost", "--server.port", str(port),
           "--browser.gatherUsageStats", "false"]
    kw = {}
    if os.name == "nt":
        kw["creationflags"] = (subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW
                               | subprocess.DETACHED_PROCESS)
    else:
        kw["start_new_session"] = True
    log = open(log_dir / "streamlit.log", "ab")
    return subprocess.Popen(cmd, cwd=workdir, stdout=log, stderr=subprocess.STDOUT,
                            stdin=subprocess.DEVNULL, env=env, **kw)


def open_window(url: str, browser: str | None) -> None:
    if browser:
        subprocess.Popen([browser, f"--app={url}", "--window-size=1400,900"])
    else:
        webbrowser.open(url)          # no Chromium browser: a normal tab


def _message(text: str) -> None:
    """Show an error even without a console (pythonw)."""
    if os.name == "nt":
        import ctypes
        ctypes.windll.user32.MessageBoxW(None, text, "forkairos", 0x10)
    else:
        print(text, file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="forkairos-window", description=__doc__.splitlines()[0])
    ap.add_argument("--port", type=int, default=8501)
    ap.add_argument("--dir", default=".", help="working folder of the app")
    ap.add_argument("--browser", default=None)
    ap.add_argument("--timeout", type=float, default=90.0, help="seconds to wait for the server")
    a = ap.parse_args(argv)
    url = f"http://localhost:{a.port}"
    if not is_up(a.port):
        proc = start_server(a.port, Path(a.dir).resolve())
        t0 = time.time()
        while not is_up(a.port):
            if proc.poll() is not None or time.time() - t0 > a.timeout:
                _message("No pude iniciar la app de forkairos. Revisa "
                         f"{Path(a.dir).resolve() / 'outputs' / 'app' / 'streamlit.log'}.")
                return 1
            time.sleep(0.5)
    open_window(url, find_browser(a.browser))
    return 0


if __name__ == "__main__":
    sys.exit(main())
