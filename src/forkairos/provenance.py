"""Provenance record written next to every forkairos output.

A ``<output>.json`` file states what product went in (with checksums), with
which forkairos version and configuration, and what scaling was decided for
each variable and why. It is plain JSON so that other tools (or a future
interface) can read it without forkairos.
"""
from __future__ import annotations

import hashlib
import json
import platform
import subprocess
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def checksums(path: str | Path, chunk: int = 1 << 20) -> dict[str, str]:
    """MD5 (kept for continuity) and SHA-256 of a file, in one pass."""
    m, s = hashlib.md5(), hashlib.sha256()
    with open(path, "rb") as f:
        while block := f.read(chunk):
            m.update(block)
            s.update(block)
    return {"md5": m.hexdigest(), "sha256": s.hexdigest()}


def md5(path: str | Path, chunk: int = 1 << 20) -> str:
    return checksums(path, chunk)["md5"]


# packages whose version can change a result; recorded when installed
DEPENDENCIES = ("numpy", "pandas", "xarray", "scipy", "netCDF4", "h5netcdf", "rasterio", "pyproj", "shapely",
                "geopandas", "numcodecs", "eccodes", "cdsapi", "requests", "pyyaml", "streamlit")


def _dependencies() -> dict[str, str]:
    from importlib import metadata
    out = {}
    for name in DEPENDENCIES:
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            pass
    return out


def _git_state() -> dict[str, Any]:
    """Commit of the forkairos source tree and, if it has local changes, which files and
    a SHA-256 of the diff (the changes are not stored, but a run can be matched to them)."""
    here = Path(__file__).resolve().parent
    run = lambda *a: subprocess.run(["git", "-C", str(here), *a], capture_output=True, text=True, timeout=5)
    try:
        head = run("rev-parse", "HEAD")
        if head.returncode != 0:
            return {}
        changed = [l[3:] for l in run("status", "--porcelain", "--", ".").stdout.splitlines() if l.strip()]
        out: dict[str, Any] = {"commit": head.stdout.strip(), "dirty": bool(changed)}
        if changed:
            diff = run("diff", "HEAD", "--", ".").stdout
            out["changed_files"] = changed
            out["diff_sha256"] = hashlib.sha256(diff.encode("utf-8")).hexdigest()
        return out
    except (OSError, subprocess.SubprocessError):
        return {}


def _git_commit() -> str | None:
    """Commit of the forkairos source tree, if it runs from a git checkout."""
    here = Path(__file__).resolve().parent
    try:
        out = subprocess.run(["git", "-C", str(here), "rev-parse", "HEAD"],
                             capture_output=True, text=True, timeout=5)
        if out.returncode != 0:
            return None
        dirty = subprocess.run(["git", "-C", str(here), "status", "--porcelain", "--", "."],
                               capture_output=True, text=True, timeout=5).stdout.strip()
        return out.stdout.strip() + ("+dirty" if dirty else "")
    except (OSError, subprocess.SubprocessError):
        return None


@dataclass
class ScalingDecision:
    """What was done to one variable between the product grid and the target."""
    variable: str
    method: str              # e.g. "lapse_rate", "interpolation_only", "none"
    reason: str              # why this method (needed / possible)
    parameters: dict[str, Any] = field(default_factory=dict)


@dataclass
class Provenance:
    product: str
    inputs: list[dict[str, str]] = field(default_factory=list)   # {"path", "md5"} or {"request"}
    config: dict[str, Any] = field(default_factory=dict)
    scaling: list[ScalingDecision] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def add_input(self, path: str | Path | None = None, request: dict | None = None) -> None:
        if path is not None:
            self.inputs.append({"path": str(path), **checksums(path)})
        if request is not None:
            self.inputs.append({"request": json.dumps(request, sort_keys=True, default=str)})

    def to_dict(self) -> dict[str, Any]:
        from forkairos import __version__
        from forkairos.schema import FORMAT_VERSION
        git = _git_state()
        return {
            "forkairos_version": __version__,
            "forkairos_commit": _git_commit(),
            "forkairos_git": git,
            "format_version": FORMAT_VERSION,
            "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "python": platform.python_version(),
            "platform": platform.platform(),
            "dependencies": _dependencies(),
            **asdict(self),
        }

    def write(self, output: str | Path) -> Path:
        """Write ``<output>.json`` next to ``output`` (a file, or a folder of files) and return its path."""
        output = Path(output)
        record = self.to_dict()
        if output.is_file():
            record["output"] = {"path": str(output), **checksums(output)}
        path = output.with_name(output.name + ".json")
        path.write_text(json.dumps(record, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
        return path
