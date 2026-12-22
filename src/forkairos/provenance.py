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


def md5(path: str | Path, chunk: int = 1 << 20) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        while block := f.read(chunk):
            h.update(block)
    return h.hexdigest()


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
            self.inputs.append({"path": str(path), "md5": md5(path)})
        if request is not None:
            self.inputs.append({"request": json.dumps(request, sort_keys=True, default=str)})

    def to_dict(self) -> dict[str, Any]:
        from forkairos import __version__
        return {
            "forkairos_version": __version__,
            "forkairos_commit": _git_commit(),
            "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "python": platform.python_version(),
            **asdict(self),
        }

    def write(self, output: str | Path) -> Path:
        """Write ``<output>.json`` next to ``output`` (a file, or a folder of files) and return its path."""
        output = Path(output)
        record = self.to_dict()
        if output.is_file():
            record["output"] = {"path": str(output), "md5": md5(output)}
        path = output.with_name(output.name + ".json")
        path.write_text(json.dumps(record, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
        return path
