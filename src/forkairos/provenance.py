"""Provenance record written next to every forkairos output.

A ``<output>.json`` file states what product went in (with checksums), with
which forkairos version and configuration, and what scaling was decided for
each variable and why. It is plain JSON so that other tools (or a future
interface) can read it without forkairos.

Pairing a data file with its record. The data file and the record are each written
atomically, but two renames are not one transaction: an interruption between them, or a
later overwrite, could leave a data file without its record or with an older one. So every
write gets an identifier (``forkairos_write_id``), stored in the NetCDF before its rename and
in ``output.write_id`` of the record; :func:`check` compares them (cheap: no full read) and,
with ``full=True`` or for files that carry no identifier, the checksums. A folder of files
(MuSA) is checked against the list of files and checksums in its record.
"""
from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import uuid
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


WRITE_ID_ATTR = "forkairos_write_id"


class ProvenanceMismatch(ValueError):
    """A forkairos output whose provenance record is missing, unreadable or of another write."""


def new_write_id() -> str:
    return uuid.uuid4().hex


def record_path(output: str | Path) -> Path:
    output = Path(output)
    return output.with_name(output.name + ".json")


def _nc_write_id(path: Path) -> str | None:
    import netCDF4
    with netCDF4.Dataset(path) as nc:
        return nc.getncattr(WRITE_ID_ATTR) if WRITE_ID_ATTR in nc.ncattrs() else None


def _checksum_problem(path: Path, rec: dict) -> str | None:
    have = {k: rec[k] for k in ("sha256", "md5") if k in rec}
    if not have:
        return f"{path.name}: the provenance record has no checksum for it"
    now = checksums(path)
    key = "sha256" if "sha256" in have else "md5"
    return None if now[key] == have[key] else f"{path.name}: content differs from its provenance record ({key})"


def check(output: str | Path, full: bool = False) -> list[str]:
    """Problems that make the provenance record of ``output`` (a file or a folder of files)
    not correspond to it; empty if it does. See the module notes."""
    output = Path(output)
    rp = record_path(output)
    if not rp.exists():
        return [f"{output.name}: no provenance record ({rp.name})"]
    try:
        out = json.loads(rp.read_text(encoding="utf-8")).get("output")
    except ValueError:
        return [f"{rp.name}: unreadable provenance record"]
    if not isinstance(out, dict):
        return [f"{rp.name}: the record does not describe its output"]
    problems = []
    if output.is_dir():
        listed = {f["name"]: f for f in out.get("files", [])}
        present = {f.name for f in output.glob("*.nc")}
        problems += [f"{output.name}/{n}: listed in the record but absent" for n in sorted(set(listed) - present)]
        problems += [f"{output.name}/{n}: not in the record (another export?)" for n in sorted(present - set(listed))]
        for n in sorted(set(listed) & present):
            f = output / n
            wid = _nc_write_id(f)
            if out.get("write_id") and wid != out["write_id"]:
                problems.append(f"{output.name}/{n}: written by another export than its record")
            elif full or not out.get("write_id"):
                problems += [p for p in [_checksum_problem(f, listed[n])] if p]
        for extra in out.get("extra_files", []):
            f = Path(extra["path"])
            wid = _nc_write_id(f) if f.exists() and f.suffix == ".nc" else None
            if not f.exists():
                problems.append(f"{f.name}: listed in the record but absent")
            elif out.get("write_id") and wid is not None and wid != out["write_id"]:
                problems.append(f"{f.name}: written by another export than its record")
            elif full or wid is None:
                problems += [p for p in [_checksum_problem(f, extra)] if p]
        return problems
    if not output.exists():
        return [f"{output.name}: absent"]
    wid = _nc_write_id(output) if output.suffix == ".nc" else None
    if out.get("write_id") is not None or wid is not None:
        if wid != out.get("write_id"):
            return [f"{output.name}: written by another write than its provenance record "
                    f"(identifiers {wid} and {out.get('write_id')})"]
        if not full:
            return []
    return [p for p in [_checksum_problem(output, out)] if p]


def require(output: str | Path, full: bool = False) -> None:
    """Raise :class:`ProvenanceMismatch` if :func:`check` finds problems."""
    problems = check(output, full=full)
    if problems:
        raise ProvenanceMismatch("; ".join(problems) + ". Regenerate the output (forkairos does not use a "
                                 "file whose provenance does not correspond to it)")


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

    def write(self, output: str | Path, write_id: str | None = None,
              extra_files: list[str | Path] = ()) -> Path:
        """Write ``<output>.json`` next to ``output`` (a file, or a folder of ``.nc`` files),
        atomically, and return its path. ``write_id``: the identifier written into the output
        (module notes); ``extra_files``: files of the same export outside the folder."""
        output = Path(output)
        record = self.to_dict()
        if output.is_file():
            record["output"] = {"path": str(output), "write_id": write_id, **checksums(output)}
        elif output.is_dir():
            record["output"] = {"path": str(output), "write_id": write_id,
                                "files": [{"name": f.name, **checksums(f)} for f in sorted(output.glob("*.nc"))],
                                "extra_files": [{"path": str(f), **checksums(f)} for f in map(Path, extra_files)]}
        path = record_path(output)
        tmp = path.with_name(path.name + ".part")
        try:
            tmp.write_text(json.dumps(record, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)
        return path
