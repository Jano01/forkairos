"""WRF-SAAG downloads: the limit of simultaneous requests (NCAR GDEX allows 10 per user), retries
counted, reuse of a cached larger window, locks between processes sharing a cache, the command
line and the progress line of the app. Offline: the HTTP session is replaced by reads of the
synthetic archive of test_adapter_wrf_saag, so the real request code (semaphore, ranges,
retries) is what runs."""
import json
import os
import threading
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from shapely.geometry import box

from forkairos import Domain
from forkairos.adapters import wrf_saag as W
from forkairos.app import core

from test_adapter_wrf_saag import DAY, archive, domain, latlon  # noqa: F401  (fixture)


class _Resp:
    def __init__(self, status, content=b"", headers=None):
        self.status_code, self.content, self.headers = status, content, headers or {}


class FakeSession:
    """GET with Range / HEAD on files below ``root``, slow enough to overlap; records the most
    requests in flight, and fails the first ``fail`` GETs."""

    def __init__(self, root, delay=0.01, fail=0):
        self.root, self.delay, self.fail = Path(root), delay, fail
        self.now = self.peak = self.calls = 0
        self.lock = threading.Lock()

    def _path(self, url):
        return self.root / url.split("d616000/", 1)[1]

    def _enter(self, can_fail=True):
        with self.lock:
            self.now += 1
            self.calls += 1
            self.peak = max(self.peak, self.now)
            failing = can_fail and self.fail > 0
            if failing:
                self.fail -= 1
        time.sleep(self.delay)
        return failing

    def _exit(self):
        with self.lock:
            self.now -= 1

    def head(self, url, **k):
        try:
            self._enter(can_fail=False)
            p = self._path(url)
            return _Resp(200, headers={"Content-Length": str(p.stat().st_size)}) if p.exists() else _Resp(404)
        finally:
            self._exit()

    def get(self, url, headers=None, **k):
        try:
            if self._enter():
                raise ConnectionError("synthetic connection reset")
            p = self._path(url)
            if not p.exists():
                return _Resp(404)
            a, b = (int(v) for v in headers["Range"].split("=")[1].split("-"))
            with open(p, "rb") as fh:
                fh.seek(a)
                return _Resp(206, fh.read(b - a + 1))
        finally:
            self._exit()


def http(root, workers, **k):
    """The real HttpSource on a fake session (metadata in this process: a child would not see it)."""
    src = W.HttpSource(base_url="https://data.gdex.ucar.edu/d616000", workers=workers, retries=3,
                       metadata_processes=0)
    src.session = FakeSession(root, **k)
    return src


class LocalHttp(W.HttpSource):
    """HttpSource whose "server" is a local folder (base_url): rebuilt as it is in the metadata
    processes, so the pipeline of :func:`download` runs for real, offline."""

    def _size(self, url):
        self._count(requests=1)
        return os.path.getsize(url)

    def _range(self, url, start, size, what="chunks"):
        with self._streams:
            with open(url, "rb") as fh:
                fh.seek(start)
                b = fh.read(size)
        self._count(requests=1)
        with self._lock:
            self.bytes += len(b)
            self.stats[f"bytes_{what}"] += len(b)
        return b


def test_stream_limit_is_the_gdex_one():
    with pytest.raises(ValueError, match="at most 10 simultaneous"):
        W.HttpSource(workers=11)
    with pytest.raises(ValueError):
        W.HttpSource(workers=0)
    assert W.HttpSource().workers == W.DEFAULT_WORKERS <= W.MAX_STREAMS


@pytest.mark.parametrize("workers", [1, 3])
def test_requests_in_flight_never_exceed_workers(archive, tmp_path, workers):  # noqa: F811
    root, lat, lon = archive
    src = http(root, workers)
    reqs = W.plan(domain(lat, lon), DAY, DAY, None, tmp_path / "c", W.LocalSource(root))
    stats = W.download(reqs, src)
    assert src.session.peak <= workers and stats["downloaded"] == len(reqs)
    assert stats["requests"] == src.session.calls and stats["failed_attempts"] == 0
    assert stats["MB"] > 0 and stats["bytes_metadata"] > 0 and stats["bytes_chunks"] > 0
    # the same values as reading the files directly
    ref = W.plan(domain(lat, lon), DAY, DAY, None, tmp_path / "ref", W.LocalSource(root))
    W.download(ref, W.LocalSource(root))
    for a, b in zip(reqs, ref):
        with xr.open_dataset(a.target) as x, xr.open_dataset(b.target) as y:
            for v in a.names:
                assert np.array_equal(x[v].values, y[v].values)


def test_metadata_in_separate_processes(archive, tmp_path):  # noqa: F811
    root, lat, lon = archive
    src = LocalHttp(base_url=str(root), workers=4)
    assert src.metadata_processes == 2
    reqs = W.plan(domain(lat, lon), DAY, DAY, None, tmp_path / "c", W.LocalSource(root))[:6]
    stats = W.download(reqs, src)
    assert stats["downloaded"] == 6 and stats["metadata_processes"] == 2
    assert stats["bytes_metadata"] > 0 and stats["bytes_chunks"] > 0      # both counted, children included
    assert abs(stats["MB"] - (stats["bytes_metadata"] + stats["bytes_chunks"]) / 2**20) <= 0.06
    ref = W.plan(domain(lat, lon), DAY, DAY, None, tmp_path / "ref", W.LocalSource(root))[:6]
    W.download(ref, W.LocalSource(root))
    for a, b in zip(reqs, ref):
        with xr.open_dataset(a.target) as x, xr.open_dataset(b.target) as y:
            for v in a.names:
                assert np.array_equal(x[v].values, y[v].values)
    with pytest.raises(ValueError, match="at least one"):
        W.HttpSource(workers=2, metadata_processes=2)


def test_failed_attempts_are_retried_and_counted(archive, tmp_path):  # noqa: F811
    root, lat, lon = archive
    src = http(root, 2, fail=2)
    reqs = W.plan(domain(lat, lon), DAY, DAY, ["tas"], tmp_path / "c", W.LocalSource(root))[:2]
    stats = W.download(reqs, src)
    assert stats["failed_attempts"] == 2 and stats["downloaded"] == 2


class Refuse(W.Source):
    kind = "refuse"

    def read(self, path, names, window):
        raise AssertionError(f"downloaded {path}: should have been cut from the cache")


def test_larger_cached_window_is_reused(archive, tmp_path):  # noqa: F811
    root, lat, lon = archive
    cache = tmp_path / "cache"
    d1 = domain(lat, lon)
    la, lo = lat[3:6, 3:6], lon[3:6, 3:6]
    d2 = Domain.from_bbox((float(lo.min()), float(la.min()), float(lo.max()), float(la.max())), name="t2")
    stats = W.prefetch([d1, d2], DAY, DAY, ["tas", "pr"], cache, source=W.LocalSource(root))
    assert stats["downloaded"] == 26
    cut = 0
    for d in (d1, d2):
        reqs = W.plan(d, DAY, DAY, ["tas", "pr"], cache, W.LocalSource(root))
        assert W.traffic_mb(reqs) == 0.0
        assert all(r.target.exists() or W.container(r) is not None for r in reqs)
        s = W.download(reqs, Refuse())
        assert s["cut_from_cache"] + s["cached"] == 26 and s["downloaded"] == 0
        cut += s["cut_from_cache"]
        ref = W.plan(d, DAY, DAY, ["tas", "pr"], tmp_path / f"ref_{d.name}", W.LocalSource(root))
        W.download(ref, W.LocalSource(root))
        for a, b in zip(reqs, ref):
            with xr.open_dataset(a.target) as x, xr.open_dataset(b.target) as y:
                assert x.attrs["window"] == y.attrs["window"]
                for v in a.names:
                    assert np.array_equal(x[v].values, y[v].values) and x[v].dtype == y[v].dtype
    assert cut == 26                     # the smaller domain came entirely from the union window
    # fewer fields in the larger file: not a container
    more = W.plan(d1, DAY, DAY, ["tas", "pr", "rsds"], cache, W.LocalSource(root))
    assert W.container(more[1]) is None


def test_a_file_another_process_writes_is_waited_for(archive, tmp_path):  # noqa: F811
    root, lat, lon = archive
    reqs = W.plan(domain(lat, lon), DAY, DAY, ["tas"], tmp_path / "c", W.LocalSource(root))[:3]
    other = reqs[1]
    lock = other.target.with_name(other.target.name + ".lock")
    lock.write_text("other process")
    out = {}
    t = threading.Thread(target=lambda: out.update(W.download(reqs, W.LocalSource(root), wait_s=60)))
    t.start()
    time.sleep(1.0)
    assert t.is_alive() and not other.target.exists()            # waiting, not downloading it
    fields, a = W.LocalSource(root).read(other.path, other.names, other.window)
    W._save(other, fields, {k: a[k] for k in W.KEEP_ATTRS if k in a})    # "the other process" ends
    lock.unlink()
    t.join(30)
    assert out["downloaded"] == 2 and out["waited_for_other_process"] == 1
    assert not list(other.target.parent.glob("*.lock")) and not list(other.target.parent.glob("*.part"))


def test_a_stale_lock_is_taken_over(archive, tmp_path):  # noqa: F811
    root, lat, lon = archive
    reqs = W.plan(domain(lat, lon), DAY, DAY, ["tas"], tmp_path / "c", W.LocalSource(root))[:2]
    lock = reqs[1].target.with_name(reqs[1].target.name + ".lock")
    lock.parent.mkdir(parents=True, exist_ok=True)
    lock.write_text("dead")
    old = time.time() - W.LOCK_STALE_S - 10
    os.utime(lock, (old, old))
    stats = W.download(reqs, W.LocalSource(root))
    assert stats["downloaded"] == 2 and not lock.exists()


def test_command_line_fetch_and_resume(archive, tmp_path, monkeypatch, capsys):  # noqa: F811
    from forkairos import cli
    root, lat, lon = archive
    real = W.fetch
    seen = {}

    def fake(*a, **k):
        seen.update(k)
        return real(*a, **{**k, "root": root})
    monkeypatch.setattr(W, "fetch", fake)
    b = domain(lat, lon).bbox
    code = cli.main(["fetch", "wrf_saag", "--bbox", *map(str, b), "--buffer-km", "0", "--start", DAY, "--end", DAY,
                     "--variables", "tas,pr", "--work-dir", str(tmp_path / "w"), "--cache-dir", str(tmp_path / "c"),
                     "--workers", "3"])
    assert code == 0
    last = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert last["state"] == "done" and Path(last["result"]).exists()
    job = Path(last["job"])
    assert json.loads((job / "job.json").read_text())["workers"] == 3 and seen["workers"] == 3
    assert seen["cache_dir"].startswith(str(tmp_path / "c"))
    assert cli.main(["resume", str(job)]) == 0
    assert cli.main(["fetch", "wrf_saag", "--bbox", *map(str, b), "--start", DAY, "--end", DAY,
                     "--work-dir", str(tmp_path / "w"), "--workers", "11"]) == 1


def test_app_reads_the_wrf_progress_line():
    log = ("2026-12-30 10:00:00,000 INFO WRF-SAAG 24/50 files, 410 MB, 8.2 MB/s (50 s)\n"
           "2026-12-30 10:01:00,000 INFO WRF-SAAG 48/50 files, 820 MB, 8.1 MB/s (101 s)\n")
    p = core.progress(log, now=time.mktime(time.strptime("2026-12-30 10:01:00", "%Y-%m-%d %H:%M:%S")))
    assert p["source"] == "WRF-SAAG" and p["done"] == 48 and p["total"] == 50


def test_job_cache_root_from_the_environment(tmp_path, monkeypatch):
    monkeypatch.setenv("FORKAIROS_CACHE", str(tmp_path / "shared"))
    basin = gpd.GeoDataFrame(geometry=[box(-70.1, -33.7, -69.8, -33.4)], crs="EPSG:4326")
    job = core.new_job(tmp_path / "w", core.providers()["wrf_saag"], basin, "t", 0.0, "2020-06-17", "2020-06-17",
                       ["tas"])
    j = json.loads((job / "job.json").read_text())
    assert j["cache"]["wrf_saag"] == str((tmp_path / "shared" / ".cache_wrf_saag").resolve())
    assert j["workers"] == W.DEFAULT_WORKERS
    with pytest.raises(ValueError):
        core.new_job(tmp_path / "w", core.providers()["wrf_saag"], basin, "t", 0.0, "2020-06-17", "2020-06-17",
                     ["tas"], workers=12)
