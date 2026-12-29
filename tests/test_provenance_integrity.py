"""A data file is never accepted with a provenance record that does not correspond to it
(review of 29-dic-2026, finding 2). See forkairos.provenance, module notes."""
import json
import shutil

import netCDF4
import pytest

from forkairos import io, provenance
from forkairos.app import core
from forkairos.provenance import Provenance, ProvenanceMismatch
from forkairos.writers import chm, musa
from test_adapter_local import chm14_file
from test_cf import _with_period
from test_scaling import source
from test_writers import _scaled, north_plane_dem  # noqa: F401  (fixture)


def _write(path, product="a"):
    return io.write_intermediate(_with_period(source(times=24)), path, Provenance(product=product))


def test_written_file_and_record_correspond(tmp_path):
    p = _write(tmp_path / "r.nc")
    assert provenance.check(p) == [] and provenance.check(p, full=True) == []
    rec = json.loads(provenance.record_path(p).read_text())
    assert rec["output"]["write_id"] and "sha256" in rec["output"]
    assert "forkairos_write_id" not in io.open_intermediate(p).attrs        # removed on reading
    assert not list(tmp_path.glob("*.part"))


def test_new_data_with_old_record_is_refused(tmp_path):
    """An overwrite interrupted between the two renames: new NetCDF, record of the earlier write."""
    p = _write(tmp_path / "r.nc", "first")
    old_record = provenance.record_path(p).read_text()
    _write(tmp_path / "r.nc", "second")
    provenance.record_path(p).write_text(old_record)
    with pytest.raises(ProvenanceMismatch, match="another write"):
        io.open_intermediate(p)


def test_interrupted_record_write_leaves_the_old_record_and_is_detected(tmp_path, monkeypatch):
    p = _write(tmp_path / "r.nc", "first")
    before = provenance.record_path(p).read_text()

    def boom(self, *a, **k):
        raise KeyboardInterrupt
    monkeypatch.setattr(Provenance, "to_dict", boom)
    with pytest.raises(KeyboardInterrupt):
        _write(tmp_path / "r.nc", "second")
    monkeypatch.undo()
    assert provenance.record_path(p).read_text() == before                     # not truncated
    assert not list(tmp_path.glob("*.part"))
    with pytest.raises(ProvenanceMismatch):
        io.open_intermediate(p)


def test_missing_or_truncated_record_is_refused(tmp_path):
    p = _write(tmp_path / "r.nc")
    rp = provenance.record_path(p)
    rp.write_text(rp.read_text()[:40])
    with pytest.raises(ProvenanceMismatch, match="unreadable"):
        io.open_intermediate(p)
    rp.unlink()
    with pytest.raises(ProvenanceMismatch, match="no provenance record"):
        io.open_intermediate(p)
    assert io.open_intermediate(p, check_provenance=False).sizes["time"] == 24   # explicit opt-out


def test_full_check_sees_a_changed_content_with_the_same_identifier(tmp_path):
    p = _write(tmp_path / "r.nc")
    with netCDF4.Dataset(p, "a") as nc:
        nc["tas"][0, 0, 0] = 200.0
    assert provenance.check(p) == []                         # the cheap check: same write
    assert any("content differs" in x for x in provenance.check(p, full=True))


def test_chm_forcing_and_record(tmp_path):
    from forkairos.adapters import local
    f = local.fetch(chm14_file(tmp_path / "f.nc"), "hres_mbcn_courard")
    out = chm.write(f.ds, tmp_path / "chm.nc", f.provenance)
    assert provenance.check(out, full=True) == []
    other = chm.write(f.ds, tmp_path / "chm2.nc", f.provenance)
    shutil.copy(other, out)                                   # another write, old record
    assert provenance.check(out)


def test_musa_folder_is_one_export(tmp_path, north_plane_dem):  # noqa: F811
    ds, prov = _scaled(north_plane_dem)
    folder, dem = tmp_path / "Forcing", tmp_path / "DEM" / "DEM.nc"
    files = musa.write(ds, folder, prov, freq="D", dem_path=dem)
    musa.check(folder, full=True)
    rec = json.loads(provenance.record_path(folder).read_text())
    assert [f["name"] for f in rec["output"]["files"]] == [f.name for f in files]
    assert rec["output"]["extra_files"][0]["path"] == str(dem)
    # a stray file, a missing file
    (folder / "forcing_other.nc").write_bytes(files[0].read_bytes())
    with pytest.raises(ProvenanceMismatch, match="not in the record"):
        musa.check(folder)
    (folder / "forcing_other.nc").unlink()
    files[1].unlink()
    with pytest.raises(ProvenanceMismatch, match="absent"):
        musa.check(folder)


def test_musa_overwrite_interrupted_before_the_record(tmp_path, north_plane_dem, monkeypatch):  # noqa: F811
    ds, prov = _scaled(north_plane_dem)
    folder = tmp_path / "Forcing"
    musa.write(ds, folder, prov, freq="D")

    def boom(self, *a, **k):
        raise KeyboardInterrupt
    monkeypatch.setattr(Provenance, "write", boom)
    with pytest.raises(KeyboardInterrupt):
        musa.write(ds, folder, prov, freq="MS", overwrite=True)    # new files, old record
    monkeypatch.undo()
    with pytest.raises(ProvenanceMismatch):
        musa.check(folder)


def test_app_exports_refuse_a_result_without_its_record(tmp_path):
    p = _write(tmp_path / "result.nc")
    provenance.record_path(p).unlink()
    ds, prov = core.open_result(p)                            # viewing: opens, with the problem noted
    assert prov["provenance_problems"]
    with pytest.raises(ProvenanceMismatch):
        core.open_result(p, strict=True)                      # exports: refused
