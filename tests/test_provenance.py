import hashlib
import json

from forkairos import Provenance, ScalingDecision, __version__


def test_provenance_written_next_to_output(tmp_path, intermediate):
    out = tmp_path / "forcing.nc"
    intermediate.to_netcdf(out)
    src = tmp_path / "source.nc"
    src.write_bytes(b"raw product")

    prov = Provenance(product="synthetic", config={"target": "grid_200m"})
    prov.add_input(path=src)
    prov.scaling.append(ScalingDecision("pr", "none", "no reliable gradient (H-29)"))
    path = prov.write(out)

    assert path.name == "forcing.nc.json"
    rec = json.loads(path.read_text(encoding="utf-8"))
    assert rec["forkairos_version"] == __version__
    assert rec["inputs"][0]["md5"] == hashlib.md5(b"raw product").hexdigest()
    assert rec["output"]["path"].endswith("forcing.nc")
    assert rec["scaling"][0] == {"variable": "pr", "method": "none",
                                 "reason": "no reliable gradient (H-29)", "parameters": {}}
