import pytest

from forkairos.domain import Domain


def test_domain_bbox_order(synthetic_domain):
    west, south, east, north = synthetic_domain.bbox
    assert west < east and south < north


def test_buffer_contains_original(synthetic_domain):
    west, south, east, north = synthetic_domain.bbox
    assert west < -70.5 and east > -70.0 and south < -33.8 and north > -33.3


def test_bbox_rounded_outwards():
    d = Domain.from_bbox((-70.12345, -33.98761, -70.00001, -33.90009))
    assert d.west <= -70.12345 and d.south <= -33.98761
    assert d.east >= -70.00001 and d.north >= -33.90009


def test_from_utm_bbox():
    """D-011 of SPTC: 10 x 10 km box in EPSG:32719 (El Yeso headwaters)."""
    d = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")
    west, south, east, north = d.bbox
    assert -70.1 < west < east < -69.8
    assert -33.7 < south < north < -33.4


def test_requires_one_source():
    with pytest.raises(ValueError):
        Domain()
