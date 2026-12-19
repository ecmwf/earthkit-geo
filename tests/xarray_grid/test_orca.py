# (c) Copyright 2026 European Centre for Medium-Range Weather Forecasts (ECMWF).
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Recognition of NEMO ORCA grids in 2D xarray lat/lon coordinates.

The ORCA grids of the catalogue in :mod:`earthkit.geo.grids.xarray.orca` are
recognized from a pair of 2D latitudes and longitudes without any CF grid
mapping: by their shape, by a fingerprint of seven interior points, and, at
last, by the points of the one variant they name — which are the only thing in
this whole chain that eckit-geo ever fetches. The tests here therefore spy on
:func:`~.orca._eckit_orca_latlons`, the single place the module asks eckit for
points, and check both that a grid which is not ORCA never gets there and that
a grid which does reach it is only accepted when the points agree. The last
test is the one real ORCA file of the test data, ``sosaline_2d.nc``: an ORAS5
field on the ORCA025_T grid, whose points eckit downloads from its atlas (the
mark of the test).

The synthetic fields are not ORCA grids — they are smooth curvilinear surfaces
whose seven fingerprint points have been set to the values recorded from the
eckit atlas of the variant they pretend to. That is enough for the
fingerprint; the point check below them is answered by the spy, which hands
back the field itself in place of the atlas.
"""

from unittest.mock import Mock

import numpy as np
import pytest

from earthkit.geo.grids.xarray import orca
from earthkit.geo.grids.xarray.loader import variables as get_variables
from earthkit.geo.grids.xarray.orca import (
    ORCA_FINGERPRINTS,
    ORCA_NAMES,
    _fingerprint_indices,
    orca_grid_spec,
)
from earthkit.geo.utils.testing import get_test_data

xr = pytest.importorskip("xarray")

# the shape of the smallest known ORCA grid, which every synthetic field of
# this file wears when it wants to be taken for ORCA, and sheds by one column
# when it does not
ORCA_SHAPE = (149, 182)
OTHER_SHAPE = (149, 180)


def _curved_fields(shape):
    """A smooth curvilinear pair of ``(lat, lon)`` fields of no regular grid.

    The wobble keeps the fields from looking like a regular lat/lon grid to
    the detectors which run before the ORCA one; nothing about them looks like
    an ORCA grid either, until a fingerprint point is set.
    """
    ny, nx = shape
    rows = np.arange(ny, dtype=np.float64)[:, None]
    cols = np.arange(nx, dtype=np.float64)[None, :]
    lat = -70.0 + 140.0 * rows / (ny - 1) + 0.5 * np.sin(cols / 13.0)
    lon = 170.0 - 340.0 * cols / (nx - 1) + 0.5 * np.cos(rows / 9.0)
    return np.broadcast_to(lat, shape).astype(np.float64).copy(), np.broadcast_to(lon, shape).astype(np.float64).copy()


def _orca_like_fields(name, shape=None):
    """The fields of :func:`_curved_fields`, wearing the fingerprint of ``name``.

    The seven fingerprint points of ``shape`` are set to the values recorded
    for ``name``, so the data's coordinates agree with that variant at the
    indices :func:`orca_grid_spec` reads its fingerprint at.
    """
    shape = shape or next(s for s, names in ORCA_NAMES.items() if name in names)
    lat, lon = _curved_fields(shape)
    lats, lons = ORCA_FINGERPRINTS[name]
    for (row, col), want_lat, want_lon in zip(_fingerprint_indices(*shape), lats, lons):
        lat[row, col] = want_lat
        lon[row, col] = want_lon
    return lat, lon


def _dataset(lat, lon, transposed=False):
    """A dataset of one variable on the 2D coordinates ``lat``/``lon``.

    Written the way a NEMO file writes them: dimensions without coordinate
    values, named ``y`` and ``x``, and the two 2D ``nav_lat``/``nav_lon``
    coordinates defined on them. With ``transposed`` the variable indexes the
    grid ``(x, y)``, the other way round than the coordinates are stored.
    """
    ny, nx = lat.shape
    dims = ("x", "y") if transposed else ("y", "x")
    values = np.zeros((nx, ny) if transposed else (ny, nx), dtype="float32")
    lat_da = xr.DataArray(
        lat.astype("float32"),
        dims=("y", "x"),
        name="nav_lat",
        attrs={"standard_name": "latitude", "units": "degrees_north"},
    )
    lon_da = xr.DataArray(
        lon.astype("float32"),
        dims=("y", "x"),
        name="nav_lon",
        attrs={"standard_name": "longitude", "units": "degrees_east"},
    )
    return xr.Dataset({"foo": (dims, values)}, coords={"nav_lat": lat_da, "nav_lon": lon_da})


def _answer_with_the_points(lat, lon):
    """A spy for :func:`orca._eckit_orca_latlons` which hands the data back as the atlas.

    Returns the spy; called with the name of the variant, it answers with that
    variant's shape and the very coordinates it is asked about, so that a grid
    whose fingerprint matched is matched by the point check too.
    """
    shape = lat.shape

    def fake(name):
        names = ORCA_NAMES[shape]
        assert name in names, f"{name} is not an ORCA grid of shape {shape}"
        return tuple(shape), lat.copy(), lon.copy()

    return Mock(side_effect=fake)


def _atlas_shifted_by_fold(lat, lon, shift):
    """A spy answering with the points, their fold row moved by ``shift`` degrees."""
    shape = lat.shape

    def fake(name):
        shifted_lat = lat.copy()
        shifted_lat[-1] += shift
        return tuple(shape), shifted_lat, lon.copy()

    return Mock(side_effect=fake)


# --------------------------------------------------------------------------------------
# the catalogue tables themselves
# --------------------------------------------------------------------------------------


def test_orca_tables_are_consistent():
    # every name the shapes promise has a fingerprint, and only the known
    # shapes are promised
    names = [name for group in ORCA_NAMES.values() for name in group]
    assert len(names) == len(set(names)), "a name stands for two shapes"
    assert set(names) == set(ORCA_FINGERPRINTS), "ORCA_NAMES and ORCA_FINGERPRINTS disagree"

    for shape, group in ORCA_NAMES.items():
        ny, nx = shape
        indices = _fingerprint_indices(ny, nx)
        assert len(indices) == len(set(indices)), "a shape reads one fingerprint point twice"
        for row, col in indices:
            assert 0 <= row < ny and 0 <= col < nx, (shape, row, col)
        for name in group:
            lats, lons = ORCA_FINGERPRINTS[name]
            assert len(lats) == len(lons) == len(indices), name
            assert all(np.isfinite(lats)) and all(np.isfinite(lons)), name


def test_orca_fingerprints_separate_the_variants():
    # two variants of a shape must differ, at every one of the fingerprint
    # points, by more than twice the tolerance a data point is matched at: no
    # coordinates can then sit within the tolerance of two of them
    for group in ORCA_NAMES.values():
        for i, a in enumerate(group):
            for b in group[i + 1 :]:
                lats_a, lons_a = ORCA_FINGERPRINTS[a]
                lats_b, lons_b = ORCA_FINGERPRINTS[b]
                dists = [
                    max(
                        abs(la - lb),
                        abs((oa - ob + 180.0) % 360.0 - 180.0),
                    )
                    for la, lb, oa, ob in zip(lats_a, lats_b, lons_a, lons_b)
                ]
                assert min(dists) > 2 * orca._FINGERPRINT_ATOL, (a, b, dists)


# --------------------------------------------------------------------------------------
# orca_grid_spec: when it may, and may not, ask eckit for points
# --------------------------------------------------------------------------------------


def test_orca_grid_spec_other_shape_never_looks_at_eckit(monkeypatch):
    spy = Mock(side_effect=AssertionError("must not be called"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    lat, lon = _curved_fields(OTHER_SHAPE)
    assert orca_grid_spec(lat, lon) is None
    assert not spy.called


def test_orca_grid_spec_orca_shape_other_coordinates_never_looks_at_eckit(monkeypatch):
    # the shape says ORCA, the coordinates say it is not: the fingerprint
    # settles that without eckit, whose points are the only thing here that a
    # wrong guess would have to pay for
    spy = Mock(side_effect=AssertionError("must not be called"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    lat, lon = _curved_fields(ORCA_SHAPE)
    assert orca_grid_spec(lat, lon) is None
    assert not spy.called


def test_orca_grid_spec_nan_fingerprint_never_looks_at_eckit(monkeypatch):
    spy = Mock(side_effect=AssertionError("must not be called"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    lat, lon = _orca_like_fields("ORCA2_T")
    row, col = _fingerprint_indices(*ORCA_SHAPE)[3]
    lat[row, col] = np.nan
    assert orca_grid_spec(lat, lon) is None
    assert not spy.called


def test_orca_grid_spec_ambiguous_fingerprint_never_looks_at_eckit(monkeypatch):
    # two variants sharing a fingerprint is a table defect, and this is how the
    # code treats one: no candidate is trusted, and no atlas is fetched
    spy = Mock(side_effect=AssertionError("must not be called"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)
    fingerprints = dict(ORCA_FINGERPRINTS)
    fingerprints["ORCA2_U"] = fingerprints["ORCA2_T"]
    monkeypatch.setattr(orca, "ORCA_FINGERPRINTS", fingerprints)

    lat, lon = _orca_like_fields("ORCA2_T")
    assert orca_grid_spec(lat, lon) is None
    assert not spy.called


def test_orca_grid_spec_asks_only_for_the_matched_variant(monkeypatch):
    lat, lon = _orca_like_fields("ORCA2_V")
    spy = _answer_with_the_points(lat, lon)
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    assert orca_grid_spec(lat, lon) == {"grid": "ORCA2_V"}

    assert spy.call_count == 1
    assert spy.call_args[0] == ("ORCA2_V",)


def test_orca_grid_spec_points_disagree(monkeypatch):
    # a fingerprint the data wears but points which are not its own: the grid
    # keeps its unstructured treatment
    lat, lon = _orca_like_fields("ORCA2_T")
    shifted_lat = lat.copy()
    shifted_lat[0] += 0.5  # not the fold row: the strict tolerance rules there
    monkeypatch.setattr(orca, "_eckit_orca_latlons", Mock(return_value=(ORCA_SHAPE, shifted_lat, lon)))

    assert orca_grid_spec(lat, lon) is None


def test_orca_grid_spec_fold_row_disagrees_a_little(monkeypatch):
    # the fold of the tripolar grid: the atlas and the files of one
    # configuration spell its apex differently, and the row is matched loosely
    lat, lon = _orca_like_fields("ORCA2_T")
    monkeypatch.setattr(orca, "_eckit_orca_latlons", _atlas_shifted_by_fold(lat, lon, 0.05))
    assert orca_grid_spec(lat, lon) == {"grid": "ORCA2_T"}

    # beyond even the fold tolerance, the grid is not that grid
    monkeypatch.setattr(orca, "_eckit_orca_latlons", _atlas_shifted_by_fold(lat, lon, 0.5))
    assert orca_grid_spec(lat, lon) is None


def test_orca_grid_spec_eckit_error_is_no_answer(monkeypatch):
    # no network, no catalogue: whatever eckit cannot give, the grid was not
    # an ORCA grid as far as this module is concerned, and nothing is raised
    spy = Mock(side_effect=RuntimeError("cannot download"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    lat, lon = _orca_like_fields("ORCA2_T")
    assert orca_grid_spec(lat, lon) is None
    assert spy.call_count == 1


def test_orca_grid_spec_wants_two_matching_fields():
    lat, lon = _orca_like_fields("ORCA2_T")
    assert orca_grid_spec(lat, lon.T) is None
    assert orca_grid_spec(lat[0], lon[0]) is None


# --------------------------------------------------------------------------------------
# the loader: a variable on a curvilinear pair goes ORCA or stays unstructured
# --------------------------------------------------------------------------------------


def test_xarray_grid_orca_synthetic(monkeypatch):
    lat, lon = _orca_like_fields("ORCA2_T")
    ds = _dataset(lat, lon)
    # the spy answers with the points as the dataset holds them, float32 and all
    spy = _answer_with_the_points(
        ds.nav_lat.values.astype(np.float64),
        ds.nav_lon.values.astype(np.float64),
    )
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    (v,) = get_variables(ds)

    assert v.xr_grid.grid_spec == {"grid": "ORCA2_T"}
    assert v.geo_dims == ("y", "x")
    assert v.point_order is None
    assert v.repeated_lon_dim is None
    assert v.ek_grid.type == "ORCA"
    assert tuple(v.ek_grid.shape) == ORCA_SHAPE


def test_xarray_grid_orca_transposed_indexing_stays_unstructured(monkeypatch):
    # the eckit ORCA grid iterates its points row by row: a variable indexing
    # the coordinates the other way round cannot number them, and is not even
    # asked
    spy = Mock(side_effect=AssertionError("must not be called"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    lat, lon = _orca_like_fields("ORCA2_T")
    ds = _dataset(lat, lon, transposed=True)

    (v,) = get_variables(ds)

    assert v.xr_grid.grid_spec is None
    assert v.ek_grid.type == "unstructured_ll"
    assert not spy.called


def test_xarray_grid_orca_grid_mapping_outranks_the_points(monkeypatch):
    # a variable which declares a grid mapping keeps that description of its
    # grid whatever its coordinates look like: the ORCA table is never read
    spy = Mock(side_effect=AssertionError("must not be called"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    lat, lon = _orca_like_fields("ORCA2_T")
    ds = _dataset(lat, lon)
    ds["foo"].attrs["grid_mapping"] = "crs"
    ds["crs"] = xr.DataArray(np.int32(0), attrs={"grid_mapping_name": "latitude_longitude"})

    (v,) = get_variables(ds)

    assert v.ek_grid.type == "unstructured_ll"
    assert not spy.called


def test_xarray_grid_orca_shape_other_coordinates_stays_unstructured(monkeypatch):
    # the whole check of the brief, through the loader: an ORCA-shaped
    # curvilinear grid of unknown coordinates asks eckit for nothing and is
    # the unstructured scatter of its points, as it was before
    spy = Mock(side_effect=AssertionError("must not be called"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    lat, lon = _curved_fields(ORCA_SHAPE)
    ds = _dataset(lat, lon)

    (v,) = get_variables(ds)

    assert v.xr_grid.grid_spec is None
    assert v.ek_grid.type == "unstructured_ll"
    assert tuple(v.ek_grid.shape) == (np.prod(ORCA_SHAPE),)
    assert not spy.called


def test_xarray_grid_orca_other_shape_stays_unstructured(monkeypatch):
    spy = Mock(side_effect=AssertionError("must not be called"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    lat, lon = _curved_fields(OTHER_SHAPE)
    ds = _dataset(lat, lon)

    (v,) = get_variables(ds)

    assert v.ek_grid.type == "unstructured_ll"
    assert not spy.called


def test_xarray_grid_orca_eckit_error_falls_back(monkeypatch):
    # and a grid which does look like an ORCA one, fingerprint and all, keeps
    # its unstructured treatment when eckit has no points to say
    spy = Mock(side_effect=RuntimeError("cannot download the atlas"))
    monkeypatch.setattr(orca, "_eckit_orca_latlons", spy)

    lat, lon = _orca_like_fields("ORCA2_T")
    ds = _dataset(lat, lon)

    (v,) = get_variables(ds)

    assert v.xr_grid.grid_spec is None
    assert v.ek_grid.type == "unstructured_ll"
    assert tuple(v.ek_grid.shape) == (np.prod(ORCA_SHAPE),)
    assert spy.call_count == 1


# --------------------------------------------------------------------------------------
# the one real ORCA file
# --------------------------------------------------------------------------------------


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(300)
def test_xarray_grid_orca_sosaline():
    # sosaline_2d.nc is an ORAS5 field on the ORCA025 T points: nav_lat and
    # nav_lon name the grid and the loader now reads it as the eckit grid it
    # is. The file's own coordinates are float32 and hold no fill value at the
    # land points; the atlas and the file sit 1e-5 degrees apart at every
    # point except one: the apex of the tripolar fold, 0.03 degrees from the
    # atlas' reading of it
    ds = xr.open_dataset(get_test_data("sosaline_2d.nc", subfolder="xr"))

    (v,) = [v for v in get_variables(ds) if v.name == "sosaline"]

    assert v.xr_grid.grid_spec == {"grid": "ORCA025_T"}
    assert v.geo_dims == ("y", "x")
    assert v.ek_grid.type == "ORCA"
    assert tuple(v.ek_grid.shape) == (1021, 1442)

    ek_lat, ek_lon = (np.asarray(a, dtype=np.float64) for a in v.ek_grid.to_latlons())
    lat = ds.nav_lat.values.astype(np.float64).flatten()
    lon = ds.nav_lon.values.astype(np.float64).flatten()

    assert np.abs(ek_lat - lat).max() <= orca._ORCA_FOLD_ATOL
    dlon = (ek_lon - lon + 180.0) % 360.0 - 180.0
    assert np.abs(dlon).max() <= orca._ORCA_MATCH_ATOL
    # the strict tolerance holds everywhere but at the fold
    assert np.abs(ek_lat - lat).reshape(1021, 1442)[:-1].max() <= orca._ORCA_MATCH_ATOL
