# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Tests for the public :func:`earthkit.geo.search.nearest_values` entry point.

``nearest_values`` searches the grid of each (grid, values) part of the data for
the point nearest to each target and returns the values of that part at those
points, in a container mirroring the structure of the data. The search is the
haversine emulation of ``_search_nearest`` for now, so the expected values are
checked against the known nearest indices of the 10-degree grid. FieldList and
xarray data are covered by their own integration tests; multi-part behaviour is
exercised here through a dummy data handler, and the ``in_dims`` plumbing
through a recording stand-in for the xarray handler's ``map_values`` (the
non-xarray ``ValueError`` through the real handlers).
"""

import numpy as np
import pytest
from eckit.geo import Grid

import earthkit.geo.grids._data as data_module
import earthkit.geo.search as search
from earthkit.geo.grids._data.handler import DataHandler
from earthkit.geo.search import nearest_values
from earthkit.geo.utils.testing import NO_EKD

# The 10-degree regular lat/lon grid: 19 latitudes x 36 longitudes + 2 poles.
GRID_SPEC = {"grid": [10, 10]}
JSON_SPEC = '{"grid": [10, 10]}'
N = 684

# Two targets and the indices of the nearest points of the 10-degree grid,
# computed with nearest_point_haversine: (50, 10) gives 145, (-35, 140) gives 446.
TARGET_LATS = [50.0, -35.0]
TARGET_LONS = [10.0, 140.0]
EXPECTED_INDICES = np.array([145, 446])


class DummyMultiPart:
    """Fake multi-part data (like a FieldList): a list of (grid, values) parts."""

    def __init__(self, parts):
        self.parts = parts


class DummyMultiPartHandler(DataHandler):
    """Handler for :class:`DummyMultiPart`, calling ``func`` once per part."""

    @staticmethod
    def match(data):
        return isinstance(data, DummyMultiPart)

    def regrid(self, values, in_grid=None, out_grid=None, **kwargs):
        raise NotImplementedError

    def map_values(self, data, func, in_grid=None, **kwargs):
        return [func(grid, values) for grid, values in data.parts]


@pytest.fixture
def dummy_handler(monkeypatch):
    """Register the dummy multi-part handler for these tests."""
    monkeypatch.setattr(data_module, "DATA_HANDLERS", data_module.DATA_HANDLERS + [DummyMultiPartHandler])


@pytest.fixture
def searches(monkeypatch):
    """Replace ``_search_nearest`` with a recorder and return the recorded calls."""
    recorded = []

    def fake(grid, target_latitudes, target_longitudes):
        recorded.append((grid, target_latitudes, target_longitudes))
        return EXPECTED_INDICES

    monkeypatch.setattr(search, "_search_nearest", fake)
    return recorded


# --- plain NumPy arrays ------------------------------------------------------------------------------------


def test_ndarray_1d():
    data = np.arange(N, dtype=float)
    result = nearest_values(data, (TARGET_LATS, TARGET_LONS), in_grid=GRID_SPEC)

    assert isinstance(result, np.ndarray)
    assert result.shape == (2,)
    np.testing.assert_array_equal(result, data[EXPECTED_INDICES])
    np.testing.assert_array_equal(result, np.array([145.0, 446.0]))


def test_ndarray_2d_leading_dim():
    data = np.arange(3 * N, dtype=float).reshape(3, N)
    result = nearest_values(data, (TARGET_LATS, TARGET_LONS), in_grid=GRID_SPEC)

    # the grid axis is replaced by one entry per target, the leading dim is kept
    assert result.shape == (3, 2)
    np.testing.assert_array_equal(result, data[:, EXPECTED_INDICES])


@pytest.mark.parametrize("in_grid", [GRID_SPEC, JSON_SPEC, Grid(GRID_SPEC)], ids=["dict", "json", "grid"])
def test_ndarray_in_grid_forms(in_grid):
    data = np.arange(N, dtype=float)
    result = nearest_values(data, ([50.0], [10.0]), in_grid=in_grid)
    np.testing.assert_array_equal(result, [145.0])


def test_target_latlons_as_numpy_pair():
    # a 2 x N NumPy array works as the (latitudes, longitudes) pair, like the tuple
    data = np.arange(N, dtype=float)
    result = nearest_values(data, np.array([TARGET_LATS, TARGET_LONS]), in_grid=GRID_SPEC)

    np.testing.assert_array_equal(result, [145.0, 446.0])
    np.testing.assert_array_equal(result, nearest_values(data, (TARGET_LATS, TARGET_LONS), in_grid=GRID_SPEC))


def test_target_latlons_as_keyword():
    # the pair can also be passed as the target_latlons keyword
    data = np.arange(N, dtype=float)
    result = nearest_values(data, target_latlons=(TARGET_LATS, TARGET_LONS), in_grid=GRID_SPEC)

    np.testing.assert_array_equal(result, [145.0, 446.0])


def test_empty_targets():
    data = np.arange(N, dtype=float)
    result = nearest_values(data, ([], []), in_grid=GRID_SPEC)

    assert result.shape == (0,)


def test_empty_targets_with_leading_dim():
    data = np.arange(3 * N, dtype=float).reshape(3, N)
    result = nearest_values(data, ([], []), in_grid=GRID_SPEC)

    assert result.shape == (3, 0)


# --- the arguments reach the search step --------------------------------------------------------------------


def test_arguments_reach_the_search_step(searches):
    result = nearest_values(np.arange(N, dtype=float), ([[50, -35]], TARGET_LONS), in_grid=JSON_SPEC)

    assert len(searches) == 1
    grid, latitudes, longitudes = searches[0]
    assert isinstance(grid, Grid)
    assert grid.size() == N
    assert latitudes.ndim == 1 and latitudes.dtype == np.dtype("float64")
    assert latitudes.tolist() == [50.0, -35.0]
    assert longitudes.tolist() == [10.0, 140.0]
    np.testing.assert_array_equal(result, [145.0, 446.0])


def test_in_grid_is_forwarded(monkeypatch):
    seen = []

    def fake_map(data, func, in_grid=None, in_dims=None):
        seen.append((data, in_grid, in_dims))
        return "mapped"

    monkeypatch.setattr(data_module, "map_values_from_data", fake_map)
    data = np.zeros(N)
    result = nearest_values(data, ([50.0], [10.0]), in_grid=GRID_SPEC)

    assert result == "mapped"
    # in_dims defaults to None and is always passed on
    assert seen == [(data, GRID_SPEC, None)]


# --- multi-part data: one search per grid ---------------------------------------------------------------------


def test_indices_memoised_per_grid(dummy_handler, searches):
    grid_a = Grid(GRID_SPEC)
    grid_a_again = Grid(GRID_SPEC)  # a separate object with the same uid
    grid_b = Grid({"grid": [20, 20]})
    data = DummyMultiPart([
        (grid_a, np.arange(N, dtype=float)),
        (grid_a_again, np.arange(N, 2 * N, dtype=float)),
        (grid_b, np.zeros(N, dtype=float)),
    ])

    result = nearest_values(data, (TARGET_LATS, TARGET_LONS))

    # parts sharing a grid (by uid) are searched once
    assert len(searches) == 2
    assert searches[0][0].uid == grid_a.uid
    assert searches[1][0].uid == grid_b.uid
    # a list with one result per part, in order
    assert isinstance(result, list) and len(result) == 3
    np.testing.assert_array_equal(result[0], [145.0, 446.0])
    np.testing.assert_array_equal(result[1], EXPECTED_INDICES + N)
    np.testing.assert_array_equal(result[2], np.zeros(2))


# --- grid-only data has no values --------------------------------------------------------------------------------


@pytest.mark.parametrize("data", [Grid(GRID_SPEC), GRID_SPEC, JSON_SPEC], ids=["grid", "dict", "str"])
def test_grid_like_data_has_no_values(data):
    with pytest.raises(ValueError, match="no values"):
        nearest_values(data, (TARGET_LATS, TARGET_LONS))


def test_grid_like_data_with_in_grid_still_has_no_values():
    with pytest.raises(ValueError, match="no values"):
        nearest_values(GRID_SPEC, ([50.0], [10.0]), in_grid=GRID_SPEC)


# --- bad inputs ----------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "target_latlons", [([50.0, -35.0], [10.0]), ([50.0], [[10.0], [140.0]])], ids=["one-lon", "2d-lons"]
)
def test_unequal_targets(searches, target_latlons):
    with pytest.raises(ValueError, match="same number of elements"):
        nearest_values(np.zeros(N), target_latlons, in_grid=GRID_SPEC)
    assert searches == []


@pytest.mark.parametrize(
    "target_latlons",
    [
        [50.0],
        ([50.0], [10.0], [20.0]),
        50.0,
        None,
        {50.0: [99.0], 10.0: [88.0]},
        {1.0, 2.0},
        "ab",
    ],
    ids=["one-item", "three-items", "scalar", "none", "dict", "set", "string"],
)
def test_target_latlons_not_a_pair(searches, target_latlons):
    with pytest.raises(ValueError, match="target_latlons must be a"):
        nearest_values(np.zeros(N), target_latlons, in_grid=GRID_SPEC)
    assert searches == []


def test_k_and_radius_are_rejected(searches):
    # the k and radius keyword arguments were removed from the signature
    with pytest.raises(TypeError, match="unexpected keyword argument"):
        nearest_values(np.zeros(N), ([50.0], [10.0]), k=1, in_grid=GRID_SPEC)
    with pytest.raises(TypeError, match="unexpected keyword argument"):
        nearest_values(np.zeros(N), ([50.0], [10.0]), radius=1e6, in_grid=GRID_SPEC)
    assert searches == []


def test_ndarray_without_in_grid():
    with pytest.raises(ValueError, match="in_grid must be specified"):
        nearest_values(np.zeros(N), ([50.0], [10.0]))


def test_ndarray_size_mismatch():
    with pytest.raises(ValueError, match=r"does not match the 684 points"):
        nearest_values(np.zeros(10), ([50.0], [10.0]), in_grid=GRID_SPEC)


def test_unsupported_data_type():
    with pytest.raises(ValueError, match=r"type int"):
        nearest_values(42, ([50.0], [10.0]))


# --- in_dims (xarray only) -------------------------------------------------------------------------------------


requires_ekd = pytest.mark.skipif(NO_EKD, reason="No earthkit-data available")

IN_DIMS_ERROR = "only supported for xarray data"


@pytest.fixture(scope="module")
def grib_message():
    """The bytes of one 10x10 global lat-lon GRIB message (the values are never read)."""
    if NO_EKD:
        pytest.skip("No earthkit-data available")

    import gribapi

    handle = gribapi.grib_new_from_samples("regular_ll_sfc_grib1")
    try:
        gribapi.grib_set(handle, "Ni", 36)
        gribapi.grib_set(handle, "Nj", 19)
        gribapi.grib_set(handle, "latitudeOfFirstGridPointInDegrees", 90)
        gribapi.grib_set(handle, "longitudeOfFirstGridPointInDegrees", 0)
        gribapi.grib_set(handle, "iDirectionIncrementInDegrees", 10)
        gribapi.grib_set(handle, "jDirectionIncrementInDegrees", 10)
        gribapi.grib_set(handle, "latitudeOfLastGridPointInDegrees", -90)
        gribapi.grib_set(handle, "longitudeOfLastGridPointInDegrees", 350)
        gribapi.grib_set(handle, "parameter", "134")
        return gribapi.grib_get_message(handle)
    finally:
        gribapi.grib_release(handle)


def test_in_dims_with_ndarray():
    with pytest.raises(ValueError, match=IN_DIMS_ERROR):
        nearest_values(np.zeros(N), ([50.0], [10.0]), in_grid=GRID_SPEC, in_dims=["x"])


@requires_ekd
def test_in_dims_with_fieldlist(grib_message):
    from earthkit.data import from_source

    fields = from_source("memory", grib_message * 2).to_fieldlist()
    with pytest.raises(ValueError, match=IN_DIMS_ERROR):
        nearest_values(fields, ([50.0], [10.0]), in_dims="x")


@requires_ekd
def test_in_dims_with_field(grib_message):
    from earthkit.data import from_source

    field = from_source("memory", grib_message).to_fieldlist()[0]
    with pytest.raises(ValueError, match=IN_DIMS_ERROR):
        nearest_values(field, ([50.0], [10.0]), in_dims=["x"])


@requires_ekd
def test_in_dims_with_grib_bytes(grib_message):
    with pytest.raises(ValueError, match=IN_DIMS_ERROR):
        nearest_values(grib_message, ([50.0], [10.0]), in_dims=["x"])


@requires_ekd
def test_in_dims_with_grib_bytesio(grib_message):
    from io import BytesIO

    with pytest.raises(ValueError, match=IN_DIMS_ERROR):
        nearest_values(BytesIO(grib_message), ([50.0], [10.0]), in_dims=["x"])


@pytest.mark.parametrize("data", [Grid(GRID_SPEC), GRID_SPEC, JSON_SPEC], ids=["grid", "dict", "str"])
def test_grid_like_data_with_in_dims_keeps_the_no_values_error(data):
    # the existing "no values" error comes first: it is about the data, not about in_dims
    with pytest.raises(ValueError, match="no values"):
        nearest_values(data, ([50.0], [10.0]), in_dims=["x"])


def _stub_xarray_map_values(monkeypatch):
    """Replace ``XarrayDataHandler.map_values`` with a recorder of its arguments.

    Returns the list of ``(data, in_grid, extra kwargs)`` calls it records. Only
    the plumbing through :func:`map_values_from_data` is tested here, so the
    xarray handler itself (which still evolves) is not involved; the stub needs
    xarray only to build data that the handler matches.
    """
    pytest.importorskip("xarray")
    from earthkit.geo.grids._data.xarray.handler import XarrayDataHandler

    calls = []

    def fake_map_values(self, data, func, in_grid=None, **kwargs):
        calls.append((data, in_grid, kwargs))
        return "mapped"

    monkeypatch.setattr(XarrayDataHandler, "map_values", fake_map_values)
    return calls


def test_in_dims_none_leaves_the_handler_call_unchanged(monkeypatch):
    xr = pytest.importorskip("xarray")
    calls = _stub_xarray_map_values(monkeypatch)
    ds = xr.Dataset({"t": (("row", "col"), np.zeros((19, 36)))})

    result = nearest_values(ds, ([50.0], [10.0]))

    assert result == "mapped"
    assert len(calls) == 1
    _, in_grid, kwargs = calls[0]
    assert in_grid is None
    # without in_dims nothing changes: the keyword is not even passed on
    assert "in_dims" not in kwargs


def test_in_dims_reaches_the_xarray_handler(monkeypatch):
    xr = pytest.importorskip("xarray")
    calls = _stub_xarray_map_values(monkeypatch)
    ds = xr.Dataset({"t": (("row", "col"), np.zeros((19, 36)))})

    result = nearest_values(ds, ([50.0], [10.0]), in_grid=GRID_SPEC, in_dims=["row", "col"])

    assert result == "mapped"
    assert len(calls) == 1
    data, in_grid, kwargs = calls[0]
    assert data is ds
    assert in_grid == GRID_SPEC
    # forwarded as the in_dims keyword, as given, for the xarray handler to use
    assert kwargs == {"in_dims": ["row", "col"]}


# --- the public interface ------------------------------------------------------------------------------------------


def test_nearest_values_is_public():
    import earthkit.geo

    assert earthkit.geo.search.nearest_values is nearest_values
    # no new top-level name
    assert "nearest_values" not in earthkit.geo.__all__
