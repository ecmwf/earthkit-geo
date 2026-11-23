# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Tests for value mapping in xarray data.

:meth:`XarrayDataHandler.map_values` calls a function once per geographical
variable of an ``xarray.Dataset`` or ``xarray.DataArray``, with that variable's
grid and its values flattened onto the grid (points on the LAST axis, leading
dimensions kept), and returns the results in a container mirroring the data:
the single result for a DataArray, a dict for a Dataset. It is reached through
the shared resolver :func:`map_values_from_data`, which dispatches xarray
objects to this handler.

The ``in_dims`` argument lets the user name the geographical dimensions of the
data instead of having them detected, in the order their points are laid out in.
"""

import numpy as np
import pytest
from eckit.geo import Grid

from earthkit.geo.grids._data import map_values_from_data
from earthkit.geo.grids._data.xarray.handler import XarrayDataHandler

xr = pytest.importorskip("xarray")

# The regular lat/lon grid of the synthetic test data: 3 latitudes x 4 longitudes,
# 10 degrees apart, detected by the loader as a regular_ll grid.
LAT = np.array([50.0, 40.0, 30.0])
LON = np.array([0.0, 10.0, 20.0, 30.0])
GRID_SPEC = {"grid": [10, 10], "area": [50, 0, 30, 30]}
NLAT, NLON = 3, 4
N = NLAT * NLON

# The synthetic field: value = 100 * lat_index + lon_index, so the flattened
# values handed to func identify the grid point order by themselves.
VALUES = (100 * np.arange(NLAT)[:, None] + np.arange(NLON)[None, :]).astype(np.float64)
# The expected values for func: the field flattened in (lat, lon) order, which
# is the point order of the regular_ll grid detected from the coordinates.
FLAT = VALUES.reshape(N)
# The same values flattened in (lon, lat) order, i.e. by the in_dims argument
# given the other way round from the dimensions detected from the coordinates.
FLAT_LON_LAT = VALUES.T.reshape(N)

# The global 10-degree grid (684 points), too big for the 12-point test data.
GLOBAL_SPEC = {"grid": [10, 10]}
GLOBAL_N = 684

# A 12-point unstructured grid holding the same points as the detected regular_ll
# grid in the same order, but with its own uid: an explicit in_grid to override it.
UNSTRUCTURED_SPEC = {"latitudes": np.repeat(LAT, NLON).tolist(), "longitudes": np.tile(LON, NLAT).tolist()}

# The same points, in the (lon, lat) order the data is in when it is flattened
# with in_dims=["lon", "lat"].
UNSTRUCTURED_LON_LAT_SPEC = {"latitudes": np.tile(LAT, NLON).tolist(), "longitudes": np.repeat(LON, NLAT).tolist()}


def _field(name="a"):
    """The synthetic 3 x 4 lat/lon DataArray, named by default."""
    return xr.DataArray(VALUES, dims=("lat", "lon"), coords={"lat": LAT, "lon": LON}, name=name)


def _mystery_field(name="a"):
    """The synthetic field on dimensions the guesser does not know, without coordinates."""
    return xr.DataArray(VALUES, dims=("row", "col"), name=name)


def _xy_field(name="a"):
    """The synthetic field on x/y dimensions with numeric coordinates and no projection.

    The guesser recognises x and y and detects an x/y grid, but that grid cannot be
    turned into an eckit one without projection metadata: only an explicit in_grid
    says what points the values sit on.
    """
    return xr.DataArray(VALUES, dims=("y", "x"), coords={"y": LAT, "x": LON}, name=name)


def _unguessable_field(name="a"):
    """The synthetic field on dimensions the guesser cannot build a grid out of.

    Its 2-D ``lat`` and 1-D ``lon`` coordinates are recognised as grid coordinates,
    but their dimensions do not agree, so guessing the grid raises.
    """
    return xr.DataArray(
        VALUES,
        dims=("row", "col"),
        coords={"lat": (("row", "col"), VALUES), "lon": ("col", LON)},
        name=name,
    )


def _timed_field():
    """The synthetic field with a time dimension, stored as (time, lon, lat)."""
    # value = 10000 * time_index + 100 * lat_index + lon_index, in (time, lon, lat) order
    data = 10000 * np.arange(2)[:, None, None] + np.arange(NLON)[None, :, None] + 100 * np.arange(NLAT)[None, None, :]
    return xr.DataArray(
        data.astype(np.float64),
        dims=("time", "lon", "lat"),
        coords={"time": np.array([1.0, 2.0]), "lat": LAT, "lon": LON},
        name="a",
    )


class Recorder:
    """A ``func`` that records its (grid, values) calls and returns the values it was given."""

    def __init__(self):
        self.calls = []

    def __call__(self, grid, values):
        self.calls.append((grid, values))
        return values


# --- DataArray ---------------------------------------------------------------------------


def test_data_array_values_flattened():
    """A 2-D lat/lon DataArray gives one call with its values flattened in grid point order."""
    func = Recorder()
    result = XarrayDataHandler().map_values(_field(), func)

    assert len(func.calls) == 1
    grid, values = func.calls[0]
    assert isinstance(grid, Grid)
    assert grid.uid == Grid(GRID_SPEC).uid
    assert values.ndim == 1
    np.testing.assert_array_equal(values, FLAT)
    # the result of func is returned unchanged, not wrapped
    assert result is values


def test_data_array_unnamed():
    """An unnamed DataArray works too: it is given a temporary name for the loader."""
    func = Recorder()
    result = XarrayDataHandler().map_values(_field().rename(None), func)

    assert len(func.calls) == 1
    np.testing.assert_array_equal(func.calls[0][1], FLAT)
    np.testing.assert_array_equal(result, FLAT)


def test_leading_dim_geo_dims_not_last():
    """With a time dimension and the geo dims not last, the leading dimension is kept."""
    func = Recorder()
    result = XarrayDataHandler().map_values(_timed_field(), func)

    assert len(func.calls) == 1
    grid, values = func.calls[0]
    assert grid.uid == Grid(GRID_SPEC).uid
    # points on the LAST axis, time in front of it, transposed from (time, lon, lat)
    assert values.shape == (2, N)
    np.testing.assert_array_equal(values, 10000 * np.arange(2)[:, None] + FLAT[None, :])
    np.testing.assert_array_equal(result, values)


def test_func_result_returned_as_is():
    """Whatever func returns for the single variable is the result."""
    sentinel = object()
    result = XarrayDataHandler().map_values(_field(), lambda grid, values: sentinel)
    assert result is sentinel


# --- Dataset ------------------------------------------------------------------------------


def test_dataset_two_variables():
    """A Dataset gives a dict keyed by variable name, one func call per variable."""
    ds = xr.Dataset(
        {
            "a": xr.Variable(("lat", "lon"), VALUES),
            "b": xr.Variable(("lat", "lon"), 2 * VALUES),
        },
        coords={"lat": LAT, "lon": LON},
    )
    func = Recorder()
    result = XarrayDataHandler().map_values(ds, func)

    assert isinstance(result, dict)
    assert list(result) == ["a", "b"]
    assert len(func.calls) == 2
    np.testing.assert_array_equal(result["a"], FLAT)
    np.testing.assert_array_equal(result["b"], 2 * FLAT)


def test_dataset_two_grids():
    """Variables on different grids are supported: each call gets its own grid."""
    values_b = np.arange(10, dtype=np.float64).reshape(2, 5)
    ds = xr.Dataset(
        {
            "a": xr.Variable(("lat", "lon"), VALUES),
            "b": xr.Variable(("latitude", "longitude"), values_b),
        },
        coords={
            "lat": LAT,
            "lon": LON,
            "latitude": np.array([80.0, 70.0]),
            "longitude": np.array([0.0, 15.0, 30.0, 45.0, 60.0]),
        },
    )
    func = Recorder()
    result = XarrayDataHandler().map_values(ds, func)

    assert sorted(result) == ["a", "b"]
    assert len(func.calls) == 2
    (grid_a, values_a), (grid_b, values_b) = func.calls
    assert grid_a.uid == Grid(GRID_SPEC).uid
    assert grid_b.uid != grid_a.uid
    assert grid_a.size() == N
    assert grid_b.size() == 10
    assert values_a.shape == (N,)
    assert values_b.shape == (10,)
    np.testing.assert_array_equal(result["a"], FLAT)
    np.testing.assert_array_equal(result["b"], values_b.reshape(10))


def test_dataset_auxiliary_variable_skipped():
    """A non-geographical variable is not visited and does not appear in the dict."""
    ds = xr.Dataset(
        {
            "a": xr.Variable(("lat", "lon"), VALUES),
            "station": xr.Variable(("station",), np.arange(N, dtype=np.float64)),
        },
        coords={"lat": LAT, "lon": LON},
    )
    func = Recorder()
    result = XarrayDataHandler().map_values(ds, func)

    assert list(result) == ["a"]
    assert len(func.calls) == 1
    np.testing.assert_array_equal(result["a"], FLAT)


# --- explicit in_grid ----------------------------------------------------------------------


def test_in_grid_used_for_every_variable():
    """With in_grid given it is the grid of every selected variable, not the detected one."""
    ds = xr.Dataset(
        {
            "a": xr.Variable(("lat", "lon"), VALUES),
            "b": xr.Variable(("lat", "lon"), 2 * VALUES),
        },
        coords={"lat": LAT, "lon": LON},
    )
    func = Recorder()
    result = XarrayDataHandler().map_values(ds, func, in_grid=UNSTRUCTURED_SPEC)

    assert sorted(result) == ["a", "b"]
    assert len(func.calls) == 2
    for grid, values in func.calls:
        assert grid.uid == Grid(UNSTRUCTURED_SPEC).uid
        assert grid.uid != Grid(GRID_SPEC).uid

    np.testing.assert_array_equal(result["a"], FLAT)
    np.testing.assert_array_equal(result["b"], 2 * FLAT)


def test_in_grid_size_mismatch():
    """The grid dimensions of a variable must have as many points as its grid."""
    with pytest.raises(ValueError, match="does not match"):
        XarrayDataHandler().map_values(_field(), lambda grid, values: None, in_grid=GLOBAL_SPEC)


def test_in_grid_without_geo_variable():
    """Coordinate-free data holds no grid dimensions even with in_grid: a clear error."""
    ds = xr.Dataset({"a": xr.Variable(("values",), np.zeros(GLOBAL_N))})
    with pytest.raises(ValueError, match=r"in_grid"):
        XarrayDataHandler().map_values(ds, lambda grid, values: None, in_grid=GLOBAL_SPEC)


# --- explicit in_dims ----------------------------------------------------------------------


def test_in_dims_data_array_the_guesser_cannot_read():
    """in_dims selects a DataArray whose dimensions the guesser does not know, with the given in_grid."""
    func = Recorder()
    result = XarrayDataHandler().map_values(_mystery_field(), func, in_grid=GRID_SPEC, in_dims=["row", "col"])

    assert len(func.calls) == 1
    grid, values = func.calls[0]
    assert grid.uid == Grid(GRID_SPEC).uid
    np.testing.assert_array_equal(values, FLAT)
    np.testing.assert_array_equal(result, FLAT)

    # the same data holds no geographical variable at all without in_dims
    with pytest.raises(ValueError, match=r"in_grid"):
        XarrayDataHandler().map_values(_mystery_field(), lambda grid, values: None)


def test_in_dims_survives_failed_coordinate_guessing():
    """Coordinates the guesser raises on cannot defeat an explicit in_grid plus in_dims."""
    data = _unguessable_field()
    with pytest.raises(ValueError, match="Cannot establish grid"):
        XarrayDataHandler().map_values(data, lambda grid, values: None, in_grid=GRID_SPEC)

    func = Recorder()
    result = XarrayDataHandler().map_values(data, func, in_grid=GRID_SPEC, in_dims=["row", "col"])

    assert len(func.calls) == 1
    assert func.calls[0][0].uid == Grid(GRID_SPEC).uid
    np.testing.assert_array_equal(result, FLAT)


def test_in_dims_dataset():
    """in_dims on a Dataset gives a dict with every variable defined on the dimensions."""
    ds = xr.Dataset({"a": xr.Variable(("row", "col"), VALUES), "b": xr.Variable(("row", "col"), 2 * VALUES)})
    func = Recorder()
    result = XarrayDataHandler().map_values(ds, func, in_grid=UNSTRUCTURED_SPEC, in_dims=["row", "col"])

    assert list(result) == ["a", "b"]
    assert len(func.calls) == 2
    for grid, values in func.calls:
        assert grid.uid == Grid(UNSTRUCTURED_SPEC).uid
    np.testing.assert_array_equal(result["a"], FLAT)
    np.testing.assert_array_equal(result["b"], 2 * FLAT)


def test_in_dims_overrides_the_detected_order():
    """The dimensions are flattened in the order in_dims gives, not in the detected one."""
    func = Recorder()
    result = XarrayDataHandler().map_values(_field(), func, in_grid=UNSTRUCTURED_LON_LAT_SPEC, in_dims=["lon", "lat"])

    assert len(func.calls) == 1
    grid, values = func.calls[0]
    assert grid.uid == Grid(UNSTRUCTURED_LON_LAT_SPEC).uid
    np.testing.assert_array_equal(values, FLAT_LON_LAT)
    assert not np.array_equal(values, FLAT)
    np.testing.assert_array_equal(result, FLAT_LON_LAT)


def test_in_dims_with_leading_dimension():
    """in_dims on data with a leading dimension keeps that dimension in front of the points."""
    data = np.arange(2 * N, dtype=np.float64).reshape(2, NLAT, NLON)
    array = xr.DataArray(data, dims=("time", "row", "col"))

    func = Recorder()
    result = XarrayDataHandler().map_values(array, func, in_grid=GRID_SPEC, in_dims=["row", "col"])

    assert result.shape == (2, N)
    np.testing.assert_array_equal(result[0], np.arange(N))
    np.testing.assert_array_equal(result[1], np.arange(N, 2 * N))


def test_in_dims_single_name():
    """in_dims can be a single dimension name, and a one-dimensional variable can be the data."""
    array = xr.DataArray(np.arange(N, dtype=np.float64), dims=("station",), name="a")

    func = Recorder()
    result = XarrayDataHandler().map_values(array, func, in_grid=UNSTRUCTURED_SPEC, in_dims="station")

    assert len(func.calls) == 1
    assert func.calls[0][0].uid == Grid(UNSTRUCTURED_SPEC).uid
    np.testing.assert_array_equal(result, np.arange(N))


def test_in_dims_variable_without_the_dimensions_is_skipped():
    """A variable missing one of the in_dims dimensions is left out, not an error."""
    data_vars = {
        "a": xr.Variable(("row", "col"), VALUES),
        "b": xr.Variable(("row",), np.zeros(NLAT)),
        "c": xr.Variable(("site", "col"), np.zeros((5, NLON))),
    }
    ds = xr.Dataset(data_vars)
    func = Recorder()
    result = XarrayDataHandler().map_values(ds, func, in_grid=GRID_SPEC, in_dims=["row", "col"])

    assert list(result) == ["a"]
    assert len(func.calls) == 1
    np.testing.assert_array_equal(result["a"], FLAT)


def test_in_dims_auxiliary_variable_is_skipped():
    """in_dims does not rescue an auxiliary variable: the skip set still applies."""
    ds = xr.Dataset(
        {
            "a": xr.Variable(("lat", "lon"), VALUES),
            "weights": xr.Variable(("lat", "lon"), np.ones((NLAT, NLON))),
        },
        coords={"lat": LAT, "lon": LON},
    )
    ds["a"].attrs["coordinates"] = "weights"

    func = Recorder()
    result = XarrayDataHandler().map_values(ds, func, in_dims=["lat", "lon"])

    assert list(result) == ["a"]
    assert len(func.calls) == 1
    np.testing.assert_array_equal(result["a"], FLAT)


def test_in_dims_no_variable_matches():
    """No variable on the in_dims dimensions is an error naming them and the ones there are."""
    with pytest.raises(ValueError) as excinfo:
        XarrayDataHandler().map_values(_field(), lambda grid, values: None, in_dims=["x", "y"])

    message = str(excinfo.value)
    assert "'in_dims'" in message
    assert "['x', 'y']" in message
    assert "lat" in message and "lon" in message


def test_in_dims_without_grid():
    """Dimensions that match but no grid to lay them on still ask for an in_grid."""
    with pytest.raises(ValueError, match=r"in_grid"):
        XarrayDataHandler().map_values(_mystery_field(), lambda grid, values: None, in_dims=["row", "col"])


def test_in_dims_grid_that_cannot_be_built():
    """Coordinates detected but impossible to turn into a grid ask for an in_grid too.

    Here the guesser does recognise the x/y coordinates of the data, and the grid it
    builds from them cannot be converted into an eckit one without projection
    metadata: that must not escape as an error over the given in_dims.
    """
    data = _xy_field()

    func = Recorder()
    result = XarrayDataHandler().map_values(data, func, in_grid=UNSTRUCTURED_SPEC, in_dims=["y", "x"])
    assert len(func.calls) == 1
    assert func.calls[0][0].uid == Grid(UNSTRUCTURED_SPEC).uid
    np.testing.assert_array_equal(result, FLAT)

    with pytest.raises(ValueError, match=r"in_grid"):
        XarrayDataHandler().map_values(data, lambda grid, values: None, in_dims=["y", "x"])

    # the same through the shared resolver
    with pytest.raises(ValueError, match=r"in_grid"):
        map_values_from_data(data, lambda grid, values: None, in_dims=["y", "x"])
    size = map_values_from_data(data, lambda grid, values: grid.size(), in_grid=UNSTRUCTURED_SPEC, in_dims=["y", "x"])
    assert size == N

    # without in_dims nothing is swallowed: the unbuildable grid still raises, as it
    # did before in_dims existed
    with pytest.raises(NotImplementedError, match="latlon not available"):
        XarrayDataHandler().map_values(data, lambda grid, values: None)


def test_in_dims_grid_size_mismatch():
    """The in_dims dimensions must hold as many points as the grid they are laid on."""
    with pytest.raises(ValueError, match="does not match"):
        XarrayDataHandler().map_values(
            _mystery_field(), lambda grid, values: None, in_grid=GLOBAL_SPEC, in_dims=["row", "col"]
        )


@pytest.mark.parametrize(
    "in_dims,expected",
    [
        ([], "at least one dimension"),
        ((), "at least one dimension"),
        ([""], "empty string"),
        (["lat", "lat"], "same dimension more than once"),
        (["lat", "lon", "lat"], "same dimension more than once"),
        (["lat", 1], "dimension names"),
        (5, "dimension names"),
    ],
)
def test_in_dims_invalid(in_dims, expected):
    """An in_dims that names no dimension, or not only dimensions, is rejected."""
    with pytest.raises(ValueError, match=expected):
        XarrayDataHandler().map_values(_field(), lambda grid, values: None, in_dims=in_dims)


def test_in_dims_none_leaves_the_results_unchanged():
    """Without in_dims, or with the dimensions that were detected anyway, nothing changes."""
    ds = _field().to_dataset()

    expected = XarrayDataHandler().map_values(ds, Recorder())
    func = Recorder()
    result = XarrayDataHandler().map_values(ds, func, in_dims=None)
    np.testing.assert_array_equal(result["a"], expected["a"])
    assert func.calls[0][0].uid == Grid(GRID_SPEC).uid

    func = Recorder()
    result = XarrayDataHandler().map_values(ds, func, in_dims=["lat", "lon"])
    np.testing.assert_array_equal(result["a"], FLAT)
    assert func.calls[0][0].uid == Grid(GRID_SPEC).uid


# --- errors ---------------------------------------------------------------------------------


def test_no_grid_in_dataset():
    """Coordinate-free data holds no grid: the error suggests providing one."""
    ds = xr.Dataset({"a": xr.Variable(("values",), np.arange(N, dtype=np.float64))})
    with pytest.raises(ValueError, match=r"in_grid"):
        XarrayDataHandler().map_values(ds, lambda grid, values: None)


def test_one_dimensional_variable_no_grid():
    """A variable with a single grid coordinate is not geographical: no values to map."""
    ds = xr.Dataset({"a": xr.Variable(("lat",), np.zeros(NLAT))}, coords={"lat": LAT})
    with pytest.raises(ValueError, match=r"in_grid"):
        XarrayDataHandler().map_values(ds, lambda grid, values: None)


# --- through the shared resolver -------------------------------------------------------------


def test_map_values_from_data_data_array():
    """The resolver dispatches a DataArray to this handler and returns its single result."""
    result = map_values_from_data(_field(), lambda grid, values: values.sum())
    assert result == FLAT.sum()


def test_map_values_from_data_timed_field():
    """A time dimension comes through the resolver with the points on the last axis."""
    result = map_values_from_data(_timed_field(), lambda grid, values: values[:, 0])
    np.testing.assert_array_equal(result, np.array([0.0, 10000.0]))


def test_map_values_from_data_dataset():
    """The resolver returns the handler's dict for a Dataset."""
    ds = _field().to_dataset()
    result = map_values_from_data(ds, lambda grid, values: grid.size())
    assert result == {"a": N}


def test_map_values_from_data_in_grid():
    """The resolver passes in_grid on to the handler."""
    result = map_values_from_data(_field(), lambda grid, values: grid.uid, in_grid=UNSTRUCTURED_SPEC)
    assert result == Grid(UNSTRUCTURED_SPEC).uid


def test_map_values_from_data_no_grid():
    """The no-grid error surfaces through the resolver, suggesting in_grid."""
    ds = xr.Dataset({"a": xr.Variable(("values",), np.arange(N, dtype=np.float64))})
    with pytest.raises(ValueError, match=r"in_grid"):
        map_values_from_data(ds, lambda grid, values: None)
