# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Tests for grid discovery in xarray data.

:meth:`XarrayDataHandler.get_grid` finds the ``eckit.geo.Grid`` an
``xarray.Dataset`` or ``xarray.DataArray`` is defined on, using
:func:`~earthkit.geo.grids._from_data.grid_object` (an explicit ``in_grid``
takes precedence over the data). It is reached through the shared resolver
:func:`get_grid_from_data`, which dispatches xarray objects to this handler.
"""

import numpy as np
import pytest
from eckit.geo import Grid

from earthkit.geo.grids._data import get_grid_from_data
from earthkit.geo.grids._data.xarray.handler import XarrayDataHandler

xr = pytest.importorskip("xarray")

# The regular lat/lon grid of the synthetic test data: 3 latitudes x 4 longitudes,
# 10 degrees apart, detected by the loader as a regular_ll grid.
LAT = np.array([50.0, 40.0, 30.0])
LON = np.array([0.0, 10.0, 20.0, 30.0])
GRID_SPEC = {"grid": [10, 10], "area": [50, 0, 30, 30]}
N = 12

# The global 10-degree grid (684 points) used as an explicit in_grid.
GLOBAL_SPEC = {"grid": [10, 10]}
GLOBAL_N = 684


def _dataset():
    """The synthetic two-dimensional dataset: one variable "a" on a regular lat/lon grid."""
    return xr.Dataset(
        {"a": xr.Variable(("lat", "lon"), np.arange(N, dtype=np.float64).reshape(3, 4))},
        coords={"lat": LAT, "lon": LON},
    )


def _assert_grid(grid, spec=GRID_SPEC, size=N):
    """Check that ``grid`` is a ``Grid`` equal to the one described by ``spec``."""
    assert isinstance(grid, Grid)
    assert grid.uid == Grid(spec).uid
    assert grid.size() == size


# --- discovered from the data -----------------------------------------------------------


def test_dataset():
    """A Dataset with one geographical variable returns its grid."""
    _assert_grid(XarrayDataHandler().get_grid(_dataset()))


def test_named_data_array():
    """A named DataArray returns the same grid as the Dataset holding it."""
    _assert_grid(XarrayDataHandler().get_grid(_dataset()["a"]))


def test_unnamed_data_array():
    """An unnamed DataArray works too: it is given a temporary name for the loader."""
    _assert_grid(XarrayDataHandler().get_grid(_dataset()["a"].rename(None)))


def test_data_array_built_directly():
    """A DataArray made from scratch (not extracted from a Dataset) returns its grid."""
    da = xr.DataArray(np.zeros((3, 4)), dims=("lat", "lon"), coords={"lat": LAT, "lon": LON})
    _assert_grid(XarrayDataHandler().get_grid(da))


def test_two_variables_same_grid():
    """Several variables on one grid return that grid."""
    ds = _dataset().assign(b=(("lat", "lon"), np.ones((3, 4))))
    _assert_grid(XarrayDataHandler().get_grid(ds))


def test_via_get_grid_from_data():
    """The shared resolver dispatches xarray objects to this handler."""
    _assert_grid(get_grid_from_data(_dataset()))
    _assert_grid(get_grid_from_data(_dataset()["a"]))


# --- explicit in_grid --------------------------------------------------------------------


def test_in_grid_spec_dict_not_inspecting_data():
    """With in_grid given, the grid is returned even for data it cannot detect one in."""
    ds = xr.Dataset({"a": xr.Variable(("values",), np.zeros(GLOBAL_N))})
    _assert_grid(XarrayDataHandler().get_grid(ds, in_grid=GLOBAL_SPEC), spec=GLOBAL_SPEC, size=GLOBAL_N)


def test_in_grid_json_str():
    """A JSON grid spec string is converted to a Grid like any other spec."""
    ds = xr.Dataset({"a": xr.Variable(("values",), np.zeros(GLOBAL_N))})
    _assert_grid(
        XarrayDataHandler().get_grid(ds, in_grid='{"grid": [10, 10]}'),
        spec=GLOBAL_SPEC,
        size=GLOBAL_N,
    )


def test_in_grid_object_is_returned_as_is():
    """A Grid object passed as in_grid is handed back unchanged."""
    in_grid = Grid(GRID_SPEC)
    assert XarrayDataHandler().get_grid(_dataset(), in_grid=in_grid) is in_grid


def test_in_grid_overrides_detected_grid():
    """in_grid takes precedence over the grid the data would be detected on."""
    _assert_grid(XarrayDataHandler().get_grid(_dataset(), in_grid=GLOBAL_SPEC), spec=GLOBAL_SPEC, size=GLOBAL_N)


def test_in_grid_via_get_grid_from_data():
    """The shared resolver passes in_grid on to the handler."""
    ds = xr.Dataset({"a": xr.Variable(("values",), np.zeros(GLOBAL_N))})
    _assert_grid(get_grid_from_data(ds, in_grid=GLOBAL_SPEC), spec=GLOBAL_SPEC, size=GLOBAL_N)


# --- errors -------------------------------------------------------------------------------


def test_two_variables_different_grids():
    """Variables on different grids cannot share one grid: a clear error."""
    ds = xr.Dataset(
        {
            "a": xr.Variable(("lat", "lon"), np.zeros((3, 4))),
            "b": xr.Variable(("latitude", "longitude"), np.zeros((2, 5))),
        },
        coords={
            "lat": LAT,
            "lon": LON,
            "latitude": np.array([80.0, 70.0]),
            "longitude": np.array([0.0, 15.0, 30.0, 45.0, 60.0]),
        },
    )
    with pytest.raises(ValueError, match="not on a single grid"):
        XarrayDataHandler().get_grid(ds)
    # both variables are named in the error
    with pytest.raises(ValueError, match=r"variable 'a'.*variable 'b'"):
        XarrayDataHandler().get_grid(ds)


def test_no_grid_in_dataset():
    """Coordinate-free data holds no grid: the error says no variable describes one."""
    ds = xr.Dataset({"a": xr.Variable(("values",), np.arange(N, dtype=np.float64))})
    with pytest.raises(ValueError, match="no data variable of the xarray input describes one"):
        XarrayDataHandler().get_grid(ds)


def test_no_grid_in_dataset_via_get_grid_from_data():
    """The same error through the shared resolver."""
    ds = xr.Dataset({"a": xr.Variable(("values",), np.arange(N, dtype=np.float64))})
    with pytest.raises(ValueError, match="no data variable of the xarray input describes one"):
        get_grid_from_data(ds)


def test_one_dimensional_variable_no_grid():
    """A variable with a single grid coordinate is not geographical: no grid found."""
    ds = xr.Dataset(
        {"a": xr.Variable(("lat",), np.zeros(3))},
        coords={"lat": LAT},
    )
    with pytest.raises(ValueError, match="no data variable of the xarray input describes one"):
        XarrayDataHandler().get_grid(ds)
