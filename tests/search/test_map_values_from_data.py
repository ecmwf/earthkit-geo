# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Tests for the shared grid-and-values mapper and the base-handler support it builds on.

:func:`map_values_from_data` calls a function with the grid and the values of
each part of the data, whatever the data type: plain NumPy arrays (which require
``in_grid``), and, through the registered data handlers, everything else.
Grid-like data (``Grid`` objects, grid spec dicts and JSON strings) has points
but no values, so it is an error.
"""

import numpy as np
import pytest
from eckit.geo import Grid

import earthkit.geo.grids._data as data_module
from earthkit.geo.grids._data import DATA_HANDLERS, map_values_from_data
from earthkit.geo.grids._data.handler import DataHandler

# The 10-degree regular lat/lon grid: 19 latitudes x 36 longitudes + 2 poles.
GRID_SPEC = {"grid": [10, 10]}
JSON_SPEC = '{"grid": [10, 10]}'
N = 684


class MinimalHandler(DataHandler):
    """A concrete handler that implements nothing but the abstract ``regrid``."""

    def regrid(self, values, in_grid=None, out_grid=None, **kwargs):
        raise NotImplementedError


def test_regrid_is_the_only_abstract_method():
    assert DataHandler.__abstractmethods__ == frozenset({"regrid"})


def test_base_map_values_raises_not_implemented():
    with pytest.raises(NotImplementedError, match="MinimalHandler"):
        MinimalHandler().map_values(np.zeros(N), lambda grid, values: None)


# --- NumPy arrays -------------------------------------------------------------------


def test_numpy_handler_map_values_1d():
    from earthkit.geo.grids._data.numpy import NumpyDataHandler

    data = np.arange(N, dtype=float)
    calls = []
    sentinel = {"result": [1, 2, 3]}

    def func(grid, values):
        calls.append((grid, values))
        return sentinel

    result = NumpyDataHandler().map_values(data, func, in_grid=GRID_SPEC)

    # the result of func is returned unchanged
    assert result is sentinel
    # func is called once, with the Grid and the array itself
    assert len(calls) == 1
    grid, values = calls[0]
    assert isinstance(grid, Grid)
    assert grid.size() == N
    assert values is data


def test_numpy_handler_map_values_2d():
    from earthkit.geo.grids._data.numpy import NumpyDataHandler

    data = np.arange(3 * N, dtype=float).reshape(3, N)
    calls = []

    def func(grid, values):
        calls.append((grid, values))
        return values.sum(axis=-1)

    # the points are on the LAST axis, the leading dimension is kept
    result = NumpyDataHandler().map_values(data, func, in_grid=GRID_SPEC)
    assert len(calls) == 1
    grid, values = calls[0]
    assert isinstance(grid, Grid)
    assert values is data
    assert result.shape == (3,)
    np.testing.assert_array_equal(result, data.sum(axis=-1))


def test_numpy_handler_map_values_with_grid_object():
    from earthkit.geo.grids._data.numpy import NumpyDataHandler

    in_grid = Grid(GRID_SPEC)
    data = np.zeros(N)
    seen = []
    NumpyDataHandler().map_values(data, lambda grid, values: seen.append(grid), in_grid=in_grid)
    # create_grid_object keeps a Grid as it is
    assert seen == [in_grid]


def test_numpy_handler_map_values_without_in_grid():
    from earthkit.geo.grids._data.numpy import NumpyDataHandler

    with pytest.raises(ValueError, match="in_grid must be specified"):
        NumpyDataHandler().map_values(np.zeros(N), lambda grid, values: None)


def test_numpy_handler_map_values_size_mismatch():
    from earthkit.geo.grids._data.numpy import NumpyDataHandler

    with pytest.raises(ValueError, match=r"does not match the 684 points"):
        NumpyDataHandler().map_values(np.zeros(10), lambda grid, values: None, in_grid=GRID_SPEC)


def test_numpy_handler_map_values_size_mismatch_2d():
    from earthkit.geo.grids._data.numpy import NumpyDataHandler

    # the leading dimension is fine, but the last axis is not the grid
    with pytest.raises(ValueError, match=r"Array of shape \(3, 10\) does not match the 684 points"):
        NumpyDataHandler().map_values(np.zeros((3, 10)), lambda grid, values: None, in_grid=GRID_SPEC)


def test_numpy_handler_map_values_0d():
    from earthkit.geo.grids._data.numpy import NumpyDataHandler

    with pytest.raises(ValueError, match=r"does not match the 684 points"):
        NumpyDataHandler().map_values(np.array(1.0), lambda grid, values: None, in_grid=GRID_SPEC)


# --- through the resolver -------------------------------------------------------------


def test_map_values_from_data_ndarray():
    data = np.arange(N, dtype=float)
    result = map_values_from_data(data, lambda grid, values: values[grid.size() - 1], in_grid=JSON_SPEC)
    assert result == N - 1


def test_map_values_from_data_ndarray_without_in_grid():
    with pytest.raises(ValueError, match="in_grid must be specified"):
        map_values_from_data(np.zeros(N), lambda grid, values: None)


def test_map_values_from_data_ndarray_size_mismatch():
    with pytest.raises(ValueError, match=r"does not match the 684 points"):
        map_values_from_data(np.zeros(10), lambda grid, values: None, in_grid=GRID_SPEC)


def test_map_values_from_data_ndarray_2d():
    data = np.arange(2 * N, dtype=float).reshape(2, N)
    result = map_values_from_data(data, lambda grid, values: values.shape, in_grid=GRID_SPEC)
    assert result == (2, N)


# --- grid-like data has no values ------------------------------------------------------


@pytest.mark.parametrize("data", [Grid(GRID_SPEC), GRID_SPEC, JSON_SPEC], ids=["grid", "dict", "str"])
def test_grid_like_data_has_no_values(data):
    with pytest.raises(ValueError, match="no values"):
        map_values_from_data(data, lambda grid, values: None)


@pytest.mark.parametrize("data", [Grid(GRID_SPEC), GRID_SPEC, JSON_SPEC], ids=["grid", "dict", "str"])
def test_grid_like_data_with_in_grid_still_has_no_values(data):
    with pytest.raises(ValueError, match="no values"):
        map_values_from_data(data, lambda grid, values: None, in_grid=GRID_SPEC)


# --- other types ---------------------------------------------------------------------


def test_unsupported_type():
    with pytest.raises(ValueError, match=r"type int"):
        map_values_from_data(42, lambda grid, values: None)


def _unused(grid, values):
    """A ``func`` that does nothing, for the tests that only check dispatch."""
    return None


def test_delegation_to_handler(monkeypatch):
    class Dummy:
        pass

    calls = []

    class DummyHandler(DataHandler):
        @staticmethod
        def match(data):
            return isinstance(data, Dummy)

        def regrid(self, values, in_grid=None, out_grid=None, **kwargs):
            raise NotImplementedError

        def map_values(self, data, func, in_grid=None, **kwargs):
            calls.append((data, func, in_grid))
            return ["mapped"]

    dummy = Dummy()
    in_grid = Grid(GRID_SPEC)
    monkeypatch.setattr(data_module, "DATA_HANDLERS", DATA_HANDLERS + [DummyHandler])

    result = map_values_from_data(dummy, _unused, in_grid=in_grid)
    # the handler's result is returned unchanged
    assert result == ["mapped"]
    # the data, the function and in_grid are handed to the matching handler's map_values
    assert calls == [(dummy, _unused, in_grid)]


def test_handler_without_map_values(monkeypatch):
    class Dummy:
        pass

    class DummyHandler(DataHandler):
        @staticmethod
        def match(data):
            return isinstance(data, Dummy)

        def regrid(self, values, in_grid=None, out_grid=None, **kwargs):
            raise NotImplementedError

    monkeypatch.setattr(data_module, "DATA_HANDLERS", DATA_HANDLERS + [DummyHandler])

    with pytest.raises(NotImplementedError, match="DummyHandler"):
        map_values_from_data(Dummy(), lambda grid, values: None)
