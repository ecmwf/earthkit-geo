# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Tests for the shared data-to-Grid resolver and the base-handler support it builds on.

:func:`get_grid_from_data` resolves the grid of any supported data for the
methods that only need the grid (e.g. search): plain NumPy arrays (which
require ``in_grid``), grid-like data (``Grid`` objects, grid spec dicts and
JSON strings) and, through the registered data handlers, everything else.
"""

import numpy as np
import pytest
from eckit.geo import Grid

import earthkit.geo.grids._data as data_module
from earthkit.geo.grids._data import DATA_HANDLERS, get_grid_from_data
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


def test_base_get_grid_raises_not_implemented():
    with pytest.raises(NotImplementedError, match="MinimalHandler"):
        MinimalHandler().get_grid(np.zeros(N))


# --- NumPy arrays -------------------------------------------------------------------


def test_numpy_handler_match():
    from earthkit.geo.grids._data.numpy import NumpyDataHandler

    assert NumpyDataHandler.match(np.zeros(3))
    assert not NumpyDataHandler.match([0.0, 1.0])
    assert not NumpyDataHandler.match("abc")


def test_ndarray_with_dict_spec():
    grid = get_grid_from_data(np.zeros(N), in_grid=GRID_SPEC)
    assert isinstance(grid, Grid)
    assert grid.size() == N


def test_ndarray_with_grid_object():
    in_grid = Grid(GRID_SPEC)
    grid = get_grid_from_data(np.ones(N), in_grid=in_grid)
    # create_grid_object keeps a Grid as it is
    assert grid is in_grid


def test_ndarray_with_json_str():
    grid = get_grid_from_data(np.zeros(N), in_grid=JSON_SPEC)
    assert isinstance(grid, Grid)
    assert grid.size() == N
    assert grid.uid == Grid(GRID_SPEC).uid


def test_ndarray_without_in_grid():
    with pytest.raises(ValueError, match="in_grid must be specified"):
        get_grid_from_data(np.zeros(N))


def test_ndarray_size_mismatch():
    with pytest.raises(ValueError, match=r"size 10 does not match the 684 points"):
        get_grid_from_data(np.zeros(10), in_grid=GRID_SPEC)


# --- grid-like data ------------------------------------------------------------------


def test_grid_object():
    grid = Grid(GRID_SPEC)
    assert get_grid_from_data(grid) is grid


def test_dict_spec():
    grid = get_grid_from_data(GRID_SPEC)
    assert isinstance(grid, Grid)
    assert grid.size() == N


def test_json_str_spec():
    grid = get_grid_from_data(JSON_SPEC)
    assert isinstance(grid, Grid)
    assert grid.size() == N


@pytest.mark.parametrize("data", [Grid(GRID_SPEC), GRID_SPEC, JSON_SPEC], ids=["grid", "dict", "str"])
def test_grid_like_with_in_grid_raises(data):
    with pytest.raises(ValueError, match="in_grid cannot be given"):
        get_grid_from_data(data, in_grid=GRID_SPEC)


# --- other types ---------------------------------------------------------------------


def test_unsupported_type():
    with pytest.raises(ValueError, match=r"type int"):
        get_grid_from_data(42)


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

        def get_grid(self, data, in_grid=None, **kwargs):
            calls.append((data, in_grid))
            return Grid(GRID_SPEC)

    dummy = Dummy()
    in_grid = Grid(GRID_SPEC)
    monkeypatch.setattr(data_module, "DATA_HANDLERS", DATA_HANDLERS + [DummyHandler])

    grid = get_grid_from_data(dummy, in_grid=in_grid)
    assert isinstance(grid, Grid)
    assert grid.size() == N
    # the data and in_grid are handed to the matching handler's get_grid
    assert calls == [(dummy, in_grid)]


# --- backend_from_kwargs ---------------------------------------------------------------


def test_backend_from_kwargs_not_required():
    kwargs = {}
    assert MinimalHandler().backend_from_kwargs(kwargs, required=False) is None
    assert kwargs == {}


def test_backend_from_kwargs_required_by_default():
    with pytest.raises(ValueError, match="Missing 'backend'"):
        MinimalHandler().backend_from_kwargs({})
