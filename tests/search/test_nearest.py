# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Tests for the public :func:`earthkit.geo.search.nearest` entry point.

``nearest`` validates its arguments, builds a ``Grid`` from the data with the
shared :func:`~earthkit.geo.grids._data.get_grid_from_data` resolver and
hands grid and targets over to the private ``_search_nearest`` step. That step
emulates the real search with ``nearest_point_haversine`` for now (``radius``
and ``k`` are validated but ignored), so the tests check the real indices it
returns, and monkeypatch it to check the arguments it receives.
"""

import ast
import inspect

import numpy as np
import pytest
from eckit.geo import Grid

import earthkit.geo.search as search
from earthkit.geo.search import nearest

# The 10-degree regular lat/lon grid: 19 latitudes x 36 longitudes + 2 poles.
GRID_SPEC = {"grid": [10, 10]}
JSON_SPEC = '{"grid": [10, 10]}'
N = 684

# Two targets and the indices of the nearest points of the 10-degree grid,
# computed with nearest_point_haversine: (50, 10) gives 145, (-35, 140) gives 446.
TARGET_LATS = [50.0, -35.0]
TARGET_LONS = [10.0, 140.0]
EXPECTED = np.array([145, 446])


@pytest.fixture
def calls(monkeypatch):
    """Replace ``_search_nearest`` with a recorder and return the recorded calls."""
    recorded = []

    def fake(grid, target_latitudes, target_longitudes, radius, k):
        recorded.append((grid, target_latitudes, target_longitudes, radius, k))
        return "searched"

    monkeypatch.setattr(search, "_search_nearest", fake)
    return recorded


def check_call(call, expected_size=None):
    """Check the arguments a single ``_search_nearest`` call received."""
    grid, latitudes, longitudes, radius, k = call
    assert isinstance(grid, Grid)
    if expected_size is not None:
        assert grid.size() == expected_size
    for values in (latitudes, longitudes):
        assert isinstance(values, np.ndarray)
        assert values.ndim == 1
        assert values.dtype == np.dtype("float64")
    assert latitudes.size == longitudes.size
    return radius, k


# --- the grid is built from the data and handed over with the targets -----------------------------------


def test_ndarray_with_in_grid(calls):
    result = nearest(np.zeros(N), (TARGET_LATS, TARGET_LONS), radius=1e6, k=3, in_grid=GRID_SPEC)

    assert len(calls) == 1
    radius, k = check_call(calls[0], expected_size=N)
    grid, latitudes, longitudes = calls[0][:3]
    assert grid.uid == Grid(GRID_SPEC).uid
    assert latitudes.tolist() == [50.0, -35.0]
    assert longitudes.tolist() == [10.0, 140.0]
    assert radius == 1e6
    assert k == 3
    # whatever the search step returns is what nearest returns
    assert result == "searched"


def test_targets_are_flattened_and_converted(calls):
    nearest(np.zeros(N), ([[50, -35]], [[[10.0]], [[140.0]]]), in_grid=JSON_SPEC)

    assert len(calls) == 1
    check_call(calls[0], expected_size=N)
    _, latitudes, longitudes, radius, k = calls[0]
    assert latitudes.tolist() == [50.0, -35.0]
    assert longitudes.tolist() == [10.0, 140.0]
    # defaults
    assert radius is None
    assert k == 1


def test_dict_grid_spec_as_data(calls):
    nearest(GRID_SPEC, ([50.0], [10.0]))

    assert len(calls) == 1
    check_call(calls[0], expected_size=N)


def test_json_grid_spec_as_data(calls):
    nearest(JSON_SPEC, ([50.0], [10.0]))

    assert len(calls) == 1
    check_call(calls[0], expected_size=N)


def test_grid_object_as_data(calls):
    grid = Grid(GRID_SPEC)
    nearest(grid, ([50.0], [10.0]))

    assert len(calls) == 1
    check_call(calls[0], expected_size=N)
    # a Grid given as data is used as it is
    assert calls[0][0] is grid


def test_k_none_with_radius_is_accepted(calls):
    result = nearest(GRID_SPEC, ([50.0], [10.0]), radius=1e6, k=None)

    assert len(calls) == 1
    radius, k = check_call(calls[0])
    assert radius == 1e6
    assert k is None
    assert result == "searched"


# --- the haversine emulation returns real indices ---------------------------------------------------------


def test_indices_ndarray_with_in_grid():
    result = nearest(np.zeros(N), (TARGET_LATS, TARGET_LONS), in_grid=GRID_SPEC)

    np.testing.assert_array_equal(result, EXPECTED)
    assert np.issubdtype(result.dtype, np.integer)


@pytest.mark.parametrize("data", [GRID_SPEC, JSON_SPEC, Grid(GRID_SPEC)], ids=["dict", "json", "grid"])
def test_indices_grid_like_data(data):
    result = nearest(data, (TARGET_LATS, TARGET_LONS))

    np.testing.assert_array_equal(result, EXPECTED)
    assert np.issubdtype(result.dtype, np.integer)


def test_indices_single_target():
    result = nearest(GRID_SPEC, ([50.0], [10.0]))

    np.testing.assert_array_equal(result, [145])


def test_target_latlons_as_numpy_pair():
    # a 2 x N NumPy array works as the (latitudes, longitudes) pair, like the tuple
    result = nearest(GRID_SPEC, np.array([TARGET_LATS, TARGET_LONS]))

    np.testing.assert_array_equal(result, EXPECTED)
    np.testing.assert_array_equal(result, nearest(GRID_SPEC, (TARGET_LATS, TARGET_LONS)))


def test_target_latlons_as_keyword():
    # the pair can also be passed as the target_latlons keyword
    result = nearest(GRID_SPEC, target_latlons=(TARGET_LATS, TARGET_LONS))

    np.testing.assert_array_equal(result, EXPECTED)


def test_radius_and_k_are_ignored_for_now():
    # the emulation always gives the single nearest point per target
    np.testing.assert_array_equal(nearest(GRID_SPEC, (TARGET_LATS, TARGET_LONS), radius=1e6, k=3), EXPECTED)
    np.testing.assert_array_equal(nearest(GRID_SPEC, (TARGET_LATS, TARGET_LONS), radius=1e6, k=None), EXPECTED)


def test_empty_targets():
    result = nearest(GRID_SPEC, ([], []))

    assert isinstance(result, np.ndarray)
    assert result.shape == (0,)
    # empty targets would give a float array from the haversine loop: indices are integers
    assert result.dtype == np.intp


# --- bad inputs -------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "target_latlons", [([50.0, -35.0], [10.0]), ([50.0], [[10.0], [140.0]])], ids=["one-lon", "2d-lons"]
)
def test_unequal_targets(calls, target_latlons):
    with pytest.raises(ValueError, match="same number of elements"):
        nearest(GRID_SPEC, target_latlons)
    assert calls == []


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
def test_target_latlons_not_a_pair(calls, target_latlons):
    with pytest.raises(ValueError, match="target_latlons must be a"):
        nearest(GRID_SPEC, target_latlons)
    assert calls == []


def test_negative_radius(calls):
    with pytest.raises(ValueError, match="radius must be greater than or equal to 0"):
        nearest(GRID_SPEC, ([50.0], [10.0]), radius=-1)
    assert calls == []


def test_not_a_number_radius(calls):
    with pytest.raises(ValueError, match="radius must be None or a number"):
        nearest(GRID_SPEC, ([50.0], [10.0]), radius="10km")
    assert calls == []


def test_k_zero(calls):
    with pytest.raises(ValueError, match="k must be greater than or equal to 1"):
        nearest(GRID_SPEC, ([50.0], [10.0]), k=0)
    assert calls == []


def test_k_not_an_integer(calls):
    with pytest.raises(ValueError, match="k must be an integer"):
        nearest(GRID_SPEC, ([50.0], [10.0]), k=1.5)
    assert calls == []


def test_k_bool(calls):
    with pytest.raises(ValueError, match="k must be an integer"):
        nearest(GRID_SPEC, ([50.0], [10.0]), k=True)
    assert calls == []


def test_k_none_without_radius(calls):
    with pytest.raises(ValueError, match="k cannot be None unless"):
        nearest(GRID_SPEC, ([50.0], [10.0]), k=None)
    assert calls == []


def test_ndarray_without_in_grid(calls):
    with pytest.raises(ValueError, match="in_grid must be specified"):
        nearest(np.zeros(N), ([50.0], [10.0]))
    assert calls == []


def test_ndarray_size_mismatch(calls):
    with pytest.raises(ValueError, match=r"size 10 does not match the 684 points"):
        nearest(np.zeros(10), ([50.0], [10.0]), in_grid=GRID_SPEC)
    assert calls == []


def test_grid_like_data_with_in_grid(calls):
    with pytest.raises(ValueError, match="in_grid cannot be given"):
        nearest(GRID_SPEC, ([50.0], [10.0]), in_grid=GRID_SPEC)
    assert calls == []


def test_unsupported_data_type(calls):
    with pytest.raises(ValueError, match=r"type int"):
        nearest(42, ([50.0], [10.0]))
    assert calls == []


# --- the public interface ---------------------------------------------------------------------------------


def test_module_is_importable_from_the_package():
    import earthkit.geo

    assert earthkit.geo.search.nearest is nearest
    # no new top-level name
    assert "nearest" not in earthkit.geo.__all__


def test_grid_search_is_not_called():
    # Grid.search does not work yet, so nothing may call it. The Grid class is a
    # pybind11 type, which cannot be patched, so the source is inspected instead.
    called = set()
    for node in ast.walk(ast.parse(inspect.getsource(search))):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            called.add(node.func.attr)
    assert "search" not in called, called
