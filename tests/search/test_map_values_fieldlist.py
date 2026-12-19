# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Tests for ``map_values()`` on the FieldList, Field and raw GRIB message handlers.

The three handlers extend :meth:`DataHandler.map_values
<earthkit.geo.grids._data.handler.DataHandler.map_values>` for
earthkit-data input: :class:`FieldListDataHandler` calls ``func`` once per field
with that field's own grid (``fieldlist/grid.py:get_grid``, so fields on
different grids are allowed, unlike in ``get_grid``) and its values, and returns
the results in a list, in field order; :class:`FieldDataHandler` wraps the field
in a one-element FieldList and returns the single result;
:class:`GribMessageDataHandler` wraps the message into a Field (as its ``regrid``
fallback does) and delegates. An explicit ``in_grid`` always takes precedence and
is used for every field. Before ``func`` is called the number of values of each
field is checked against the number of points of its grid, whether that grid was
discovered from the field or given as ``in_grid``, and a mismatch raises a
``ValueError`` naming the field.

The GRIB input is created locally with the ecCodes bindings (a regular lat-lon
message with values 1..n), so nothing is downloaded and no ``download`` marker is
needed. Everything skips without earthkit-data (``NO_EKD``), following the
regrid GRIB tests.
"""

from importlib import import_module

import numpy as np
import pytest
from eckit.geo import Grid

from earthkit.geo.grids._data import get_grid_from_data, map_values_from_data
from earthkit.geo.grids._data.fieldlist import FieldDataHandler, FieldListDataHandler
from earthkit.geo.grids._data.grib import GribMessageDataHandler
from earthkit.geo.utils.testing import NO_EKD

pytestmark = pytest.mark.skipif(NO_EKD, reason="No earthkit-data available")

if not NO_EKD:
    import gribapi
    from earthkit.data import FieldList, from_source

# The 10-degree regular lat/lon grid: 19 latitudes x 36 longitudes + 2 poles.
GRID_SPEC = {"grid": [10, 10]}
N = 684

# Another global grid, to build a FieldList whose fields are on different grids.
# NOTE: the step must divide 90 for the message (90 to -90) to be the grid eckit
# builds from its grid spec, unlike e.g. a 20-degree one (whose points are 162).
OTHER_SPEC = {"grid": [30, 30]}
M = 84

# A third grid, only ever given as an explicit in_grid that is the WRONG SIZE:
# its 312 points match neither the 684 nor the 84 values of the fields above,
# so every mapping through it raises before ``func`` is called.
IN_GRID_SPEC = {"grid": [15, 15]}
K = 312

# The global 10x10 grid shifted 20 degrees east: as many points as the 10x10
# fields have values (684), so it passes the size check, but it is a different
# grid than theirs (different uid), so a test can tell an explicit in_grid from
# the grid discovered from a field.
MATCHING_SPEC = {"grid": [10, 10], "area": [90, 20, -90, 370]}

# The messages hold values 1..n, so these are the sums of their values.
SUM = N * (N + 1) / 2
OTHER_SUM = M * (M + 1) / 2

# The module defining FieldListDataHandler, and its per-field grid finder. It cannot be
# imported with "import ... .handler as X": the "handler" attribute of the fieldlist
# package is the list of handler classes, not the submodule.
HANDLER_MODULE = "earthkit.geo.grids._data.fieldlist.handler"


def _global_ll_message(step):
    """One regular lat-lon GRIB1 message: the global ``step``-degree grid, values 1..n."""
    ni = 360 // step
    nj = 180 // step + 1
    handle = gribapi.grib_new_from_samples("regular_ll_sfc_grib1")
    try:
        gribapi.grib_set(handle, "Ni", ni)
        gribapi.grib_set(handle, "Nj", nj)
        gribapi.grib_set(handle, "latitudeOfFirstGridPointInDegrees", 90)
        gribapi.grib_set(handle, "longitudeOfFirstGridPointInDegrees", 0)
        gribapi.grib_set(handle, "iDirectionIncrementInDegrees", step)
        gribapi.grib_set(handle, "jDirectionIncrementInDegrees", step)
        gribapi.grib_set(handle, "latitudeOfLastGridPointInDegrees", -90)
        gribapi.grib_set(handle, "longitudeOfLastGridPointInDegrees", 360 - step)
        gribapi.grib_set(handle, "parameter", "134")
        gribapi.grib_set_double_array(handle, "values", np.arange(1, ni * nj + 1, dtype=float).tolist())
        return gribapi.grib_get_message(handle)
    finally:
        gribapi.grib_release(handle)


def _fieldlist(*messages):
    """The earthkit-data GRIB FieldList holding one field per message."""
    return from_source("memory", b"".join(messages)).to_fieldlist()


@pytest.fixture(scope="module")
def message():
    """The bytes of one 10x10 global lat-lon GRIB message."""
    return _global_ll_message(10)


@pytest.fixture(scope="module")
def other_message():
    """The bytes of one 30x30 global lat-lon GRIB message."""
    return _global_ll_message(30)


@pytest.fixture(scope="module")
def fieldlist(message):
    """A two-field GRIB FieldList, both fields on the 10x10 grid."""
    return _fieldlist(message, message)


@pytest.fixture(scope="module")
def mixed_fieldlist(message, other_message):
    """A two-field GRIB FieldList whose fields are on different grids."""
    return _fieldlist(message, other_message)


class Recorder:
    """A ``func`` that records its calls and returns the sum of the values it got."""

    def __init__(self, ret=None):
        self.calls = []
        self.ret = ret

    def __call__(self, grid, values):
        self.calls.append((grid, values))
        return values.sum() if self.ret is None else self.ret

    @property
    def grids(self):
        return [grid for grid, _ in self.calls]

    @property
    def values_list(self):
        return [values for _, values in self.calls]


def _assert_10x10(grid):
    """The grid is the global 10x10 lat-lon grid."""
    assert isinstance(grid, Grid)
    assert grid.size() == N
    assert grid.uid == Grid(GRID_SPEC).uid


def _assert_other(grid):
    """The grid is the global 30x30 lat-lon grid."""
    assert isinstance(grid, Grid)
    assert grid.size() == M
    assert grid.uid == Grid(OTHER_SPEC).uid


def _assert_matching(grid):
    """The grid is the 684-point MATCHING_SPEC grid, another grid than the fields' own one."""
    assert isinstance(grid, Grid)
    assert grid.size() == N
    assert grid.uid == Grid(MATCHING_SPEC).uid
    assert grid.uid != Grid(GRID_SPEC).uid


# --- FieldList with one grid for all the fields --------------------------------------------


def test_fieldlist_result_is_a_list(fieldlist):
    result = FieldListDataHandler().map_values(fieldlist, Recorder())

    assert isinstance(result, list)
    assert len(result) == len(fieldlist) == 2
    assert result == [SUM, SUM]


def test_fieldlist_one_call_per_field(fieldlist):
    func = Recorder()
    FieldListDataHandler().map_values(fieldlist, func)

    assert len(func.calls) == 2
    for grid in func.grids:
        _assert_10x10(grid)


def test_fieldlist_values_are_the_field_values(fieldlist):
    func = Recorder(ret="sentinel")
    result = FieldListDataHandler().map_values(fieldlist, func)

    # whatever func returns is what ends up in the list, unchanged
    assert result == ["sentinel", "sentinel"]
    assert len(func.calls) == 2
    for i, values in enumerate(func.values_list):
        assert isinstance(values, np.ndarray)
        # the points of the grid are on the LAST axis of the values
        assert values.ndim == 1
        assert values.shape[-1] == func.grids[i].size() == N
        np.testing.assert_array_equal(values, fieldlist[i].to_numpy(flatten=True))
        np.testing.assert_array_equal(values, np.arange(1, N + 1, dtype=float))


def test_fieldlist_via_map_values_from_data(fieldlist):
    assert map_values_from_data(fieldlist, Recorder()) == [SUM, SUM]


# --- FieldList with fields on different grids ----------------------------------------------


def test_mixed_fieldlist_uses_each_fields_own_grid(mixed_fieldlist):
    func = Recorder()
    result = FieldListDataHandler().map_values(mixed_fieldlist, func)

    assert len(func.calls) == 2
    _assert_10x10(func.grids[0])
    _assert_other(func.grids[1])
    assert func.grids[0].uid != func.grids[1].uid

    # different grids, so a different number of values each, and the results are in field order
    assert [values.size for values in func.values_list] == [N, M]
    assert result == [SUM, OTHER_SUM]


def test_mixed_fieldlist_ragged_results(mixed_fieldlist):
    # a func returning results of different lengths works: the container is a list
    result = FieldListDataHandler().map_values(mixed_fieldlist, lambda grid, values: values[[0, -1]])

    assert len(result) == 2
    np.testing.assert_array_equal(result[0], [1.0, N])
    np.testing.assert_array_equal(result[1], [1.0, M])


def test_mixed_fieldlist_does_not_require_a_common_grid(mixed_fieldlist):
    # unlike get_grid(), map_values() accepts fields on different grids
    with pytest.raises(ValueError, match="not on a single grid"):
        get_grid_from_data(mixed_fieldlist)

    assert map_values_from_data(mixed_fieldlist, Recorder()) == [SUM, OTHER_SUM]


def test_mixed_fieldlist_result_order(message, other_message):
    func = Recorder()
    assert FieldListDataHandler().map_values(_fieldlist(other_message, message), func) == [OTHER_SUM, SUM]
    _assert_other(func.grids[0])
    _assert_10x10(func.grids[1])


# --- single Field --------------------------------------------------------------------------


def test_field_result_is_not_a_list(fieldlist):
    result = FieldDataHandler().map_values(fieldlist[0], Recorder())

    assert result == SUM


def test_field_keeps_a_list_result_of_func(fieldlist):
    # a list returned by func stays as it is: it is the single result, not a per-field one
    result = FieldDataHandler().map_values(fieldlist[0], lambda grid, values: [values[0], values[-1]])

    assert result == [1.0, N]


def test_field_values_and_grid(fieldlist):
    func = Recorder()
    FieldDataHandler().map_values(fieldlist[0], func)

    assert len(func.calls) == 1
    _assert_10x10(func.grids[0])
    np.testing.assert_array_equal(func.values_list[0], fieldlist[0].to_numpy(flatten=True))


def test_field_on_another_grid(mixed_fieldlist):
    # the second field of the mixed list is on its own grid, with its own values
    func = Recorder()
    assert map_values_from_data(mixed_fieldlist[1], func) == OTHER_SUM
    _assert_other(func.grids[0])
    assert func.values_list[0].size == M


def test_field_via_map_values_from_data(fieldlist):
    assert map_values_from_data(fieldlist[0], Recorder()) == SUM


# --- raw GRIB message ----------------------------------------------------------------------


def test_grib_bytes(message):
    func = Recorder()
    result = GribMessageDataHandler().map_values(message, func)

    assert result == SUM
    assert len(func.calls) == 1
    _assert_10x10(func.grids[0])
    np.testing.assert_array_equal(func.values_list[0], np.arange(1, N + 1, dtype=float))


def test_grib_bytes_via_map_values_from_data(message):
    assert map_values_from_data(message, Recorder()) == SUM


def test_grib_bytesio(message):
    from io import BytesIO

    func = Recorder()
    assert GribMessageDataHandler().map_values(BytesIO(message), func) == SUM
    assert map_values_from_data(BytesIO(message), Recorder()) == SUM

    assert len(func.calls) == 1
    np.testing.assert_array_equal(func.values_list[0], np.arange(1, N + 1, dtype=float))


def test_grib_result_is_not_a_list(message):
    result = GribMessageDataHandler().map_values(message, lambda grid, values: [grid.size(), values.size])

    assert result == [N, N]


def test_grib_other_message(other_message):
    func = Recorder()
    assert map_values_from_data(other_message, func) == OTHER_SUM
    _assert_other(func.grids[0])


# --- empty FieldList -----------------------------------------------------------------------


def test_empty_fieldlist_returns_empty_list():
    empty = FieldList.from_fields([])
    func = Recorder()

    assert FieldListDataHandler().map_values(empty, func) == []
    assert func.calls == []


def test_empty_fieldlist_via_map_values_from_data():
    empty = FieldList.from_fields([])

    assert map_values_from_data(empty, Recorder()) == []


def test_empty_fieldlist_with_in_grid():
    empty = FieldList.from_fields([])
    func = Recorder()

    assert FieldListDataHandler().map_values(empty, func, in_grid=GRID_SPEC) == []
    assert func.calls == []


# --- grid that cannot be determined --------------------------------------------------------


class _NoGridGeography:
    """A geography that answers an empty grid spec, so no grid can be built from it."""

    def grid_spec(self):
        return {}


class _NoGridField:
    """A stand-in for a field that answers no grid spec (the handler only iterates the fields)."""

    def __init__(self):
        self.geography = _NoGridGeography()


def test_no_grid_determined_names_the_field():
    with pytest.raises(ValueError, match=r"field\[0\] could not be determined"):
        FieldListDataHandler().map_values([_NoGridField(), _NoGridField()], Recorder())


def test_no_grid_determined_suggests_in_grid():
    with pytest.raises(ValueError, match="in_grid"):
        FieldListDataHandler().map_values([_NoGridField()], Recorder())


def test_no_grid_determined_before_any_call():
    # the first field already fails, so func is called neither for it nor for the rest
    func = Recorder()
    with pytest.raises(ValueError, match=r"field\[0\] could not be determined"):
        FieldListDataHandler().map_values([_NoGridField(), _NoGridField()], func)
    assert func.calls == []


def test_second_field_without_grid(monkeypatch, fieldlist):
    # only the grid of the second field cannot be determined: the error names field[1]
    module = import_module(HANDLER_MODULE)
    real = module.get_field_grid

    def fake(field, index):
        return None if index else real(field, index)

    monkeypatch.setattr(module, "get_field_grid", fake)

    func = Recorder()
    with pytest.raises(ValueError, match=r"field\[1\] could not be determined"):
        map_values_from_data(fieldlist, func)
    # the error aborts the mapping: field[0] was visited, and its result is dropped
    assert len(func.calls) == 1


def test_undeterminable_grid_not_checked_when_in_grid_given(monkeypatch, fieldlist):
    # with an explicit in_grid the fields are not inspected, so no error is possible
    module = import_module(HANDLER_MODULE)

    def fail(field, index):
        raise AssertionError("get_field_grid must not be called with an explicit in_grid")

    monkeypatch.setattr(module, "get_field_grid", fail)

    assert map_values_from_data(fieldlist, Recorder(), in_grid=GRID_SPEC) == [SUM, SUM]


# --- values that do not match the grid ------------------------------------------------------


def test_discovered_grid_of_the_wrong_size_is_rejected(monkeypatch, fieldlist):
    # a grid finder returning a grid that is not the fields' own one: the values
    # are checked against it before func is called, for discovered grids too
    module = import_module(HANDLER_MODULE)
    monkeypatch.setattr(module, "get_field_grid", lambda field, index: Grid(IN_GRID_SPEC))

    func = Recorder()
    with pytest.raises(ValueError, match=r"field\[0\] has 684 values, which does not match the 312 points"):
        map_values_from_data(fieldlist, func)
    assert func.calls == []


def test_in_grid_of_the_wrong_size_is_rejected(fieldlist):
    # an explicit grid is checked just like a discovered one: 312 points, 684 values
    func = Recorder()
    with pytest.raises(ValueError, match=r"field\[0\] has 684 values, which does not match the 312 points"):
        FieldListDataHandler().map_values(fieldlist, func, in_grid=IN_GRID_SPEC)
    # the error aborts the mapping: func is called only once the check passed
    assert func.calls == []


def test_in_grid_checked_against_every_field(mixed_fieldlist):
    # the explicit grid matches field[0] (684 values) but not field[1] (84): the
    # check is per field, and the error names the field that fails
    func = Recorder()
    with pytest.raises(ValueError, match=r"field\[1\] has 84 values, which does not match the 684 points"):
        map_values_from_data(mixed_fieldlist, func, in_grid=GRID_SPEC)
    # field[0] passed the check, so it was mapped before the failure
    assert len(func.calls) == 1


def test_field_wrong_size_is_rejected(fieldlist):
    # the single Field handler delegates, so it inherits the check
    with pytest.raises(ValueError, match=r"field\[0\] has 684 values, which does not match the 312 points"):
        FieldDataHandler().map_values(fieldlist[0], Recorder(), in_grid=IN_GRID_SPEC)


def test_grib_message_wrong_size_is_rejected(message):
    # the GRIB message handler delegates too: the message holds field[0]
    with pytest.raises(ValueError, match=r"field\[0\] has 684 values, which does not match the 312 points"):
        GribMessageDataHandler().map_values(message, Recorder(), in_grid=IN_GRID_SPEC)


# --- explicit in_grid ----------------------------------------------------------------------


def test_in_grid_used_for_every_field(fieldlist):
    # an override with as many points as the fields' values: it is checked against
    # that size and passes, and it replaces the fields' own grids
    func = Recorder()
    result = FieldListDataHandler().map_values(fieldlist, func, in_grid=MATCHING_SPEC)

    assert len(func.calls) == 2
    for grid in func.grids:
        _assert_matching(grid)
    # the values still come from the fields: in_grid only replaces their grids
    assert [values.size for values in func.values_list] == [N, N]
    assert result == [SUM, SUM]


def test_in_grid_via_map_values_from_data(fieldlist):
    func = Recorder()
    assert map_values_from_data(fieldlist, func, in_grid=MATCHING_SPEC) == [SUM, SUM]
    assert [grid.uid for grid in func.grids] == [Grid(MATCHING_SPEC).uid] * 2


def test_in_grid_json_str(message):
    func = Recorder()
    in_grid = '{"grid": [10, 10], "area": [90, 20, -90, 370]}'
    assert GribMessageDataHandler().map_values(message, func, in_grid=in_grid) == SUM
    _assert_matching(func.grids[0])


def test_in_grid_object_is_passed_as_is(fieldlist):
    in_grid = Grid(MATCHING_SPEC)
    func = Recorder()
    FieldDataHandler().map_values(fieldlist[0], func, in_grid=in_grid)

    # create_grid_object keeps a Grid as it is
    assert func.grids == [in_grid]
