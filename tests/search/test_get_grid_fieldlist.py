# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Tests for ``get_grid()`` on the FieldList, Field and raw GRIB message handlers.

The three handlers extend :meth:`DataHandler.get_grid <earthkit.geo.grids._data.handler.DataHandler.get_grid>`
for earthkit-data input: without an ``in_grid`` each of them determines the
grid with :func:`earthkit.geo.grids._from_data.grid_object`, which reads the
grid spec of every field and requires all fields to share one grid; a raw GRIB
message is wrapped into a field by ``grid_object`` itself. An explicit
``in_grid`` always takes precedence and is returned as a Grid.

The GRIB input is created locally with the ecCodes bindings (a regular lat-lon
message with values 1..n), so nothing is downloaded and no ``download`` marker
is needed. Everything skips without earthkit-data (``NO_EKD``), following the
regrid GRIB tests.
"""

import numpy as np
import pytest
from eckit.geo import Grid

from earthkit.geo.grids._data import get_grid_from_data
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
OTHER_SPEC = {"grid": [20, 20]}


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
        gribapi.grib_set(handle, "latitudeOfLastGridPointInDegrees", -90)
        gribapi.grib_set(handle, "longitudeOfLastGridPointInDegrees", 360 - step)
        gribapi.grib_set(handle, "iDirectionIncrementInDegrees", step)
        gribapi.grib_set(handle, "jDirectionIncrementInDegrees", step)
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
    """The bytes of one 20x20 global lat-lon GRIB message."""
    return _global_ll_message(20)


@pytest.fixture(scope="module")
def fieldlist(message):
    """A two-field GRIB FieldList, both fields on the 10x10 grid."""
    return _fieldlist(message, message)


@pytest.fixture(scope="module")
def mixed_fieldlist(message, other_message):
    """A two-field GRIB FieldList whose fields are on different grids."""
    return _fieldlist(message, other_message)


def _assert_10x10(grid):
    """The result is a Grid with the points of the global 10x10 lat-lon grid."""
    assert isinstance(grid, Grid)
    assert grid.size() == N
    assert grid.uid == Grid(GRID_SPEC).uid


def _assert_other(grid):
    """The result is a Grid with the points of the global 20x20 lat-lon grid."""
    assert isinstance(grid, Grid)
    assert grid.uid == Grid(OTHER_SPEC).uid


# --- FieldList ---------------------------------------------------------------------------


def test_fieldlist_direct(fieldlist):
    _assert_10x10(FieldListDataHandler().get_grid(fieldlist))


def test_fieldlist_via_get_grid_from_data(fieldlist):
    _assert_10x10(get_grid_from_data(fieldlist))


def test_fieldlist_single_field_in_list(message):
    _assert_10x10(FieldListDataHandler().get_grid(_fieldlist(message)))


def test_fieldlist_one_grid_for_all_fields(fieldlist):
    # the two fields share their grid: exactly one Grid comes back
    grid = FieldListDataHandler().get_grid(fieldlist)
    assert len(fieldlist) == 2
    _assert_10x10(grid)


# --- single Field ------------------------------------------------------------------------


def test_field_direct(fieldlist):
    _assert_10x10(FieldDataHandler().get_grid(fieldlist[0]))


def test_field_via_get_grid_from_data(fieldlist):
    _assert_10x10(get_grid_from_data(fieldlist[0]))


# --- raw GRIB message --------------------------------------------------------------------


def test_grib_bytes_direct(message):
    _assert_10x10(GribMessageDataHandler().get_grid(message))


def test_grib_bytes_via_get_grid_from_data(message):
    _assert_10x10(get_grid_from_data(message))


def test_grib_bytesio(message):
    from io import BytesIO

    _assert_10x10(GribMessageDataHandler().get_grid(BytesIO(message)))
    _assert_10x10(get_grid_from_data(BytesIO(message)))


# --- error cases -------------------------------------------------------------------------


def test_mixed_grids_fieldlist(mixed_fieldlist):
    with pytest.raises(ValueError, match="not on a single grid"):
        FieldListDataHandler().get_grid(mixed_fieldlist)


def test_mixed_grids_via_get_grid_from_data(mixed_fieldlist):
    with pytest.raises(ValueError, match=r"field\[0\].*field\[1\]"):
        get_grid_from_data(mixed_fieldlist)


def test_empty_fieldlist():
    empty = FieldList.from_fields([])
    with pytest.raises(ValueError, match="the field list is empty"):
        FieldListDataHandler().get_grid(empty)
    with pytest.raises(ValueError, match="the field list is empty"):
        get_grid_from_data(empty)


class _NoGridGeography:
    """A geography that answers an empty grid spec, so no grid can be built from it."""

    def grid_spec(self):
        return {}


class _NoGridField:
    """A stand-in for a field that answers no grid spec.

    ``grid_object`` only reads the field's ``geography.grid_spec()`` and its
    ``metadata`` keys, so a fake offering just those is enough for the
    "answers no grid spec" path.
    """

    def __init__(self):
        self.geography = _NoGridGeography()

    def metadata(self, key, *args, **kwargs):
        raise KeyError(key)


def test_no_grid_determined():
    # grid_object needs a real FieldList, not a plain list, to take the fields
    fields = FieldList.from_fields([_NoGridField(), _NoGridField()])
    with pytest.raises(ValueError, match=r"field\[0\].*answers no grid spec"):
        FieldListDataHandler().get_grid(fields)


# --- explicit in_grid --------------------------------------------------------------------


def test_in_grid_dict_spec(fieldlist):
    _assert_other(FieldListDataHandler().get_grid(fieldlist, in_grid=OTHER_SPEC))


def test_in_grid_via_get_grid_from_data(fieldlist):
    _assert_other(get_grid_from_data(fieldlist, in_grid=OTHER_SPEC))


def test_in_grid_json_str(message):
    _assert_other(GribMessageDataHandler().get_grid(message, in_grid='{"grid": [20, 20]}'))


def test_in_grid_object_is_returned_as_is(fieldlist):
    in_grid = Grid(OTHER_SPEC)
    assert FieldListDataHandler().get_grid(fieldlist, in_grid=in_grid) is in_grid


def test_in_grid_takes_precedence_over_mixed_grids(mixed_fieldlist):
    # with an explicit in_grid the fields are not inspected, so no error is raised
    _assert_10x10(get_grid_from_data(mixed_fieldlist, in_grid=GRID_SPEC))


def test_in_grid_on_empty_fieldlist():
    empty = FieldList.from_fields([])
    _assert_10x10(FieldListDataHandler().get_grid(empty, in_grid=GRID_SPEC))
