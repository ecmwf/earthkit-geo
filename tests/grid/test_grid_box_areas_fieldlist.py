# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

"""Tests for the private :func:`grid_box_areas_fieldlist` of ``earthkit.data`` fields.

:func:`earthkit.geo.grids._grid_box_areas.fieldlist.grid_box_areas_fieldlist` gives
every input field a result field on the grid of the input, with the grid box areas of
its grid as values. The parameter is renamed: ``parameter.variable`` is
``"grid_box_area"`` and ``parameter.units`` is ``"m2"`` (read with
``field.get("parameter.variable")`` and ``field.get("parameter.units")``). GRIB-only
keys such as ``shortName`` are then not readable with ``field.metadata()``, which
raises ``KeyError``. What is checked here:

* a single ``Field`` in gives a single ``Field`` out, a ``FieldList`` in gives a
  ``FieldList`` out, in the input order, one result per input field;
* the values read back with ``to_numpy()`` equal ``grid_box_areas(grid)`` flattened,
  within ``rtol=1e-9`` -- no GRIB re-packing of the ~1e10 m2 areas loses precision;
* fields on the same grid share one MIR computation (counted by a spy on
  ``mir.grid_box_areas``), fields on different grids each get their own areas;
* the result is named ``grid_box_area`` in ``m2``, the old parameter name is gone
  (``metadata("shortName")`` raises ``KeyError``), and the grid of the result field
  equals that of the input (``grid_spec``);
* the areas of a global result field sum to the MIR sphere, 4 * pi * R^2 with
  R = 6371229 m (rtol 1e-6), on the tracked ``tests/data/o32.grib2`` (a
  ``reduced_gg`` grid) and on an in-memory ``regular_ll`` GRIB field whose areas
  are also checked against the analytic zone areas;
* the regression of bug 1 for fields: a GRIB field whose latitudes ascend
  (``jScansPositively``) stores its values south to north and must get the
  boxes of its own rows, both it and its descending twin checked against the
  analytic zone areas cut at the edges of their asymmetric regional grid;
* a ``reduced_ll`` GRIB field is refused with a ``ValueError`` (the guard of
  issue #183, via :func:`earthkit.geo.grids.grid_object`), and inputs which are
  neither a field nor a field list with a ``TypeError``;
* the wiring at the bottom of the file: the public
  :func:`earthkit.geo.grids.grid_box_areas` sends a Field or a FieldList to this
  branch and hands its result back, and one such user call -- even on a FieldList
  of two fields on two grids -- gives exactly one ``ExperimentalWarning`` (the
  branch and the array step it calls are undecorated).

The GRIB fields are read with earthkit-data and the areas computed by MIR, so the
whole module carries a module-level skip when either is missing (``NO_EKD`` /
``NO_MIR``); the two in-memory GRIB builders need ``eccodes`` and skip without it.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from earthkit.utils.decorators import ExperimentalWarning

from earthkit.geo.grids import grid_box_areas, grid_object, grid_spec
from earthkit.geo.grids._grid_box_areas.fieldlist import grid_box_areas_fieldlist
from earthkit.geo.utils.testing import NO_EKD, NO_MIR, earthkit_test_data_path

try:
    import earthkit.data
    from earthkit.data import FieldList, from_source
except ImportError:
    FieldList = None
    from_source = None

try:
    import eccodes
except ImportError:
    eccodes = None

try:
    import mir
except ImportError:
    mir = None

pytestmark = pytest.mark.skipif(NO_EKD or NO_MIR, reason="Needs earthkit-data and mir")

# The MIR Earth radius; the areas of a global grid sum to its sphere (grid_box_areas docstring).
R = 6371229.0
SPHERE_AREA = 4 * np.pi * R**2


def _o32_field():
    """The single ``reduced_gg`` O32 field of the tracked test file, never downloaded."""
    return from_source("file", earthkit_test_data_path("o32.grib2")).to_fieldlist()[0]


def _regular_ll_field():
    """A field of a GRIB1 message on a regular lat/lon grid, made in memory.

    The ``regular_ll_sfc_grib1`` sample with its grid keys set to the global
    10 x 10 degree grid (19 x 36 points, north to south), as the recipe of
    ``tests/regrid/regrid_mir/test_regrid_fieldlist_grib.py`` does for the
    reduced_ll grid: the values are the index of each point, so the storage
    order can be seen from them.
    """
    n_points = 19 * 36
    message = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib1")
    try:
        eccodes.codes_set(message, "Ni", 36)
        eccodes.codes_set(message, "Nj", 19)
        eccodes.codes_set(message, "latitudeOfFirstGridPointInDegrees", 90)
        eccodes.codes_set(message, "latitudeOfLastGridPointInDegrees", -90)
        eccodes.codes_set(message, "jDirectionIncrementInDegrees", 10)
        eccodes.codes_set(message, "longitudeOfFirstGridPointInDegrees", 0)
        eccodes.codes_set(message, "longitudeOfLastGridPointInDegrees", 350)
        eccodes.codes_set(message, "iDirectionIncrementInDegrees", 10)
        eccodes.codes_set_double_array(message, "values", np.arange(n_points, dtype=np.float64))
        raw = eccodes.codes_get_message(message)
    finally:
        eccodes.codes_release(message)

    return from_source("memory", raw).to_fieldlist()[0]


# the rows of an octahedral O4 grid, which is the grid of the probe notes' reduced_ll
# message: the same counts, on equally spaced latitudes instead of Gaussian ones
_REDUCED_LL_PL = [20, 24, 28, 32, 32, 28, 24, 20]


def _reduced_ll_field():
    """A field of a GRIB1 message on the reduced_ll grid, made in memory.

    The builder of ``tests/regrid/regrid_mir/test_regrid_fieldlist_grib.py``,
    kept here so this module stands on its own: the grid keys of the sample
    replaced by the rows of the pl, the equally spaced latitudes and the values
    of the latitude of their own row. It is the field whose gridspec
    :func:`earthkit.geo.grids.grid_object` refuses (the guard of issue #183).
    """
    message = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib1")
    try:
        eccodes.codes_set(message, "gridType", "reduced_ll")
        eccodes.codes_set(message, "Nj", len(_REDUCED_LL_PL))
        eccodes.codes_set(message, "latitudeOfFirstGridPointInDegrees", 90)
        eccodes.codes_set(message, "latitudeOfLastGridPointInDegrees", -90)
        eccodes.codes_set(message, "jDirectionIncrementInDegrees", 180.0 / (len(_REDUCED_LL_PL) - 1))
        eccodes.codes_set(message, "longitudeOfFirstGridPointInDegrees", 0)
        eccodes.codes_set(message, "longitudeOfLastGridPointInDegrees", 350)
        eccodes.codes_set(message, "iDirectionIncrementInDegrees", 10)
        eccodes.codes_set_long_array(message, "pl", _REDUCED_LL_PL)
        latitudes = [
            90.0 - 180.0 * row / (len(_REDUCED_LL_PL) - 1)
            for row in range(len(_REDUCED_LL_PL))
            for _ in range(_REDUCED_LL_PL[row])
        ]
        eccodes.codes_set_double_array(message, "values", latitudes)
        raw = eccodes.codes_get_message(message)
    finally:
        eccodes.codes_release(message)

    return from_source("memory", raw).to_fieldlist()[0]


def _flat_areas(field):
    """The reference areas of a field's grid, flat, in the order of the field values."""
    return grid_box_areas(grid_object(field)).reshape(-1)


def _assert_named_as_areas(result):
    """The result is named ``grid_box_area`` in m2, read with the earthkit-data ``get``.

    The old parameter name is gone: GRIB-only keys are not readable with ``metadata()``.
    """
    assert result.get("parameter.variable") == "grid_box_area"
    assert result.get("parameter.units") == "m2"
    with pytest.raises(KeyError):
        result.metadata("shortName")


def _regional_ll_field(ascending):
    """A GRIB1 regular lat/lon field over N 60, W 0, S 30, E 40: 4 rows of 5 points.

    With ``ascending`` the message scans its rows positively in j
    (``jScansPositively``, first latitude 30, last 60), so its values run south
    to north and the grid spec carries ``order`` ``i+j+``; otherwise it runs
    north to south as usual. The domain is asymmetric in both directions, so
    the order of the stored areas is visible from their values.
    """
    message = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib1")
    try:
        eccodes.codes_set(message, "Ni", 5)
        eccodes.codes_set(message, "Nj", 4)
        if ascending:
            eccodes.codes_set(message, "latitudeOfFirstGridPointInDegrees", 30)
            eccodes.codes_set(message, "latitudeOfLastGridPointInDegrees", 60)
            eccodes.codes_set(message, "jScansPositively", 1)
        else:
            eccodes.codes_set(message, "latitudeOfFirstGridPointInDegrees", 60)
            eccodes.codes_set(message, "latitudeOfLastGridPointInDegrees", 30)
        eccodes.codes_set(message, "jDirectionIncrementInDegrees", 10)
        eccodes.codes_set(message, "longitudeOfFirstGridPointInDegrees", 0)
        eccodes.codes_set(message, "longitudeOfLastGridPointInDegrees", 40)
        eccodes.codes_set(message, "iDirectionIncrementInDegrees", 10)
        eccodes.codes_set_double_array(message, "values", np.arange(20, dtype=np.float64))
        raw = eccodes.codes_get_message(message)
    finally:
        eccodes.codes_release(message)

    return from_source("memory", raw).to_fieldlist()[0]


def _box_areas(lats, lons, dlat, dlon, area):
    """The analytic grid box area of every point, in m2, as a spherical zone cut
    at the edges of the area ``[N, W, S, E]``: half the step to each neighbour,
    clamped to the area, as MIR computes the edge boxes of a sub-area.
    """
    lats = np.asarray(lats, dtype=np.float64)
    lons = np.asarray(lons, dtype=np.float64)
    north, west, south, east = area
    top = np.minimum(np.minimum(lats + dlat / 2, 90.0), north)
    bottom = np.maximum(np.maximum(lats - dlat / 2, -90.0), south)
    left = np.maximum(lons - dlon / 2, west)
    right = np.minimum(lons + dlon / 2, east)
    return R**2 * np.radians(right - left) * (np.sin(np.radians(top)) - np.sin(np.radians(bottom)))


@pytest.mark.skipif(eccodes is None, reason="No access to ecCodes")
@pytest.mark.parametrize("ascending", [False, True])
def test_regional_field_areas_follow_the_scanned_field_values(ascending):
    """Bug 1 for fields: a scanned GRIB field stores its values in its scan order,
    so the first value of an ascending-latitude field must be the box of its
    southernmost row. Both fields are checked, value by value, against the
    analytic zones of their rows and columns, cut at the area edges.
    """
    field = _regional_ll_field(ascending)
    assert field.metadata("gridType") == "regular_ll"
    grid = grid_object(field)
    assert grid.shape == (4, 5)
    assert (grid.spec.get("order") == "i+j+") == ascending

    out = grid_box_areas_fieldlist(field)

    values = np.asarray(out.to_numpy(flatten=True)).reshape(4, 5)
    rows = np.arange(30.0, 61.0, 10.0) if ascending else np.arange(60.0, 29.0, -10.0)
    columns = np.arange(0.0, 41.0, 10.0)
    expected = _box_areas(rows[:, None], columns[None, :], 10.0, 10.0, [60, 0, 30, 40])
    np.testing.assert_allclose(values, expected, rtol=1e-9)
    # the check is order sensitive: no two rows of this domain are equal
    for row in range(1, 4):
        assert not np.allclose(values[row], values[0])
    # and the same domain scanned the other way gives the rows in the other order
    twin = _regional_ll_field(not ascending)
    twin_values = np.asarray(grid_box_areas_fieldlist(twin).to_numpy(flatten=True)).reshape(4, 5)
    np.testing.assert_allclose(values, np.flipud(twin_values), rtol=1e-9)


def _counting_mir(monkeypatch):
    """A spy on ``mir.grid_box_areas``: returns it, and the list its calls append to."""
    calls = []
    real = mir.grid_box_areas

    def spy(grid):
        calls.append(grid)
        return real(grid)

    monkeypatch.setattr(mir, "grid_box_areas", spy)
    return calls


def test_single_field_gives_a_field_of_the_areas():
    """One field in gives one field out: the areas, exactly, named grid_box_area in m2."""
    field = _o32_field()
    reference = _flat_areas(field)
    grid_uid = grid_object(field).uid
    assert field.metadata("shortName") == "q"  # the input has its own name

    out = grid_box_areas_fieldlist(field)

    assert isinstance(out, earthkit.data.Field)
    values = out.to_numpy(flatten=True)
    assert values.shape == reference.shape
    # the values are the areas, bit for bit: no GRIB re-packing rounds them off
    assert np.array_equal(values, reference)
    _assert_named_as_areas(out)
    assert grid_object(out).uid == grid_uid  # the result sits on the same grid
    assert grid_spec(out) == grid_spec(field)
    assert values.sum() == pytest.approx(SPHERE_AREA, rel=1e-6)


def test_old_parameter_name_is_gone():
    """The result no longer carries the input's parameter: only the new name is left."""
    field = _o32_field()
    assert field.get("parameter.variable") == "q"
    assert field.metadata("shortName") == "q"

    out = grid_box_areas_fieldlist(field)

    assert out.get("parameter.variable") != "q"
    assert out.get("parameter.variable") == "grid_box_area"
    with pytest.raises(KeyError):
        out.metadata("shortName")
    # the input field is not changed
    assert field.get("parameter.variable") == "q"
    assert field.metadata("shortName") == "q"


def test_fieldlist_of_two_fields_on_one_grid_computes_the_areas_once(monkeypatch):
    """Two fields on the same grid: one MIR call, two result fields, input order."""
    field = _o32_field()
    reference = _flat_areas(field)
    # a second field on the same grid: only its values differ
    second = field.set(values=np.ones(reference.shape))
    assert grid_object(second).uid == grid_object(field).uid
    fields = FieldList.from_fields([field, second])

    calls = _counting_mir(monkeypatch)
    out = grid_box_areas_fieldlist(fields)

    assert len(calls) == 1, f"the areas of one grid were computed {len(calls)} times"
    assert isinstance(out, earthkit.data.FieldList)
    assert len(out) == 2
    for i, result in enumerate(out):
        values = result.to_numpy(flatten=True)
        assert np.array_equal(values, reference)
        _assert_named_as_areas(result)
        assert grid_spec(result) == grid_spec(fields[i])
    assert out.to_numpy(flatten=True).size == 2 * reference.size


def test_fieldlist_with_two_grids_gives_each_field_the_areas_of_its_own_grid():
    """A mixed field list: one result per input field, each on its own grid."""
    first = _o32_field()
    second = _regular_ll_field()
    reference_first = _flat_areas(first)
    reference_second = _flat_areas(second)
    assert grid_object(first).uid != grid_object(second).uid

    out = grid_box_areas_fieldlist(FieldList.from_fields([first, second]))

    assert len(out) == 2
    assert np.array_equal(out[0].to_numpy(flatten=True), reference_first)
    assert np.array_equal(out[1].to_numpy(flatten=True), reference_second)
    for result, source in zip(out, (first, second)):
        _assert_named_as_areas(result)
        assert grid_spec(result) == grid_spec(source)


def test_empty_fieldlist_gives_an_empty_fieldlist():
    """No input field: no result field, no grid read, nothing computed."""
    out = grid_box_areas_fieldlist(FieldList.from_fields([]))

    assert isinstance(out, earthkit.data.FieldList)
    assert len(out) == 0


@pytest.mark.skipif(eccodes is None, reason="No access to ecCodes")
def test_regular_ll_field_areas_follow_the_field_order_and_the_analytic_zones():
    """An in-memory regular lat/lon field: the 2D order of the values is kept.

    The result field keeps the ``(19, 36)`` shape of the input and each stored
    area equals the analytic zone area of its latitude row -- the zone between
    the mid-latitudes to the neighbours, 90 degrees at the poleward edge -- so
    the check pins the order of the values, not only their multiset.
    """
    field = _regular_ll_field()
    assert field.metadata("gridType") == "regular_ll"
    reference = grid_box_areas(grid_object(field))
    assert reference.shape == (19, 36)

    out = grid_box_areas_fieldlist(field)

    assert isinstance(out, earthkit.data.Field)
    assert out.shape == (19, 36)
    values = out.to_numpy()
    assert values.shape == (19, 36)
    assert np.array_equal(values.reshape(-1), reference.reshape(-1))
    _assert_named_as_areas(out)
    assert grid_spec(out) == grid_spec(field)
    assert values.sum() == pytest.approx(SPHERE_AREA, rel=1e-6)

    # analytic zone areas: 10 degrees apart, north to south, like the field
    latitudes = np.arange(90.0, -91.0, -10.0)
    edges = np.concatenate(([90.0], 0.5 * (latitudes[:-1] + latitudes[1:]), [-90.0]))
    sin_edges = np.sin(np.radians(edges))
    zone = R**2 * np.abs(np.diff(sin_edges)) * np.radians(10.0)
    rows = values[:, 0]
    np.testing.assert_allclose(rows, zone, rtol=1e-9)
    assert np.allclose(values, rows[:, None])  # every column of a row is equal
    assert rows[0] < rows[9]  # the polar box is smaller than the equatorial one


@pytest.mark.skipif(eccodes is None, reason="No access to ecCodes")
def test_reduced_ll_field_is_refused():
    """The #183 guard reaches the fields: a reduced_ll field raises, no wrong areas."""
    field = _reduced_ll_field()
    assert field.metadata("gridType") == "reduced_ll"

    with pytest.raises(ValueError, match="cannot be turned into a grid"):
        grid_box_areas_fieldlist(field)


@pytest.mark.parametrize("bad", ["O20", {"grid": [10, 10]}, np.zeros(19 * 36), None])
def test_other_inputs_raise_type_error(bad):
    """Only fields are taken here; the dispatch of anything else is the public function's."""
    with pytest.raises(TypeError, match="earthkit.data Field or FieldList"):
        grid_box_areas_fieldlist(bad)


# ---------------------------------------------------------------------------
# Wiring: the public grid_box_areas() dispatches fields to this branch and hands the
# result back.
# ---------------------------------------------------------------------------

requires_ekd = pytest.mark.skipif(NO_EKD, reason="No earthkit-data available")


@requires_ekd
def test_field_input_gives_a_field_of_the_areas():
    """A Field in gives a Field out: the areas as values, named grid_box_area in m2."""
    import earthkit.data
    from earthkit.data import from_source

    field = from_source("file", earthkit_test_data_path("o32.grib2")).to_fieldlist()[0]
    reference = grid_box_areas(grid_object(field)).reshape(-1)

    out = grid_box_areas(field)

    assert isinstance(out, earthkit.data.Field)
    values = out.to_numpy(flatten=True)
    # exact: no GRIB re-packing may round these ~1e10 m2 values off
    assert np.array_equal(values, reference)
    _assert_named_as_areas(out)
    assert grid_spec(out) == grid_spec(field)
    assert values.sum() == pytest.approx(SPHERE_AREA, rel=1e-6)


@requires_ekd
def test_fieldlist_input_gives_a_fieldlist_in_the_input_order():
    """A FieldList in gives a FieldList out, one result per input field."""
    import earthkit.data
    from earthkit.data import FieldList, from_source

    field = from_source("file", earthkit_test_data_path("o32.grib2")).to_fieldlist()[0]
    reference = grid_box_areas(grid_object(field)).reshape(-1)
    # a second field on the same grid: its values differ, its grid does not
    fields = FieldList.from_fields([field, field.set(values=np.ones(reference.shape))])

    out = grid_box_areas(fields)

    assert isinstance(out, earthkit.data.FieldList)
    assert len(out) == 2
    for result in out:
        assert np.array_equal(result.to_numpy(flatten=True), reference)
        _assert_named_as_areas(result)


@requires_ekd
@pytest.mark.skipif(eccodes is None, reason="No access to ecCodes")
def test_fieldlist_input_warns_once_for_the_whole_list():
    """One user call on two fields on two grids: exactly one ExperimentalWarning.

    The decorated public function warns once; the fields branch and the array
    step it calls per grid are undecorated, so neither the two fields nor their
    two grids add a warning. ``simplefilter("always")`` inside the block switches
    off Python's de-duplication, so a decorated nested call would be recorded
    too instead of hidden behind the first warning.
    """
    first = _o32_field()
    second = _regular_ll_field()  # another grid: a reduced_gg and a regular_ll field
    assert grid_object(first).uid != grid_object(second).uid
    fields = FieldList.from_fields([first, second])

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        grid_box_areas(fields)

    recorded = [w for w in caught if issubclass(w.category, ExperimentalWarning)]
    assert len(recorded) == 1
    message = str(recorded[0].message)
    assert message.startswith("earthkit experimental:")
    assert "grid_box_areas" in message
