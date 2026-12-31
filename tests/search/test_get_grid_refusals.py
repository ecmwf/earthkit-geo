# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Tests that the search ``get_grid`` path refuses what ``grid_object`` refuses.

The handlers' ``get_grid`` (field, field list, GRIB message and xarray) determine
the grid with :func:`earthkit.geo.grids._from_data.grid_object` when no
``in_grid`` is given, so :func:`earthkit.geo.search.nearest` and
:func:`~earthkit.geo.grids._data.get_grid_from_data` now refuse the inputs
``grid_object`` refuses, with its error texts. Every case below is tried on both
public entry points, and each refusal names the text develop's own tests pin
(see ``tests/grid/test_grid_from_data.py``, whose fixtures these reuse).

The last two sections hold the other side of the contract: an explicit
``in_grid`` short-circuits every check (the handler returns that grid without
reading the data), and the helpers the old handlers called
(:func:`~earthkit.geo.grids._data.fieldlist.grid.get_grid` and the xarray
loader) still ACCEPT the same inputs -- which is what makes the refusals above
new behaviour rather than a wall both sides always held.

The GRIB messages are made in memory with the ecCodes bindings, and the xarray
data with numpy: nothing is downloaded. Only the cases which read a GRIB
message, a field or a real FieldList skip without earthkit-data
(``requires_ekd``, following ``tests/search/test_nearest_values.py``): the
xarray path of ``grid_object`` never imports the package (see
:mod:`earthkit.geo.grids._from_data`), so the xarray cases and the old-path
test of the fake specless field run without it, skipping only without xarray
(``pytest.importorskip``).
"""

import io

import numpy as np
import pytest
from eckit.geo import Grid

from earthkit.geo.grids._data import get_grid_from_data
from earthkit.geo.grids._data.fieldlist.grid import get_grid as get_field_grid
from earthkit.geo.search import nearest
from earthkit.geo.utils.testing import NO_EKD

# only the cases which read a GRIB message, a field or a real FieldList need
# the package; the xarray path of grid_object never imports it
requires_ekd = pytest.mark.skipif(NO_EKD, reason="No earthkit-data available")

if not NO_EKD:
    import gribapi
    from earthkit.data import FieldList, from_source

xr = pytest.importorskip("xarray")

# One target for every search.nearest call: the search only needs a valid pair,
# the refusal is raised before the grid is ever searched.
TARGET = ([40.0], [10.0])

# The grid given as an explicit in_grid everywhere: the global 10-degree grid.
IN_GRID = {"grid": [10, 10]}
IN_GRID_N = 684


# --- in-memory GRIB messages (no files, no downloads) ------------------------------------


def _reduced_ll_message(pl):
    """The bytes of a GRIB1 reduced_ll message on the equally spaced rows of ``pl``.

    Copied from ``tests/grid/test_grid_from_data.py`` (TestReducedLlSamples): a
    reduced_ll message is the one GRIB grid whose ecCodes spec -- the points per
    latitude, and nothing naming the grid -- builds a grid of another type.
    """
    message = gribapi.grib_new_from_samples("regular_ll_sfc_grib1")
    try:
        gribapi.grib_set(message, "gridType", "reduced_ll")
        gribapi.grib_set(message, "Nj", len(pl))
        # north to south, one full circle of longitudes: the only area a reduced
        # grid of these rows is on (any other reads as a span short of the circle)
        gribapi.grib_set(message, "latitudeOfFirstGridPointInDegrees", 90)
        gribapi.grib_set(message, "latitudeOfLastGridPointInDegrees", -90)
        gribapi.grib_set(message, "jDirectionIncrementInDegrees", 180.0 / (len(pl) - 1))
        gribapi.grib_set(message, "longitudeOfFirstGridPointInDegrees", 0)
        step = 360.0 / max(pl)
        gribapi.grib_set(message, "longitudeOfLastGridPointInDegrees", 360 - step)
        gribapi.grib_set(message, "iDirectionIncrementInDegrees", step)
        gribapi.grib_set_long_array(message, "pl", pl)
        latitudes = [90.0 - 180.0 * row / (len(pl) - 1) for row in range(len(pl)) for _ in range(pl[row])]
        gribapi.grib_set_double_array(message, "values", latitudes)
        return gribapi.grib_get_message(message)
    finally:
        gribapi.grib_release(message)


# the rows of an octahedral O4 grid, Gaussian-valid so that eckit builds a
# reduced_gg grid of the wrong latitudes from them (the reduced_ll probe notes)
_REDUCED_PL = [20, 24, 28, 32, 32, 28, 24, 20]


def _wrong_increment_message():
    """A 6x6 GRIB1 message spanning 25 degrees while storing a 2 degree increment.

    The contradiction of TestEncodedSamples in ``tests/grid/test_grid_from_data.py``:
    ecCodes computes the spec from the span (5 degrees) and the message holds its
    own (2 degrees), within neither the tolerance nor any angle lattice rounding.
    """
    message = gribapi.grib_new_from_samples("regular_ll_sfc_grib1")
    try:
        gribapi.grib_set(message, "Ni", 6)
        gribapi.grib_set(message, "Nj", 6)
        gribapi.grib_set_double_array(message, "values", [0.0] * 36)
        gribapi.grib_set(message, "latitudeOfFirstGridPointInDegrees", 35.0)
        gribapi.grib_set(message, "longitudeOfFirstGridPointInDegrees", 0.0)
        gribapi.grib_set(message, "latitudeOfLastGridPointInDegrees", 10.0)
        gribapi.grib_set(message, "longitudeOfLastGridPointInDegrees", 25.0)
        gribapi.grib_set(message, "iDirectionIncrementInDegrees", 2.0)
        gribapi.grib_set(message, "jDirectionIncrementInDegrees", 2.0)
        return gribapi.grib_get_message(message)
    finally:
        gribapi.grib_release(message)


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


def _field(message):
    """The earthkit-data field one GRIB message reads as."""
    return from_source("memory", message).to_fieldlist()[0]


def _fieldlist(*messages):
    """The earthkit-data GRIB FieldList holding one field per message."""
    return from_source("memory", b"".join(messages)).to_fieldlist()


# --- in-memory xarray data ----------------------------------------------------------------


# the points of a mesh no grid describes (TestNonFiniteFallbackPoints in
# tests/grid/test_grid_from_data.py): the variable falls back to listing them,
# which is where a coordinate that is no number gets into a gridspec
_MESH_LAT = np.array([[10.0, 20.0, 30.5], [11.0, 21.0, 31.5], [12.0, 22.0, 32.5]])
_MESH_LON = np.array([[0.0, 1.0, 2.5], [3.0, 4.0, 5.5], [6.0, 7.0, 8.5]])


def _mesh_dataset(name="temperature", lat=None, lon=None):
    """A Dataset of scattered points: an irregular 3 x 3 mesh of 2D latitudes and longitudes."""
    lat = _MESH_LAT.copy() if lat is None else lat
    lon = _MESH_LON.copy() if lon is None else lon
    return xr.Dataset(
        {name: (("y", "x"), np.ones(lat.shape))},
        coords={
            "lat": (("y", "x"), lat, {"standard_name": "latitude", "units": "degrees_north"}),
            "lon": (("y", "x"), lon, {"standard_name": "longitude", "units": "degrees_east"}),
        },
    )


# --- fake fields --------------------------------------------------------------------------


class _NoSpecGeography:
    """A geography that answers no grid spec, but computes its latlons.

    The non-GRIB field of the latlons fallback the refactor removed: the old
    ``fieldlist/grid.get_grid`` scattered such a field to its latlons, while
    ``grid_object`` has no latlons fallback and refuses it.
    """

    def grid_spec(self):
        return None

    def latlons(self, flatten=True):
        latitudes = np.linspace(-90.0, 90.0, 9)
        longitudes = np.linspace(0.0, 360.0, 9, endpoint=False)
        return latitudes, longitudes


class _NoSpecField:
    """A stand-in for a non-GRIB field: no grid spec, readable latlons, no metadata."""

    def __init__(self):
        self.geography = _NoSpecGeography()

    def metadata(self, key, *args, **kwargs):
        raise KeyError(key)


def _no_spec_fieldlist():
    """A real FieldList (what grid_object recognises) of one fake field that answers nothing."""
    return FieldList.from_fields([_NoSpecField()])


# --- fixtures -----------------------------------------------------------------------------


@pytest.fixture(scope="module")
def reduced_ll_bytes():
    return _reduced_ll_message(_REDUCED_PL)


@pytest.fixture(scope="module")
def reduced_ll_field(reduced_ll_bytes):
    return _field(reduced_ll_bytes)


@pytest.fixture(scope="module")
def wrong_increment_bytes():
    return _wrong_increment_message()


@pytest.fixture(scope="module")
def wrong_increment_field(wrong_increment_bytes):
    return _field(wrong_increment_bytes)


@pytest.fixture(scope="module")
def two_grid_fieldlist():
    return _fieldlist(_global_ll_message(10), _global_ll_message(20))


@pytest.fixture(scope="module")
def mesh_dataset():
    lat = _MESH_LAT.copy()
    lat[0, 0] = np.nan
    lon = _MESH_LON.copy()
    lon[1, 2] = np.inf
    return _mesh_dataset(lat=lat, lon=lon)


@pytest.fixture
def no_spec_fieldlist():
    return _no_spec_fieldlist()


# --- the refusals -------------------------------------------------------------------------


def _assert_refused(data, *texts):
    """Both public search paths refuse ``data`` with a ValueError naming every text."""
    for call in (lambda: get_grid_from_data(data), lambda: nearest(data, TARGET)):
        with pytest.raises(ValueError) as excinfo:
            call()
        message = str(excinfo.value)
        for text in texts:
            assert text in message, message


class TestRefusals:
    """The inputs the search path now refuses, each refused with develop's own error text."""

    @requires_ekd
    @pytest.mark.parametrize("form", ["field", "bytes", "BytesIO"])
    def test_reduced_ll_with_typeless_pl(self, form, reduced_ll_bytes):
        """1. A reduced_ll field whose pl rows spell a reduced Gaussian grid."""
        if form == "field":
            data = _field(reduced_ll_bytes)
        else:
            data = io.BytesIO(reduced_ll_bytes) if form == "BytesIO" else reduced_ll_bytes
        _assert_refused(
            data,
            "cannot be turned into a grid",
            "field[0]",
            "'reduced_ll'",
            "'reduced_gg'",
            '"pl"',
        )

    @requires_ekd
    @pytest.mark.parametrize("as_message", [False, True], ids=["field", "message"])
    def test_contradictory_increments(self, as_message, wrong_increment_bytes):
        """2. A lat/lon message storing increments its own span contradicts."""
        data = wrong_increment_bytes if as_message else _field(wrong_increment_bytes)
        _assert_refused(
            data,
            "contradict",
            "field[0]",
            "longitude",
            "5.0 degrees",
            "2.0 degrees",
            "iDirectionIncrementInDegrees",
        )

    @pytest.mark.parametrize("as_array", [False, True], ids=["dataset", "dataarray"])
    def test_non_finite_points(self, as_array, mesh_dataset):
        """3. Unstructured xarray points of which some are no coordinates."""
        data = mesh_dataset["temperature"] if as_array else mesh_dataset
        _assert_refused(
            data,
            "non-finite",
            "variable 'temperature'",
            "2 of its 9 points",
            "for example",
        )

    @requires_ekd
    def test_empty_fieldlist(self):
        """4. An empty FieldList holds no field to read a grid off."""
        _assert_refused(FieldList.from_fields([]), "the field list is empty")

    @requires_ekd
    def test_fieldlist_on_two_grids(self, two_grid_fieldlist):
        """5. Fields on different grids share no grid to return."""
        _assert_refused(
            two_grid_fieldlist,
            "not on a single grid",
            "field[0]",
            "field[1]",
        )

    @requires_ekd
    def test_field_answering_no_grid_spec(self, no_spec_fieldlist):
        """6. A non-GRIB field with no grid spec: the latlons fallback is gone."""
        _assert_refused(
            no_spec_fieldlist,
            "the field answers no grid spec",
            "field[0]",
        )

    def test_dataset_on_two_grids(self):
        """7a. Variables on different grids share no grid to return."""
        ds = xr.Dataset(
            {
                "a": xr.Variable(("lat", "lon"), np.zeros((3, 4))),
                "b": xr.Variable(("latitude", "longitude"), np.zeros((2, 5))),
            },
            coords={
                "lat": np.array([50.0, 40.0, 30.0]),
                "lon": np.array([0.0, 10.0, 20.0, 30.0]),
                "latitude": np.array([80.0, 70.0]),
                "longitude": np.array([0.0, 15.0, 30.0, 45.0, 60.0]),
            },
        )
        _assert_refused(
            ds,
            "not on a single grid",
            "variable 'a'",
            "variable 'b'",
        )

    def test_dataset_without_geographic_variable(self):
        """7b. Coordinate-free data describes no grid."""
        ds = xr.Dataset({"a": xr.Variable(("values",), np.arange(12, dtype=np.float64))})
        _assert_refused(ds, "no data variable of the xarray input describes one")


# --- the in_grid bypass --------------------------------------------------------------------


# one refused input per refusal case 1, 2, 3 and 6, by fixture name; only the
# GRIB/FieldList ones need earthkit-data, the xarray one never imports it
_BYPASS_CASES = [
    pytest.param("reduced_ll_bytes", marks=requires_ekd),
    pytest.param("wrong_increment_bytes", marks=requires_ekd),
    pytest.param("mesh_dataset"),
    pytest.param("no_spec_fieldlist", marks=requires_ekd),
]


def _assert_in_grid(grid):
    """The result is the Grid of the IN_GRID spec, whatever the data held."""
    assert isinstance(grid, Grid)
    assert grid.uid == Grid(IN_GRID).uid
    assert grid.size() == IN_GRID_N


@pytest.mark.parametrize("case", _BYPASS_CASES)
class TestInGridBypass:
    """An explicit in_grid is returned without inspecting data the bare path refuses."""

    def test_get_grid_from_data(self, case, request):
        data = request.getfixturevalue(case)
        # the same input is refused without an in_grid (TestRefusals above)
        _assert_in_grid(get_grid_from_data(data, in_grid=IN_GRID))

    def test_nearest(self, case, request):
        data = request.getfixturevalue(case)
        indices = nearest(data, TARGET, in_grid=IN_GRID)
        assert indices.shape == (1,)
        assert 0 <= int(indices[0]) < IN_GRID_N

    def test_in_grid_object_is_returned_as_is(self, case, request):
        # the bypass also takes a Grid object, and hands it back unchanged
        data = request.getfixturevalue(case)
        in_grid = Grid(IN_GRID)
        assert get_grid_from_data(data, in_grid=in_grid) is in_grid


# --- the old path accepted the same inputs --------------------------------------------------


class TestOldPathAccepted:
    """What the pre-refactor handlers' own helpers still make of these inputs.

    The old ``FieldListDataHandler.get_grid`` looped over
    :func:`~earthkit.geo.grids._data.fieldlist.grid.get_grid` and compared uids;
    the old ``XarrayDataHandler.get_grid`` ran the loader
    :func:`~earthkit.geo.grids.xarray.loader.variables` and compared uids. Both
    helpers are still in the tree (regrid and map_values use them), and this
    class covers the four input categories the refactor NEWLY refused -- the
    GRIB reduced_ll message, the contradictory increments, the non-finite
    xarray points and the field answering no grid spec -- which the helpers
    still ACCEPT, so the refusals above are the change and not a wall that
    stood before it. The empty and the mixed-grid inputs are not among them:
    the old code refused those too, and their refusal changes nothing.
    """

    @requires_ekd
    def test_reduced_ll_became_the_wrong_grid(self, reduced_ll_field):
        """The old path handed out a reduced_gg grid for a reduced_ll field."""
        grid = get_field_grid(reduced_ll_field, 0)
        assert grid is not None
        assert grid.type == "reduced_gg"
        assert grid.size() == sum(_REDUCED_PL)
        # the northern latitude of that grid is not the pole the field is on
        assert np.nanmax(grid.to_latlons()[0]) == pytest.approx(73.799, abs=1e-3)

    @requires_ekd
    def test_contradictory_increments_were_taken_at_the_specs_word(self, wrong_increment_field):
        """The old path built the grid of the computed spec, losing the stored one."""
        grid = get_field_grid(wrong_increment_field, 0)
        assert grid is not None
        assert grid.type == "regular_ll"
        assert grid.size() == 36

    def test_non_finite_points_were_handed_back_as_points(self, mesh_dataset):
        """The old loader built an unstructured grid holding the NaN as a coordinate."""
        from earthkit.geo.grids.xarray.loader import variables as loader_variables

        variables = loader_variables(mesh_dataset)
        assert [v.name for v in variables] == ["temperature"]
        grid = variables[0].ek_grid
        assert grid is not None
        assert grid.type == "unstructured_ll"
        assert grid.size() == 9
        assert not np.all(np.isfinite(np.asarray(grid.to_latlons()[0])))

    def test_no_spec_field_was_scattered_to_its_latlons(self):
        """The removed fallback: the old get_grid scattered a specless field."""
        grid = get_field_grid(_NoSpecField(), 0)
        assert grid is not None
        assert grid.type == "unstructured_ll"
        assert grid.size() == 9
