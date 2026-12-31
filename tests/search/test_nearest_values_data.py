# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""End-to-end tests for :func:`earthkit.geo.search.nearest_values` and :func:`~earthkit.geo.search.nearest`
on real earthkit-data and xarray inputs.

``nearest_values`` searches the grid of each (grid, values) part of the data
for the points nearest to the targets and returns the values at those points,
in a container mirroring the data: a list with one array per field for a
FieldList, a single array for a Field or a GRIB message or a DataArray, and a
dict keyed by variable name for a Dataset. ``nearest`` performs the same
search on a single grid and returns its indices.

``in_dims`` names the geographical dimensions of xarray data instead of having
them detected from its coordinates, in the order their points are laid out in on
the grid. The ``in_dims`` tests below check it end to end, including on data whose
dimensions the guesser does not know or cannot build a grid out of, which needs an
``in_grid`` as well.

The expected results are computed independently of ``nearest``/``nearest_values``
with :func:`earthkit.geo.distance.nearest_point_haversine`, on the latitudes and
longitudes of the data's own grid: the GRIB point order is rebuilt from the
metadata of the synthetic messages (north to south, west to east), and the
xarray one by meshing the coordinate arrays in the flattening order of the
geographical dimensions. The targets are (50, 10), (-35, 140) and (0.5, 359),
the last one exercising the wrap-around of the longitudes.

The GRIB messages are created locally with the ecCodes bindings (a regular
lat-lon message with values 1..n), so nothing is downloaded. The earthkit-data
tests skip without earthkit-data (``NO_EKD``); the xarray ones skip without
xarray (``pytest.importorskip`` in their fixtures), so each backend's tests
still run when only the other one is installed.
"""

import numpy as np
import pytest

from earthkit.geo.distance import nearest_point_haversine
from earthkit.geo.search import nearest, nearest_values
from earthkit.geo.utils.testing import NO_EKD

if not NO_EKD:
    import gribapi
    from earthkit.data import from_source

# The 10-degree regular lat/lon grid: 19 latitudes x 36 longitudes = 684 points.
SPEC_10 = {"grid": [10, 10]}
N_10 = 684

# Another global grid, to build a FieldList whose fields are on different grids.
# NOTE: the step must divide 90 for the message (90 to -90) to be the grid eckit
# builds from its grid spec, unlike e.g. a 20-degree one (whose points are 162).
SPEC_30 = {"grid": [30, 30]}
N_30 = 84

# Three targets, one of them across the 0/360 meridian.
TARGET_LATS = [50.0, -35.0, 0.5]
TARGET_LONS = [10.0, 140.0, 359.0]

# The small 3 x 4 lat/lon grid of the synthetic xarray data, as in the map_values
# xarray tests: value = 100 * lat_index + lon_index, so the flattened values
# identify the grid point order by themselves.
LAT = np.array([50.0, 40.0, 30.0])
LON = np.array([0.0, 10.0, 20.0, 30.0])
NLAT, NLON = 3, 4
N_SMALL = NLAT * NLON
VALUES = (100 * np.arange(NLAT)[:, None] + np.arange(NLON)[None, :]).astype(np.float64)
FLAT = VALUES.reshape(N_SMALL)
# The same points as the loader's grid, in its point order (lat, lon) C flattening.
SMALL_LATS = np.repeat(LAT, NLON)
SMALL_LONS = np.tile(LON, NLAT)
# The field flattened in the (lon, lat) order, i.e. by an in_dims given the other way
# round from the dimensions detected from the coordinates, and the points of the grid
# in that same order.
FLAT_LON_LAT = VALUES.T.reshape(N_SMALL)
LON_LAT_LATS = np.tile(LAT, NLON)
LON_LAT_LONS = np.repeat(LON, NLAT)

# The grids the in_dims tests lay the small field on: the regular lat/lon one the
# loader detects from its coordinates, and unstructured grids holding the same points
# in the (lat, lon) and in the (lon, lat) order.
GRID_SPEC = {"grid": [10, 10], "area": [50, 0, 30, 30]}
UNSTRUCTURED = {"latitudes": SMALL_LATS.tolist(), "longitudes": SMALL_LONS.tolist()}
UNSTRUCTURED_LON_LAT = {"latitudes": LON_LAT_LATS.tolist(), "longitudes": LON_LAT_LONS.tolist()}

# The second, different xarray grid: 2 latitudes x 5 longitudes, 10 points.
LAT_B = np.array([80.0, 70.0])
LON_B = np.array([0.0, 15.0, 30.0, 45.0, 60.0])
VALUES_B = np.arange(10, dtype=np.float64).reshape(2, 5)
LATS_B = np.repeat(LAT_B, len(LON_B))
LONS_B = np.tile(LON_B, len(LAT_B))


def _global_ll_latlons(step):
    """The latitudes and longitudes of the global ``step``-degree lat-lon GRIB
    message below, in its scan order: rows from 90 to -90, each west to east.
    Rebuilt from the metadata that created the message, not from the grid object.
    """
    lats = np.repeat(np.arange(90.0, -91.0, -step), 360 // step)
    lons = np.tile(np.arange(0.0, 360.0, step), 180 // step + 1)
    return lats, lons


def _haversine_indices(grid_lats, grid_lons):
    """The independent expectation: the index of the nearest grid point of each
    target, computed with ``nearest_point_haversine`` on the grid's own points.
    """
    indices, _ = nearest_point_haversine((TARGET_LATS, TARGET_LONS), (grid_lats, grid_lons))
    return np.asarray(indices, dtype=int)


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


# The expectations for the global grids: the message values are 1..n, so the
# value at an index is index + 1.
LATLONS_10 = _global_ll_latlons(10)
LATLONS_30 = _global_ll_latlons(30)
INDICES_10 = _haversine_indices(*LATLONS_10)
INDICES_30 = _haversine_indices(*LATLONS_30)
EXPECTED_10 = np.arange(1, N_10 + 1, dtype=float)[INDICES_10]
EXPECTED_30 = np.arange(1, N_30 + 1, dtype=float)[INDICES_30]


@pytest.mark.skipif(NO_EKD, reason="No earthkit-data available")
class TestFieldList:
    """nearest_values / nearest on earthkit-data FieldLists, Fields and GRIB messages."""

    def test_fieldlist_same_grid_is_a_list_of_arrays(self, fieldlist):
        result = nearest_values(fieldlist, (TARGET_LATS, TARGET_LONS))

        assert isinstance(result, list)
        assert len(result) == len(fieldlist) == 2
        for field, values in zip(fieldlist, result):
            assert isinstance(values, np.ndarray)
            assert values.shape == (len(TARGET_LATS),)
            # the expectation combines the independent haversine indices with the
            # values as earthkit-data reads the field itself
            np.testing.assert_array_equal(values, field.to_numpy(flatten=True)[INDICES_10])
            np.testing.assert_array_equal(values, EXPECTED_10)

    def test_fieldlist_mixed_grids_uses_each_fields_own_grid(self, mixed_fieldlist):
        result = nearest_values(mixed_fieldlist, (TARGET_LATS, TARGET_LONS))

        assert isinstance(result, list) and len(result) == 2
        np.testing.assert_array_equal(result[0], EXPECTED_10)
        np.testing.assert_array_equal(result[1], EXPECTED_30)
        # the two grids give genuinely different answers: the entries could not
        # have come from one and the same search
        assert not np.array_equal(EXPECTED_10, EXPECTED_30)

    def test_field_is_a_single_ndarray(self, fieldlist):
        result = nearest_values(fieldlist[0], (TARGET_LATS, TARGET_LONS))

        assert isinstance(result, np.ndarray)
        np.testing.assert_array_equal(result, EXPECTED_10)

    def test_grib_bytes(self, message):
        result = nearest_values(message, (TARGET_LATS, TARGET_LONS))

        assert isinstance(result, np.ndarray)
        np.testing.assert_array_equal(result, EXPECTED_10)

    def test_grib_bytesio(self, message):
        from io import BytesIO

        result = nearest_values(BytesIO(message), (TARGET_LATS, TARGET_LONS))

        assert isinstance(result, np.ndarray)
        np.testing.assert_array_equal(result, EXPECTED_10)

    def test_other_grib_message_uses_its_own_grid(self, other_message):
        result = nearest_values(other_message, (TARGET_LATS, TARGET_LONS))

        np.testing.assert_array_equal(result, EXPECTED_30)

    def test_target_across_the_meridian(self, message):
        # the third target is at longitude 359: its nearest point of the 10-degree
        # grid (columns 0..350) wraps around to column 0, not to the last column
        assert LATLONS_10[1][INDICES_10[-1]] == 0.0
        assert LATLONS_10[0][INDICES_10[-1]] == 0.0

        result = nearest_values(message, (TARGET_LATS, TARGET_LONS))
        # the values are 1..n, so the point at index 324 holds 325
        assert result[-1] == EXPECTED_10[-1] == 325.0

    def test_nearest_on_a_field_returns_the_haversine_indices(self, fieldlist):
        result = nearest(fieldlist[0], (TARGET_LATS, TARGET_LONS))

        assert isinstance(result, np.ndarray)
        np.testing.assert_array_equal(result, INDICES_10)

    def test_nearest_on_a_fieldlist_with_one_grid(self, fieldlist):
        result = nearest(fieldlist, (TARGET_LATS, TARGET_LONS))

        np.testing.assert_array_equal(result, INDICES_10)

    def test_nearest_on_mixed_fieldlist_raises(self, mixed_fieldlist):
        # nearest searches a single grid for the whole data; a ragged FieldList has none
        with pytest.raises(ValueError, match="not on a single grid"):
            nearest(mixed_fieldlist, (TARGET_LATS, TARGET_LONS))


class TestXarray:
    """nearest_values / nearest on xarray DataArrays and Datasets.

    The data is built in fixtures that call ``pytest.importorskip("xarray")``, so
    these tests skip without xarray while the earthkit-data ones still run.
    """

    @pytest.fixture
    def small_field(self):
        xr = pytest.importorskip("xarray")
        return xr.DataArray(VALUES, dims=("lat", "lon"), coords={"lat": LAT, "lon": LON}, name="a")

    @pytest.fixture
    def timed_field(self):
        xr = pytest.importorskip("xarray")
        # the synthetic field with a time dimension, stored as (time, lon, lat)
        data = (
            10000 * np.arange(2)[:, None, None] + np.arange(NLON)[None, :, None] + 100 * np.arange(NLAT)[None, None, :]
        )
        return xr.DataArray(
            data.astype(np.float64),
            dims=("time", "lon", "lat"),
            coords={"time": np.array([1.0, 2.0]), "lat": LAT, "lon": LON},
            name="a",
        )

    @pytest.fixture
    def dataset(self):
        xr = pytest.importorskip("xarray")
        return xr.Dataset(
            {
                "a": xr.Variable(("lat", "lon"), VALUES),
                "b": xr.Variable(("lat", "lon"), 2 * VALUES),
            },
            coords={"lat": LAT, "lon": LON},
        )

    @pytest.fixture
    def dataset_two_grids(self):
        xr = pytest.importorskip("xarray")
        return xr.Dataset(
            {
                "a": xr.Variable(("lat", "lon"), VALUES),
                "b": xr.Variable(("latitude", "longitude"), VALUES_B),
            },
            coords={"lat": LAT, "lon": LON, "latitude": LAT_B, "longitude": LON_B},
        )

    @pytest.fixture
    def mystery_field(self):
        xr = pytest.importorskip("xarray")
        # the synthetic field on dimensions the guesser does not know, without coordinates
        return xr.DataArray(VALUES, dims=("row", "col"), name="a")

    @pytest.fixture
    def unguessable_field(self):
        xr = pytest.importorskip("xarray")
        # its 2-D lat and 1-D lon coordinates are recognised as grid coordinates, but
        # their dimensions do not agree, so guessing the grid from them raises
        return xr.DataArray(
            VALUES,
            dims=("row", "col"),
            coords={"lat": (("row", "col"), VALUES), "lon": ("col", LON)},
            name="a",
        )

    @pytest.fixture
    def mystery_dataset(self):
        xr = pytest.importorskip("xarray")
        # the synthetic field and its double, on dimensions the guesser does not know
        data_vars = {
            "a": xr.Variable(("row", "col"), VALUES),
            "b": xr.Variable(("row", "col"), 2 * VALUES),
        }
        return xr.Dataset(data_vars)

    @pytest.fixture
    def mystery_partial_dataset(self):
        xr = pytest.importorskip("xarray")
        # a Dataset with a variable that is not defined on the whole grid
        data_vars = {
            "a": xr.Variable(("row", "col"), VALUES),
            "counts": xr.Variable(("row",), np.arange(NLAT, dtype=np.float64) + 1000.0),
        }
        return xr.Dataset(data_vars)

    @pytest.fixture
    def mystery_timed_field(self):
        xr = pytest.importorskip("xarray")
        # the synthetic field with a time dimension, stored as (time, row, col)
        data = 10000 * np.arange(2)[:, None, None] + VALUES[None, :, :]
        return xr.DataArray(data, dims=("time", "row", "col"), coords={"time": np.array([1.0, 2.0])}, name="a")

    @pytest.fixture
    def flat_field(self):
        xr = pytest.importorskip("xarray")
        # the small grid as it is already flattened, in its (lat, lon) point order
        return xr.DataArray(FLAT, dims=("station",), name="a")

    # the small grid searched independently: (50, 10) is a grid point, (-35, 140)
    # picks the far corner (30, 30) and (0.5, 359) wraps around to (30, 0)
    INDICES_SMALL = _haversine_indices(SMALL_LATS, SMALL_LONS)
    EXPECTED_SMALL = FLAT[INDICES_SMALL]
    INDICES_B = _haversine_indices(LATS_B, LONS_B)
    # the same points searched on the grid that lays them out in (lon, lat) order
    INDICES_LON_LAT = _haversine_indices(LON_LAT_LATS, LON_LAT_LONS)

    def test_data_array_is_a_single_ndarray(self, small_field):
        result = nearest_values(small_field, (TARGET_LATS, TARGET_LONS))

        assert isinstance(result, np.ndarray)
        np.testing.assert_array_equal(result, self.EXPECTED_SMALL)

    def test_data_array_with_time_dim(self, timed_field):
        result = nearest_values(timed_field, (TARGET_LATS, TARGET_LONS))

        # one entry per target on the last axis, the time dimension kept in front
        assert isinstance(result, np.ndarray)
        assert result.shape == (2, len(TARGET_LATS))
        # the values as stored: 10000 * time_index + the flat value of the point
        values = 10000 * np.arange(2)[:, None] + FLAT[None, :]
        np.testing.assert_array_equal(result, values[:, self.INDICES_SMALL])

    def test_target_across_the_meridian_on_the_small_grid(self):
        # longitude 359 is nearest to the column at 0 degrees, not to 30 degrees
        assert SMALL_LONS[self.INDICES_SMALL[-1]] == 0.0
        assert SMALL_LATS[self.INDICES_SMALL[-1]] == 30.0

    def test_nearest_on_a_data_array(self, small_field):
        result = nearest(small_field, (TARGET_LATS, TARGET_LONS))

        np.testing.assert_array_equal(result, self.INDICES_SMALL)

    def test_dataset_is_a_dict_of_arrays(self, dataset):
        result = nearest_values(dataset, (TARGET_LATS, TARGET_LONS))

        assert isinstance(result, dict)
        assert list(result) == ["a", "b"]
        np.testing.assert_array_equal(result["a"], self.EXPECTED_SMALL)
        np.testing.assert_array_equal(result["b"], (2 * FLAT)[self.INDICES_SMALL])

    def test_dataset_two_grids_each_variable_uses_its_own_grid(self, dataset_two_grids):
        result = nearest_values(dataset_two_grids, (TARGET_LATS, TARGET_LONS))

        assert isinstance(result, dict)
        assert sorted(result) == ["a", "b"]
        np.testing.assert_array_equal(result["a"], self.EXPECTED_SMALL)
        np.testing.assert_array_equal(result["b"], VALUES_B.reshape(10)[self.INDICES_B])
        assert not np.array_equal(self.INDICES_SMALL, self.INDICES_B)

    def test_nearest_on_two_grid_dataset_raises(self, dataset_two_grids):
        # nearest searches a single grid for the whole data; the variables have two
        with pytest.raises(ValueError, match="not on a single grid"):
            nearest(dataset_two_grids, (TARGET_LATS, TARGET_LONS))

    # --- in_dims: the geographical dimensions named by the user -------------------------
    #
    # The expected values are read off the small grid by hand: value = 100 * lat_index +
    # lon_index on the latitudes (50, 40, 30) and longitudes (0, 10, 20, 30), so the
    # nearest point of (50, 10) holds 1, that of (-35, 140) is the far corner (30, 30)
    # with 203, and (0.5, 359) wraps around to (30, 0) with 200.

    def test_in_dims_on_dimensions_the_guesser_does_not_know(self, mystery_field):
        # no coordinate and no dimension name the grid: without in_dims there is no
        # geographical variable to search, even with a grid given
        with pytest.raises(ValueError, match="in_grid"):
            nearest_values(mystery_field, (TARGET_LATS, TARGET_LONS))
        with pytest.raises(ValueError, match="in_grid"):
            nearest_values(mystery_field, (TARGET_LATS, TARGET_LONS), in_grid=GRID_SPEC)

        result = nearest_values(mystery_field, (TARGET_LATS, TARGET_LONS), in_grid=GRID_SPEC, in_dims=["row", "col"])

        assert isinstance(result, np.ndarray)
        np.testing.assert_array_equal(result, [1.0, 203.0, 200.0])
        np.testing.assert_array_equal(result, self.EXPECTED_SMALL)

    def test_in_dims_without_a_grid_asks_for_one(self, mystery_field):
        # the dimensions are known but no grid can be detected to lay their points on
        with pytest.raises(ValueError, match="in_grid"):
            nearest_values(mystery_field, (TARGET_LATS, TARGET_LONS), in_dims=["row", "col"])

    def test_in_dims_survives_coordinates_that_cannot_be_guessed(self, unguessable_field):
        # coordinates the guesser raises on defeat the search without in_dims
        with pytest.raises(ValueError, match="Cannot establish grid"):
            nearest_values(unguessable_field, (TARGET_LATS, TARGET_LONS))

        # with in_dims nothing is guessed at all: the grid is the in_grid and the values
        # are flattened in the order of the dimensions, here a tuple of names
        result = nearest_values(
            unguessable_field, (TARGET_LATS, TARGET_LONS), in_grid=UNSTRUCTURED, in_dims=("row", "col")
        )

        np.testing.assert_array_equal(result, [1.0, 203.0, 200.0])

    def test_in_dims_on_a_dataset_is_a_dict(self, mystery_dataset):
        result = nearest_values(
            mystery_dataset, (TARGET_LATS, TARGET_LONS), in_grid=UNSTRUCTURED, in_dims=["row", "col"]
        )

        assert isinstance(result, dict)
        assert list(result) == ["a", "b"]
        np.testing.assert_array_equal(result["a"], [1.0, 203.0, 200.0])
        # the second variable holds twice the values, so twice the answers
        np.testing.assert_array_equal(result["b"], [2.0, 406.0, 400.0])

    def test_in_dims_skips_a_variable_without_those_dimensions(self, mystery_partial_dataset):
        # "counts" is not defined on the whole grid: it is left out, not an error
        result = nearest_values(
            mystery_partial_dataset, (TARGET_LATS, TARGET_LONS), in_grid=GRID_SPEC, in_dims=["row", "col"]
        )

        assert list(result) == ["a"]
        np.testing.assert_array_equal(result["a"], [1.0, 203.0, 200.0])

    def test_in_dims_in_another_order_than_the_detected_one(self, small_field):
        # the dimensions the guesser does find, given back the other way round, on a
        # grid whose points are in that same (lon, lat) order
        result = nearest_values(
            small_field, (TARGET_LATS, TARGET_LONS), in_grid=UNSTRUCTURED_LON_LAT, in_dims=["lon", "lat"]
        )

        # the same physical points as in the detected order, searched in this one
        np.testing.assert_array_equal(result, FLAT_LON_LAT[self.INDICES_LON_LAT])
        np.testing.assert_array_equal(result, [1.0, 203.0, 200.0])
        # mixing up the two orders gives genuinely different answers, so the result
        # cannot have come from the flattening order being ignored (the (lat, lon)
        # values on this grid's points) ...
        assert not np.array_equal(result, FLAT[self.INDICES_LON_LAT])
        # ... nor from its grid being ignored (these values on the detected points)
        assert not np.array_equal(result, FLAT_LON_LAT[self.INDICES_SMALL])

    def test_in_dims_with_a_leading_dimension(self, mystery_timed_field):
        result = nearest_values(
            mystery_timed_field, (TARGET_LATS, TARGET_LONS), in_grid=UNSTRUCTURED, in_dims=["row", "col"]
        )

        # one entry per target on the last axis, the time dimension kept in front
        assert result.shape == (2, len(TARGET_LATS))
        # the values as stored: 10000 * time_index + the value of the point
        values = 10000 * np.arange(2)[:, None] + FLAT[None, :]
        np.testing.assert_array_equal(result, values[:, self.INDICES_SMALL])

    def test_in_dims_as_a_single_name(self, flat_field):
        # a single dimension name, for data that is already flattened on the grid
        result = nearest_values(flat_field, (TARGET_LATS, TARGET_LONS), in_grid=UNSTRUCTURED, in_dims="station")

        np.testing.assert_array_equal(result, [1.0, 203.0, 200.0])
