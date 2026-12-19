# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Tests for :func:`earthkit.geo.grids.grid_spec` and :func:`earthkit.geo.grids.grid_object`.

The xarray tests build their data in memory; the earthkit-data tests are
skipped without it (``NO_EKD``) and marked ``download`` because they read GRIB
files from the test-data server (cached in ``tests/data/grib``). The two
netCDF samples of a geostationary scan are marked ``download`` for the same
reason (cached in ``tests/data/xr``), and read with plain xarray. The specs
eckit cannot build are produced by monkeypatching the per-item extractor, as
no test file answers one, and the fields which store no increments, or none it
declares given, are fake ones, as no test file holds every way a message can
answer nothing. The messages of :class:`TestEncodedSamples` and
:class:`TestReducedLlSamples` are the only GRIB ones which are no files at all:
ecCodes makes them in memory out of its own samples, so they are neither on the
server nor in this repository.
:class:`TestGribMessages` hands those files in as the bytes they are, or as a
``BytesIO`` of them, which is the input a field cannot be without the reader
that makes one: its tests therefore need earthkit-data as much as the files of
:class:`TestFields` do, and only the buffer which is no message at all is had
for free.
"""

from __future__ import annotations

import io
import math
import sys

import numpy as np
import pytest
import xarray as xr

import earthkit.geo.grids._from_data as from_data
from earthkit.geo.grids import grid_object, grid_spec
from earthkit.geo.utils.testing import NO_EKD, get_test_data

try:
    import eccodes
except ImportError:
    eccodes = None


def _ll_dataset(name="temperature", spacing=10.0):
    """A Dataset holding one variable on a regular global lat/lon grid."""
    lat = np.arange(-90.0, 91.0, spacing)
    lon = np.arange(0.0, 360.0, spacing)
    dims = ("latitude", "longitude") if name == "temperature" else (f"lat_{name}", f"lon_{name}")
    coords = {
        dims[0]: (dims[0], lat, {"standard_name": "latitude", "units": "degrees_north"}),
        dims[1]: (dims[1], lon, {"standard_name": "longitude", "units": "degrees_east"}),
    }
    return xr.Dataset({name: (dims, np.zeros((len(lat), len(lon))))}, coords=coords)


class TestSyntheticXarray:
    """grid_spec and grid_object on in-memory xarray objects, no network."""

    def test_dataset(self):
        ds = _ll_dataset()
        spec = grid_spec(ds)
        assert spec["grid"] == [10.0, 10.0]
        assert spec["area"] == [90.0, 0.0, -90.0, 350.0]

        grid = grid_object(ds)
        assert grid.type == "regular_ll"
        assert grid.shape == (19, 36)

    def test_dataarray_named(self):
        ds = _ll_dataset()
        assert grid_spec(ds["temperature"]) == grid_spec(ds)
        assert grid_object(ds["temperature"]).uid == grid_object(ds).uid

    def test_dataarray_unnamed(self):
        da = xr.DataArray(
            np.zeros((19, 36)),
            dims=("latitude", "longitude"),
            coords={"latitude": np.arange(-90.0, 91.0, 10.0), "longitude": np.arange(0.0, 360.0, 10.0)},
        )
        spec = grid_spec(da)
        assert spec["grid"] == [10.0, 10.0]

    def test_two_variables_on_one_grid(self):
        ds = _ll_dataset()
        ds["specific_humidity"] = ds["temperature"]
        # one grid, reported once, whatever the number of variables on it
        assert grid_spec(ds) == grid_spec(ds["temperature"])

    def test_grid_mapping_variable(self):
        """A CF grid mapping held as a variable of the dataset locates the points."""
        rlat = np.arange(-2.0, 3.0, 1.0)
        rlon = np.arange(0.0, 10.0, 2.0)
        ds = xr.Dataset(
            {"temp": (("rlat", "rlon"), np.zeros((5, 5)))},
            coords={
                "rlat": ("rlat", rlat, {"standard_name": "grid_latitude", "units": "degree"}),
                "rlon": ("rlon", rlon, {"standard_name": "grid_longitude", "units": "degree"}),
            },
        )
        ds["crs"] = xr.DataArray(
            0,
            attrs={
                "grid_mapping_name": "rotated_latitude_longitude",
                "grid_north_pole_latitude": 40.0,
                "grid_north_pole_longitude": -30.0,
            },
        )
        ds["temp"].attrs["grid_mapping"] = "crs"

        spec = grid_spec(ds)
        # the points of the rotated frame, computed through the mapping: the
        # first one sits at (48 N, 150 E), not at (rlat, rlon) = (-2, 0)
        assert set(spec) == {"latitudes", "longitudes"}
        assert spec["latitudes"][0] == pytest.approx(48.0, abs=0.01)
        assert spec["longitudes"][0] == pytest.approx(150.0, abs=0.01)
        assert len(spec["latitudes"]) == 25

        grid = grid_object(ds)
        assert grid.type == "unstructured_ll"
        assert grid.shape == (25,)

    def test_mixed_grids_raise(self):
        ds = _ll_dataset()
        other = _ll_dataset(name="sea_surface", spacing=20.0)
        ds = xr.merge([ds, other])

        with pytest.raises(ValueError, match="not on a single grid") as excinfo:
            grid_spec(ds)
        message = str(excinfo.value)
        assert "variable 'temperature'" in message
        assert "variable 'sea_surface'" in message
        assert '"grid": [10.0, 10.0]' in message
        assert '"grid": [20.0, 20.0]' in message

        with pytest.raises(ValueError, match="not on a single grid"):
            grid_object(ds)

    def test_use_first_mixed_grids(self):
        ds = xr.merge([_ll_dataset(), _ll_dataset(name="sea_surface", spacing=20.0)])
        assert grid_spec(ds, use_first=True) == grid_spec(ds["temperature"])
        assert grid_object(ds, use_first=True).type == "regular_ll"

    def test_use_first_does_not_inspect_later_variables(self, monkeypatch):
        ds = xr.merge([_ll_dataset(), _ll_dataset(name="sea_surface", spacing=20.0)])
        expected = grid_spec(_ll_dataset())

        calls = []
        real = from_data._variable_grid_spec

        def spy(dataset, name):
            calls.append(name)
            if name == "sea_surface":
                raise RuntimeError("inspection of the later variable")
            return real(dataset, name)

        monkeypatch.setattr(from_data, "_variable_grid_spec", spy)

        assert grid_spec(ds, use_first=True) == expected
        assert calls == ["temperature"]

        with pytest.raises(RuntimeError, match="later variable"):
            grid_spec(ds)

    def test_use_first_ignores_a_later_variable_naming_the_first(self):
        """A later variable which calls the first one its auxiliary does not hide it.

        The loader skips every variable another declares auxiliary (see
        :func:`earthkit.geo.grids.xarray.loader.auxiliary_names`), which it can
        only know by reading the attributes of all of them. Done that way before
        the first variable is answered for, a declaration in a *later* one takes
        the first out of the run, and ``use_first`` answers another grid than the
        data's own. Read per variable, as here, it can say nothing about a
        variable which does not refer to it.
        """
        ds = xr.merge([_ll_dataset(), _ll_dataset(name="sea_surface", spacing=20.0)])
        # the temperature of the first grid, read as the auxiliary coordinate
        # of a proxy: it describes that data, it is no data of its own to the loader
        ds["proxy"] = xr.DataArray(np.zeros(3), dims="level", coords={"level": [0, 1, 2]})
        ds["proxy"].attrs["coordinates"] = "temperature"

        assert grid_spec(ds, use_first=True) == grid_spec(_ll_dataset())

        # the whole run still reports both grids, and the proxy no grid of its own
        with pytest.raises(ValueError, match="not on a single grid") as excinfo:
            grid_spec(ds)
        message = str(excinfo.value)
        assert "variable 'temperature'" in message
        assert "variable 'sea_surface'" in message
        assert "variable 'proxy'" not in message

    def test_use_first_never_reads_a_later_variable(self, monkeypatch):
        """The references of a later variable are not even asked for.

        The dataset is built so that reading the rest of it could change the
        answer: the later variable refers to a grid mapping the dataset does not
        hold, which is reported missing where it is read, and the reference
        discovery of the first one is made to raise on it.
        """
        ds = xr.merge([_ll_dataset(), _ll_dataset(name="sea_surface", spacing=20.0)])
        ds["sea_surface"].attrs["grid_mapping"] = "no_such_grid_mapping"
        expected = grid_spec(_ll_dataset())

        seen = []
        real = from_data._references

        def spy(variable, *args):
            seen.append(variable.name)
            if variable.name == "sea_surface":
                raise RuntimeError("the references of the later variable")
            return real(variable, *args)

        monkeypatch.setattr(from_data, "_references", spy)

        assert grid_spec(ds, use_first=True) == expected
        # nothing of the rest of the dataset was consulted: only the variable
        # answered for, and the coordinates it is selected with
        assert set(seen) <= {"temperature", "latitude", "longitude"}

        # without use_first the run is complete, and this later variable is read
        with pytest.raises(RuntimeError, match="later variable"):
            grid_spec(ds)
        assert "sea_surface" in seen

    def test_conventional_latlon_data_variables(self):
        """A latitude and longitude held as data variables locate the data, and are no data of their own.

        ``patch_latlon`` turns such a pair into the coordinates of a dataset
        (see :func:`earthkit.geo.grids.xarray.patch.patch_latlon`), which the
        per-variable selection has to keep for it to work on it at all. The two
        of them index one axis each, so neither describes a grid of its own:
        the data they locate is the one reported.
        """
        lat = np.array([-90.0, 0.0, 90.0])
        lon = np.array([0.0, 90.0, 180.0, 270.0])
        attrs = {"standard_name": "latitude", "units": "degrees_north"}
        attrs_lon = {"standard_name": "longitude", "units": "degrees_east"}

        ds = xr.Dataset({
            "latitude": ("y", lat, attrs),
            "sea_surface_temperature": (("y", "x"), np.zeros((3, 4))),
            "longitude": ("x", lon, attrs_lon),
        })
        # the same data with the two held the way CF means them, as coordinates
        reference = xr.Dataset(
            {"sea_surface_temperature": (("y", "x"), np.zeros((3, 4)))},
            coords={"latitude": ("y", lat, attrs), "longitude": ("x", lon, attrs_lon)},
        )

        assert grid_spec(ds) == grid_spec(reference)
        assert grid_object(ds).shape == (3, 4)

        # the latitude comes first among the data variables, and describes no
        # grid of its own: use_first goes on to the data it locates
        assert grid_spec(ds, use_first=True) == grid_spec(ds)

        from earthkit.geo.grids.xarray import loader

        assert [v.variable.name for v in loader.variables(ds)] == ["sea_surface_temperature"]

    def test_empty_dataset(self):
        with pytest.raises(ValueError, match="no data variable"):
            grid_spec(xr.Dataset())
        with pytest.raises(ValueError, match="no data variable"):
            grid_object(xr.Dataset())

    def test_dataset_without_geographic_variable(self):
        ds = xr.Dataset({"proxy": ("time", [1.0, 2.0, 3.0])}, coords={"time": [0, 1, 2]})
        with pytest.raises(ValueError, match="no data variable"):
            grid_spec(ds)
        with pytest.raises(ValueError, match="no data variable"):
            grid_object(ds)

    @pytest.mark.parametrize(
        "data",
        [
            None,
            42,
            "tests/data/grib/regular_ll.grib1",
            np.zeros((2, 2)),
            {},
            [1, 2],
            # a GRIB message is bytes or a BytesIO, nothing else which holds the
            # same bytes: the two buffers below are no message to read, and are
            # refused as any other unsupported type is, without being converted
            bytearray(b"GRIB"),
            memoryview(b"GRIB"),
        ],
    )
    def test_unsupported_types(self, data):
        for function in (grid_spec, grid_object):
            with pytest.raises(TypeError, match="Cannot determine a grid") as excinfo:
                function(data)
            message = str(excinfo.value)
            assert "earthkit-data Field or FieldList" in message
            assert "bytes or io.BytesIO" in message
            assert "xarray Dataset or DataArray" in message


# the points of a mesh no grid describes: an irregular 3 x 3 field of latitudes
# and longitudes, which answers no regular spec and is therefore listed as the
# unstructured spec of the points themselves
_MESH_LAT = np.array([[10.0, 20.0, 30.5], [11.0, 21.0, 31.5], [12.0, 22.0, 32.5]])
_MESH_LON = np.array([[0.0, 1.0, 2.5], [3.0, 4.0, 5.5], [6.0, 7.0, 8.5]])


def _mesh_dataset(name="temperature", lat=None, lon=None):
    """A Dataset of scattered points: an irregular mesh of 2D latitudes and longitudes.

    No grid fits these 9 points, so the variable is described by the fallback alone:
    the unstructured spec listing its coordinates, one beside each value of the data.
    That list is the one way a coordinate which is no number gets into a gridspec, which
    is what the tests below put in it.
    """
    lat = _MESH_LAT.copy() if lat is None else lat
    lon = _MESH_LON.copy() if lon is None else lon
    return xr.Dataset(
        {name: (("y", "x"), np.ones(lat.shape))},
        coords={
            "lat": (("y", "x"), lat, {"standard_name": "latitude", "units": "degrees_north"}),
            "lon": (("y", "x"), lon, {"standard_name": "longitude", "units": "degrees_east"}),
        },
    )


def _missing_lon_dataset(name="scattered"):
    """A scattered variable whose longitude at one point is a NaN, and nothing else."""
    lon = _MESH_LON.copy()
    lon[0, 1] = np.nan
    return _mesh_dataset(name=name, lon=lon)


class TestNonFiniteFallbackPoints:
    """grid_spec refusing an unstructured fallback whose points are nowhere.

    A variable with no gridspec is listed as its own points, which is a spec only as
    long as every one of them is a coordinate: a NaN or an infinity beside a value of
    the data is a point which is nowhere, and eckit builds a grid of the list without
    a word about it. The count of points which are missing is what the error names, so
    these cases are held on meshes which miss exactly that many of them; the files the
    case came from are tested on the server copies of them, in
    :class:`TestGeostationaryFallback`.
    """

    def test_finite_points_keep_their_spec(self):
        """The control: a scattered mesh of points which are all coordinates is no error."""
        ds = _mesh_dataset()
        spec = grid_spec(ds)
        assert sorted(spec) == ["latitudes", "longitudes"]
        assert len(spec["latitudes"]) == 9
        assert grid_object(ds).type == "unstructured_ll"

    def test_nan_latitude_and_longitude_raise(self):
        """(a) Neither coordinate at one point, and no latitude at another: two points."""
        lat = _MESH_LAT.copy()
        lon = _MESH_LON.copy()
        lat[0, 0] = np.nan
        lon[0, 0] = np.nan
        lat[2, 2] = np.nan

        ds = _mesh_dataset(lat=lat, lon=lon)
        with pytest.raises(ValueError, match="non-finite") as excinfo:
            grid_spec(ds)
        message = str(excinfo.value)
        assert "variable 'temperature'" in message
        assert "2 of its 9 points" in message
        # these are no projection but a mesh with a coordinate missing, and the
        # message has to leave the off-disk points of one as an example of a cause
        assert "for example" in message

        with pytest.raises(ValueError, match="non-finite"):
            grid_object(ds)

    def test_infinite_value_raises(self):
        """(b) An infinity is as much no coordinate as a NaN, and a point is counted once."""
        lat = _MESH_LAT.copy()
        lon = _MESH_LON.copy()
        lat[0, 1] = -np.inf
        lon[1, 2] = np.inf
        lat[1, 2] = np.inf

        ds = _mesh_dataset(lat=lat, lon=lon)
        with pytest.raises(ValueError, match="non-finite") as excinfo:
            grid_spec(ds)
        # the point whose two coordinates are both infinite is one of them, not two
        assert "2 of its 9 points" in str(excinfo.value)

    def test_missing_longitude_raises(self):
        """(c) A latitude which is a number excuses no longitude which is not."""
        lon = _MESH_LON.copy()
        lon[0, 1] = np.nan
        lon[2, 0] = np.inf

        ds = _mesh_dataset(lon=lon)
        with pytest.raises(ValueError, match="non-finite") as excinfo:
            grid_spec(ds)
        message = str(excinfo.value)
        assert "variable 'temperature'" in message
        assert "2 of its 9 points" in message

    def test_infinity_is_refused_where_it_is_answered(self):
        """The guard itself, on points which hold the infinity rather than the NaN it becomes.

        A grid cleans its points before answering them (see
        :func:`earthkit.geo.grids.xarray.grid._clean_latlons`): the infinity of a
        coordinate reaches the guard as a NaN. A list which never went through
        that cleaning holds it as it is, and is refused the same way.
        """
        lat = np.array([0.0, np.inf, 2.0, -np.inf])
        lon = np.array([0.0, 1.0, np.nan, 3.0])

        with pytest.raises(ValueError, match="non-finite") as excinfo:
            from_data._check_finite_points("scattered", lat, lon)
        # one point with no latitude, one with no longitude, one with neither
        assert "3 of its 4 points" in str(excinfo.value)

        # nothing to count in: no numbers, and two lists which hold no point each,
        # are left as they were
        from_data._check_finite_points("temperature", np.array([0.0, 1.0]), np.array([-180.0, 180.0]))
        from_data._check_finite_points("temperature", np.array(["a", "b"]), np.array(["c", "d"]))
        from_data._check_finite_points("temperature", np.array([0.0, np.nan]), np.array([1.0]))

    def test_use_first_leaves_a_later_variable_unread(self):
        """A variable past the one answered for is never read, its points included."""
        ds = xr.merge([_ll_dataset(), _missing_lon_dataset()])
        assert [str(name) for name in ds.data_vars] == ["temperature", "scattered"]

        assert grid_spec(ds, use_first=True) == grid_spec(_ll_dataset())
        assert grid_object(ds, use_first=True).type == "regular_ll"

        # the whole run does come across the missing point, and refuses the data
        with pytest.raises(ValueError, match="non-finite") as excinfo:
            grid_spec(ds)
        assert "variable 'scattered'" in str(excinfo.value)

    def test_use_first_raises_when_the_first_variable_is_refused(self):
        """The first variable is the one refused: use_first answers the same error."""
        ds = xr.merge([_missing_lon_dataset(), _ll_dataset(name="sea_surface", spacing=20.0)])
        assert [str(name) for name in ds.data_vars] == ["scattered", "sea_surface"]

        for use_first in (False, True):
            with pytest.raises(ValueError, match="non-finite") as excinfo:
                grid_spec(ds, use_first=use_first)
            assert "variable 'scattered'" in str(excinfo.value)


@pytest.mark.download
class TestGeostationaryFallback:
    """grid_spec refusing the two geostationary samples whose off-disc points are NaN.

    Both files scan an 11 x 11 square of plane angles wider than the disc their
    perspective point height sees. No regular_xy spec matches the points of such a
    scan -- that fallback is what ``tests/xarray_grid/test_cf_grid_mappings.py``
    asserts -- and the unstructured list of them holds the off-disc points, which are
    nowhere. The counts are the off-disc points of each file's scan.
    """

    # (file, its data variable, points which are nowhere, all points of the scan)
    SAMPLES = [
        pytest.param("gdal_geos_rad.nc", "fakedata", 52, 121, id="radians"),
        pytest.param("gdal_geos_microradian.nc", "fakedata", 30, 121, id="microradians"),
    ]

    @pytest.mark.parametrize("filename,variable,missing,points", SAMPLES)
    def test_off_disc_points_refused(self, filename, variable, missing, points):
        with xr.open_dataset(get_test_data(filename, subfolder="xr")) as ds:
            # the scattered data comes first among the variables, and the grid mapping
            # it names describes no grid of its own: it is the one variable inspected
            assert [str(name) for name in ds.data_vars][0] == variable

            for use_first in (False, True):
                with pytest.raises(ValueError, match="non-finite") as excinfo:
                    grid_spec(ds, use_first=use_first)
                message = str(excinfo.value)
                assert f"variable {variable!r}" in message
                assert f"{missing} of its {points} points" in message

            with pytest.raises(ValueError, match="non-finite"):
                grid_object(ds)


_ABSENT = object()

# the metadata a fake regular lat/lon field answers by default: the increments of
# the 5 degree global grid its spec describes, the flags which say that the message
# stores both of them, and the angle lattice of a GRIB2 message -- the finest there
# is, so that a case excused by no rounding has to be a contradiction
_LL_METADATA = {
    "gridType": "regular_ll",
    "Ni": 72,
    "Nj": 37,
    "angleSubdivisions": 1_000_000,
    "iDirectionIncrementInDegrees": 5.0,
    "jDirectionIncrementInDegrees": 5.0,
    "iDirectionIncrementGiven": 1,
    "jDirectionIncrementGiven": 1,
}


class _FakeGeography:
    """The ``geography`` of a fake field, answering one gridspec."""

    def __init__(self, spec):
        self._spec = spec

    def grid_spec(self):
        return dict(self._spec)


class _FakeField:
    """A field which answers a gridspec and metadata keys out of dicts, with no message behind it.

    Only what :func:`earthkit.geo.grids.grid_spec` reads of a field is here: its
    ``geography.grid_spec()`` and its ``metadata()``. A key the dict does not hold
    is answered the way earthkit-data answers a key which no GRIB field of that
    grid type holds, with a ``KeyError``, and a key holding an exception is
    answered with it: a field whose metadata cannot be read is a case of its own.
    """

    def __init__(self, spec, metadata):
        self.geography = _FakeGeography(spec)
        self._metadata = dict(metadata)

    def metadata(self, key):
        if key not in self._metadata:
            raise KeyError(key)
        value = self._metadata[key]
        if isinstance(value, BaseException):
            raise value
        return value


def _ll_field(spec, **metadata):
    """A fake regular lat/lon field, with its spec and some of its metadata keys replaced.

    A key given as :data:`_ABSENT` is one the message does not hold at all.
    """
    values = dict(_LL_METADATA)
    for key, value in metadata.items():
        if value is _ABSENT:
            values.pop(key, None)
        else:
            values[key] = value
    return _FakeField(spec, values)


class TestFieldIncrements:
    """grid_spec refusing a field whose spec contradicts the increments of its message.

    A fake field answers the spec and the metadata keys, with ``_is_field``
    monkeypatched to take it for a real one: no message is read, and the cases
    which are nothing but the absence of a key -- an increment not given, a
    missing value, an axis of a single point -- are not files worth shipping one
    per case. The file these cases came from is tested on the server copy of it,
    in :class:`TestFields`.
    """

    @staticmethod
    def _spec(monkeypatch, field):
        """The gridspec of a fake field, through the public function."""
        monkeypatch.setattr(from_data, "_is_field", lambda data: isinstance(data, _FakeField))
        return grid_spec(field)

    def test_contradictory_longitude_increment(self, monkeypatch):
        field = _ll_field({"grid": [5, 5]}, iDirectionIncrementInDegrees=2.0)

        with pytest.raises(ValueError, match="contradict") as excinfo:
            self._spec(monkeypatch, field)
        message = str(excinfo.value)
        assert "field[0]" in message
        assert "longitude" in message
        assert "5.0 degrees" in message
        assert "2.0 degrees" in message
        assert "iDirectionIncrementInDegrees" in message
        # the latitude increment agrees: only the axis which does not is named
        assert "jDirectionIncrementInDegrees" not in message

    def test_contradictory_latitude_increment(self, monkeypatch):
        field = _ll_field({"grid": [5, 10]}, jDirectionIncrementInDegrees=2.5)

        with pytest.raises(ValueError, match="contradict") as excinfo:
            self._spec(monkeypatch, field)
        message = str(excinfo.value)
        assert "latitude" in message
        assert "10.0 degrees" in message
        assert "2.5 degrees" in message
        assert "jDirectionIncrementInDegrees" in message
        # the longitude agrees: only the axis which does not is named
        assert "iDirectionIncrementInDegrees" not in message

    def test_increment_outside_the_tolerance(self, monkeypatch):
        """A whole per cent off is a different increment, however well it is encoded."""
        field = _ll_field({"grid": [5, 5]}, iDirectionIncrementInDegrees=5.05)

        with pytest.raises(ValueError, match="contradict"):
            self._spec(monkeypatch, field)

    @pytest.mark.parametrize("stored", [5.0, 5.001, 4.9995])
    def test_matching_increments_pass(self, monkeypatch, stored):
        """One and the same increment, whatever the rounding of the spec's or the message's."""
        field = _ll_field({"grid": [5, 5]}, iDirectionIncrementInDegrees=stored, jDirectionIncrementInDegrees=stored)
        assert self._spec(monkeypatch, field) == {"grid": [5, 5]}

    def test_matching_fine_increment(self, monkeypatch):
        """The tolerance is relative: a fifth of a hundredth of a degree is nothing at 0.02."""
        field = _ll_field(
            {"grid": [0.02, 0.02]},
            iDirectionIncrementInDegrees=0.0200001,
            jDirectionIncrementInDegrees=0.0200001,
        )
        assert self._spec(monkeypatch, field) == {"grid": [0.02, 0.02]}

    def test_rounding_of_a_coarse_angle_lattice(self, monkeypatch):
        """What a GRIB1 message holds of a twelfth of a degree is 83 thousandths."""
        field = _ll_field(
            {"grid": [1 / 12, 1 / 12]},
            iDirectionIncrementInDegrees=0.083,
            jDirectionIncrementInDegrees=0.083,
            angleSubdivisions=1_000,
        )
        assert self._spec(monkeypatch, field) == {"grid": [1 / 12, 1 / 12]}

    @pytest.mark.parametrize("subdivisions", [1_000_000, _ABSENT], ids=["grib2 lattice", "no lattice key"])
    def test_rounding_of_a_fine_angle_lattice(self, monkeypatch, subdivisions):
        """The same 0.083 on a lattice of millionths is a different increment: 1/12 fits it exactly.

        A GRIB2 message recomputes its own last point from the increment, so a
        real one contradicts itself nowhere near this way: what is spelled out
        here is the lattice, not a case off a file.
        """
        field = _ll_field(
            {"grid": [1 / 12, 1 / 12]},
            iDirectionIncrementInDegrees=0.083,
            jDirectionIncrementInDegrees=0.083,
            angleSubdivisions=subdivisions,
        )
        with pytest.raises(ValueError, match="contradict"):
            self._spec(monkeypatch, field)

    def test_no_lattice_is_coarse_enough_to_excuse_a_contradiction(self, monkeypatch):
        """A lattice of whole degrees excuses a thousandth, not a factor of two and a half."""
        field = _ll_field(
            {"grid": [5, 5]},
            iDirectionIncrementInDegrees=2.0,
            jDirectionIncrementInDegrees=2.0,
            angleSubdivisions=1,
        )
        with pytest.raises(ValueError, match="contradict"):
            self._spec(monkeypatch, field)

    @pytest.mark.parametrize(
        "spec,metadata",
        [
            # nothing stored to be contradicted
            pytest.param(
                {"grid": [5, 5]},
                {"iDirectionIncrementInDegrees": _ABSENT, "jDirectionIncrementInDegrees": _ABSENT},
                id="no-increment-keys",
            ),
            pytest.param({"grid": [5, 5]}, {"jDirectionIncrementInDegrees": _ABSENT}, id="one-axis-only"),
            pytest.param({"grid": [5, 5]}, {"iDirectionIncrementInDegrees": float("inf")}, id="missing-value"),
            pytest.param(
                {"grid": [5, 5]},
                {"jDirectionIncrementInDegrees": RuntimeError("no message")},
                id="metadata-raises",
            ),
            # an increment the message declares as not given, by its own flag or
            # by the resolution flags of a message which holds no flag per axis
            pytest.param(
                {"grid": [5, 5]},
                {"iDirectionIncrementInDegrees": 2.0, "iDirectionIncrementGiven": 0},
                id="i-not-given",
            ),
            pytest.param(
                {"grid": [5, 5]},
                {"jDirectionIncrementInDegrees": 2.0, "jDirectionIncrementGiven": 0},
                id="j-not-given",
            ),
            pytest.param(
                {"grid": [5, 5]},
                {
                    "iDirectionIncrementInDegrees": 2.0,
                    "jDirectionIncrementInDegrees": 2.0,
                    "iDirectionIncrementGiven": _ABSENT,
                    "jDirectionIncrementGiven": _ABSENT,
                    "resolutionAndComponentFlags": 0,
                },
                id="resolution-flags-0",
            ),
            # an axis of one point, which the spec gives as 0 whatever the message
            # holds: the convention of ecCodes for a single point grid
            pytest.param(
                {"area": [50, 10, 50, 10], "grid": [0, 0]},
                {"Ni": 1, "Nj": 1, "iDirectionIncrementInDegrees": 10.0, "jDirectionIncrementInDegrees": 10.0},
                id="single-point",
            ),
            pytest.param(
                {"grid": [0, 5]},
                {"Ni": 1, "iDirectionIncrementInDegrees": 10.0},
                id="single-column",
            ),
            # a grid which spells no increments at all
            pytest.param({"grid": "N32"}, {"iDirectionIncrementInDegrees": 2.0}, id="gaussian-truncation"),
            pytest.param({"x": [0, 100, 10]}, {"iDirectionIncrementInDegrees": 2.0}, id="projected-spec"),
        ],
    )
    def test_nothing_to_check(self, monkeypatch, spec, metadata):
        """The spec of a field which contradicts nothing is its own, increments aside."""
        field = _ll_field(spec, **metadata)
        assert self._spec(monkeypatch, field) == spec

    def test_single_point_axis_does_not_excuse_the_other(self, monkeypatch):
        """The axis of one point is left alone; the axis of 37 of them is not."""
        field = _ll_field(
            {"area": [90, 10, -90, 10], "grid": [0, 5]},
            Ni=1,
            jDirectionIncrementInDegrees=2.0,
        )

        with pytest.raises(ValueError, match="contradict") as excinfo:
            self._spec(monkeypatch, field)
        assert "latitude" in str(excinfo.value)

    def test_field_answering_no_metadata(self, monkeypatch):
        """A field which answers no key at all keeps its spec: nothing contradicts it."""
        field = _FakeField({"grid": [5, 5]}, {})
        assert self._spec(monkeypatch, field) == {"grid": [5, 5]}


# the rows of an octahedral O4 grid, which is at the same time the only spec ecCodes
# answers for a GRIB reduced_ll message: a list of points per latitude and nothing
# naming the grid (the reduced_ll probe notes, section 4)
_REDUCED_PL = [20, 24, 28, 32, 32, 28, 24, 20]

# the rows of the 31-row reduced_ll grid of the same notes (section 5), which are on no
# Gaussian table at all: eckit builds no grid from them, and the failure to build one
# tells nothing of the grid the field is on
_UNBUILDABLE_PL = [8] * 31


class TestFieldGridType:
    """grid_spec refusing a typeless points-per-latitude spec of another grid type.

    The sibling check of :class:`TestFieldIncrements`, on the other way a GRIB
    message can be at odds with its own spec: a list of points per latitude is the
    reduced Gaussian spelling of eckit, so the spec a field answers says nothing
    about which reduced grid it is, and the ``gridType`` of the message is all there
    is to compare the built grid with. A fake field answers the spec of a reduced_ll
    message with a gridType of its own: the rows are Gaussian-valid ones, so eckit
    builds them a reduced Gaussian grid without a word -- with latitudes of 73.8
    where the equally spaced rows of the same pl begin at 90. Rows no Gaussian table
    agrees with are refused the same way: what the spec of a reduced_ll field builds
    is its grid or none of them, and the error says which of the two happened. No
    increments are read of a spec which spells no ``grid``, and a key a fake field
    does not hold is answered the way earthkit-data answers one no message holds.
    """

    @staticmethod
    def _as_field(monkeypatch):
        """Take a fake field for a real one, for the rest of the test."""
        monkeypatch.setattr(from_data, "_is_field", lambda data: isinstance(data, _FakeField))

    @classmethod
    def _spec(cls, monkeypatch, field):
        """The gridspec of a fake field, through the public function."""
        cls._as_field(monkeypatch)
        return grid_spec(field)

    def test_reduced_ll_refused(self, monkeypatch):
        """The pl spec of a field the message calls reduced_ll is refused, not built as a Gaussian grid."""
        field = _FakeField({"pl": _REDUCED_PL}, {"gridType": "reduced_ll"})

        with pytest.raises(ValueError, match="cannot be turned into a grid") as excinfo:
            self._spec(monkeypatch, field)
        message = str(excinfo.value)
        assert "field[0]" in message
        assert "'reduced_ll'" in message
        # what the spec does build, and the spec itself: the two grids name themselves in the error
        assert "'reduced_gg'" in message
        assert '"pl"' in message

    def test_reduced_gg_rows_pass(self, monkeypatch):
        """One and the same spec, declared the grid eckit builds from it, is the grid of the field."""
        field = _FakeField({"pl": _REDUCED_PL}, {"gridType": "reduced_gg"})
        self._as_field(monkeypatch)

        assert grid_spec(field) == {"pl": _REDUCED_PL}
        assert grid_object(field).type == "reduced_gg"

    def test_field_answering_no_grid_type_passes(self, monkeypatch):
        """A field which names no gridType is compared with nothing: its spec stands."""
        field = _FakeField({"pl": _REDUCED_PL}, {})

        assert self._spec(monkeypatch, field) == {"pl": _REDUCED_PL}

    def test_spec_naming_its_grid_builds_nothing(self, monkeypatch):
        """The comparison is made where a spec can mean two grids, and nowhere else."""
        calls = []
        real = from_data._build_grid

        def spy(spec):
            calls.append(spec)
            return real(spec)

        monkeypatch.setattr(from_data, "_build_grid", spy)

        # each of these specs says which grid it is -- a pair of increments is a
        # lat/lon grid, a truncation a reduced Gaussian one, a type the grid of the
        # rows it lists -- so none is built
        assert self._spec(monkeypatch, _FakeField({"grid": [5, 5]}, {"gridType": "regular_ll"})) == {"grid": [5, 5]}
        assert self._spec(monkeypatch, _FakeField({"grid": "N32"}, {"gridType": "reduced_gg"})) == {"grid": "N32"}
        typed = {"type": "reduced_ll", "pl": _REDUCED_PL}
        assert self._spec(monkeypatch, _FakeField(typed, {"gridType": "reduced_ll"})) == typed
        assert calls == []

        # the one spelling which can mean two grids is built, once
        field = _FakeField({"pl": _REDUCED_PL}, {"gridType": "reduced_gg"})
        assert self._spec(monkeypatch, field) == {"pl": _REDUCED_PL}
        assert calls == [{"pl": _REDUCED_PL}]

    def test_spec_with_a_rotation_builds_nothing(self, monkeypatch):
        """Rows with a rotation or a projection on them are compared with no gridType.

        What eckit builds out of such a spec is the unrotated grid of its points:
        the ``reduced_rotated_gg`` of a message would be refused for a name no grid
        of that spec ever answers, and the check is made where a spec can mean more
        than one grid and nowhere else.
        """
        calls = []
        real = from_data._build_grid

        def spy(spec):
            calls.append(spec)
            return real(spec)

        monkeypatch.setattr(from_data, "_build_grid", spy)

        # (the reduced_rotated_gg of a GRIB message, and a projected grid: the type of
        # what eckit builds out of either is the name of its points, not the name of
        # the message, so neither is compared at all)
        rotated = {"pl": _REDUCED_PL, "rotation": [40.0, -30.0]}
        assert self._spec(monkeypatch, _FakeField(rotated, {"gridType": "reduced_rotated_gg"})) == rotated

        projected = {"pl": _REDUCED_PL, "projection": {"type": "proj", "target": {"proj": "laea"}}}
        assert self._spec(monkeypatch, _FakeField(projected, {"gridType": "reduced_ll"})) == projected

        assert calls == []

    def test_reduced_ll_rows_eckit_builds_no_grid_from_are_refused_too(self, monkeypatch):
        """Rows no Gaussian table agrees with are refused with the same message.

        Neither branch of the check is a silent one: no grid was built for the field
        which declares this gridType, and the error says so instead of naming a type
        it did not build.
        """
        field = _FakeField({"pl": _UNBUILDABLE_PL}, {"gridType": "reduced_ll"})
        self._as_field(monkeypatch)

        for function in (grid_spec, grid_object):
            with pytest.raises(ValueError, match="cannot be turned into a grid") as excinfo:
                function(field)
            message = str(excinfo.value)
            assert "field[0]" in message
            assert "'reduced_ll'" in message
            assert '"pl"' in message
            # what the spec did build: nothing, which the error says instead of a type
            assert "no grid at all" in message
            assert "'reduced_gg'" not in message

    def test_rows_of_another_grid_type_keep_their_own_error(self, monkeypatch):
        """Unbuildable rows on a field which names a Gaussian grid are refused by eckit alone.

        The guard has nothing to say about a spec whose gridType eckit cannot be
        asked for: :func:`grid_spec` keeps answering the dict, as it does for every
        spec eckit cannot build, and :func:`grid_object` reports the assertion it is
        refused by -- the clear error it was before anything compared a gridType.
        """
        rows = {"pl": _UNBUILDABLE_PL}
        field = _FakeField(rows, {"gridType": "reduced_gg"})
        self._as_field(monkeypatch)

        assert grid_spec(field) == rows
        with pytest.raises(ValueError, match="eckit cannot build a Grid"):
            grid_object(field)


@pytest.mark.skipif(NO_EKD, reason="No access to earthkit-data")
@pytest.mark.skipif(eccodes is None, reason="No access to ecCodes")
class TestEncodedSamples:
    """grid_spec on GRIB messages made in memory out of the ecCodes samples.

    What a message can say of its own increments is a thing no fake field and no
    file spells out: the 1/12 of a degree a grid means is 0.083 on the thousandths
    a GRIB1 angle is encoded in and 0.083333 on the millionths of a GRIB2 one. The
    samples of :func:`eccodes.codes_grib_new_from_samples` are the shortest way to
    a real message of either encoding -- no file to ship, nothing to download.
    """

    # the samples scan a field north to south, so the first latitude is the northern one
    _CORNERS = dict(north=11.0, west=0.0, south=10.0, east=1.0)

    @staticmethod
    def _field(edition, ni, nj, north, west, south, east, increment):
        """A field of a regular lat/lon message of that shape and increment, filled in memory."""
        import earthkit.data as ekd

        message = eccodes.codes_grib_new_from_samples(f"regular_ll_sfc_grib{edition}")
        try:
            eccodes.codes_set(message, "Ni", ni)
            eccodes.codes_set(message, "Nj", nj)
            # numberOfDataPoints is read only: it follows the values
            eccodes.codes_set_values(message, [0.0] * (ni * nj))
            eccodes.codes_set(message, "latitudeOfFirstGridPointInDegrees", north)
            eccodes.codes_set(message, "longitudeOfFirstGridPointInDegrees", west)
            eccodes.codes_set(message, "latitudeOfLastGridPointInDegrees", south)
            eccodes.codes_set(message, "longitudeOfLastGridPointInDegrees", east)
            eccodes.codes_set(message, "iDirectionIncrementInDegrees", increment)
            eccodes.codes_set(message, "jDirectionIncrementInDegrees", increment)
            raw = eccodes.codes_get_message(message)
        finally:
            eccodes.codes_release(message)
        return ekd.from_source("memory", raw).to_fieldlist()[0]

    def test_grib1_rounds_a_twelfth_of_a_degree_to_a_thousandth(self):
        """Thirteen points of a GRIB1 grid over a degree: 0.083 stored, 0.0833333333333333 in the spec.

        The two are four thousandths apart, which a tolerance of relative error
        takes for a contradiction, and which is nothing but the message unable to
        hold a twelfth -- its angles are thousandths of a degree.
        """
        field = self._field(1, 13, 13, increment=1 / 12, **self._CORNERS)

        assert field.metadata("angleSubdivisions") == 1_000
        stored = field.metadata("iDirectionIncrementInDegrees")
        assert stored == 0.083

        spec = grid_spec(field)
        assert not math.isclose(spec["grid"][0], stored, rel_tol=1e-3)
        assert abs(spec["grid"][0] - stored) <= 2 / 1_000
        assert spec["grid"][1] == pytest.approx(1 / 12, abs=1e-3)

        grid = grid_object(field)
        assert grid.type == "regular_ll"
        assert grid.shape == (13, 13)

    @pytest.mark.parametrize("edition,subdivisions", [(1, 1_000), (2, 1_000_000)], ids=["grib1", "grib2"])
    @pytest.mark.parametrize(
        "points,increment",
        [
            pytest.param(13, 1 / 12, id="twelfth"),
            pytest.param(4, 1 / 3, id="third"),
            pytest.param(11, 0.1, id="tenth"),
        ],
    )
    def test_a_fraction_of_a_degree_is_the_increment_the_span_gives(self, edition, subdivisions, points, increment):
        """A grid of points a fraction of a degree apart is a grid, in either edition."""
        field = self._field(edition, points, points, increment=increment, **self._CORNERS)

        assert field.metadata("angleSubdivisions") == subdivisions
        step = 1.0 / subdivisions
        stored = field.metadata("iDirectionIncrementInDegrees")
        assert abs(stored - increment) <= step

        spec = grid_spec(field)
        assert spec["grid"][0] == pytest.approx(increment, abs=step)
        assert spec["grid"][1] == pytest.approx(increment, abs=step)

        grid = grid_object(field)
        assert grid.type == "regular_ll"
        assert grid.shape == (points, points)

    @pytest.mark.parametrize("edition", [1, 2], ids=["grib1", "grib2"])
    def test_a_coarser_store_than_the_span_contradicts_it(self, edition):
        """The same way of making a message, set to 2 degrees on a grid which spans 5 of them.

        No encoding rounds a 2 away into a 5: this is the contradiction of the
        regular_ll_wrong_increment.grib test file, of either edition, and the fine
        lattice of a GRIB2 message excuses it no more than the coarse one.
        """
        field = self._field(edition, 6, 6, north=35.0, west=0.0, south=10.0, east=25.0, increment=2.0)
        assert field.metadata("iDirectionIncrementInDegrees") == 2.0

        with pytest.raises(ValueError, match="contradict") as excinfo:
            grid_spec(field)
        message = str(excinfo.value)
        assert "5.0 degrees" in message
        assert "2.0 degrees" in message

        with pytest.raises(ValueError, match="contradict"):
            grid_object(field)


@pytest.mark.skipif(NO_EKD, reason="No access to earthkit-data")
@pytest.mark.skipif(eccodes is None, reason="No access to ecCodes")
class TestReducedLlSamples:
    """grid_spec and grid_object on a GRIB message of the reduced_ll gridType.

    The one GRIB grid whose spec says nothing of what it is. ecCodes knows the
    gridType -- it reads the equally spaced latitudes of such a message back, pole to
    pole -- and answers its grid as a list of points per latitude, which is the
    reduced Gaussian spelling of eckit. The spec path used to follow that spelling in
    silence: the grid of such a field came back the reduced Gaussian one of the same
    rows, whose northernmost latitude is 73.8 degrees and not the 90 the field
    carries, or, for row counts no Gaussian table agrees with, the assertion eckit
    refuses them with (the reduced_ll probe notes, sections 4 and 5). Both are refused
    by name now: such a field is on the grid its gridType says, and no reading of its
    rows puts it there -- which the error says too, the grid it built named in one case
    and the lack of one in the other. No sample of the grid exists, so the message is
    the regular lat/lon surface sample with its grid keys replaced, and its values are
    the latitude of their own row.
    """

    @staticmethod
    def _message(pl):
        """The bytes of a GRIB1 reduced_ll message on the equally spaced rows of ``pl``."""
        message = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib1")
        try:
            eccodes.codes_set(message, "gridType", "reduced_ll")
            eccodes.codes_set(message, "Nj", len(pl))
            # north to south, one full circle of longitudes: the only area a reduced
            # grid of these rows is on. The step of that circle is the one of its
            # densest row, the equatorial one: ecCodes reads any other as a span short
            # of the circle, and answers an "area" of its own in the spec
            eccodes.codes_set(message, "latitudeOfFirstGridPointInDegrees", 90)
            eccodes.codes_set(message, "latitudeOfLastGridPointInDegrees", -90)
            eccodes.codes_set(message, "jDirectionIncrementInDegrees", 180.0 / (len(pl) - 1))
            eccodes.codes_set(message, "longitudeOfFirstGridPointInDegrees", 0)
            step = 360.0 / max(pl)
            eccodes.codes_set(message, "longitudeOfLastGridPointInDegrees", 360 - step)
            eccodes.codes_set(message, "iDirectionIncrementInDegrees", step)
            eccodes.codes_set_long_array(message, "pl", pl)
            latitudes = [90.0 - 180.0 * row / (len(pl) - 1) for row in range(len(pl)) for _ in range(pl[row])]
            eccodes.codes_set_double_array(message, "values", latitudes)
            return eccodes.codes_get_message(message)
        finally:
            eccodes.codes_release(message)

    @classmethod
    def _field(cls, pl=_REDUCED_PL):
        """A field of one of those messages."""
        import earthkit.data as ekd

        return ekd.from_source("memory", cls._message(pl)).to_fieldlist()[0]

    @staticmethod
    def _reduced_gg_field():
        """A field of the reduced Gaussian sample message: the pl list the gridType agrees with."""
        import earthkit.data as ekd

        message = eccodes.codes_grib_new_from_samples("reduced_gg_sfc_grib1")
        try:
            raw = eccodes.codes_get_message(message)
        finally:
            eccodes.codes_release(message)
        return ekd.from_source("memory", raw).to_fieldlist()[0]

    def test_the_premise_of_the_message(self):
        """What the message is, and what ecCodes and eckit make of it: the ground of the checks below."""
        field = self._field()

        assert field.metadata("gridType") == "reduced_ll"
        assert field.geography.grid_spec() == {"pl": _REDUCED_PL}
        assert field.metadata("numberOfDataPoints") == sum(_REDUCED_PL)
        # the field's own northern latitude is the pole ...
        assert np.nanmax(field.geography.latlons()[0]) == pytest.approx(90.0)
        # ... and the grid its spec spells, which eckit builds without a word, is not on it
        gaussian = from_data._build_grid({"pl": _REDUCED_PL})
        assert gaussian.type == "reduced_gg"
        assert np.nanmax(gaussian.to_latlons()[0]) == pytest.approx(73.799, abs=1e-3)

    @pytest.mark.parametrize("as_message", [False, True], ids=["field", "message"])
    def test_both_public_functions_refuse_it(self, as_message):
        """Neither hands out the pl dict of a field which is not on the grid that dict spells."""
        data = self._message(_REDUCED_PL) if as_message else self._field()

        for function in (grid_spec, grid_object):
            with pytest.raises(ValueError, match="cannot be turned into a grid") as excinfo:
                function(data)
            message = str(excinfo.value)
            assert "field[0]" in message
            # the two grids the field and its spec mean name one another in the error
            assert "'reduced_ll'" in message
            assert "'reduced_gg'" in message
            assert '"pl"' in message

    @pytest.mark.parametrize("as_message", [False, True], ids=["field", "message"])
    def test_rows_on_no_gaussian_table_are_refused_the_same_way(self, as_message):
        """The 31-row reduced_ll message of the probe notes: its rows build no grid, and are refused all the same.

        Eckit refuses those rows with an assertion of its own, on the counts of a
        Gaussian grid it tried to make of them. What the field is on is still the
        equally spaced grid its gridType names, so both functions say that, and
        :func:`grid_spec` no longer answers a spec of points which are on no grid it
        can name.
        """
        data = self._message(_UNBUILDABLE_PL) if as_message else self._field(_UNBUILDABLE_PL)
        if not as_message:
            # (what the message is: the premise the refusal is made on)
            assert data.metadata("gridType") == "reduced_ll"
            assert data.geography.grid_spec() == {"pl": _UNBUILDABLE_PL}
            assert data.metadata("numberOfDataPoints") == sum(_UNBUILDABLE_PL)

        for function in (grid_spec, grid_object):
            with pytest.raises(ValueError, match="cannot be turned into a grid") as excinfo:
                function(data)
            message = str(excinfo.value)
            assert "field[0]" in message
            assert "'reduced_ll'" in message
            assert "no grid at all" in message
            # the guard's error, not the bare assertion of the build it could not make
            assert "eckit cannot build a Grid" not in message

    def test_a_fieldlist_names_the_field_which_is_on_no_such_grid(self):
        """Of a list of valid fields and one reduced_ll one, the message names the position of the last."""
        import earthkit.data as ekd

        good = self._reduced_gg_field()
        bad = self._field()
        # (the list, the position of its reduced_ll field in it)
        cases = [
            (ekd.FieldList.from_fields([good, bad]), 1),
            (ekd.FieldList.from_fields([bad, good]), 0),
        ]

        for fields, index in cases:
            for function in (grid_spec, grid_object):
                with pytest.raises(ValueError, match="cannot be turned into a grid") as excinfo:
                    function(fields)
                assert f"field[{index}]" in str(excinfo.value)

    def test_use_first_refuses_only_the_field_it_reads(self):
        """The check is one field's: with a good field first, the reduced_ll one is never read."""
        import earthkit.data as ekd

        good = self._reduced_gg_field()
        bad = self._field()

        assert grid_spec(ekd.FieldList.from_fields([good, bad]), use_first=True) == {"grid": "N32"}
        with pytest.raises(ValueError, match="cannot be turned into a grid"):
            grid_spec(ekd.FieldList.from_fields([bad, good]), use_first=True)

    def test_the_valid_reduced_gg_field_is_untouched(self):
        """A Gaussian grid whose rows answer its own truncation keeps spec and grid as they were."""
        field = self._reduced_gg_field()

        assert field.metadata("gridType") == "reduced_gg"
        assert grid_spec(field) == {"grid": "N32"}
        grid = grid_object(field)
        assert grid.type == "reduced_gg"
        assert grid.size() == 6114


# A projected GRIB grid whose type is named after its projection (lambert, mercator,
# polar_stereographic, lambert_azimuthal_equal_area) answers no gridspec on the installed
# stack: ecCodes computes its ``gridSpec`` key through eckit's grid factory, and that
# factory has no builder for those names, so ``metadata("gridSpec")`` raises
# ``CodesInternalError: Problem with calculation of geographic attributes`` (eckit logs
# ``Bad parameter: Factory(grid) has no builder for lambert``), ``geography.grid_spec()``
# answers nothing, and :func:`grid_spec` can only refuse the field. Finding G6 in
# ``.ecmwf-multi-agents/notes/triage-short.md``: identical on eckit 2.5.0.32 and 2.5.1.38,
# and the same missing builders are why two names of grid.yaml do not build either
# (finding L-D, test_grid_named.py). The cases below keep the spec the field is expected to
# answer, so that the day ecCodes answers it they check it.
NO_PROJECTED_GRIB_SPECS = (
    "BROKEN: G6 a lambert GRIB field answers no gridspec: metadata('gridSpec') raises "
    "CodesInternalError: Problem with calculation of geographic attributes, because the installed "
    "eckit grid factory has no builder for the projection-typed grid names (lambert, mercator, "
    "polar_stereographic, lambert_azimuthal_equal_area), so grid_spec() cannot know the grid and "
    "refuses the field instead of reporting the lcc spec the message carries"
)


@pytest.mark.skipif(NO_EKD, reason="No access to earthkit-data")
@pytest.mark.download
class TestFields:
    """grid_spec and grid_object on earthkit-data fields and field lists."""

    @staticmethod
    def _fields(filename):
        """The fields of a test file, as a ``FieldList`` of its own."""
        import earthkit.data as ekd

        return ekd.from_source("file", get_test_data(filename, subfolder="grib")).to_fieldlist()

    def test_single_field(self):
        field = self._fields("regular_ll.grib1")[0]
        assert grid_spec(field) == {"grid": [10, 10]}
        grid = grid_object(field)
        assert grid.type == "regular_ll"
        assert grid.shape == (19, 36)

    def test_fieldlist_repeated_specs(self, monkeypatch):
        fields = self._fields("5x5_multi.grib2")
        assert len(fields) == 2

        calls = []
        real = from_data._field_grid_spec

        def spy(field, index):
            calls.append(index)
            return real(field, index)

        monkeypatch.setattr(from_data, "_field_grid_spec", spy)

        assert grid_spec(fields) == {"grid": [5, 5]}
        # without use_first, every field is checked, not just the first
        assert calls == [0, 1]

    def test_fieldlist_mixed_specs_raise(self):
        fields = self._fields("different_grid_resolutions.grib")

        with pytest.raises(ValueError, match="not on a single grid") as excinfo:
            grid_spec(fields)
        message = str(excinfo.value)
        assert "field[0]" in message
        assert "field[1]" in message
        assert '"grid": [5, 5]' in message
        assert '"grid": [4, 4]' in message

    def test_fieldlist_use_first(self, monkeypatch):
        fields = self._fields("different_grid_resolutions.grib")

        calls = []
        real = from_data._field_grid_spec

        def spy(field, index):
            calls.append(index)
            return real(field, index)

        monkeypatch.setattr(from_data, "_field_grid_spec", spy)

        assert grid_spec(fields, use_first=True) == {"grid": [5, 5]}
        # the other field is not read at all
        assert calls == [0]

    @pytest.mark.xfail(strict=True, reason=NO_PROJECTED_GRIB_SPECS)
    def test_projected_grib(self):
        """A Lambert field answers its native projection spec, not its latlons."""
        fields = self._fields("lambert_conformal.grib")
        spec = grid_spec(fields)
        assert spec["projection"]["type"] == "lcc"
        assert "latitudes" not in spec

        grid = grid_object(fields)
        assert grid.type == "regular_xy"
        assert grid.shape == (475, 475)

    def test_spectral_grib(self):
        """A spectral field answers its native truncation spec."""
        fields = self._fields("sh_t63.grib")
        assert grid_spec(fields) == {"grid": "T63"}
        assert grid_object(fields).type == "sh"

    def test_field_without_spec_raises(self):
        """A wrongly encoded grid answers no spec: ValueError, never latlons."""
        with pytest.raises(ValueError, match="no grid spec"):
            grid_spec(self._fields("regular_gg_wrong_increment.grib"))

    def test_wrong_increment_raises(self):
        """A spec whose increments contradict the ones the message stores is refused.

        ecCodes computes the ``grid`` of a lat/lon spec from the area of the
        message, so this field of a 5 degree span over 2 degree increments answers
        a clean ``{"grid": [5, 5]}``: the error has to say what the two
        increments are, and neither of the two public functions may let it pass.
        """
        fields = self._fields("regular_ll_wrong_increment.grib")
        for data in (fields, fields[0]):
            with pytest.raises(ValueError, match="contradict") as excinfo:
                grid_spec(data)
            message = str(excinfo.value)
            assert "field[0]" in message
            assert "5.0 degrees" in message
            assert "2.0 degrees" in message
            assert "iDirectionIncrementInDegrees" in message

            with pytest.raises(ValueError, match="contradict"):
                grid_object(data)

    def test_empty_fieldlist(self):
        import earthkit.data as ekd

        empty = ekd.FieldList.from_fields([])
        with pytest.raises(ValueError, match="empty"):
            grid_spec(empty)
        with pytest.raises(ValueError, match="empty"):
            grid_object(empty, use_first=True)

    def test_data_object_is_refused(self):
        """A data object of a reader is no field list, and is not made into one.

        What ``from_source("file", ...)`` answers before it is turned into a
        field list can produce one, but it is no ``FieldList`` of its own: a
        field list, a field or an xarray object is the input of these functions,
        so such an object is refused with the same TypeError as any other
        unsupported type, never converted behind the caller's back.
        """
        import earthkit.data as ekd

        source = ekd.from_source("file", get_test_data("regular_ll.grib1", subfolder="grib"))
        assert not isinstance(source, ekd.FieldList)

        named = f"object of type {type(source).__name__}"
        for function in (grid_spec, grid_object):
            with pytest.raises(TypeError, match="Cannot determine a grid") as excinfo:
                function(source)
            assert named in str(excinfo.value)

    def test_fieldlist_is_never_turned_into_another_one(self, monkeypatch):
        """A field list is walked as it is: nothing of its fields is converted.

        A new field list of the same fields extracts the values of every one of
        them into memory, which no gridspec needs: only their metadata is read,
        and with ``use_first`` not even that of the fields past the first. A list
        which refuses that conversion therefore says that nothing but itself was
        iterated.
        """
        fields = self._fields("5x5_multi.grib2")

        def refuse(*args, **kwargs):
            raise AssertionError("a field list is never turned into another one")

        monkeypatch.setattr(fields, "to_fieldlist", refuse)

        for use_first in (False, True):
            assert grid_spec(fields, use_first=use_first) == {"grid": [5, 5]}
            assert grid_object(fields, use_first=use_first).type == "regular_ll"


@pytest.mark.skipif(NO_EKD, reason="No access to earthkit-data")
@pytest.mark.download
class TestGribMessages:
    """grid_spec and grid_object on a raw GRIB message: bytes, or a BytesIO of them.

    Such a buffer is no field, and the package which reads one is not something
    its type can promise: the message is wrapped into an earthkit-data field,
    exactly as the GRIB backend fallback of regrid wraps it, and the spec of
    that field is the spec of the message -- taken through the very path of a
    field, so that the increment check of :class:`TestFieldIncrements` and
    :class:`TestEncodedSamples` holds for it too. The buffers are the files of
    :class:`TestFields` read as bytes, and what the two ways of handing the same
    grid in must answer is one and the same spec.
    """

    @staticmethod
    def _message(filename):
        """The bytes of a test file: one message, or the first of the ones it holds."""
        with open(get_test_data(filename, subfolder="grib"), "rb") as f:
            return f.read()

    @staticmethod
    def _field(filename):
        """The first field of a test file, the spec a buffer of the same file must answer."""
        import earthkit.data as ekd

        return ekd.from_source("file", get_test_data(filename, subfolder="grib")).to_fieldlist()[0]

    # the multi-message files are the point of two of these: a buffer of more
    # than one message is read as the first of them, which is what ecCodes
    # makes of it and what the file read as a field list answers for its [0]
    @pytest.mark.parametrize(
        "filename",
        [
            "regular_ll.grib1",
            "regular_ll.grib2",
            "rotated_ll.grib1",
            "5x5_multi.grib2",
            "different_grid_resolutions.grib",
            pytest.param(
                "lambert_conformal.grib",
                marks=pytest.mark.xfail(strict=True, reason=NO_PROJECTED_GRIB_SPECS),
            ),
            "sh_t63.grib",
        ],
    )
    def test_a_message_answers_the_spec_of_its_field(self, filename):
        field = self._field(filename)
        expected = grid_spec(field)
        message = self._message(filename)

        for data in (message, io.BytesIO(message)):
            assert grid_spec(data) == expected
            assert grid_object(data).uid == grid_object(field).uid

        assert grid_spec(message, use_first=True) == expected

    def test_a_bytesio_is_read_whatever_its_position(self):
        """The buffer is taken whole: a reader which already looked at it loses nothing."""
        message = self._message("regular_ll.grib1")
        expected = grid_spec(self._field("regular_ll.grib1"))

        moved = io.BytesIO(message)
        moved.read(len(message))
        assert moved.tell() == len(message)

        assert grid_spec(moved) == expected

        partial = io.BytesIO(message)
        partial.read(8)
        assert grid_spec(partial) == expected

    def test_the_message_of_a_field_round_trips(self):
        """What a field hands out as its own message answers that field's spec again."""
        field = self._field("different_grid_resolutions.grib")
        message = field.message()

        assert isinstance(message, bytes)
        assert grid_spec(message) == grid_spec(field)

    def test_a_wrongly_encoded_message_is_refused_as_its_field_is(self):
        """The increment check is the field's, so the message which fails it says the same thing.

        The spec of the 5 degree grid this file spans contradicts the 2 degrees
        its message stores: wrapped into a field, the buffer is that field, and
        the error names the field of index 0 the buffer became.
        """
        message = self._message("regular_ll_wrong_increment.grib")
        with pytest.raises(ValueError, match="contradict") as excinfo:
            grid_spec(self._field("regular_ll_wrong_increment.grib"))
        expected = str(excinfo.value)

        for data in (message, io.BytesIO(message)):
            for function in (grid_spec, grid_object):
                with pytest.raises(ValueError, match="contradict") as excinfo:
                    function(data)
                assert str(excinfo.value) == expected
                assert "field[0]" in str(excinfo.value)
                assert "5.0 degrees" in str(excinfo.value)
                assert "2.0 degrees" in str(excinfo.value)

    def test_bytes_which_are_no_message_are_not_refused_as_a_type(self):
        """A buffer of the right kind and of no GRIB at all is read, and what it says is the reader's.

        The type is no ground for an error here: bytes are a message to be read,
        and what ecCodes cannot parse answers no gridspec, which is the error of
        :func:`_field_grid_spec` for a field which holds none. Which of the two
        the reader makes of it is its own business, so only the TypeError which
        would refuse the buffer for its type is ruled out.
        """
        with pytest.raises(Exception) as excinfo:
            grid_spec(b"GRIB")
        assert not isinstance(excinfo.value, (TypeError, ImportError))

    @pytest.mark.parametrize("wrapper", [bytearray, memoryview])
    def test_another_buffer_of_the_same_bytes_is_no_message(self, wrapper):
        """Only the two buffers of a message are one: what holds the same bytes is not read."""
        message = self._message("regular_ll.grib1")

        for function in (grid_spec, grid_object):
            with pytest.raises(TypeError, match="Cannot determine a grid") as excinfo:
                function(wrapper(message))
            assert f"object of type {wrapper.__name__}" in str(excinfo.value)

    def test_a_message_needs_earthkit_data(self, monkeypatch):
        """Without the package which reads a message, that input says so; no other one needs it.

        ``earthkit.data`` is never imported at module level, so nothing here has
        asked for it but the message: a buffer which is no message, and so no
        message to read, is still refused for its type with the package away.
        """
        message = self._message("regular_ll.grib1")
        monkeypatch.setitem(sys.modules, "earthkit.data", None)
        monkeypatch.setitem(sys.modules, "earthkit.data.field.grib.create", None)

        for function in (grid_spec, grid_object):
            with pytest.raises(ImportError, match="need earthkit-data to read one") as excinfo:
                function(message)
            assert "grid_spec() and grid_object()" in str(excinfo.value)
            assert isinstance(excinfo.value.__cause__, ImportError)

        with pytest.raises(TypeError, match="Cannot determine a grid"):
            grid_spec(bytearray(message))


@pytest.mark.skipif(NO_EKD, reason="No access to earthkit-data")
@pytest.mark.download
class TestUnbuildableSpecs:
    """Comparison and construction of specs eckit cannot build (monkeypatched extractor)."""

    @staticmethod
    def _fields(filename="regular_ll.grib1"):
        """The fields of a test file, as a ``FieldList`` of its own."""
        import earthkit.data as ekd

        return ekd.from_source("file", get_test_data(filename, subfolder="grib")).to_fieldlist()

    def test_single_unbuildable_spec_returned(self, monkeypatch):
        bad = {"type": "no-such-grid-type"}
        monkeypatch.setattr(from_data, "_field_grid_spec", lambda field, index: dict(bad))

        assert grid_spec(self._fields()[0]) == bad

    def test_grid_object_reports_unbuildable_spec(self, monkeypatch):
        bad = {"type": "no-such-grid-type"}
        monkeypatch.setattr(from_data, "_field_grid_spec", lambda field, index: dict(bad))

        with pytest.raises(ValueError, match="eckit cannot build a Grid from the grid spec") as excinfo:
            grid_object(self._fields())
        assert "no-such-grid-type" in str(excinfo.value)

    def test_identical_unbuildable_specs_compare_equal(self, monkeypatch):
        bad = {"type": "no-such-grid-type"}
        monkeypatch.setattr(from_data, "_field_grid_spec", lambda field, index: dict(bad))

        assert grid_spec(self._fields()) == bad

    def test_distinct_unbuildable_specs_raise(self, monkeypatch):
        monkeypatch.setattr(
            from_data, "_field_grid_spec", lambda field, index: {"type": "no-such-grid-type", "n": index}
        )

        with pytest.raises(ValueError, match="not on a single grid") as excinfo:
            grid_spec(self._fields())
        message = str(excinfo.value)
        assert '"n": 0' in message
        assert '"n": 1' in message

    def test_equivalent_buildable_specs_compare_equal(self, monkeypatch):
        """Two spellings of one grid: the eckit-normalised key takes them for it."""
        specs = [
            {"grid": [5, 5]},
            # the same global regular_ll grid, spelled out with its default area
            {"area": [90, 0, -90, 355], "grid": [5, 5]},
        ]
        monkeypatch.setattr(from_data, "_field_grid_spec", lambda field, index: dict(specs[index % 2]))

        # the raw spec of the first item is what comes back
        assert grid_spec(self._fields()) == specs[0]
