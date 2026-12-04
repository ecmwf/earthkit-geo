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
files from the test-data server (cached in ``tests/data/grib``). The specs
eckit cannot build are produced by monkeypatching the per-item extractor, as
no test file answers one.
"""

from __future__ import annotations

import numpy as np
import pytest
import xarray as xr

import earthkit.geo.grids._from_data as from_data
from earthkit.geo.grids import grid_object, grid_spec
from earthkit.geo.utils.testing import NO_EKD, get_test_data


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
        "data", [None, 42, "tests/data/grib/regular_ll.grib1", b"GRIB", np.zeros((2, 2)), {}, [1, 2]]
    )
    def test_unsupported_types(self, data):
        with pytest.raises(TypeError, match="Cannot determine a grid"):
            grid_spec(data)
        with pytest.raises(TypeError, match="Cannot determine a grid"):
            grid_object(data)


@pytest.mark.skipif(NO_EKD, reason="No access to earthkit-data")
@pytest.mark.download
class TestFields:
    """grid_spec and grid_object on earthkit-data fields and field lists."""

    @staticmethod
    def _fields(filename):
        import earthkit.data as ekd

        return ekd.from_source("file", get_test_data(filename, subfolder="grib"))

    def test_single_field(self):
        field = self._fields("regular_ll.grib1").to_fieldlist()[0]
        assert grid_spec(field) == {"grid": [10, 10]}
        grid = grid_object(field)
        assert grid.type == "regular_ll"
        assert grid.shape == (19, 36)

    def test_fieldlist_repeated_specs(self, monkeypatch):
        fields = self._fields("5x5_multi.grib2").to_fieldlist()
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
        fields = self._fields("different_grid_resolutions.grib").to_fieldlist()

        with pytest.raises(ValueError, match="not on a single grid") as excinfo:
            grid_spec(fields)
        message = str(excinfo.value)
        assert "field[0]" in message
        assert "field[1]" in message
        assert '"grid": [5, 5]' in message
        assert '"grid": [4, 4]' in message

    def test_fieldlist_use_first(self, monkeypatch):
        fields = self._fields("different_grid_resolutions.grib").to_fieldlist()

        calls = []
        real = from_data._field_grid_spec

        def spy(field, index):
            calls.append(index)
            return real(field, index)

        monkeypatch.setattr(from_data, "_field_grid_spec", spy)

        assert grid_spec(fields, use_first=True) == {"grid": [5, 5]}
        # the other field is not read at all
        assert calls == [0]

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

    def test_empty_fieldlist(self):
        import earthkit.data as ekd

        empty = ekd.FieldList.from_fields([])
        with pytest.raises(ValueError, match="empty"):
            grid_spec(empty)
        with pytest.raises(ValueError, match="empty"):
            grid_object(empty, use_first=True)


@pytest.mark.skipif(NO_EKD, reason="No access to earthkit-data")
@pytest.mark.download
class TestUnbuildableSpecs:
    """Comparison and construction of specs eckit cannot build (monkeypatched extractor)."""

    @staticmethod
    def _fields(filename="regular_ll.grib1"):
        import earthkit.data as ekd

        return ekd.from_source("file", get_test_data(filename, subfolder="grib"))

    def test_single_unbuildable_spec_returned(self, monkeypatch):
        bad = {"type": "no-such-grid-type"}
        monkeypatch.setattr(from_data, "_field_grid_spec", lambda field, index: dict(bad))

        assert grid_spec(self._fields().to_fieldlist()[0]) == bad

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
