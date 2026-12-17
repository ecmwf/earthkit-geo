"""
Tests for the CF grid mapping and axis coordinates written for regridded
targets.

``XarrayOutputGeographyBuilder`` describes the grid of a regridded field with a
CF grid mapping (a scalar coordinate carrying the projection) plus the one-
dimensional axis coordinates that the mapping needs but a two-dimensional
latitude/longitude field cannot provide.  Together they are what lets
:func:`~earthkit.geo.grids.xarray.variables` read the grid back from the
output alone, so the tests below ask the output builder for the mapping of a
target grid and check that a dataset written with it, and with the axes the
target reports, is detected as the same grid again.

The target grids are the specs an eckit backend hands to the builder: the
normalised, typed form of what a user asks for.

A reduced Gaussian target is described differently: its CF encoding writes the
mapping and the ``pl`` table as data variables of the output dataset, and the
mapping carries the grid's ``gaussian_number`` beside its subtype — the entry
which lets a variable selected from the output, which has left the table
behind, still say which grid it sits on (see the class at the end).
"""

import warnings

import numpy as np
import pytest

xarray = pytest.importorskip("xarray")

from earthkit.geo.grids._regrid.data.utils import create_grid_object  # noqa: E402
from earthkit.geo.grids.xarray import promote_grid_mappings, variables  # noqa: E402
from earthkit.geo.grids.xarray.output import (  # noqa: E402
    CF_HEALPIX_INDEX_NAME,
    CF_HEALPIX_MAPPING_NAME,
    CF_LATITUDE_DIM,
    CF_MAPPING_NAME,
    CF_PL_NAME,
    CF_PROJECTION_X_NAME,
    CF_PROJECTION_Y_NAME,
    CF_ROTATED_LATITUDE_NAME,
    CF_ROTATED_LONGITUDE_NAME,
    CF_ROTATED_MAPPING_NAME,
    TargetGridMapping,
    XarrayOutputGeographyBuilder,
    cf_target_clash,
)
from earthkit.geo.utils.testing import NO_MIR  # noqa: E402

# a rotated grid scanned north to south: 31 rotated latitudes from 60 to 30,
# 21 rotated longitudes from -10 to 10, about a north pole at (40, 130)
ROTATION = {"type": "rotation", "south_pole": [-50.0, -40.0]}


def _rotated(order=None):
    spec = {
        "type": "rotated_ll",
        "area": [60, -10, 30, 10],
        "grid": [1, 1],
        "projection": ROTATION,
    }
    if order is not None:
        spec["order"] = order
    return spec


def _xy(projection, x, y):
    """A projected grid, from the ``(start, end, step)`` triples of its plane axes.

    eckit's ``regular_xy`` takes the increments as positive and the bounding box
    of the plane it scans: the corner the scan starts at is the axis's own end,
    and the corner it ends at is half an increment the further way, so that the
    lattice it counts from the box is the mesh of the axes (see
    :func:`~earthkit.geo.grids.xarray.grid_spec.regular_xy_grid_spec`). The order
    is named only when it is not eckit's own ``i+j-``.
    """
    (x0, x1, dx), (y0, y1, dy) = x, y
    nx = int(round((x1 - x0) / dx)) + 1
    ny = int(round((y1 - y0) / dy)) + 1

    if dx > 0:
        x_min, x_max = x0, x0 + (nx - 1 + 0.5) * dx
    else:
        x_max, x_min = x0, x0 + (nx - 1 + 0.5) * dx
    if dy > 0:
        y_min, y_max = y0, y0 + (ny - 1 + 0.5) * dy
    else:
        y_max, y_min = y0, y0 + (ny - 1 + 0.5) * dy

    spec = {
        "type": "regular_xy",
        "projection": projection,
        "grid": [abs(dx), abs(dy)],
        "bounding_box_xy": [x_min, y_min, x_max, y_max],
    }
    order = f"i{'-' if dx < 0 else '+'}j{'+' if dy > 0 else '-'}"
    if order != "i+j-":
        spec["order"] = order
    return spec


# the Swiss planes as eckit knows them, by the code of their CRS
LV95 = {"type": "proj", "target": "EPSG:2056"}
LV03 = {"type": "proj", "target": "EPSG:21781"}

SWISS = _xy(LV95, [2500000, 2800000, 2000], [1100000, 1160000, 2000])
SWISS_SOUTH_NORTH = _xy(LV95, [2500000, 2800000, 2000], [1160000, 1100000, -2000])
SWISS03 = _xy(LV03, [450000, 600000, 2000], [40000, 150000, 2000])
LAEA = _xy(
    {"type": "proj", "target": "+proj=laea +lat_0=52 +lon_0=10"},
    [-1000000, 1000000, 500000],
    [-1000000, 1000000, 500000],
)
HEALPIX = {"type": "healpix", "grid": "H8"}
HEALPIX_NESTED = {"type": "healpix", "grid": "H8", "order": "nested"}
HEALPIX_H6 = {"type": "healpix", "grid": "H6"}

NO_MAPPING = {
    "regular_ll": {"type": "regular_ll", "area": [90, -180, -90, 170], "grid": [10, 10]},
    "regular_gg": {"type": "regular_gg", "N": 9},
    "reduced_gg": "O48",
    "unstructured": {"type": "unstructured_ll", "latitudes": [0.0, 30.0, 60.0], "longitudes": [0.0, 90.0, 180.0]},
    "orca": {"type": "ORCA", "grid": "ORCA2_T"},
    "healpix H6": HEALPIX_H6,
}


def _mapping(spec):
    """The grid mapping the output builder computes for a target grid."""
    return XarrayOutputGeographyBuilder(spec).cf_target


def _axis(mapping, name):
    """The axis of a mapping under a given name."""
    return next(axis for axis in mapping.axes if axis.name == name)


def _written(builder):
    """A regridded field sitting on the builder's grid, with its mapping written in.

    Built the way a regrid handler builds it: the geography the builder's
    ``coords`` give the field, the mapping attached by
    :meth:`~XarrayOutputGeographyBuilder.add_cf_target_mapping`, and the quiet
    of a writer that is not meant to warn.
    """
    dims = builder.geo_dims()
    sizes, coords, coords_dims = builder.coords()
    da = xarray.DataArray(
        np.zeros([sizes[dim] for dim in dims], dtype="float32"),
        dims=dims,
        name="value",
    )
    da = da.assign_coords({name: (coords_dims[name], values) for name, values in coords.items()})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return builder.add_cf_target_mapping(da, dims=dims)


def _detected_spec(obj):
    """The grid spec ``variables`` reads back from a written object."""
    (found,) = variables(obj.to_dataset())
    return found.xr_grid


def _same_points(spec, other):
    """Whether two grid specs build grids with the same shape and the same points."""
    grid, wanted = create_grid_object(spec), create_grid_object(other)
    if grid.shape != wanted.shape:
        return False
    lat, lon = grid.to_latlons()
    w_lat, w_lon = wanted.to_latlons()
    lat_diff = np.asarray(lat) - np.asarray(w_lat)
    lon_diff = (np.asarray(lon) - np.asarray(w_lon) + 180.0) % 360.0 - 180.0
    return bool(np.allclose(lat_diff, 0, atol=1e-4) and np.allclose(lon_diff, 0, atol=1e-4))


# ---------------------------------------------------------------------------
# what the writer returns, per target
# ---------------------------------------------------------------------------


class TestTargets:
    """Which targets get a grid mapping, and what it holds."""

    # A regular, scattered or ORCA target is already described by the
    # latitude/longitude of its points, and a reduced Gaussian one is written
    # by the CF encoding of its index; a mapping would add nothing to any of them.
    @pytest.mark.parametrize("spec", list(NO_MAPPING.values()), ids=list(NO_MAPPING))
    def test_no_mapping(self, spec):
        assert _mapping(spec) is None
        assert XarrayOutputGeographyBuilder(spec).cf_target_mapping() is None

    def test_rotated(self):
        mapping = _mapping(_rotated())
        assert mapping is not None
        assert mapping.name == CF_ROTATED_MAPPING_NAME
        assert mapping.attrs == {
            "grid_mapping_name": "rotated_latitude_longitude",
            "grid_north_pole_latitude": 40.0,
            "grid_north_pole_longitude": 130.0,
        }
        assert [axis.name for axis in mapping.axes] == [CF_ROTATED_LATITUDE_NAME, CF_ROTATED_LONGITUDE_NAME]
        rlat = _axis(mapping, CF_ROTATED_LATITUDE_NAME)
        assert rlat.dim == "y"
        assert rlat.attrs == {"standard_name": "grid_latitude", "units": "degrees"}
        assert rlat.values[0] == pytest.approx(60.0)
        assert _axis(mapping, CF_ROTATED_LONGITUDE_NAME).values[0] == pytest.approx(-10.0)

    def test_projected(self):
        from pyproj import CRS

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")  # the pyproj note about the skew grid angle
            expected = CRS.from_epsg(2056).to_cf()
        mapping = _mapping(SWISS)
        assert mapping.name == expected["grid_mapping_name"] == "oblique_mercator"
        assert mapping.attrs["grid_mapping_name"] == "oblique_mercator"
        assert CRS.from_wkt(mapping.attrs["crs_wkt"]) == CRS.from_epsg(2056)
        assert [axis.name for axis in mapping.axes] == [CF_PROJECTION_Y_NAME, CF_PROJECTION_X_NAME]
        assert mapping.attrs["false_northing"] == pytest.approx(1200000.0)
        y = _axis(mapping, CF_PROJECTION_Y_NAME)
        assert y.attrs == {"standard_name": "projection_y_coordinate", "units": "m"}
        assert y.values.tolist() == pytest.approx(np.arange(1100000, 1160001, 2000))

    def test_crs_conversion_is_quiet(self):
        # pyproj warns about the rectified-grid angle a CF mapping cannot carry
        # for the Swiss projections; the writer must not pass that warning on
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert _mapping(SWISS) is not None
            assert _mapping(LAEA) is not None

    def test_healpix(self):
        mapping = _mapping(HEALPIX)
        assert mapping.name == CF_HEALPIX_MAPPING_NAME
        assert mapping.attrs == {
            "grid_mapping_name": "healpix",
            "indexing_scheme": "ring",
            "refinement_level": 3,
        }
        (index,) = mapping.axes
        assert index.name == CF_HEALPIX_INDEX_NAME
        assert index.attrs == {"standard_name": "healpix_index", "units": "1"}
        assert index.values.tolist() == list(range(768))
        assert index.values.dtype == np.int32

    def test_healpix_nested(self):
        mapping = _mapping(HEALPIX_NESTED)
        assert mapping.attrs["indexing_scheme"] == "nested"

    def test_healpix_non_power_of_two_nside(self):
        # CF states the resolution of a HEALPix mapping as a refinement level,
        # the base-2 logarithm of its nside: a grid of nside 6 has none to say
        assert _mapping(HEALPIX_H6) is None

    def test_cached(self):
        builder = XarrayOutputGeographyBuilder(_rotated())
        assert builder.cf_target is builder.cf_target

    # -------------------------------------------------------------------
    # the axes come from the returned target grid, in its own scan order
    # -------------------------------------------------------------------

    @pytest.mark.parametrize(
        "order,first",
        [(None, 60.0), ("i+j+", 30.0), ("i-j-", 60.0), ("i-j+", 30.0)],
        ids=["north-south", "south-north", "flipped", "flipped-south-north"],
    )
    def test_rotated_axes_follow_scan_order(self, order, first):
        mapping = _mapping(_rotated(order))
        assert _axis(mapping, CF_ROTATED_LATITUDE_NAME).values[0] == pytest.approx(first)

    def test_projected_axes_follow_scan_order(self):
        for y in ([1100000, 1160000, 2000], [1160000, 1100000, -2000]):
            mapping = _mapping(_xy(LV95, [2500000, 2800000, 2000], y))
            axis = _axis(mapping, CF_PROJECTION_Y_NAME)
            start, step = y[0], y[2]
            assert axis.values[:2].tolist() == pytest.approx([start, start + step])

    def test_axes_are_the_returned_grid(self):
        # the axes describe the grid the backend produced: their sizes are the
        # dimensions of the field written onto them
        builder = XarrayOutputGeographyBuilder(SWISS_SOUTH_NORTH)
        mapping = builder.cf_target
        sizes, _, _ = builder.coords()
        assert builder.shape == (sizes["y"], sizes["x"])
        assert len(_axis(mapping, CF_PROJECTION_Y_NAME).values) == sizes["y"]
        assert len(_axis(mapping, CF_PROJECTION_X_NAME).values) == sizes["x"]

    # -------------------------------------------------------------------
    # names must not collide with what the object already holds
    # -------------------------------------------------------------------

    def test_mapping_name_clash(self):
        mapping = _mapping(_rotated())
        obj = xarray.Dataset()
        obj[CF_ROTATED_MAPPING_NAME] = 5
        assert cf_target_clash(obj, mapping)
        with pytest.raises(ValueError, match=CF_ROTATED_MAPPING_NAME):
            XarrayOutputGeographyBuilder(_rotated()).add_cf_target_mapping(obj, dims=("y", "x"))

    def test_axis_name_clash(self):
        mapping = _mapping(_rotated())
        obj = xarray.Dataset(coords={CF_ROTATED_LATITUDE_NAME: ("other", np.arange(3.0))})
        obj["value"] = (("y", "x"), np.zeros((31, 21)))
        assert cf_target_clash(obj, mapping)
        with pytest.raises(ValueError, match=CF_ROTATED_LATITUDE_NAME):
            XarrayOutputGeographyBuilder(_rotated()).add_cf_target_mapping(obj, dims=("y", "x"))

    def test_no_clash_against_the_geography(self):
        # the latitude/longitude of a regridded field are not in the way
        builder = XarrayOutputGeographyBuilder(_rotated())
        obj = _written(builder)
        assert cf_target_clash(obj.to_dataset(), builder.cf_target)
        # ... but writing the mapping a second time into the result is
        with pytest.raises(ValueError):
            builder.add_cf_target_mapping(obj, dims=("y", "x"))

    def test_axis_size_must_match_the_dimension(self):
        obj = xarray.DataArray(np.zeros((4, 21), dtype="float32"), dims=("y", "x"), name="value")
        with pytest.raises(ValueError, match="rlat"):
            XarrayOutputGeographyBuilder(_rotated()).add_cf_target_mapping(obj, dims=("y", "x"))


# ---------------------------------------------------------------------------
# the mapping as coordinates, for whoever writes it into an object
# ---------------------------------------------------------------------------


class TestCoordinates:
    """The pieces :meth:`XarrayOutputGeographyBuilder.add_cf_target_mapping` writes."""

    def test_the_mapping_is_a_scalar_coordinate(self):
        mapping = _mapping(_rotated())
        coords = mapping.coords()
        assert coords[CF_ROTATED_MAPPING_NAME].dims == ()
        assert coords[CF_ROTATED_LATITUDE_NAME].dims == ("y",)
        assert coords[CF_ROTATED_LATITUDE_NAME].data.shape == (31,)

    def test_custom_dims(self):
        mapping = _mapping(_rotated())
        named = TargetGridMapping(
            name=mapping.name,
            attrs=mapping.attrs,
            axes=tuple(type(axis)(axis.name, axis.index, axis.name, axis.values, axis.attrs) for axis in mapping.axes),
        )
        assert set(named.coords()) == {CF_ROTATED_MAPPING_NAME, CF_ROTATED_LATITUDE_NAME, CF_ROTATED_LONGITUDE_NAME}
        builder = XarrayOutputGeographyBuilder(_rotated())
        remapped = builder.cf_target_mapping(dims=("rlat", "rlon"))
        assert [axis.dim for axis in remapped.axes] == ["rlat", "rlon"]
        with pytest.raises(ValueError, match="geography dimensions"):
            builder.cf_target_mapping(dims=("only",))

    def test_written_onto_a_dataset(self):
        builder = XarrayOutputGeographyBuilder(_rotated())
        obj = builder.add_cf_target_mapping(_plain_dataset(builder), dims=builder.geo_dims())
        # by default every data variable of the object is referred to the mapping
        assert obj["value"].attrs["grid_mapping"] == CF_ROTATED_MAPPING_NAME
        assert obj["other"].attrs["grid_mapping"] == CF_ROTATED_MAPPING_NAME
        assert obj["rlat"].dims == ("rlat",)
        assert obj["rotated_latitude_longitude"].dims == ()
        assert obj["rotated_latitude_longitude"].attrs["grid_mapping_name"] == CF_ROTATED_MAPPING_NAME

    def test_only_named_variables_are_referred(self):
        builder = XarrayOutputGeographyBuilder(_rotated())
        obj = _plain_dataset(builder)
        obj = builder.add_cf_target_mapping(obj, dims=builder.geo_dims(), variables=["value"])
        assert "grid_mapping" in obj["value"].attrs
        assert "grid_mapping" not in obj["other"].attrs
        assert "value" in obj and "other" in obj

    def test_named_variables_must_exist(self):
        builder = XarrayOutputGeographyBuilder(_rotated())
        with pytest.raises(ValueError, match="nope"):
            builder.add_cf_target_mapping(_plain_dataset(builder), dims=builder.geo_dims(), variables=["nope"])


def _plain_dataset(builder):
    dims = builder.geo_dims()
    sizes, coords, coords_dims = builder.coords()
    data = {name: (dims, values) for name, values in coords.items()}
    data["value"] = (dims, np.zeros([sizes[d] for d in dims], dtype="float32"))
    data["other"] = ("time", [1.0])
    ds = xarray.Dataset(data_vars=data, coords={})
    return ds


# ---------------------------------------------------------------------------
# reading the grid back from the output
# ---------------------------------------------------------------------------


class TestRoundTrip:
    """The mapping plus the axes describe the target well enough to recover it."""

    @pytest.mark.parametrize(
        "order",
        [None, "i+j+", "i-j-", "i-j+"],
        ids=["north-south", "south-north", "flipped", "flipped-south-north"],
    )
    def test_rotated(self, order):
        spec = _rotated(order)
        builder = XarrayOutputGeographyBuilder(spec)
        obj = _written(builder)
        # the frame axes name their dimensions, as CF files hold rotated grids
        assert obj.dims == ("rlat", "rlon")
        grid = _detected_spec(obj)
        assert grid.grid_type == "regular_ll"
        assert _same_points(grid.grid_spec, builder.grid.spec)
        detected = grid.grid_spec
        assert detected["area"] == pytest.approx([60, -10, 30, 10])
        assert detected["grid"] == pytest.approx([1, 1])
        south_longitude, south_latitude = detected["projection"]["south_pole"]
        # eckit states the south pole meridian the other way round when it must
        assert (south_longitude + 50.0 + 180.0) % 360.0 - 180.0 == pytest.approx(0.0)
        assert south_latitude == pytest.approx(-40.0)
        if order is not None:
            assert detected["order"] == order
        else:
            assert "order" not in detected

    def test_swisslv95(self):
        builder = XarrayOutputGeographyBuilder(SWISS)
        grid = _detected_spec(_written(builder))
        assert grid.grid_type == "regular_xy"
        assert grid.grid_spec["projection"] == LV95
        assert _same_points(grid.grid_spec, builder.grid.spec)

    def test_swisslv95_south_north(self):
        builder = XarrayOutputGeographyBuilder(SWISS_SOUTH_NORTH)
        grid = _detected_spec(_written(builder))
        assert grid.grid_spec["projection"] == LV95
        # the scan still runs south: the increments are positive and the order of
        # the axes is the box, from the northern corner the scan starts at
        assert grid.grid_spec["grid"] == pytest.approx([2000.0, 2000.0])
        assert grid.grid_spec["bounding_box_xy"] == pytest.approx([2500000.0, 1099000.0, 2801000.0, 1160000.0])
        assert "order" not in grid.grid_spec
        assert _same_points(grid.grid_spec, builder.grid.spec)

    def test_swisslv03(self):
        builder = XarrayOutputGeographyBuilder(SWISS03)
        grid = _detected_spec(_written(builder))
        assert grid.grid_spec["projection"] == LV03
        assert _same_points(grid.grid_spec, builder.grid.spec)

    def test_laea(self):
        # a target described by a PROJ definition is recovered as that
        # projection: the grids agree point by point
        builder = XarrayOutputGeographyBuilder(LAEA)
        grid = _detected_spec(_written(builder))
        assert grid.grid_type == "regular_xy"
        assert "+proj=laea" in grid.grid_spec["projection"]["target"]
        assert _same_points(grid.grid_spec, builder.grid.spec)

    @pytest.mark.parametrize("spec,nested", [(HEALPIX, False), (HEALPIX_NESTED, True)])
    def test_healpix(self, spec, nested):
        builder = XarrayOutputGeographyBuilder(spec)
        obj = _written(builder)
        assert obj.dims == ("values",)  # the point dimension keeps its name
        grid = _detected_spec(obj)
        assert grid.grid_spec == ({"grid": "H8", "order": "nested"} if nested else {"grid": "H8"})
        assert _same_points(grid.grid_spec, builder.grid.spec)

    def test_regular_ll_needs_no_mapping(self):
        # what the writer does not write must still read back: a regular grid
        # is located by its plain latitude/longitude coordinates alone
        builder = XarrayOutputGeographyBuilder(NO_MAPPING["regular_ll"])
        assert builder.cf_target_mapping() is None
        obj = _written(builder)
        grid = _detected_spec(obj)
        assert _same_points(grid.grid_spec, builder.grid.spec)


# ---------------------------------------------------------------------------
# the CF mapping of a reduced Gaussian target names its resolution too
# ---------------------------------------------------------------------------

# the plain reduced Gaussian targets the CF encoding writes: the spec to build
# the grid, its CF subtype and the gaussian_number the mapping carries — N of
# the O<N>/N<N> grid, the lines of one hemisphere of its table
CF_REDUCED_GG = [
    pytest.param({"grid": "O32"}, "octahedral", 32, id="O32"),
    pytest.param({"grid": "N16"}, "normal", 16, id="N16"),
    pytest.param({"grid": "O48", "area": [60, -10, 30, 40]}, "octahedral", 48, id="O48-area"),
]


class TestCFReducedGaussian:
    """The ``gaussian_number`` written into the CF mapping of a reduced Gaussian target."""

    @pytest.mark.parametrize("spec,subtype,number", CF_REDUCED_GG)
    def test_mapping_carries_the_gaussian_number(self, spec, subtype, number):
        builder = XarrayOutputGeographyBuilder(spec)
        attrs = builder.cf_data_vars()[CF_MAPPING_NAME].attrs

        assert attrs == {
            "grid_mapping_name": "reduced_gaussian",
            "grid_subtype": subtype,
            "latitude_dimension": CF_LATITUDE_DIM,
            "points_per_latitude": CF_PL_NAME,
            "gaussian_number": number,
        }
        # the number is the resolution of the *global* grid whatever area the
        # data holds: the rows of one hemisphere of the table written beside it
        assert attrs["gaussian_number"] == len(np.asarray(builder.cf_reduced_gaussian.pl)) // 2
        # a plain Python int, not a numpy value: the resolution of a grid
        assert type(attrs["gaussian_number"]) is int

    @pytest.mark.skipif(NO_MIR, reason="No mir available")
    def test_round_trip_promoted_mapping_detects_the_target(self):
        # the public round trip: regrid a small field onto an octahedral target,
        # promote the written mapping to a coordinate, select a variable out of
        # the dataset and ask the loader where it sits — nothing reattached
        from earthkit.geo import regrid  # the heavy import, lazy on purpose
        from earthkit.geo.grids import grid_spec

        lats = np.linspace(90.0, -90.0, 19)
        lons = np.linspace(0.0, 350.0, 36)
        ds = xarray.DataArray(
            np.zeros((lats.size, lons.size), dtype="float32"),
            dims=("latitude", "longitude"),
            coords={"latitude": lats, "longitude": lons},
            name="f",
        ).to_dataset()

        result = regrid(ds, out_grid={"grid": "O32"}, interpolation="linear")
        selected = promote_grid_mappings(result)["f"]

        # the selection keeps the mapping and loses the table it names: the
        # gaussian_number alone has to name the grid it sits on
        assert "pl" not in selected.coords
        assert selected[CF_MAPPING_NAME].attrs["gaussian_number"] == 32

        with warnings.catch_warnings():
            # the grid travels with the variable: nothing is reported missing
            warnings.simplefilter("error", UserWarning)
            assert grid_spec(selected) == {"grid": "O32"}


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
