# (C) Copyright 2023 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.


import warnings

import numpy as np
import pytest

from earthkit.geo.grids.xarray.grid_spec import cf_mapping_attributes, proj_projection, projection_plane_scale
from earthkit.geo.grids.xarray.guesser import parse_grid_mapping
from earthkit.geo.grids.xarray.loader import variables as get_variables
from earthkit.geo.utils.testing import get_test_data

xr = pytest.importorskip("xarray")

# a Lambert azimuthal equal-area projection on GRS80, held as a CF mapping both
# the way a proj4_params attribute spells it and the way CF parameters do
LAEA_PROJ4 = "+proj=laea +lat_0=52 +lon_0=10 +x_0=4321000 +y_0=3210000 +ellps=GRS80 +units=m +no_defs"

LAEA_CF = {
    "grid_mapping_name": "lambert_azimuthal_equal_area",
    "latitude_of_projection_origin": 52.0,
    "longitude_of_projection_origin": 10.0,
    "false_easting": 4321000.0,
    "false_northing": 3210000.0,
}

GEOGRAPHIC_CF = {
    "grid_mapping_name": "latitude_longitude",
    "semi_major_axis": 6378137.0,
    "inverse_flattening": 298.257223563,
}

# a geostationary disk: its angles are metres of the plane only once the
# perspective point height they are scanned against has scaled them
GEOS_CF = {
    "grid_mapping_name": "geostationary",
    "latitude_of_projection_origin": 0.0,
    "longitude_of_projection_origin": -89.5,
    "perspective_point_height": 35785831.0,
    "sweep_angle_axis": "x",
    "semi_major_axis": 6378137.0,
    "inverse_flattening": 298.257223563,
}
GEOS_HEIGHT = GEOS_CF["perspective_point_height"]

# a polar stereographic mapping spelled the modern way only: CF 1.9 moved the
# meridian through the pole to longitude_of_projection_origin, while pyproj
# still reads just the deprecated straight_vertical_longitude_from_pole -- the
# case of the cf_polar_stereographic_b sample
STEREO_CF = {
    "grid_mapping_name": "polar_stereographic",
    "latitude_of_projection_origin": 90.0,
    "longitude_of_projection_origin": -100.0,
    "scale_factor_at_projection_origin": 1.0,
    "false_easting": 0.0,
    "false_northing": 0.0,
    "semi_major_axis": 6378137.0,
    "inverse_flattening": 298.257223563,
}

# the same projection as STEREO_CF spells it, so that the points of the grid
# built from the CF parameters have an independent reference
STEREO_PROJ4 = "+proj=stere +lat_0=90 +lon_0=-100 +k=1 +x_0=0 +y_0=0 +a=6378137 +rf=298.257223563 +units=m +no_defs"


def _plane_latlons(crs, x_values, y_values):
    """The ``(lat, lon)`` of the mesh of two plane axes, the x axis fastest.

    Parameters
    ----------
    crs : pyproj.CRS
        The projection the axes are coordinates in, in its metres.
    x_values : Any
        The x axis of the plane.
    y_values : Any
        The y axis of the plane.

    Returns
    -------
    Tuple[Any, Any]
        The flat latitudes and longitudes of the mesh.
    """
    from pyproj import Transformer

    xv, yv = np.meshgrid(np.asarray(x_values, dtype=np.float64), np.asarray(y_values, dtype=np.float64))
    lon, lat = Transformer.from_crs(crs, "EPSG:4326", always_xy=True).transform(xv, yv)

    return lat.reshape(-1), lon.reshape(-1)


def _assert_close_latlons(lat, lon, ref_lat, ref_lon, atol=1e-3):
    """The two point fields agree, within ``atol`` degrees and across the antimeridian."""
    assert np.asarray(lat).shape == np.asarray(ref_lat).shape
    assert np.max(np.abs(lat - ref_lat)) <= atol
    assert np.max(np.abs((lon - ref_lon + 180.0) % 360.0 - 180.0)) <= atol


def _axes_dataset(x, y, x_attrs, y_attrs, mappings, grid_mapping):
    """A small synthetic dataset held on the two 1D axes of a projection plane.

    Parameters
    ----------
    x : Any
        The values of the x axis of the plane, as the file writes them.
    y : Any
        The values of the y axis, as the file writes them.
    x_attrs : dict
        The CF attributes of the x coordinate: its standard name and units.
    y_attrs : dict
        The CF attributes of the y coordinate.
    mappings : dict
        The grid mapping attributes to hold on a scalar variable, per name.
    grid_mapping : str
        The value of the data variable's ``grid_mapping`` attribute.

    Returns
    -------
    xr.Dataset
        The dataset, with a data variable "a" indexed ``(y, x)``.
    """
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)

    ds = xr.Dataset(
        {
            "a": xr.Variable(
                ["y", "x"],
                np.arange(len(x) * len(y), dtype=np.float64).reshape(len(y), len(x)),
                attrs={"grid_mapping": grid_mapping},
            )
        },
        coords={
            "x": (["x"], x, dict(x_attrs)),
            "y": (["y"], y, dict(y_attrs)),
        },
    )
    for name, attrs in mappings.items():
        ds[name] = xr.DataArray(0.0, attrs=dict(attrs))

    return ds


def _metres_attrs(axis):
    """The CF attributes of a projection coordinate in the metres of the plane."""
    return {"standard_name": f"projection_{axis}_coordinate", "units": "m"}


# the detections of the projected samples, per file:
#   "xy" — a regular_xy gridspec whose points are the file's own 2D lat/lon field
#   "spec" — a regular_xy gridspec, checked against the points the grid computes
#       from its axes and mapping, the file holding no lat/lon field to compare with
#   "ll" — a regular lat/lon grid, geographic or rotated, as it always was
#   "fallback" — no gridspec: the grid keeps its unstructured points
XY = "xy"
SPEC = "spec"
LL = "ll"
FALLBACK = "fallback"

# (file, detection, grid shape, names of the lat/lon field of the file, if any)
PROJECTED_FILES = [
    ("cf_albers_conical_equal_area.nc", XY, (20, 30), None),
    ("cf_albers_conical_equal_area_km.nc", XY, (20, 30), None),
    ("cf_azimuthal_equidistant.nc", XY, (20, 30), None),
    ("cf_azimuthal_equidistant_ydesc.nc", XY, (20, 30), None),
    ("cf_geostationary.nc", XY, (20, 30), None),
    ("cf_geostationary_rad.nc", XY, (20, 30), None),
    ("cf_lambert_azimuthal_equal_area.nc", XY, (20, 30), None),
    ("cf_lambert_azimuthal_equal_area_wkt.nc", XY, (20, 30), None),
    ("cf_lambert_conformal_conic_1sp.nc", XY, (20, 30), None),
    ("cf_lambert_conformal_conic_2sp.nc", XY, (20, 30), None),
    ("cf_lambert_cylindrical_equal_area.nc", XY, (20, 30), None),
    ("cf_latitude_longitude.nc", LL, (20, 30), None),
    ("cf_mercator_1sp.nc", XY, (20, 30), None),
    ("cf_mercator_2sp.nc", XY, (20, 30), None),
    ("cf_oblique_mercator.nc", XY, (20, 30), None),
    ("cf_orthographic.nc", XY, (20, 30), None),
    ("cf_polar_stereographic_a.nc", XY, (20, 30), None),
    ("cf_polar_stereographic_b.nc", XY, (20, 30), None),
    ("cf_rotated_latitude_longitude.nc", LL, (20, 30), None),
    ("cf_sinusoidal.nc", XY, (20, 30), None),
    ("cf_stereographic.nc", XY, (20, 30), None),
    ("cf_transverse_mercator.nc", XY, (20, 30), None),
    ("cf_transverse_mercator_xy_only.nc", SPEC, (20, 30), None),
    ("cf_vertical_perspective.nc", XY, (20, 30), None),
    ("gdal_cf_aea2sp_invf.nc", SPEC, (14, 11), None),
    ("gdal_cf_lcc1sp.nc", SPEC, (14, 11), None),
    ("gdal_cf_lcc2sp.nc", SPEC, (14, 11), None),
    ("gdal_expanded_form_of_grid_mapping.nc", FALLBACK, (12,), None),
    ("gdal_geos_microradian.nc", FALLBACK, (121,), None),
    ("gdal_geos_rad.nc", FALLBACK, (121,), None),
    ("gdal_MODIS_ARRAY.nc", SPEC, (4, 4), None),
    ("gdal_polar_stero_variant_a.nc", SPEC, (2, 2), None),
    ("gdal_polar_stero_variant_b.nc", SPEC, (2, 2), None),
    ("ice_lambert_azimuthal_nh.nc", XY, (432, 432), ("lat", "lon")),
    ("ice_lambert_azimuthal_sh.nc", XY, (432, 432), ("lat", "lon")),
]

# the HEALPix samples name a HEALPix grid, not a projection plane: they are
# detected by the healpix mapping reader, not by the projection paths below
# (file, indexing scheme, eckit gridspec of the full sphere at refinement level 2)
HEALPIX_FILES = [
    ("cf_healpix_nested.nc", "nested", {"grid": "H4", "order": "nested"}),
    ("cf_healpix_ring.nc", "ring", {"grid": "H4"}),
]


def _file_latlons(ds, names):
    """The flat ``(lat, lon)`` a sample names under ``names``, however it stores them.

    A 2D field is read as the data holds it; a pair of 1D axes with the data
    indexed ``(lat, lon)`` is laid out with the longitudes fastest.
    """
    lat = np.asarray(ds[names[0]].values, dtype=np.float64)
    lon = np.asarray(ds[names[1]].values, dtype=np.float64)

    if lat.ndim == 1 and lon.ndim == 1:
        lat = np.repeat(lat, lon.size)
        lon = np.tile(lon, lat.size // lon.size)

    return lat.reshape(-1), lon.reshape(-1)


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
@pytest.mark.parametrize(
    "name,expected,shape,latlon_names",
    [pytest.param(*entry) for entry in PROJECTED_FILES],
    ids=[entry[0] for entry in PROJECTED_FILES],
)
def test_xarray_grid_cf_projected_files(name, expected, shape, latlon_names):
    # every CF or GDAL projected sample of the test data: the gridspec detection
    # claims the ones it can reproduce to the file's own coordinates or to the
    # points computed from the axes, and leaves the rest its unstructured grid
    path = get_test_data(name, subfolder="xr")

    with xr.open_dataset(path) as ds:
        variables = get_variables(ds)
        assert variables

        for v in variables:
            spec = v.xr_grid.grid_spec

            if expected in (XY, SPEC):
                assert isinstance(spec, dict)
                assert spec["type"] == "regular_xy"
                assert spec["projection"]["type"] == "proj"
                assert v.ek_grid.type == "regular_xy"
                assert v.ek_grid.shape == shape

            elif expected == LL:
                assert spec is not None
                assert v.ek_grid.type == "regular_ll"
                assert v.ek_grid.shape == shape

            else:
                assert spec is None
                assert v.ek_grid.type == "unstructured_ll"
                assert v.ek_grid.shape == shape

            lat, lon = v.xr_grid.latlons
            ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())

            if expected in (XY, LL):
                # the eckit grid of the spec holds the points of the file itself
                names = latlon_names or ("latitude", "longitude")
                _assert_close_latlons(ek_lat, ek_lon, *_file_latlons(ds, names))
                # and the grid's own computations agree with them
                _assert_close_latlons(lat, lon, ek_lat, ek_lon)

            elif expected == SPEC:
                # the file holds no lat/lon of its own: the spec reproduces,
                # point for point, what the grid computes from its axes
                _assert_close_latlons(lat, lon, ek_lat, ek_lon)


def test_projection_plane_scale_units():
    # the length units of a projection plane, and the angles of a geostationary
    # instrument, scaled by the height of the perspective point they scan from
    assert projection_plane_scale(_metres_attrs("x"), GEOS_CF) == 1.0
    assert projection_plane_scale({"standard_name": "projection_x_coordinate", "units": "km"}, GEOS_CF) == 1000.0
    assert (
        projection_plane_scale({"standard_name": "projection_x_coordinate", "units": "kilometres"}, GEOS_CF) == 1000.0
    )
    # a unit the table does not name is the metre it has always been taken as
    assert projection_plane_scale({"standard_name": "projection_x_coordinate", "units": "degrees"}, GEOS_CF) == 1.0

    assert projection_plane_scale(
        {"standard_name": "projection_x_coordinate", "units": "radian"}, GEOS_CF
    ) == pytest.approx(GEOS_HEIGHT)
    assert projection_plane_scale(
        {"standard_name": "projection_x_coordinate", "units": "microradian"}, GEOS_CF
    ) == pytest.approx(1e-6 * GEOS_HEIGHT)

    # CF states the angular coordinates in radians: the standard name says it
    # even when the file leaves the units out
    assert projection_plane_scale({"standard_name": "projection_x_angular_coordinate"}, GEOS_CF) == pytest.approx(
        GEOS_HEIGHT
    )


@pytest.mark.parametrize("mapping", [{}, {"perspective_point_height": 0.0}, {"perspective_point_height": "none"}])
def test_projection_plane_scale_angles_without_height(mapping):
    # angles with no usable height to turn them into lengths: no scale
    attrs = {"standard_name": "projection_x_angular_coordinate", "units": "radian"}
    assert projection_plane_scale(attrs, mapping) is None


def test_cf_mapping_attributes_fills_the_deprecated_polar_meridian():
    # pyproj reads the meridian of a polar stereographic mapping only under its
    # deprecated name; the CF 1.9 spelling is given to it a second time
    filled = cf_mapping_attributes(STEREO_CF)

    assert filled["straight_vertical_longitude_from_pole"] == STEREO_CF["longitude_of_projection_origin"]
    assert "straight_vertical_longitude_from_pole" not in STEREO_CF  # the mapping itself untouched

    from pyproj import CRS

    assert "+proj=stere" in CRS.from_cf(filled).to_proj4()


@pytest.mark.parametrize(
    "mapping",
    [
        LAEA_CF,  # not a polar stereographic mapping
        dict(STEREO_CF, straight_vertical_longitude_from_pole=-70.0),  # the name pyproj reads is already there
        "not a mapping",
        42,
    ],
)
def test_cf_mapping_attributes_leaves_anything_else_as_it_is(mapping):
    assert cf_mapping_attributes(mapping) is mapping


def test_proj_projection_prefers_the_proj4_params():
    mapping = dict(LAEA_CF, proj4_params=LAEA_PROJ4, crs_wkt="not a WKT either")
    assert proj_projection(mapping) == {"type": "proj", "source": LAEA_PROJ4}


def test_proj_projection_reads_the_crs_wkt():
    from pyproj import CRS

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wkt = CRS.from_proj4(LAEA_PROJ4).to_wkt()

    projection = proj_projection(dict(LAEA_CF, crs_wkt=wkt))

    assert projection["type"] == "proj"
    assert "+proj=laea" in projection["source"]


def test_proj_projection_reads_the_proj4_string():
    mapping = dict(LAEA_CF, proj4_string=LAEA_PROJ4)
    assert proj_projection(mapping) == {"type": "proj", "source": LAEA_PROJ4}


def test_proj_projection_assembles_the_cf_parameters():
    # a mapping holding its projection in the CF parameters alone, the case of
    # the Lambert conformal NDFD samples: pyproj makes a PROJ description of them
    projection = proj_projection(dict(LAEA_CF, semi_major_axis=6378137.0, inverse_flattening=298.257223563))

    assert projection["type"] == "proj"
    assert "+proj=laea" in projection["source"]
    assert "lat_0=52" in projection["source"]


def test_proj_projection_normalises_a_crs_string():
    # a projection held by a plain string, the way GDAL and rioxarray write a
    # "crs" attribute: what pyproj makes of it, not the string itself
    projection = proj_projection(LAEA_PROJ4)

    assert projection["type"] == "proj"
    assert projection["source"].startswith("+proj=laea")


@pytest.mark.parametrize(
    "mapping", ["not a mapping", "", 42, None, {}, {"grid_mapping_name": "rotated_latitude_longitude"}]
)
def test_proj_projection_without_any_description(mapping):
    # nothing pyproj can make a CRS of, or a mapping left to the rotated frame:
    # no projection, and the grid keeps its unstructured treatment
    assert proj_projection(mapping) is None


@pytest.mark.parametrize(
    "attr,expected",
    [
        ("mapping", [("mapping", ())]),
        ("  mapping  ", [("mapping", ())]),
        ("", []),
        # coordinates before any mapping name: no expanded form to read
        ("x y:", [("x y:", ())]),
        ("crsOSGB: x y crsWGS84: lat lon", [("crsOSGB", ("x", "y")), ("crsWGS84", ("lat", "lon"))]),
    ],
)
def test_parse_grid_mapping(attr, expected):
    # the plain form names one mapping, the expanded one pairs each with the
    # coordinates it locates
    assert parse_grid_mapping(attr) == expected


def test_xarray_grid_projected_axes_in_kilometres():
    # axes the plane is written in kilometres of (the NDFD samples' spelling):
    # the gridspec holds its x and y in the metres of the projection
    x = 4321.0 + 5.0 * np.arange(6)
    y = 3210.0 - 5.0 * np.arange(4)

    ds = _axes_dataset(
        x,
        y,
        {"standard_name": "projection_x_coordinate", "units": "km"},
        {"standard_name": "projection_y_coordinate", "units": "km"},
        {"crs": dict(LAEA_CF, proj4_params=LAEA_PROJ4)},
        "crs",
    )
    (v,) = get_variables(ds)

    spec = v.xr_grid.grid_spec
    assert spec["type"] == "regular_xy"
    assert spec["x"] == pytest.approx([4321000.0, 4346000.0, 5000.0])
    assert spec["y"] == pytest.approx([3210000.0, 3195000.0, -5000.0])
    assert spec["projection"] == {"type": "proj", "source": LAEA_PROJ4}
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (4, 6)

    # the points are those of the projection at the metres the axes count
    from pyproj import CRS

    ref_lat, ref_lon = _plane_latlons(CRS.from_proj4(LAEA_PROJ4), 1000.0 * x, 1000.0 * y)
    lat, lon = v.xr_grid.latlons
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)

    ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
    _assert_close_latlons(ek_lat, ek_lon, ref_lat, ref_lon)


@pytest.mark.parametrize(
    "units,angular",
    [
        ("radian", False),
        ("microradian", False),
        # CF states the angular coordinates by their standard name alone
        (None, True),
    ],
)
def test_xarray_grid_geostationary_angular_axes(units, angular):
    # the scanning angles of a geostationary instrument, in radians or in the
    # microradians some GOES products write: the plane they measure is the
    # perspective point height times the angle
    angles = (np.arange(11) - 5) * 0.01
    values = angles * 1e6 if units == "microradian" else angles
    names = (
        ("projection_x_angular_coordinate", "projection_y_angular_coordinate")
        if angular or units is None
        else ("projection_x_coordinate", "projection_y_coordinate")
    )
    x_attrs = {"standard_name": names[0]}
    y_attrs = {"standard_name": names[1]}
    if units is not None:
        x_attrs["units"] = units
        y_attrs["units"] = units

    ds = _axes_dataset(values, values[::-1], x_attrs, y_attrs, {"crs": GEOS_CF}, "crs")
    (v,) = get_variables(ds)

    spec = v.xr_grid.grid_spec
    assert spec["type"] == "regular_xy"
    assert spec["x"] == pytest.approx([-0.05 * GEOS_HEIGHT, 0.05 * GEOS_HEIGHT, 0.01 * GEOS_HEIGHT])
    assert spec["y"] == pytest.approx([0.05 * GEOS_HEIGHT, -0.05 * GEOS_HEIGHT, -0.01 * GEOS_HEIGHT])
    assert "+proj=geos" in spec["projection"]["source"]
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (11, 11)

    from pyproj import CRS

    ref_lat, ref_lon = _plane_latlons(CRS.from_cf(GEOS_CF), angles * GEOS_HEIGHT, angles[::-1] * GEOS_HEIGHT)
    lat, lon = v.xr_grid.latlons
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)


def test_xarray_grid_polar_stereographic_cf_meridian_fill():
    # a polar stereographic mapping naming its meridian only the modern way: the
    # grid reads its points and writes its spec through the filled attributes
    x = -500000.0 + 100000.0 * np.arange(6)
    y = 500000.0 - 100000.0 * np.arange(4)

    ds = _axes_dataset(x, y, _metres_attrs("x"), _metres_attrs("y"), {"crs": STEREO_CF}, "crs")
    (v,) = get_variables(ds)

    spec = v.xr_grid.grid_spec
    assert spec["type"] == "regular_xy"
    assert "+proj=stere" in spec["projection"]["source"]
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (4, 6)

    from pyproj import CRS

    ref_lat, ref_lon = _plane_latlons(CRS.from_proj4(STEREO_PROJ4), x, y)
    lat, lon = v.xr_grid.latlons
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)

    ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
    _assert_close_latlons(ek_lat, ek_lon, ref_lat, ref_lon)


@pytest.mark.parametrize("grid_mapping", ["laea: x y geo: lon lat", "geo: lon lat laea: x y"])
def test_xarray_grid_expanded_form_of_grid_mapping(grid_mapping):
    # the expanded form of the attribute names each mapping with the coordinates
    # it locates: whichever order they are spelled in, the mapping paired with
    # the axes of the plane is the one the grid is built from
    x = 4321000.0 + 5000.0 * np.arange(6)
    y = 3210000.0 - 5000.0 * np.arange(4)

    ds = _axes_dataset(
        x,
        y,
        _metres_attrs("x"),
        _metres_attrs("y"),
        {"laea": dict(LAEA_CF, proj4_params=LAEA_PROJ4), "geo": GEOGRAPHIC_CF},
        grid_mapping,
    )
    (v,) = get_variables(ds)

    spec = v.xr_grid.grid_spec
    assert spec["type"] == "regular_xy"
    # the projection of the mapping paired with x and y, never the other one
    assert spec["projection"] == {"type": "proj", "source": LAEA_PROJ4}
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (4, 6)

    from pyproj import CRS

    ref_lat, ref_lon = _plane_latlons(CRS.from_proj4(LAEA_PROJ4), x, y)
    lat, lon = v.xr_grid.latlons
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)


def test_xarray_grid_geostationary_past_the_limb_falls_back():
    # angles wider than the disk a perspective point height can see: pyproj
    # computes no points for the outer ones, no gridspec can reproduce them and
    # the grid keeps its unstructured points -- detecting it must not raise
    angles = (np.arange(11) - 5) * 0.04

    ds = _axes_dataset(
        angles,
        angles[::-1],
        {"standard_name": "projection_x_angular_coordinate", "units": "radian"},
        {"standard_name": "projection_y_angular_coordinate", "units": "radian"},
        {"crs": GEOS_CF},
        "crs",
    )
    (v,) = get_variables(ds)

    assert v.xr_grid.grid_spec is None
    assert v.ek_grid.type == "unstructured_ll"
    assert v.ek_grid.shape == (121,)

    # the point under the satellite, at least, is where the disk is centred
    lat, lon = v.xr_grid.latlons
    centre = 5 * 11 + 5
    assert np.isfinite(lat[centre]) and np.isfinite(lon[centre])
    assert abs(lat[centre]) <= 1e-6
    assert abs(lon[centre] + 89.5) <= 1e-6


def _index_latlons(ds):
    """The 1D ``latitude``/``longitude`` of a sample, in the order the data holds them."""
    return tuple(np.asarray(ds[name].values, dtype=np.float64) for name in ("latitude", "longitude"))


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
@pytest.mark.parametrize(
    "name,scheme,spec",
    [pytest.param(*entry) for entry in HEALPIX_FILES],
    ids=[entry[0] for entry in HEALPIX_FILES],
)
def test_xarray_grid_cf_healpix_files(name, scheme, spec):
    # a CF healpix file holding every index of the level-2 sphere is the eckit
    # HEALPix grid itself: the spec names the indexing scheme, and the grid
    # iterates its cells in the increasing index order the file holds them in
    path = get_test_data(name, subfolder="xr")

    with xr.open_dataset(path) as ds:
        (v,) = get_variables(ds)

        assert v.geo_dims == ("healpix_index",)
        assert v.xr_grid.grid_spec == spec
        assert v.ek_grid.type == "HEALPix"
        assert v.ek_grid.spec == spec
        assert v.ek_grid.shape == (192,)

        lat, lon = v.xr_grid.latlons
        ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
        file_lat, file_lon = _index_latlons(ds)

        # the points of the grid, in the order of the data, are the cell centres
        # of the scheme; the file's own coordinates, computed independently (and
        # checked against healpy when the file was made), say the same
        _assert_close_latlons(lat, lon, ek_lat, ek_lon, atol=1e-6)
        _assert_close_latlons(ek_lat, ek_lon, file_lat, file_lon, atol=1e-6)


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
def test_xarray_grid_cf_healpix_subset_file():
    # an eckit HEALPix grid knows no sub-area (its spec ignores an area), so the
    # file holding cells 100 to 259 of the nested level-3 sphere keeps the
    # unstructured scatter of the cell centres its indices name
    path = get_test_data("cf_healpix_subset.nc", subfolder="xr")

    with xr.open_dataset(path) as ds:
        (v,) = get_variables(ds)

        assert v.geo_dims == ("healpix_index",)
        assert v.xr_grid.grid_spec is None
        assert v.ek_grid.type == "unstructured_ll"
        assert v.ek_grid.shape == (160,)

        index = np.asarray(ds["healpix_index"].values, dtype=np.int64)
        assert bool(np.all(np.diff(index) > 0)) and index[0] == 100 and index[-1] == 259

        lat, lon = v.xr_grid.latlons
        ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
        file_lat, file_lon = _index_latlons(ds)

        _assert_close_latlons(lat, lon, ek_lat, ek_lon, atol=1e-6)
        _assert_close_latlons(ek_lat, ek_lon, file_lat, file_lon, atol=1e-6)

        # the centres follow the index of the file, cell for cell
        from eckit.geo import Grid as EckitGrid

        full = EckitGrid({"grid": "H8", "order": "nested"})
        full_lat, full_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in full.to_latlons())
        _assert_close_latlons(lat, lon, full_lat[index], full_lon[index], atol=1e-6)
