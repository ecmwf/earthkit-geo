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

from earthkit.geo.grids.xarray.grid_spec import (
    cf_mapping_attributes,
    proj_projection,
    projection_plane_scale,
    swiss_projection,
)
from earthkit.geo.grids.xarray.guesser import DefaultCoordinateGuesser, cf_reference, parse_grid_mapping
from earthkit.geo.grids.xarray.loader import auxiliary_names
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

# the geostationary mapping of the MSG SEVIRI sample: the full disk over 0
# degrees, on its own reference ellipsoid, with a "units" attribute which is
# no unit at all and the sweep of its angles along the y axis
SEVIRI_CF = {
    "grid_mapping_name": "geostationary",
    "latitude_of_projection_origin": 0.0,
    "longitude_of_projection_origin": 0.0,
    "perspective_point_height": 35785831.0,
    "sweep_angle_axis": "y",
    "semi_major_axis": 6378169.0,
    "semi_minor_axis": 6356583.8,
    "false_easting": 0.0,
    "false_northing": 0.0,
    "units": "None",
}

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
    grid_mapping : str or None
        The value of the data variable's ``grid_mapping`` attribute. None writes no
        attribute at all, for a dataset which holds no mapping to name.

    Returns
    -------
    xr.Dataset
        The dataset, with a data variable "a" indexed ``(y, x)``.
    """
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)

    attrs = {} if grid_mapping is None else {"grid_mapping": grid_mapping}

    ds = xr.Dataset(
        {
            "a": xr.Variable(
                ["y", "x"],
                np.arange(len(x) * len(y), dtype=np.float64).reshape(len(y), len(x)),
                attrs=attrs,
            )
        },
        coords={
            "x": (["x"], x, dict(x_attrs)),
            "y": (["y"], y, dict(y_attrs)),
        },
    )
    for name, mapping_attrs in mappings.items():
        ds[name] = xr.DataArray(0.0, attrs=dict(mapping_attrs))

    return ds


def _metres_attrs(axis):
    """The CF attributes of a projection coordinate in the metres of the plane."""
    return {"standard_name": f"projection_{axis}_coordinate", "units": "m"}


# the detections of the projected samples, per file:
#   "xy" — a regular_xy gridspec whose points are the file's own 2D lat/lon field
#   "spec" — a regular_xy gridspec, checked against the points the grid computes
#       from its axes and mapping, the file holding no usable lat/lon field of
#       its own to compare with (either no field at all, or one filled with the
#       netCDF default fill, whose points are then computed from x/y instead)
#   "geos" — a regular_xy gridspec on the disc of a geostationary instrument:
#       the points are computed from the two 1D axes of the file, and the square
#       a full scan is written as reaches past the limb, so its corners are NaN
#       in the grid's latlons while the eckit grid, which cannot hold a gap,
#       answers them with points of its own making; the spec is checked against,
#       and agrees with, the points on the disc (see _GEOS_MATCH_ATOL)
#   "ll" — a regular lat/lon grid, geographic or rotated, as it always was
#   "fallback" — no gridspec: the grid keeps its unstructured points
XY = "xy"
SPEC = "spec"
GEOS = "geos"
LL = "ll"
FALLBACK = "fallback"

# eckit 2.5.1.38 dies on the .spec of a geostationary regular_xy grid whose scan
# reaches past the limb: BoundingBox::extend takes the box of the grid's own
# latitudes and longitudes, the off-disc ones are NaN, and the uncaught assertion
# "Assertion failed: min_.lon() <= max_.lon() && min_.lat() <= max_.lat()"
# (eckit/src/eckit/geo/area/BoundingBox.cc:69) ends the process. src will not claim
# a spec its eckit grid cannot echo, so such a grid keeps its unstructured treatment
# (the abort guard of _grid_spec_matches) and the samples below, whose scans hold
# off-disc points, are marked. The geostationary samples whose points all sit on the
# disc are claimed, and unmarked; the fix belongs in eckit, in answering a bounding
# box of points it does not have
ECKIT_OFF_DISC_SPEC = (
    "gdal_geos_rad.nc",
    "gdal_geos_microradian.nc",
    "MSG3-SEVI-MSG15-0100.nc",
)


def _eckit_off_disc_mark(name):
    """The xfail mark of a geostationary sample whose scan holds points off the disc."""
    if name not in ECKIT_OFF_DISC_SPEC:
        return ()
    return pytest.mark.xfail(
        strict=True,
        run=True,
        reason=(
            f"eckit 2.5.1.38 aborts — 'Assertion failed: min_.lon() <= max_.lon() && "
            f"min_.lat() <= max_.lat()' (BoundingBox.cc:69) — when the .spec of a geostationary "
            "regular_xy grid with off-disc points is read, so src claims no spec for "
            f"{name} and its grid keeps its unstructured treatment (needs eckit to answer "
            "a bounding box of the points it does not have)"
        ),
    )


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
    # its lat/lon field is the netCDF default fill: the points are the ones the
    # grid mapping computes from the file's x and y axes, a 3 x 4 mesh of them
    ("gdal_expanded_form_of_grid_mapping.nc", SPEC, (3, 4), None),
    ("gdal_geos_microradian.nc", GEOS, (11, 11), None),
    ("gdal_geos_rad.nc", GEOS, (11, 11), None),
    ("gdal_MODIS_ARRAY.nc", SPEC, (4, 4), None),
    ("gdal_polar_stero_variant_a.nc", SPEC, (2, 2), None),
    ("gdal_polar_stero_variant_b.nc", SPEC, (2, 2), None),
    ("ice_lambert_azimuthal_nh.nc", XY, (432, 432), ("lat", "lon")),
    ("ice_lambert_azimuthal_sh.nc", XY, (432, 432), ("lat", "lon")),
    # the MSG SEVIRI full disk: a quarter of its 3712 x 3712 points sit off
    # the disc its mapping sees, NaN in the grid's own latlons, and the rest
    # detect the regular_xy grid
    ("MSG3-SEVI-MSG15-0100.nc", GEOS, (3712, 3712), None),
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
    [pytest.param(*entry, marks=_eckit_off_disc_mark(entry[0])) for entry in PROJECTED_FILES],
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

            if expected in (XY, SPEC, GEOS):
                assert isinstance(spec, dict)
                assert spec["type"] == "regular_xy"
                assert spec["projection"]["type"] == "proj"
                assert v.ek_grid.type == "regular_xy"
                assert v.ek_grid.shape == shape
                assert v.xr_grid.grid_type == "regular_xy"

            elif expected == LL:
                assert spec is not None
                assert v.ek_grid.type == "regular_ll"
                assert v.ek_grid.shape == shape
                assert v.xr_grid.grid_type == "regular_ll"

            else:
                assert spec is None
                assert v.ek_grid.type == "unstructured_ll"
                assert v.ek_grid.shape == shape
                # no gridspec: None for points held in two dimensions,
                # "unstructured" for a list of points
                assert v.xr_grid.grid_type == (None if len(v.geo_dims) == 2 else "unstructured")

            lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)
            ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())

            # a point the grid has no coordinate for is NaN: never an infinity,
            # never the netCDF default fill, and never one value on its own
            assert not np.isinf(lat).any()
            assert not np.isinf(lon).any()
            assert np.array_equal(np.isnan(lat), np.isnan(lon))
            present = ~np.isnan(lat)
            assert np.all(np.abs(lat[present]) <= 90.0)

            if expected in (XY, LL):
                # the eckit grid of the spec holds the points of the file itself
                names = latlon_names or ("latitude", "longitude")
                _assert_close_latlons(ek_lat, ek_lon, *_file_latlons(ds, names))
                # and the grid's own computations agree with them
                _assert_close_latlons(lat, lon, ek_lat, ek_lon)

            elif expected == SPEC:
                # the file holds no usable lat/lon of its own: the spec reproduces,
                # point for point, what the grid computes from its axes
                assert present.all()
                _assert_close_latlons(lat, lon, ek_lat, ek_lon)

            elif expected == GEOS:
                # the spec reproduces, within the tolerance the limb leaves
                # (_GEOS_MATCH_ATOL), every point the disc holds; the off-disc
                # NaN are the eckit grid's own answer too, which says where the
                # projection computes no point
                assert not present.all()
                assert np.isnan(ek_lat[~present]).all() and np.isnan(ek_lon[~present]).all()
                _assert_close_latlons(lat[present], lon[present], ek_lat[present], ek_lon[present], atol=5e-3)


# the geostationary GDAL samples, per file: how many of their points fall off the
# disk the perspective point height sees, and the box the points it does see make
# (file, points, missing points, north, south, east, west)
GEOS_FILES = [
    ("gdal_geos_rad.nc", 121, 52, 47.956989, -47.956998, -36.723497, -142.276492),
    ("gdal_geos_microradian.nc", 121, 30, 59.156917, -7.084405, -76.926939, -169.585386),
]


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
@pytest.mark.parametrize(
    "name,n_points,missing,north,south,east,west",
    [pytest.param(*entry, marks=_eckit_off_disc_mark(entry[0])) for entry in GEOS_FILES],
    ids=[entry[0] for entry in GEOS_FILES],
)
def test_xarray_grid_geos_off_disk_points_are_nan(name, n_points, missing, north, south, east, west):
    # a geostationary instrument sees a disk, and these samples scan a square
    # wider than it: past the limb the projection computes no point, and the grid
    # answers with NaN. The infinity pyproj returns, and the box of infinities it
    # turns the bounding box into, are nothing any grid means anything by. The
    # gridspec these files are detected with holds that disc, and the eckit grid
    # built from it says "no point" at the same points: the gap the limb leaves
    # is kept
    path = get_test_data(name, subfolder="xr")

    with xr.open_dataset(path) as ds:
        (v,) = get_variables(ds)

        assert v.xr_grid.grid_spec is not None
        assert v.xr_grid.grid_spec["type"] == "regular_xy"
        assert v.xr_grid.grid_type == "regular_xy"
        assert v.ek_grid.type == "regular_xy"
        assert v.ek_grid.shape == (11, 11)

        lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)

        assert lat.size == n_points and lon.size == n_points
        assert not np.isinf(lat).any()
        assert not np.isinf(lon).any()
        assert not np.isclose(np.abs(lat), NETCDF_DEFAULT_FILL, rtol=1e-5).any()
        assert not np.isclose(np.abs(lon), NETCDF_DEFAULT_FILL, rtol=1e-5).any()
        assert int(np.isnan(lat).sum()) == missing
        assert int(np.isnan(lon).sum()) == missing

        present = ~np.isnan(lat)
        assert np.all(np.abs(lat[present]) <= 90.0)
        assert np.all(np.abs(lon[present]) <= 180.0)

        # the eckit grid of the spec agrees with the disc point for point, and
        # answers no point at all wherever the disc has none
        ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
        assert np.isnan(ek_lat[~present]).all() and np.isnan(ek_lon[~present]).all()
        _assert_close_latlons(lat[present], lon[present], ek_lat[present], ek_lon[present], atol=5e-3)

        # the box of the disk, and of the disk alone: a NaN bounds nothing
        assert v.xr_grid.bbox == pytest.approx((north, south, east, west), abs=1e-5)


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
def test_xarray_grid_expanded_form_file_points_come_from_xy():
    # the GDAL sample whose grid_mapping attribute is written in its expanded
    # form: its lat/lon field holds the netCDF default fill at every point, while
    # its x and y axes sit in the plane of the mapping the attribute pairs with
    # them. The fill field places nothing, so the points of the grid are those
    # axes brought back onto the globe, and the type, the gridspec, the dimension
    # order and the values are all answers about that same grid
    path = get_test_data("gdal_expanded_form_of_grid_mapping.nc", subfolder="xr")

    with xr.open_dataset(path) as ds:
        (v,) = get_variables(ds)

        g = v.xr_grid
        assert g.latlon_grid is not None and g.xy_grid is not None
        assert g._source_grid is g.xy_grid

        assert g.grid_type == "regular_xy"
        spec = g.grid_spec
        assert spec["type"] == "regular_xy"
        assert spec["grid"] == [1.0, 1.0]
        assert spec["bounding_box_xy"] == [0.0, 0.0, 3.5, 2.5]
        assert spec["order"] == "i+j+"
        assert "+proj=tmerc" in spec["projection"]["target"]

        # both grids index the data by these dimensions, in this order, so the
        # names are answered without settling which of the two holds the points
        # (see XarrayGrid.variable_dims), and they are the source grid's ones
        assert g.latlon_grid.variable_dims == g.xy_grid.variable_dims == ("y", "x")
        assert g.variable_dims == ("y", "x") == v.geo_dims
        assert g.repeated_lon_dim is None
        assert v.ek_grid.type == "regular_xy"
        assert v.ek_grid.shape == (3, 4)

        # the field of the file is what it was written with: the fill, everywhere
        assert np.allclose(np.asarray(ds["lat"].values, dtype=np.float64), NETCDF_DEFAULT_FILL, rtol=1e-9)

        lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in g.latlons)
        assert np.isfinite(lat).all() and np.isfinite(lon).all()

        # the OSGB area of validity, where its mapping places the plane
        # coordinates of the file: 49.77N 7.56W, in the English Channel
        assert np.all((lat > 49.7) & (lat < 49.8))
        assert np.all((lon > -7.6) & (lon < -7.5))

        # the eckit grid of the spec holds the same points, in the same order
        ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
        _assert_close_latlons(lat, lon, ek_lat, ek_lon, atol=1e-6)

        north, south, east, west = g.bbox
        assert north == pytest.approx(lat.max(), abs=1e-9)
        assert south == pytest.approx(lat.min(), abs=1e-9)
        assert east == pytest.approx(lon.max(), abs=1e-9)
        assert west == pytest.approx(lon.min(), abs=1e-9)


class _CountingCoordinate(np.ndarray):
    """A coordinate array which reports every read of it.

    Backing the chunks of a dask-backed xarray coordinate with this array lets
    a test see what a grid reads of it: dask fetches every block of the source
    through :meth:`__getitem__`, so a read returning more than one value is a
    piece of the coordinate loaded, while the single element a lazy index
    picks out arrives as a scalar — one element of a chunked coordinate is
    read, the whole of it is loaded. The counts land in ``counts``, under
    ``"<tag>:blocks"`` and ``"<tag>:elements"``.
    """

    def __new__(cls, values, counts, tag):
        obj = np.asarray(values, dtype=np.float64).view(cls)
        obj.counts = counts
        obj.tag = tag
        return obj

    def __getitem__(self, key):
        values = np.asarray(super().__getitem__(key))
        if values.size and getattr(self, "counts", None) is not None:
            kind = "elements" if values.ndim == 0 else "blocks"
            name = f"{self.tag}:{kind}"
            self.counts[name] = self.counts.get(name, 0) + 1
        return values

    def __array_finalize__(self, obj):
        self.counts = getattr(obj, "counts", None)
        self.tag = getattr(obj, "tag", None)


def _grid_of(ds, name):
    """The xarray grid of a variable, as a reader derives it for its fields.

    The coordinates are guessed and the grid built the way
    :func:`~earthkit.geo.grids.xarray.loader.variables` does — without the
    loader's eckit grid, whose detected spec reads every point of the
    coordinates by design, and which a reader making fields of the variables
    does not build.
    """
    guesser = DefaultCoordinateGuesser(ds)
    variable = ds[name]

    coordinates = []
    for coord in variable.coords:
        c = guesser.guess(ds[coord], coord)
        if coord not in variable.dims:
            c.is_dim = False
        coordinates.append(c)

    return guesser.grid(coordinates, variable)


def _lazy_latlons(ds, counts, chunks=(4, 5)):
    """A dataset with its 2D lat/lon coordinates backed by counting chunks."""
    import dask.array as da

    lazy = {}
    for coord in ("latitude", "longitude"):
        variable = ds[coord]
        lazy[coord] = xr.DataArray(
            da.from_array(_CountingCoordinate(variable.values, counts, coord), chunks=chunks),
            dims=variable.dims,
            attrs=variable.attrs,
            name=coord,
        )
    return ds.assign_coords(lazy)


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
def test_xarray_grid_field_construction_does_not_load_latlons():
    # a reader asks the grid which dimensions its points sit on, and which of
    # its grids is the source, when it makes a field of a variable — long before
    # it asks for a single point. The dimensions are what both of its grids name
    # alike; the source of a lat/lon grid which holds a point beside a projected
    # x/y grid is the lat/lon grid:
    # one usable pair at the heads of the coordinates proves it, and the
    # coordinate fields themselves have to stay on disk for the asking (one
    # element of each, read lazily, is all the judgement costs)
    pytest.importorskip("dask.array")

    path = get_test_data("cf_transverse_mercator.nc", subfolder="xr")

    counts = {}
    with xr.open_dataset(path) as opened:
        ds = _lazy_latlons(opened.load(), counts)

    g = _grid_of(ds, "air_temperature")
    assert g.latlon_grid is not None and g.xy_grid is not None

    # deriving the grid read nothing of either coordinate
    assert not counts

    assert g.variable_dims == ("y", "x")
    assert g.repeated_lon_dim is None
    assert g.point_order is None
    assert g._source_grid is g.latlon_grid

    # answering all of that loaded no block of either coordinate: each gave up
    # its head, one element, and nothing else
    assert counts.get("latitude:blocks", 0) == 0
    assert counts.get("longitude:blocks", 0) == 0
    assert counts.get("latitude:elements", 0) <= 1
    assert counts.get("longitude:elements", 0) <= 1

    # and the points are all there when they are asked for
    counts.clear()
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in g.latlons)
    assert counts.get("latitude:blocks") and counts.get("longitude:blocks")
    assert lat.size == 600 and lon.size == 600
    assert np.isfinite(lat).all() and np.isfinite(lon).all()

    # the kind of grid is the eckit-geo type of the gridspec detected from the
    # points, so it is not answered before they are read; with them read it
    # costs no further block
    counts.clear()
    assert g.grid_type == "regular_xy"
    assert not counts


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
def test_xarray_grid_missing_head_of_latlon_still_holds_a_point():
    # a missing value at the head of a coordinate is one point, not a verdict
    # on the grid: the sample answers nothing and the full scan decides — and a
    # field of valid points behind the hole holds a point, so the lat/lon grid
    # stays the source and keeps its dimension names and its type
    path = get_test_data("cf_transverse_mercator.nc", subfolder="xr")

    with xr.open_dataset(path) as opened:
        ds = opened.load()

    ds["latitude"].values[0, 0] = np.nan

    g = _grid_of(ds, "air_temperature")

    assert g._source_grid is g.latlon_grid
    assert g.variable_dims == ("y", "x")
    assert g.grid_type is None

    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in g.latlons)
    assert np.isnan(lat[0]) and np.isnan(lon[0])
    assert np.isfinite(lat[1:]).all() and np.isfinite(lon[1:]).all()


def _counted_values(store, name, values):
    """``values``, with a note in ``store`` that they have just been computed."""
    store[name] = store.get(name, 0) + 1
    return values


def _delayed_latlons(ds, store, missing_head=False):
    """A dataset whose 2D lat/lon coordinates are each one delayed dask task.

    A coordinate built by :func:`dask.array.from_delayed` is one block: there is
    no reading a piece of it, or one element of it, without running the task
    which computes the whole field. ``store`` counts those runs per coordinate,
    so it says whatever the grid read of either coordinate — which is what a
    grid answering the dimensions of its points must not do, a fieldlist makes
    its fields out of those names before it asks for a single point of them.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset to take the ``latitude`` and ``longitude`` coordinates of.
    store : dict
        Where the counts of the tasks land, under the name of the coordinate.
    missing_head : bool, optional
        Leave the first latitude of the field missing, the case of a coordinate
        whose head is no point: the judgement of the source grid then reads the
        whole field twice, once for the sample and once for the scan.

    Returns
    -------
    xr.Dataset
        The dataset, with the two coordinates backed by delayed tasks.
    """
    import dask.array as da
    from dask import delayed

    lazy = {}
    for coord in ("latitude", "longitude"):
        variable = ds[coord]
        values = np.asarray(variable.values, dtype=np.float64)
        if missing_head and coord == "latitude":
            values = values.copy()
            values[0, 0] = np.nan

        lazy[coord] = xr.DataArray(
            da.from_delayed(
                delayed(_counted_values)(store, coord, values),
                shape=values.shape,
                dtype=values.dtype,
            ),
            dims=variable.dims,
            attrs=variable.attrs,
            name=coord,
        )

    return ds.assign_coords(lazy)


def _dask_latlons_of(path, store, missing_head=False):
    """A dataset read from ``path``, its lat/lon coordinates delayed tasks."""
    with xr.open_dataset(path) as opened:
        return _delayed_latlons(opened.load(), store, missing_head=missing_head)


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
def test_xarray_grid_field_construction_computes_no_dask_latlons():
    # a reader names the dimensions of its fields long before it asks the grid
    # for a single point of them. Those names are the dimensions the data is
    # indexed by, which the lat/lon grid and the x/y grid of one variable both
    # hold, so the grid answers them without judging which of the two the
    # points come from — and judging that reads the coordinates, which for
    # coordinates computed by dask means computing both fields of them
    pytest.importorskip("dask.array")

    path = get_test_data("cf_transverse_mercator.nc", subfolder="xr")

    store = {}
    g = _grid_of(_dask_latlons_of(path, store), "air_temperature")

    assert g.latlon_grid is not None and g.xy_grid is not None
    assert g.latlon_grid.variable_dims == g.xy_grid.variable_dims == ("y", "x")

    # building the grid, and answering everything a fieldlist asks of it then,
    # ran no task of either coordinate
    assert g.variable_dims == ("y", "x")
    assert g.point_order is None
    assert store == {}

    # the names are the ones the source grid answers too; and settling the source
    # runs no task of either coordinate: the points of a grid which holds a spec
    # are the ones the spec computes, not the ones the file wrote
    assert g._source_grid is g.latlon_grid
    assert store == {}
    assert g.variable_dims == g._source_grid.variable_dims == ("y", "x")

    # and the points are all there when they are asked for, still with no task run
    store.clear()
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in g.latlons)
    assert store == {}
    assert lat.size == 600 and lon.size == 600
    assert np.isfinite(lat).all() and np.isfinite(lon).all()


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
def test_xarray_grid_field_construction_computes_no_dask_latlons_with_a_missing_head():
    # the worst case of the judgement over a computed coordinate: its head is no
    # point, so the sample loads the field and answers nothing, and the full scan
    # loads it again to settle the question. None of that is needed to name the
    # dimensions the points sit on, whatever the two grids' points turn out to be
    pytest.importorskip("dask.array")

    path = get_test_data("cf_transverse_mercator.nc", subfolder="xr")

    store = {}
    g = _grid_of(_dask_latlons_of(path, store, missing_head=True), "air_temperature")

    assert g.latlon_grid.variable_dims == g.xy_grid.variable_dims == ("y", "x")

    assert g.variable_dims == ("y", "x")
    assert g.point_order is None
    assert store == {}

    # and the hole at the head changes nothing about the grid behind those names:
    # the field holds points, the lat/lon grid stays the source, and it answers
    # the same dimensions the shortcut did
    assert g._source_grid is g.latlon_grid
    assert g.variable_dims == g._source_grid.variable_dims == ("y", "x")

    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in g.latlons)
    assert np.isnan(lat[0]) and np.isnan(lon[0])
    assert np.isfinite(lat[1:]).all() and np.isfinite(lon[1:]).all()


def test_xarray_grid_variable_dims_of_grids_which_disagree_name_the_source():
    # the two grids answering the same names is what lets the answer stand
    # without the source: grids which index the data differently, or which name
    # no dimension at all, take the names of the grid the points come from
    x = 4321000.0 + 5000.0 * np.arange(6)
    y = 3210000.0 - 5000.0 * np.arange(4)

    ds = _latlon_over_axes_dataset(
        x,
        y,
        np.full((4, 6), NETCDF_DEFAULT_FILL),
        np.full((4, 6), NETCDF_DEFAULT_FILL),
        mapping=dict(LAEA_CF, proj4_params=LAEA_PROJ4),
    )
    (v,) = get_variables(ds)

    g = v.xr_grid
    assert g._source_grid is g.xy_grid
    assert g.latlon_grid.variable_dims == g.xy_grid.variable_dims == ("y", "x")
    assert g.variable_dims == ("y", "x")

    # the grids index the data in different orders: the source answers
    g.latlon_grid.variable_dims = ("x", "y")
    assert g.variable_dims == ("y", "x")

    # the lat/lon grid names no dimension of its own: the source answers
    g.latlon_grid.variable_dims = None
    assert g.variable_dims == ("y", "x")

    # and neither grid names any, which is no dimension rather than the source's
    g.xy_grid.variable_dims = None
    assert g.variable_dims is None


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
    # the PROJ description of the mapping is the one eckit knows by its EPSG code
    assert proj_projection(mapping) == {"type": "proj", "target": "EPSG:3035"}


def test_proj_projection_reads_the_crs_wkt():
    from pyproj import CRS

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wkt = CRS.from_proj4(LAEA_PROJ4).to_wkt()

    projection = proj_projection(dict(LAEA_CF, crs_wkt=wkt))

    assert projection["type"] == "proj"
    assert projection["target"] == "EPSG:3035"


def test_proj_projection_reads_the_proj4_string():
    mapping = dict(LAEA_CF, proj4_string=LAEA_PROJ4)
    assert proj_projection(mapping) == {"type": "proj", "target": "EPSG:3035"}


def test_proj_projection_assembles_the_cf_parameters():
    # a mapping holding its projection in the CF parameters alone, the case of
    # the Lambert conformal NDFD samples: pyproj makes a PROJ description of them
    projection = proj_projection(dict(LAEA_CF, semi_major_axis=6378137.0, inverse_flattening=298.257223563))

    assert projection["type"] == "proj"
    assert "+proj=laea" in projection["target"]
    assert "lat_0=52" in projection["target"]


def test_proj_projection_normalises_a_crs_string():
    # a projection held by a plain string, the way GDAL and rioxarray write a
    # "crs" attribute: what pyproj makes of it, not the string itself
    projection = proj_projection(LAEA_PROJ4)

    assert projection["type"] == "proj"
    assert projection["target"] == "EPSG:3035"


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
    # the increments eckit takes as positive, and the box from the corner the
    # scan starts at, exactly, to half an increment beyond the one it ends at
    assert spec["grid"] == pytest.approx([5000.0, 5000.0])
    assert spec["bounding_box_xy"] == pytest.approx([4321000.0, 3192500.0, 4348500.0, 3210000.0])
    assert spec["projection"] == {"type": "proj", "target": "EPSG:3035"}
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
    step = 0.01 * GEOS_HEIGHT
    assert spec["type"] == "regular_xy"
    # the axes, in the metres the angles scan: positive increments, the box from
    # the corner the scan starts at to half an increment past the one it ends at
    assert spec["grid"] == pytest.approx([step, step])
    assert spec["bounding_box_xy"] == pytest.approx([-5 * step, -5.5 * step, 5.5 * step, 5 * step])
    assert "+proj=geos" in spec["projection"]["target"]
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
    assert "+proj=stere" in spec["projection"]["target"]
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
    assert spec["projection"] == {"type": "proj", "target": "EPSG:3035"}
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (4, 6)

    from pyproj import CRS

    ref_lat, ref_lon = _plane_latlons(CRS.from_proj4(LAEA_PROJ4), x, y)
    lat, lon = v.xr_grid.latlons
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)


def _decoded_like(ds, variable="a"):
    """A dataset as ``xr.open_dataset(..., decode_coords="all")`` leaves it.

    xarray turns the grid mapping a variable refers to into a coordinate of the
    dataset, and moves the reference naming it out of the attributes of the
    referring variable, which describe the data, into its encoding, which
    describes how the data was read: nothing else about the dataset changes.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset, written the way a file holds it: the reference among the
        attributes of the variable, the mapping among its data variables.
    variable : str
        The name of the variable carrying the reference.

    Returns
    -------
    xr.Dataset
        The dataset, with the reference in the encoding of the variable and the
        mappings it names among the coordinates.
    """
    ds = ds.copy()

    ref = ds[variable].attrs.pop("grid_mapping", None)
    if ref is None:
        return ds

    ds[variable].encoding["grid_mapping"] = ref
    for name, _ in parse_grid_mapping(ref):
        if name in ds.data_vars:
            ds = ds.set_coords(name)

    return ds


# a projected grid, its mapping referred to the plain way and the expanded way:
# (the grid_mapping attribute, the mappings it names, the one which locates the
# axes of the plane and is therefore the one the grid is built from)
PLAIN = "crs"
EXPANDED_FIRST = "laea: x y geo: lon lat"
EXPANDED_LAST = "geo: lon lat laea: x y"

PROJECTIONS = [
    (PLAIN, {"crs": dict(LAEA_CF, proj4_params=LAEA_PROJ4)}, "crs"),
    (EXPANDED_FIRST, {"laea": dict(LAEA_CF, proj4_params=LAEA_PROJ4), "geo": GEOGRAPHIC_CF}, "laea"),
    (EXPANDED_LAST, {"laea": dict(LAEA_CF, proj4_params=LAEA_PROJ4), "geo": GEOGRAPHIC_CF}, "laea"),
]


@pytest.mark.parametrize("grid_mapping,mappings,picked", PROJECTIONS, ids=["plain", "expanded first", "expanded last"])
def test_xarray_grid_grid_mapping_reference_in_the_encoding(grid_mapping, mappings, picked):
    # the reference to a grid mapping decoded into a coordinate sits in the encoding
    # of the variable which refers to it and in nowhere else: read there as well, a
    # dataset opened with decode_coords="all" describes the same grid as the file it
    # came from — and so does one variable of it, which keeps its mapping coordinate
    x = 4321000.0 + 5000.0 * np.arange(6)
    y = 3210000.0 - 5000.0 * np.arange(4)

    ds = _axes_dataset(x, y, _metres_attrs("x"), _metres_attrs("y"), mappings, grid_mapping)
    decoded = _decoded_like(ds)

    assert "grid_mapping" not in decoded["a"].attrs
    assert decoded["a"].encoding["grid_mapping"] == grid_mapping

    # the resolver reads the reference where xarray left it, and picks from it the
    # mapping which locates the coordinates it is given
    guesser = DefaultCoordinateGuesser(decoded)
    assert guesser._grid_mapping(decoded["a"], coord_names=("x", "y")) == dict(decoded[picked].attrs)

    (in_attrs,) = get_variables(ds)
    assert in_attrs.xr_grid.grid_spec is not None

    with warnings.catch_warnings():
        # every mapping any variable refers to is one of the dataset's own
        warnings.simplefilter("error", UserWarning)
        (in_encoding,) = get_variables(decoded)
        (of_variable,) = get_variables(decoded["a"].to_dataset())

    for v in (in_encoding, of_variable):
        assert v.name == "a"
        assert v.xr_grid.grid_type == "regular_xy"
        assert v.xr_grid.grid_spec == in_attrs.xr_grid.grid_spec
        assert v.xr_grid.grid_spec["projection"] == {"type": "proj", "target": "EPSG:3035"}
        assert v.xr_grid.variable_dims == ("y", "x")
        assert v.geo_dims == ("y", "x")
        assert v.ek_grid.type == "regular_xy"
        assert v.ek_grid.shape == (4, 6)

    from pyproj import CRS

    ref_lat, ref_lon = _plane_latlons(CRS.from_proj4(LAEA_PROJ4), x, y)
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in in_encoding.xr_grid.latlons)
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)


def test_cf_reference_from_the_attributes_or_the_encoding():
    # a CF reference is the attribute of a variable naming other variables of the
    # object it sits in: the attributes hold it, unless xarray has moved it to the
    # encoding, and an attribute which is no reference at all is not read for one
    def referred():
        return xr.DataArray(0.0, name="a")

    variable = referred()
    variable.attrs["grid_mapping"] = "crs"
    assert cf_reference(variable, "grid_mapping") == "crs"

    variable = referred()
    variable.encoding["grid_mapping"] = " crs "
    assert cf_reference(variable, "coordinates") is None
    assert cf_reference(variable, "grid_mapping") == " crs "

    # the attributes win, whatever the encoding holds
    variable = referred()
    variable.attrs["grid_mapping"] = "first"
    variable.encoding["grid_mapping"] = "second"
    assert cf_reference(variable, "grid_mapping") == "first"

    # and an attribute which names nothing refers to nothing
    for value in ("", "   ", None, 42, b"crs", ["crs"]):
        variable = referred()
        variable.attrs["grid_mapping"] = value
        variable.encoding["grid_mapping"] = value
        assert cf_reference(variable, "grid_mapping") is None, value


def test_auxiliary_names_from_the_attributes_or_the_encoding():
    # the variables a dataset declares auxiliary are named by the referring
    # attributes of its variables, wherever xarray left them: a mapping decoded into
    # a coordinate is still no data of its own, and neither are the bounds or the
    # climatology an encoded reference names
    x = 4321000.0 + 5000.0 * np.arange(6)
    y = 3210000.0 - 5000.0 * np.arange(4)

    ds = _axes_dataset(
        x, y, _metres_attrs("x"), _metres_attrs("y"), {"crs": dict(LAEA_CF, proj4_params=LAEA_PROJ4)}, PLAIN
    )

    # the mapping the data variable refers to, and nothing else: the axes indexing
    # it are its own dimensions, not variables it declares auxiliary
    assert auxiliary_names(ds) == {"crs"}
    assert auxiliary_names(_decoded_like(ds)) == {"crs"}

    encoded = ds.copy()
    encoded["a"].encoding["coordinates"] = "extra"
    encoded["a"].encoding["bounds"] = "a_bounds"
    encoded["a"].encoding["climatology"] = "a_climatology"
    assert auxiliary_names(encoded) == {"crs", "extra", "a_bounds", "a_climatology"}


def test_xarray_grid_missing_grid_mapping_is_reported_once():
    # the mapping a variable refers to can be no variable of the object it is read
    # from: the default decoding of a file keeps it a data variable, and selecting
    # one variable of the dataset leaves it behind. The grid then comes from the
    # coordinates alone, as it always did — but losing the projection silently is
    # no answer the user meant, so the variable says once what is missing, and what
    # would have kept it
    x = 4321000.0 + 5000.0 * np.arange(6)
    y = 3210000.0 - 5000.0 * np.arange(4)

    from pyproj import CRS

    lat_field, lon_field = _plane_latlons(CRS.from_proj4(LAEA_PROJ4), x, y)
    ds = _latlon_over_axes_dataset(
        x,
        y,
        lat_field.reshape(4, 6),
        lon_field.reshape(4, 6),
        mapping=dict(LAEA_CF, proj4_params=LAEA_PROJ4),
    )

    # the dataset as one of its own variables holds it: the reference is there, the
    # mapping it names is not
    alone = ds.drop_vars(["crs"])["a"].to_dataset()

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        (v,) = get_variables(alone)

    reported = [w for w in caught if issubclass(w.category, UserWarning)]
    assert len(reported) == 1

    message = str(reported[0].message)
    assert "'crs'" in message
    assert "promote_grid_mappings" in message
    assert "decode_coords" in message
    assert "reduced Gaussian" in message

    # the fallback is the one the coordinates always gave: no projection, the
    # points of the file's own lat/lon field
    assert v.xr_grid.grid_spec is None
    assert v.ek_grid.type == "unstructured_ll"
    assert v.geo_dims == ("y", "x")

    # and nothing else is consulted for a reference which names nothing: the same
    # variable beside two scalar candidates the guesser would take for a mapping if
    # it went looking for one, and would refuse to choose between at all
    candidates = alone.copy()
    candidates["first_candidate"] = xr.DataArray(0.0, attrs=dict(GEOGRAPHIC_CF))
    candidates["second_candidate"] = xr.DataArray(0.0, attrs={"spatial_ref": "no crs at all"})

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        (unprobed,) = get_variables(candidates)

    assert len([w for w in caught if issubclass(w.category, UserWarning)]) == 1
    assert unprobed.xr_grid.grid_spec is None
    assert unprobed.ek_grid.type == "unstructured_ll"

    # the two are no answer to a variable which refers to no mapping either: the
    # guess is only refused where there was no reference to settle it
    unreferring = candidates.copy()
    del unreferring["a"].attrs["grid_mapping"]

    with pytest.raises(ValueError, match="Multiple candidates for 'grid_mapping'"):
        get_variables(unreferring)

    # and a dataset which does hold its mappings has nothing to report: the same
    # variable of the complete dataset is the projection its mapping describes
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        (whole,) = get_variables(ds)

    assert whole.xr_grid.grid_spec["type"] == "regular_xy"
    assert whole.xr_grid.grid_spec["projection"] == {"type": "proj", "target": "EPSG:3035"}
    assert whole.ek_grid.type == "regular_xy"

    # once per variable which refers to the missing mapping, and once again per
    # call: two variables of one object are two variables to report, and another
    # look at them is another answer the user was not given yet
    pair = ds.drop_vars(["crs"])
    pair["b"] = pair["a"].copy()  # the same reference, and the same mapping to miss
    assert pair["b"].attrs == pair["a"].attrs

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        get_variables(pair)
        first = [str(w.message) for w in caught]
        caught.clear()
        get_variables(pair)
        again = [str(w.message) for w in caught]

    assert len(first) == 2, first
    assert sorted(message.split(" of variable ")[1][:3] for message in first) == ["'a'", "'b'"], first
    assert again == first

    # and a variable which refers to no mapping at all has nothing to miss
    plain = xr.Dataset(
        {
            "a": (["lat", "lon"], np.zeros((3, 4))),
        },
        coords={
            "lat": (["lat"], np.arange(3.0), {"standard_name": "latitude", "units": "degrees_north"}),
            "lon": (["lon"], np.arange(4.0), {"standard_name": "longitude", "units": "degrees_east"}),
        },
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        (unreferred,) = get_variables(plain)
    assert unreferred.xr_grid.grid_type == "regular_ll"


def test_xarray_grid_geostationary_past_the_limb_falls_back():
    # angles wider than the disk a perspective point height can see: pyproj
    # computes no points for the outer ones, and here they are the majority —
    # a minority of on-disk points cannot vouch for the whole grid, so no
    # gridspec is claimed and the grid keeps its unstructured points (see
    # _grid_spec_matches); detecting it must not raise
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
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)
    centre = 5 * 11 + 5
    assert np.isfinite(lat[centre]) and np.isfinite(lon[centre])
    assert abs(lat[centre]) <= 1e-6
    assert abs(lon[centre] + 89.5) <= 1e-6

    # and the points past the limb are NaN: the infinity pyproj answers with is
    # no coordinate, and a grid which cannot place a point says so with a NaN
    assert not np.isinf(lat).any()
    assert not np.isinf(lon).any()
    corners = [0, 10, 110, 120]
    assert np.isnan(lat[corners]).all()
    assert np.isnan(lon[corners]).all()

    # the bounding box is the disk the grid does hold, not the NaN around it
    present = ~np.isnan(lat)
    north, south, east, west = v.xr_grid.bbox
    assert north == pytest.approx(lat[present].max())
    assert south == pytest.approx(lat[present].min())
    assert east == pytest.approx(lon[present].max())
    assert west == pytest.approx(lon[present].min())
    assert np.isfinite([north, south, east, west]).all()


@pytest.mark.xfail(
    raises=TypeError,
    strict=True,
    run=True,
    reason=(
        "eckit 2.5.1.38 aborts — 'Assertion failed: min_.lon() <= max_.lon() && "
        "min_.lat() <= max_.lat()' (BoundingBox.cc:69) — when the .spec of a geostationary "
        "regular_xy grid with off-disc points is read, so src claims no spec for this scan "
        "past the limb and its grid keeps its unstructured treatment (needs eckit to answer "
        "a bounding box of the points it does not have)"
    ),
)
def test_xarray_grid_geostationary_full_disk_with_off_disk_corners_is_detected():
    # the shape of the MSG SEVIRI sample, small and synthetic: regular 1D x/y
    # axes in the metres of the plane over the full disk, no lat/lon field, and
    # a scan square whose corners reach past the limb. The points the disk holds
    # are the majority and detect the regular_xy grid; the corners are no points
    # of the projection, and stay NaN in the latlons of both grids
    step = (5568748.230366492 + 5565747.827225131) / 10
    x = -5568748.230366492 + step * np.arange(11)
    y = 5568748.230366492 - step * np.arange(11)

    ds = _axes_dataset(x, y, _metres_attrs("x"), _metres_attrs("y"), {"crs": SEVIRI_CF}, "crs")
    (v,) = get_variables(ds)

    spec = v.xr_grid.grid_spec
    assert spec["type"] == "regular_xy"
    assert spec["grid"] == pytest.approx([step, step])
    assert spec["bounding_box_xy"] == pytest.approx([x[0], y[-1] - step / 2, x[-1] + step / 2, y[0]])
    assert spec["projection"]["type"] == "proj"
    assert "+proj=geos" in spec["projection"]["target"]
    assert v.xr_grid.grid_type == "regular_xy"
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (11, 11)

    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)

    # the corners of the square are off the disk and no coordinates, the centre
    # is on it, and a point is never half missing
    corners = [0, 10, 110, 120]
    centre = 5 * 11 + 5
    assert np.isnan(lat[corners]).all() and np.isnan(lon[corners]).all()
    assert np.isfinite(lat[centre]) and np.isfinite(lon[centre])
    present = ~np.isnan(lat)
    assert np.array_equal(present, ~np.isnan(lon))
    assert int(present.sum()) * 2 > lat.size

    # the eckit grid of the spec agrees with the disk within the limb tolerance,
    # and says "no point" where the disk has none
    ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
    assert np.isnan(ek_lat[~present]).all() and np.isnan(ek_lon[~present]).all()
    _assert_close_latlons(lat[present], lon[present], ek_lat[present], ek_lon[present], atol=5e-3)


def test_grid_spec_matches_geos_mask_accepts_the_disk_and_rejects_a_wrong_mapping():
    # the masked point check itself: with allow_missing the NaN the limb leaves
    # take no part, and a spec whose on-disk points agree passes — but it must
    # still be the projection of the data: a perspective point height off by 1%
    # moves them by a tenth of a degree, which no tolerance of the fitted axes
    # lets through. Without allow_missing, the answer every non-geostationary
    # caller gets, the same NaN still veto the very same spec
    from pyproj import CRS

    from earthkit.geo.grids.xarray.grid import _GEOS_MATCH_ATOL, _grid_spec_matches
    from earthkit.geo.grids.xarray.grid_spec import regular_xy_grid_spec

    x = -4500000.0 + 900000.0 * np.arange(11)
    y = x[::-1]

    ref_lat, ref_lon = _plane_latlons(CRS.from_cf(GEOS_CF), x, y)
    off = ~np.isfinite(ref_lat) | ~np.isfinite(ref_lon)
    assert off.any() and int(off.sum()) * 2 < ref_lat.size
    lat = np.where(off, np.nan, ref_lat)
    lon = np.where(off, np.nan, ref_lon)

    spec = regular_xy_grid_spec(x, y, proj_projection(GEOS_CF))
    assert spec is not None
    shape = (len(y), len(x))

    assert _grid_spec_matches(spec, shape, lat, lon, allow_missing=True, atol=_GEOS_MATCH_ATOL)

    # the strict check, as every non-geostationary caller runs it, never passes
    # on a NaN — the missing points veto a spec which would otherwise agree
    assert not _grid_spec_matches(spec, shape, lat, lon)

    # and a wrong geostationary mapping is rejected by the masked check itself
    wrong = proj_projection(dict(GEOS_CF, perspective_point_height=1.01 * GEOS_HEIGHT))
    bad_spec = regular_xy_grid_spec(x, y, wrong)
    assert not _grid_spec_matches(bad_spec, shape, lat, lon, allow_missing=True, atol=_GEOS_MATCH_ATOL)


def test_grid_spec_matches_geos_mask_rejects_a_minority_of_on_disk_points():
    # the mask must vouch for the grid at at least half of all the points: the
    # limb test's angles hold a spec true to the mapping at their on-disk points
    # and still cannot be taken for the grid, because the majority of them sits
    # past the limb (which is why the same dataset falls back in
    # test_xarray_grid_geostationary_past_the_limb_falls_back)
    from pyproj import CRS

    from earthkit.geo.grids.xarray.grid import _GEOS_MATCH_ATOL, _grid_spec_matches
    from earthkit.geo.grids.xarray.grid_spec import regular_xy_grid_spec

    a = (np.arange(11) - 5) * 0.04 * GEOS_HEIGHT

    ref_lat, ref_lon = _plane_latlons(CRS.from_cf(GEOS_CF), a, a[::-1])
    off = ~np.isfinite(ref_lat) | ~np.isfinite(ref_lon)
    assert int(off.sum()) * 2 > ref_lat.size  # a minority on the disk
    lat = np.where(off, np.nan, ref_lat)
    lon = np.where(off, np.nan, ref_lon)

    spec = regular_xy_grid_spec(a, a[::-1], proj_projection(GEOS_CF))
    shape = (len(a), len(a))

    # the points on the disk do agree with the spec, point for point — it is
    # the minority mask alone which refuses them
    from earthkit.geo.grids.utils.spec_form import eckit_grid_from_spec

    # a dict spec goes over to eckit as its own JSON: its dict reader refuses a
    # nested string which starts with "+" (see eckit_grid_from_spec)
    ek_lat, ek_lon = (np.asarray(v, dtype=np.float64).reshape(-1) for v in eckit_grid_from_spec(spec).to_latlons())
    on = ~off
    assert np.max(np.abs(ek_lat[on] - lat[on])) <= _GEOS_MATCH_ATOL
    dlon = np.max(np.abs((ek_lon[on] - lon[on] + 180.0) % 360.0 - 180.0))
    assert dlon <= _GEOS_MATCH_ATOL

    # and the check still fails: fewer than half of all the points vouch for
    # the grid
    assert not _grid_spec_matches(spec, shape, lat, lon, allow_missing=True, atol=_GEOS_MATCH_ATOL)


NETCDF_DEFAULT_FILL = 9.969209968386869e36


def _latlon_over_axes_dataset(x, y, lat_field, lon_field, mapping=None):
    """A dataset holding a 2D lat/lon field over the 1D axes of a projection plane.

    Parameters
    ----------
    x : Any
        The values of the x axis of the plane, in metres.
    y : Any
        The values of the y axis of the plane, in metres.
    lat_field : Any
        The 2D ``(y, x)`` latitude coordinate of the data.
    lon_field : Any
        The 2D ``(y, x)`` longitude coordinate of the data.
    mapping : dict, optional
        The grid mapping attributes to hold on a scalar "crs" variable the data
        refers to, the plane's axes with it. None, the default, leaves the
        dataset with the lat/lon field alone: no x/y grid to fall back on, and no
        mapping for the data to refer to.

    Returns
    -------
    xr.Dataset
        The dataset, with a data variable "a" indexed ``(y, x)``.
    """
    ds = _axes_dataset(
        x,
        y,
        _metres_attrs("x"),
        _metres_attrs("y"),
        {"crs": mapping} if mapping is not None else {},
        None if mapping is None else "crs",
    )

    return ds.assign_coords(
        lat=(["y", "x"], np.asarray(lat_field), {"standard_name": "latitude", "units": "degrees_north"}),
        lon=(["y", "x"], np.asarray(lon_field), {"standard_name": "longitude", "units": "degrees_east"}),
    )


def test_xarray_grid_netcdf_default_fill_becomes_nan():
    # the fill netcdf-c writes for a float coordinate it never filled in, with no
    # _FillValue or missing_value attribute for xarray to mask it by: no
    # coordinate, and no point of the grid either
    shape = (2, 3)
    lat_field = np.full(shape, NETCDF_DEFAULT_FILL)
    lon_field = np.full(shape, NETCDF_DEFAULT_FILL)
    lat_field[0, 0] = 1.0
    lon_field[0, 0] = 2.0

    ds = _latlon_over_axes_dataset(np.arange(3.0), np.arange(2.0), lat_field, lon_field)
    (v,) = get_variables(ds)

    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)

    assert lat[0] == 1.0 and lon[0] == 2.0
    assert np.isnan(lat[1:]).all()
    assert np.isnan(lon[1:]).all()

    # the single point the field does hold is a point of the grid: with nothing
    # else to fall back on the grid keeps its unstructured treatment of it
    assert v.xr_grid.grid_spec is None
    assert v.ek_grid.type == "unstructured_ll"
    assert v.ek_grid.shape == (6,)


def test_xarray_grid_netcdf_default_fill_becomes_nan_in_single_precision():
    # the same fill as a float32 file holds it: rounded to the single precision of
    # the coordinate, it is still the fill and still no coordinate
    lat_axis = np.array([50.0, NETCDF_DEFAULT_FILL], dtype=np.float32)
    lon_axis = np.array([-10.0, NETCDF_DEFAULT_FILL], dtype=np.float32)

    ds = xr.Dataset(
        {"a": (["lat", "lon"], np.zeros((2, 2)), {"coordinates": "lat lon"})},
        coords={
            "lat": (["lat"], lat_axis, {"standard_name": "latitude", "units": "degrees_north"}),
            "lon": (["lon"], lon_axis, {"standard_name": "longitude", "units": "degrees_east"}),
        },
    )
    (v,) = get_variables(ds)

    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)

    # a mesh of the two axes, and a point is never half missing: the second
    # latitude goes with the second longitude, and the longitudes of the missing
    # row are missing points too, wherever they sit in the order of the mesh
    assert lat[0] == 50.0 and lon[0] == -10.0
    assert np.isnan(lat[1:]).all()
    assert np.isnan(lon[1:]).all()


def test_xarray_grid_one_valid_point_keeps_the_latlon_grid():
    # the fallback to the points computed from x/y is for a lat/lon field which
    # holds no point at all: one real coordinate is a field worth keeping, and
    # its gridspec is fitted to the mesh of the axes it lives on
    x = 4321000.0 + 5000.0 * np.arange(6)
    y = 3210000.0 - 5000.0 * np.arange(4)

    from pyproj import CRS

    ref_lat, ref_lon = _plane_latlons(CRS.from_proj4(LAEA_PROJ4), x, y)
    lat_field = ref_lat.reshape(4, 6)
    lon_field = ref_lon.reshape(4, 6)
    lat_field[0, 0] = NETCDF_DEFAULT_FILL
    lon_field[0, 0] = NETCDF_DEFAULT_FILL

    ds = _latlon_over_axes_dataset(x, y, lat_field, lon_field, mapping=dict(LAEA_CF, proj4_params=LAEA_PROJ4))
    (v,) = get_variables(ds)

    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)

    # the lat/lon grid, with the one missing point as NaN, and no spec which
    # could vouch for a field with a hole in it (see _grid_spec_matches)
    assert v.xr_grid.latlon_grid is v.xr_grid._source_grid
    assert v.xr_grid.grid_spec is None
    assert v.ek_grid.type == "unstructured_ll"
    assert np.isnan(lat[0]) and np.isnan(lon[0])
    _assert_close_latlons(lat[1:], lon[1:], ref_lat[1:], ref_lon[1:])


def test_xarray_grid_fill_latlons_fall_back_to_the_projected_axes():
    # a lat/lon field which is nothing but the netCDF default fill says nothing
    # about where the data sits: with x/y axes and a grid mapping to place them,
    # the points, their gridspec, their type and their dimension order all come
    # from that grid, and agree with each other
    x = 4321000.0 + 5000.0 * np.arange(6)
    y = 3210000.0 - 5000.0 * np.arange(4)

    lat_field = np.full((4, 6), NETCDF_DEFAULT_FILL)
    lon_field = np.full((4, 6), NETCDF_DEFAULT_FILL)

    ds = _latlon_over_axes_dataset(x, y, lat_field, lon_field, mapping=dict(LAEA_CF, proj4_params=LAEA_PROJ4))
    (v,) = get_variables(ds)

    assert v.xr_grid._source_grid is v.xr_grid.xy_grid
    assert v.xr_grid.grid_type == "regular_xy"
    assert v.xr_grid.grid_spec == {
        "type": "regular_xy",
        "grid": [5000.0, 5000.0],
        "bounding_box_xy": [x[0], y[-1] - 2500.0, x[-1] + 2500.0, y[0]],
        "projection": {"type": "proj", "target": "EPSG:3035"},
    }
    assert v.xr_grid.variable_dims == ("y", "x")
    assert v.xr_grid.repeated_lon_dim is None
    assert v.geo_dims == ("y", "x")
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (4, 6)

    from pyproj import CRS

    ref_lat, ref_lon = _plane_latlons(CRS.from_proj4(LAEA_PROJ4), x, y)
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)
    ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())

    assert not np.isnan(lat).any() and not np.isinf(lat).any()
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)
    _assert_close_latlons(ek_lat, ek_lon, ref_lat, ref_lon)

    north, south, east, west = v.xr_grid.bbox
    assert north == pytest.approx(ref_lat.max())
    assert south == pytest.approx(ref_lat.min())
    assert east == pytest.approx(ref_lon.max())
    assert west == pytest.approx(ref_lon.min())


def test_xarray_grid_latlons_beyond_the_poles_fall_back_to_the_projected_axes():
    # a latitude of 120 degrees is a number the file wrote, and so a value the
    # points keep, yet a field of nothing but those is no field of points: the
    # x/y grid is believed and the fallback holds
    x = 4321000.0 + 5000.0 * np.arange(6)
    y = 3210000.0 - 5000.0 * np.arange(4)

    ds = _latlon_over_axes_dataset(
        x,
        y,
        np.full((4, 6), 120.0),
        np.full((4, 6), -400.0),
        mapping=dict(LAEA_CF, proj4_params=LAEA_PROJ4),
    )
    (v,) = get_variables(ds)

    assert v.xr_grid._source_grid is v.xr_grid.xy_grid
    assert v.xr_grid.grid_type == "regular_xy"

    from pyproj import CRS

    ref_lat, ref_lon = _plane_latlons(CRS.from_proj4(LAEA_PROJ4), x, y)
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)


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
        assert v.xr_grid.grid_type == "HEALPix"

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
        assert v.xr_grid.grid_type == "unstructured"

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


# the fieldextra grid mappings of the Swiss grids: the grid_mapping_name is no CF
# name and the mapping carries neither crs_wkt nor proj4_params, so pyproj makes
# nothing of it; the name alone says which grid the file is on, and the grid is
# the eckit named projection over the file's own x/y axes
SWISS_LV95_CF = {
    "grid_mapping_name": "Oblique Mercator (LV95)",
    "longitude_of_projection_center": 7.439583333333333,
    "latitude_of_projection_center": 46.95240555555556,
    "false_easting": 2600000.0,
    "false_northing": 1200000.0,
    "inverse_flattening": 299.15281285,
    "semi_major_axis": 6377397.155,
    "semi_minor_axis": 6356078.963,
}

SWISS_LV03_CF = dict(
    SWISS_LV95_CF, grid_mapping_name="Oblique Mercator (CH1903)", false_easting=600000.0, false_northing=200000.0
)

# the projection each Swiss name resolves to: eckit knows both planes by their code
LV95_PROJ = {"type": "proj", "target": "EPSG:2056"}
LV03_PROJ = {"type": "proj", "target": "EPSG:21781"}

# the axes of a small Swiss grid, in the metres of each plane around its false origin
LV95_X = 2480000.0 + 1000.0 * np.arange(6)
LV95_Y = 1070000.0 + 1000.0 * np.arange(4)
LV03_X = 480000.0 + 1000.0 * np.arange(6)
LV03_Y = 70000.0 + 1000.0 * np.arange(4)


def _swiss_fields(epsg, x, y):
    """The 2D ``(y, x)`` lat/lon field of the mesh of two plane axes, per pyproj."""
    from pyproj import CRS

    lat, lon = _plane_latlons(CRS.from_epsg(epsg), x, y)
    return lat.reshape(len(y), len(x)), lon.reshape(len(y), len(x))


def test_proj_projection_names_the_swiss_grids():
    # the Swiss mapping gives a projection eckit knows by its code, not a PROJ
    # description: there is none in the file to read, only the name
    assert proj_projection(SWISS_LV95_CF) == LV95_PROJ
    assert proj_projection(SWISS_LV03_CF) == LV03_PROJ

    # LV03 under its other name, and the name read stripped and lowered the way
    # fieldextra normalises it on import
    assert proj_projection(dict(SWISS_LV03_CF, grid_mapping_name="Oblique Mercator (LV03)")) == LV03_PROJ
    assert proj_projection(dict(SWISS_LV95_CF, grid_mapping_name="  oblique mercator (lv95) ")) == LV95_PROJ
    assert proj_projection(dict(SWISS_LV95_CF, grid_mapping_name="OBLIQUE MERCATOR (LV95)")) == LV95_PROJ

    assert swiss_projection(SWISS_LV95_CF) == ("swisslv95", 2056)
    assert swiss_projection(SWISS_LV03_CF) == ("swisslv03", 21781)

    # a name which is not one of the three is no Swiss grid; with nothing else to
    # read the projection from it gives no projection at all, as it always did
    assert swiss_projection(dict(SWISS_LV95_CF, grid_mapping_name="Oblique Mercator (XYZ)")) is None
    assert proj_projection(dict(SWISS_LV95_CF, grid_mapping_name="Oblique Mercator (XYZ)")) is None

    # the CF oblique_mercator name stays with the CF paths
    assert swiss_projection({"grid_mapping_name": "oblique_mercator"}) is None

    # and nothing else about a mapping is consulted, whatever it holds
    assert proj_projection(dict(SWISS_LV95_CF, proj4_params=LAEA_PROJ4)) == LV95_PROJ


@pytest.mark.parametrize(
    "mapping,epsg,projection,x,y",
    [
        pytest.param(SWISS_LV95_CF, 2056, LV95_PROJ, LV95_X, LV95_Y, id="lv95"),
        pytest.param(SWISS_LV03_CF, 21781, LV03_PROJ, LV03_X, LV03_Y, id="lv03-ch1903"),
        pytest.param(
            dict(SWISS_LV03_CF, grid_mapping_name="Oblique Mercator (LV03)"),
            21781,
            LV03_PROJ,
            LV03_X,
            LV03_Y,
            id="lv03-alias",
        ),
        pytest.param(
            dict(SWISS_LV95_CF, grid_mapping_name="  oblique mercator (lv95) "),
            2056,
            LV95_PROJ,
            LV95_X,
            LV95_Y,
            id="name-spaces-lower",
        ),
    ],
)
def test_xarray_grid_swiss_grids_are_detected(mapping, epsg, projection, x, y):
    # the fieldextra shape of a Swiss file: 2D lat/lon over two regular 1D plane
    # axes and a grid mapping naming no projection pyproj can read; the name alone
    # is enough and the gridspec carries the eckit named projection
    from pyproj import CRS

    lat_field, lon_field = _swiss_fields(epsg, x, y)
    ds = _latlon_over_axes_dataset(x, y, lat_field, lon_field, mapping=mapping)

    (v,) = get_variables(ds)

    # the points are the file's own lat/lon field, and its projected grid is
    # detected from the frame axes under the mapping
    assert v.xr_grid._source_grid is v.xr_grid.latlon_grid
    assert v.xr_grid.variable_dims == ("y", "x")
    assert v.xr_grid.grid_type == "regular_xy"
    assert v.xr_grid.grid_spec == {
        "type": "regular_xy",
        "grid": [1000.0, 1000.0],
        "bounding_box_xy": [float(x[0]), float(y[0]), float(x[-1]) + 500.0, float(y[-1]) + 500.0],
        "projection": projection,
        "order": "i+j+",
    }
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (len(y), len(x))

    ref_lat, ref_lon = _plane_latlons(CRS.from_epsg(epsg), x, y)
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)
    ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
    _assert_close_latlons(ek_lat, ek_lon, ref_lat, ref_lon)


def test_xarray_grid_swiss_descending_y():
    # a Swiss grid whose y axis runs south: the spec states the range in the
    # direction the axis runs, and the named projection holds its points
    from pyproj import CRS

    y = LV95_Y[::-1]
    lat_field, lon_field = _swiss_fields(2056, LV95_X, y)
    ds = _latlon_over_axes_dataset(LV95_X, y, lat_field, lon_field, mapping=SWISS_LV95_CF)

    (v,) = get_variables(ds)

    assert v.xr_grid.grid_spec == {
        "type": "regular_xy",
        "grid": [1000.0, 1000.0],
        "bounding_box_xy": [float(LV95_X[0]), float(y[-1]) - 500.0, float(LV95_X[-1]) + 500.0, float(y[0])],
        "projection": LV95_PROJ,
    }
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (len(y), len(LV95_X))

    ref_lat, ref_lon = _plane_latlons(CRS.from_epsg(2056), LV95_X, y)
    ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
    _assert_close_latlons(ek_lat, ek_lon, ref_lat, ref_lon)


def test_xarray_grid_swiss_xy_only():
    # a Swiss file which keeps nothing but its plane axes: the lat/lon of the
    # points are computed through the CRS of the named projection's EPSG code,
    # and the grid is still detected as a regular_xy one
    from pyproj import CRS

    ds = _axes_dataset(LV95_X, LV95_Y, _metres_attrs("x"), _metres_attrs("y"), {"crs": SWISS_LV95_CF}, "crs")

    (v,) = get_variables(ds)

    assert v.xr_grid._source_grid is v.xr_grid.xy_grid
    assert v.xr_grid.variable_dims == ("y", "x")
    assert v.xr_grid.grid_type == "regular_xy"
    assert v.xr_grid.grid_spec == {
        "type": "regular_xy",
        "grid": [1000.0, 1000.0],
        "bounding_box_xy": [float(LV95_X[0]), float(LV95_Y[0]), float(LV95_X[-1]) + 500.0, float(LV95_Y[-1]) + 500.0],
        "projection": LV95_PROJ,
        "order": "i+j+",
    }
    assert v.ek_grid.type == "regular_xy"
    assert v.ek_grid.shape == (len(LV95_Y), len(LV95_X))

    ref_lat, ref_lon = _plane_latlons(CRS.from_epsg(2056), LV95_X, LV95_Y)
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)
    ek_lat, ek_lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.ek_grid.to_latlons())
    _assert_close_latlons(ek_lat, ek_lon, ref_lat, ref_lon)


def test_xarray_grid_swiss_renamed_dims():
    # the plane axes sit on dimensions named differently from the coordinates
    # carrying them (xarray.Dataset.rename_dims): the order is read off the
    # dimensions, and the Swiss grid keeps its detection
    from pyproj import CRS

    ds = _axes_dataset(LV95_X, LV95_Y, _metres_attrs("x"), _metres_attrs("y"), {"crs": SWISS_LV95_CF}, "crs")
    ds = ds.rename_dims({"y": "j", "x": "i"})

    (v,) = get_variables(ds)

    assert v.xr_grid.variable_dims == ("j", "i") == v.geo_dims
    assert v.xr_grid.grid_type == "regular_xy"
    assert v.xr_grid.grid_spec == {
        "type": "regular_xy",
        "grid": [1000.0, 1000.0],
        "bounding_box_xy": [float(LV95_X[0]), float(LV95_Y[0]), float(LV95_X[-1]) + 500.0, float(LV95_Y[-1]) + 500.0],
        "projection": LV95_PROJ,
        "order": "i+j+",
    }
    assert v.ek_grid.shape == (len(LV95_Y), len(LV95_X))

    ref_lat, ref_lon = _plane_latlons(CRS.from_epsg(2056), LV95_X, LV95_Y)
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)


def test_xarray_grid_swiss_unknown_name_keeps_the_fallback():
    # a grid_mapping_name which is none of the three fieldextra uses, with no
    # crs_wkt and no proj4_params: no Swiss grid, no projection pyproj can read,
    # and the grid keeps the unstructured treatment it always had — detecting it
    # must not raise
    from pyproj import CRS

    lat_field, lon_field = _swiss_fields(2056, LV95_X, LV95_Y)
    mapping = dict(SWISS_LV95_CF, grid_mapping_name="Oblique Mercator (XYZ)")
    ds = _latlon_over_axes_dataset(LV95_X, LV95_Y, lat_field, lon_field, mapping=mapping)

    (v,) = get_variables(ds)

    assert v.xr_grid.grid_spec is None
    assert v.xr_grid.grid_type is None
    assert v.ek_grid.type == "unstructured_ll"
    assert v.ek_grid.shape == (len(LV95_Y) * len(LV95_X),)

    ref_lat, ref_lon = _plane_latlons(CRS.from_epsg(2056), LV95_X, LV95_Y)
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in v.xr_grid.latlons)
    _assert_close_latlons(lat, lon, ref_lat, ref_lon)
