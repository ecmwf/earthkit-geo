# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges or immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Tests for the private Xarray branch of ``grid_box_areas``.

:func:`earthkit.geo.grids._grid_box_areas.xarray.grid_box_areas_xarray` measures
the grid boxes of an ``xarray.DataArray`` or ``xarray.Dataset``: it detects the
grid of every variable with :func:`earthkit.geo.grids.xarray.variables`, asks
:func:`earthkit.geo.grids.grid_box_areas` (MIR) for the areas of each distinct
grid once, and hands them back on the dimensions and coordinates of the
variable which showed them. The tests here cover:

* a global regular lat/lon Dataset, whose areas sum to the sphere and equal
  those of the detected ``Grid``;
* a sub-area of a regular lat/lon grid, which MIR cuts at its edges;
* a (longitude, latitude) input order, kept in the result;
* a global grid whose last longitude column repeats the first meridian, padded
  back after the measurement;
* a CF reduced Gaussian sub-area whose points the file holds in another order
  than the grid (a non-identity ``point_order``), checked point by point in the
  order of the file, where it must equal the whole-grid areas gathered by the
  global indices the file names;
* a CF HEALPix Dataset;
* Datasets with two variables on one grid, and on two different grids (naming
  of the area variables, and which layout wins);
* a dask-backed DataArray;
* auxiliary variables (the ``pl`` table, the grid mapping), which get no area;
* a projected (LAEA) grid, which MIR computes no boxes for, reported as a
  clear ``ValueError`` naming the grid type;
* an object with no geographical variable, and objects which are not Xarray,
  raising ``ValueError`` and ``TypeError``;
* the two ordering regressions of the review: a DataArray whose latitudes
  ascend (MIR answers regular grids north to south whatever the scan), and one
  whose latitudes are regional on a full circle of longitudes, whose spec eckit
  normalises to the whole grid (this used to raise);
* the ``units`` attribute of ``"m2"`` and the ``standard_name`` attribute of
  ``"cell_area"`` on the area variables.

All values are synthetic; areas are compared to ``grid_box_areas`` of the
detected (or whole) eckit grid or to the analytic spherical-zone areas.
"""

import math

import numpy as np
import pytest
from eckit.geo import Grid

from earthkit.geo.grids._grid_box_areas.grid_box_areas import grid_box_areas
from earthkit.geo.grids._grid_box_areas.xarray import grid_box_areas_xarray
from earthkit.geo.grids.xarray import variables
from earthkit.geo.utils.testing import NO_MIR

xr = pytest.importorskip("xarray")

# Dask, like xarray, is an optional dependency with no NO_DASK flag in
# earthkit.geo.utils.testing to take one from, so the file looks for it itself.
try:
    import dask.array  # noqa: F401

    NO_DASK = False
except ImportError:
    NO_DASK = True

requires_dask = pytest.mark.skipif(NO_DASK, reason="No dask available")

pytestmark = pytest.mark.skipif(NO_MIR, reason="No mir available")

# The MIR Earth radius; the areas of a global grid sum to its sphere.
R = 6371229.0
SPHERE_AREA = 4 * math.pi * R**2

# rtol of the comparisons against the sphere: far above what the summation of
# ~650 boxes in float64 needs, well below any geometry error.
REL = 1e-6


def regular_dataset(lon_step=20.0, lat_step=30.0, dims=("latitude", "longitude"), name="t", repeated_lon=False):
    """A global regular lat/lon Dataset; the steps divide 360° into an even
    number of columns, which MIR's grid boxes need of a periodic grid.
    """
    lats = np.arange(90, -91, -lat_step)
    lons = np.arange(0, 360, lon_step)
    if repeated_lon:
        lons = np.arange(0, 361, lon_step)
    shape = (len(lats), len(lons))
    data = np.zeros(shape)
    if dims == ("longitude", "latitude"):
        shape, data = shape[::-1], data.T
    return xr.Dataset(
        {name: (dims, data)},
        coords={
            dims[0]: (dims[0], lats if dims[0] == "latitude" else lons, {"units": "degrees_north"}),
            dims[1]: (dims[1], lons if dims[1] == "longitude" else lats, {"units": "degrees_east"}),
        },
    )


def named_grid_dataset(lon_step, lat_step, dims, name):
    """A global regular lat/lon Dataset on dimensions and coordinates which
    carry the grid under ``standard_name``, not under the CF default names.
    """
    lats = np.arange(90, -91, -lat_step)
    lons = np.arange(0, 360, lon_step)
    return xr.Dataset(
        {name: (dims, np.zeros((len(lats), len(lons))))},
        coords={
            dims[0]: (dims[0], lats, {"standard_name": "latitude", "units": "degrees_north"}),
            dims[1]: (dims[1], lons, {"standard_name": "longitude", "units": "degrees_east"}),
        },
    )


def _box_areas(lats, lons, dlat, dlon, area=None):
    """The analytic grid box area of every point, in m2, as a spherical zone.

    The box of a point of a regular lat/lon grid spans half the step to each
    neighbouring latitude (clamped to the poles) and half the step to each
    neighbouring longitude; for a sub-area ``[N, W, S, E]`` the edges are also
    clamped to the edges of the area, which is what MIR does of its sub-areas.
    """
    lats = np.asarray(lats, dtype=np.float64)
    lons = np.asarray(lons, dtype=np.float64)
    top = np.minimum(lats + dlat / 2, 90.0)
    bottom = np.maximum(lats - dlat / 2, -90.0)
    left = lons - dlon / 2
    right = lons + dlon / 2
    if area is not None:
        north, west, south, east = area
        top = np.minimum(top, north)
        bottom = np.maximum(bottom, south)
        left = np.maximum(left, west)
        right = np.minimum(right, east)
    return R**2 * np.radians(right - left) * (np.sin(np.radians(top)) - np.sin(np.radians(bottom)))


def latlon_dataset(lats, lons, name="t"):
    """A Dataset of one variable on the given regular lat/lon axes, coordinates
    carrying their CF ``units``.
    """
    return xr.Dataset(
        {name: (("latitude", "longitude"), np.zeros((len(lats), len(lons))))},
        coords={
            "latitude": ("latitude", np.asarray(lats, dtype=np.float64), {"units": "degrees_north"}),
            "longitude": ("longitude", np.asarray(lons, dtype=np.float64), {"units": "degrees_east"}),
        },
    )


def cf_area_index(name, area):
    """The increasing global CF indices of the points of ``{"grid": name, "area": area}``."""
    from earthkit.geo.grids.xarray.reduced_gaussian import cf_reduced_gaussian_encoding

    encoding = cf_reduced_gaussian_encoding(Grid({"grid": name, "area": area}))
    assert encoding is not None
    indices = np.asarray(encoding.indices, dtype=np.int64)
    return indices if encoding.order is None else indices[np.asarray(encoding.order)]


# The O4 reduced Gaussian sub-area the tests use: north 60, west 300, south 30,
# east 60, crossing the Greenwich meridian, which the CF index numbers in
# another order than eckit iterates the points of the grid in.
O4_AREA = [60, 300, 30, 60]
O4_INDICES = cf_area_index("O4", O4_AREA)


def reduced_gaussian_dataset():
    """A Dataset on an O4 reduced Gaussian sub-area crossing Greenwich, like a
    CF file: a grid mapping variable, its table of points per latitude and the
    global index of every point of the area, no per-point latitudes.
    """
    n = 4
    counts = np.concatenate((20 + 4 * np.arange(n), (20 + 4 * np.arange(n))[::-1])).astype(np.int32)
    lat_flat = np.asarray(Grid({"grid": f"O{n}"}).to_latlons()[0], dtype=np.float64)
    lines = [lat_flat[0]]
    for value in lat_flat[1:]:
        if value != lines[-1]:
            lines.append(value)

    ds = xr.Dataset(
        {
            "air_temperature": xr.Variable(
                ("time", "height", "reduced_gaussian_index"),
                np.zeros((1, 1, O4_INDICES.size), dtype=np.float32),
                attrs={"grid_mapping": "reduced_gaussian"},
            ),
            "pl": xr.Variable(("lat",), counts, attrs={"units": "1"}),
        },
        coords={
            "time": ("time", np.array(["2024-12-16"], dtype="datetime64[ns]")),
            "height": ("height", np.array([2.0]), {"units": "m"}),
            "reduced_gaussian_index": (
                "reduced_gaussian_index",
                O4_INDICES,
                {"standard_name": "reduced_gaussian_index", "units": "1"},
            ),
            "lat": ("lat", np.asarray(lines), {"standard_name": "latitude", "units": "degrees_north"}),
        },
    )
    ds["reduced_gaussian"] = xr.DataArray(
        0,
        attrs={
            "grid_mapping_name": "reduced_gaussian",
            "grid_subtype": "octahedral",
            "latitude_dimension": "lat",
            "points_per_latitude": "pl",
        },
    )
    return ds


def healpix_dataset(scheme="nested", level=2):
    """A Dataset on a global CF HEALPix grid, like the HEALPix NetCDF files:
    the mapping, the index of every cell and the centre of each.
    """
    grid = f"H{2**level}"
    spec = {"grid": grid} if scheme == "ring" else {"grid": grid, "order": "nested"}
    lat, lon = Grid(spec).to_latlons()
    lat = np.asarray(lat, dtype=np.float64).reshape(-1)
    lon = np.asarray(lon, dtype=np.float64).reshape(-1)
    return xr.Dataset(
        {
            "healpix": xr.DataArray(
                0,
                attrs={
                    "grid_mapping_name": "healpix",
                    "indexing_scheme": scheme,
                    "refinement_level": level,
                    "earth_radius": R,
                },
            ),
            "a": (("healpix_index",), np.arange(lat.size, dtype=np.float64), {"grid_mapping": "healpix"}),
        },
        coords={
            "healpix_index": ("healpix_index", np.arange(lat.size, dtype=np.int32), {"standard_name": "healpix_index"}),
            "latitude": ("healpix_index", lat, {"standard_name": "latitude", "units": "degrees_north"}),
            "longitude": ("healpix_index", lon, {"standard_name": "longitude", "units": "degrees_east"}),
        },
    )


def laea_dataset():
    """A Dataset on a Lambert azimuthal equal-area projection, the way a CF
    file describes one: x/y axes, the projection as a grid mapping variable.
    """
    from pyproj import CRS, Transformer

    proj = "+proj=laea +lat_0=52 +lon_0=10 +x_0=4321000 +y_0=3210000 +ellps=GRS80 +units=m +no_defs"
    x_values = 4321000.0 + 5000.0 * np.arange(6)
    y_values = 3210000.0 - 5000.0 * np.arange(4)
    transformer = Transformer.from_crs(CRS.from_proj4(proj), "EPSG:4326", always_xy=True)
    xv, yv = np.meshgrid(x_values, y_values)
    lon2d, lat2d = transformer.transform(xv, yv)

    ds = xr.Dataset(
        {
            "a": xr.Variable(
                ["y", "x"],
                np.arange(24, dtype=np.float64).reshape(4, 6),
                attrs={"grid_mapping": "mapping"},
            )
        },
        coords={
            "x": ("x", x_values, {"standard_name": "projection_x_coordinate", "units": "m"}),
            "y": ("y", y_values, {"standard_name": "projection_y_coordinate", "units": "m"}),
            "latitude": (["y", "x"], lat2d, {"standard_name": "latitude", "units": "degrees_north"}),
            "longitude": (["y", "x"], lon2d, {"standard_name": "longitude", "units": "degrees_east"}),
        },
    )
    ds["mapping"] = xr.DataArray(0.0, attrs={"grid_mapping_name": "lambert_azimuthal_equal_area", "proj4_params": proj})
    return ds


def test_global_regular_dataset():
    out = grid_box_areas_xarray(regular_dataset())
    assert isinstance(out, xr.Dataset)
    assert list(out.data_vars) == ["grid_box_area"]

    areas = out.grid_box_area
    assert areas.dims == ("latitude", "longitude")
    assert areas.shape == (7, 18)
    assert areas.dtype == np.float64
    assert bool((areas > 0).all())
    assert float(areas.sum()) == pytest.approx(SPHERE_AREA, rel=REL)


def test_global_regular_equals_the_grid_reference():
    """The measured areas are exactly those of the detected eckit grid."""
    ds = regular_dataset()
    (variable,) = variables(ds)
    reference = grid_box_areas(variable.ek_grid)

    out = grid_box_areas_xarray(ds)
    assert np.array_equal(out.grid_box_area.values, reference)


def test_regular_sub_area_cut_boxes():
    """A sub-area of a regular lat/lon grid: MIR measures its boxes cut at the
    edges of the area, and the module hands back exactly those.
    """
    lats = np.arange(60, 29, -10.0)
    lons = np.arange(0, 41, 10.0)
    ds = xr.Dataset(
        {"t": (("latitude", "longitude"), np.zeros((lats.size, lons.size)))},
        coords={
            "latitude": ("latitude", lats, {"units": "degrees_north"}),
            "longitude": ("longitude", lons, {"units": "degrees_east"}),
        },
    )
    (variable,) = variables(ds)
    assert variable.ek_grid.type == "regular_ll"
    reference = grid_box_areas(variable.ek_grid)

    out = grid_box_areas_xarray(ds)
    areas = out.grid_box_area
    assert areas.shape == (4, 5)
    assert np.array_equal(areas.values, reference)
    # the boxes are cut at the edges of the domain: much less than the sphere,
    # and less than what the whole boxes of these points would sum to
    assert float(areas.sum()) < 0.2 * SPHERE_AREA


def test_lon_lat_input_order_kept():
    """A variable held (longitude, latitude) comes back (longitude, latitude)."""
    out = grid_box_areas_xarray(regular_dataset(dims=("longitude", "latitude")))
    assert out.grid_box_area.dims == ("longitude", "latitude")

    straight = grid_box_areas_xarray(regular_dataset())
    assert np.array_equal(out.grid_box_area.values, straight.grid_box_area.values.T)


def test_repeated_longitude_column_padded():
    """A global grid whose last column repeats the first meridian is measured
    on the grid and padded back: the last column holds the first one again.
    """
    out = grid_box_areas_xarray(regular_dataset(repeated_lon=True))
    areas = out.grid_box_area
    assert areas.shape == (7, 19)

    (variable,) = variables(regular_dataset())
    reference = grid_box_areas(variable.ek_grid)
    assert np.array_equal(areas.values[:, :-1], reference)
    assert np.array_equal(areas.values[:, -1], areas.values[:, 0])
    # the repeated meridian is measured twice, so the sum overshoots the sphere
    assert float(areas.sum()) > SPHERE_AREA


def test_reduced_gaussian_sub_area_in_file_order():
    """The points of a CF reduced Gaussian sub-area crossing Greenwich, in the
    order the file holds them: the whole-grid boxes, gathered by its indices.
    """
    ds = reduced_gaussian_dataset()
    (variable,) = variables(ds)
    assert variable.ek_grid.type == "reduced_gg"
    assert variable.ek_grid.shape == (O4_INDICES.size,)
    # the test is meaningless unless the file order differs from the grid order
    assert variable.point_order is not None
    assert not np.array_equal(variable.point_order, np.arange(O4_INDICES.size))

    whole = grid_box_areas(Grid({"grid": "O4"})).reshape(-1)
    expected = whole[O4_INDICES]

    out = grid_box_areas_xarray(ds)
    assert list(out.data_vars) == ["grid_box_area"]
    areas = out.grid_box_area
    # only the point dimension travels into the result: no time, no height
    assert areas.dims == ("reduced_gaussian_index",)
    assert np.allclose(areas.values, expected, rtol=0.0, atol=1e-9 * float(whole.max()))
    assert float(areas.sum()) == pytest.approx(float(expected.sum()), rel=1e-12)


def test_healpix_dataset():
    out = grid_box_areas_xarray(healpix_dataset())
    assert list(out.data_vars) == ["grid_box_area"]
    areas = out.grid_box_area
    assert areas.dims == ("healpix_index",)
    assert areas.shape == (192,)

    (variable,) = variables(healpix_dataset())
    assert variable.ek_grid.type == "HEALPix"
    assert np.array_equal(areas.values, grid_box_areas(variable.ek_grid).reshape(-1))
    assert float(areas.sum()) == pytest.approx(SPHERE_AREA, rel=REL)


def test_dataarray_input():
    ds = regular_dataset()
    out = grid_box_areas_xarray(ds["t"])
    assert isinstance(out, xr.DataArray)
    # the result is named for what it holds, not for the variable it measured
    assert out.name == "grid_box_area"
    assert out.dims == ("latitude", "longitude")
    assert float(out.sum()) == pytest.approx(SPHERE_AREA, rel=REL)

    # the grid coordinates travel into it
    assert "latitude" in out.coords and "longitude" in out.coords
    assert np.array_equal(out.coords["latitude"].values, ds.coords["latitude"].values)


def test_two_variables_one_grid_share_one_area_variable():
    ds = regular_dataset()
    ds["q"] = ds["t"]
    out = grid_box_areas_xarray(ds)
    assert list(out.data_vars) == ["grid_box_area"]
    assert float(out.grid_box_area.sum()) == pytest.approx(SPHERE_AREA, rel=REL)


def test_shared_grid_other_dim_names_use_first_variable_layout():
    """Two variables on the same points, indexed under different names, share
    one area variable laid out like the first of them.
    """
    ds = xr.merge([regular_dataset(), named_grid_dataset(20.0, 30.0, ("lat2", "lon2"), "u")])
    out = grid_box_areas_xarray(ds)
    assert list(out.data_vars) == ["grid_box_area"]
    assert out.grid_box_area.dims == ("latitude", "longitude")


def test_two_grids_one_area_variable_each():
    ds = xr.merge([regular_dataset(), named_grid_dataset(36.0, 30.0, ("lat2", "lon2"), "u")])
    out = grid_box_areas_xarray(ds)
    # the grids differ, so each is named after the first variable which sits on it
    assert sorted(out.data_vars) == ["grid_box_area_t", "grid_box_area_u"]
    for name in out.data_vars:
        areas = out[name]
        assert bool((areas > 0).all())
        assert float(areas.sum()) == pytest.approx(SPHERE_AREA, rel=REL)

    assert out.grid_box_area_t.dims == ("latitude", "longitude")
    assert out.grid_box_area_t.shape == (7, 18)
    assert out.grid_box_area_u.dims == ("lat2", "lon2")
    assert out.grid_box_area_u.shape == (7, 10)


@requires_dask
def test_dask_backed_dataarray():
    da = regular_dataset()["t"].chunk({"latitude": 3, "longitude": 6})
    out = grid_box_areas_xarray(da)
    assert isinstance(out, xr.DataArray)
    expected = grid_box_areas_xarray(regular_dataset()["t"])
    assert np.array_equal(out.values, expected.values)


def test_auxiliary_variables_get_no_area():
    """The ``pl`` table and the grid mapping of the reduced Gaussian file are
    auxiliary: they describe the grid and are not measured as data.
    """
    ds = reduced_gaussian_dataset()
    out = grid_box_areas_xarray(ds)
    assert set(out.data_vars) == {"grid_box_area"}
    for auxiliary in ("pl", "reduced_gaussian", "air_temperature"):
        assert auxiliary not in out.data_vars


def test_projected_grid_reports_a_clear_error():
    """MIR computes no grid boxes on the plane of a projection: the probe finds
    the grid and the error names it.
    """
    (variable,) = variables(laea_dataset())
    assert variable.ek_grid.type == "regular_xy"

    with pytest.raises(ValueError, match="regular_xy"):
        grid_box_areas_xarray(laea_dataset())


def test_no_geographical_variable():
    ds = xr.Dataset({"value": ("station", np.arange(4.0))}, coords={"station": ("station", np.arange(4))})
    with pytest.raises(ValueError, match="no geographical variable"):
        grid_box_areas_xarray(ds)


@pytest.mark.parametrize("bad", [42, "O32", np.zeros((7, 18)), [{"a": 1}]])
def test_not_an_xarray_object(bad):
    with pytest.raises(TypeError, match="xarray"):
        grid_box_areas_xarray(bad)


# ---------------------------------------------------------------------------
# The two ordering regressions of the review (bug 1: MIR lists regular-grid
# boxes north to south whatever the scan of the grid; bug 2: a regional
# latitude range on a full circle of longitudes is normalised by eckit to the
# whole grid, and MIR answers its 56 boxes for a grid of 40 points) and the
# units of the result.
# ---------------------------------------------------------------------------

# The asymmetric sub-area of bug 1: N 60, W 0, S 30, E 40 of the 10 degree
# lattice; its edge rows and columns are clamped by MIR, so no two corner
# boxes are equal and a misplaced area is seen by the analytic reference.
SUB_AREA = [60, 0, 30, 40]
SUB_LONS = np.arange(0.0, 41.0, 10.0)


def test_ascending_latitude_sub_area_boxes_belong_to_their_points():
    """A DataArray with latitudes 30, 40, 50, 60 (ascending) must not carry the
    north-to-south answer MIR gave: row 0 is the southernmost row, checked
    against the analytic zone of its own latitude, cut at the area edges.
    """
    lats = np.arange(30.0, 61.0, 10.0)
    ds = latlon_dataset(lats, SUB_LONS)

    out = grid_box_areas_xarray(ds)
    areas = out.grid_box_area

    assert areas.shape == (4, 5)
    expected = _box_areas(lats[:, None], SUB_LONS[None, :], 10.0, 10.0, area=SUB_AREA)
    np.testing.assert_allclose(areas.values, expected, rtol=1e-9)

    descending = grid_box_areas_xarray(latlon_dataset(lats[::-1], SUB_LONS)).grid_box_area
    assert not np.array_equal(areas.values, descending.values)  # the area is asymmetric
    np.testing.assert_allclose(areas.values, np.flipud(descending.values), rtol=1e-9)


def test_regional_latitudes_on_a_full_circle_of_longitudes():
    """Bug 2, exact reproduction: latitudes -60..60 by 30, longitudes 0..315 by
    45 -- 40 points for which MIR answers the 56 boxes of the whole grid, which
    eckit normalises the spec to. Each point must get its own whole-grid box.
    """
    lats = np.arange(-60.0, 61.0, 30.0)
    lons = np.arange(0.0, 360.0, 45.0)
    ds = latlon_dataset(lats, lons)

    out = grid_box_areas_xarray(ds)
    areas = out.grid_box_area

    assert areas.shape == (5, 8)
    assert bool((areas > 0).all())
    # the whole-grid convention: the zone between the midpoints of the 30 degree
    # lattice, a full 45 degrees wide, not clamped to the edge latitudes
    np.testing.assert_allclose(areas.values, _box_areas(lats[:, None], lons[None, :], 30.0, 45.0), rtol=1e-9)

    descending = grid_box_areas_xarray(latlon_dataset(lats[::-1], lons)).grid_box_area
    np.testing.assert_array_equal(areas.values, np.flipud(descending.values))


def test_area_variables_carry_square_metre_units_and_cell_area_standard_name():
    """The area variables of every result form say their units and CF standard name."""
    da_out = grid_box_areas_xarray(regular_dataset()["t"])
    assert da_out.name == "grid_box_area"
    assert da_out.attrs["units"] == "m2"
    assert da_out.attrs["standard_name"] == "cell_area"

    asc = grid_box_areas_xarray(latlon_dataset(np.arange(-60.0, 61.0, 30.0), np.arange(0.0, 360.0, 45.0)))
    assert set(asc.data_vars) == {"grid_box_area"}
    assert asc.grid_box_area.attrs["units"] == "m2"
    assert asc.grid_box_area.attrs["standard_name"] == "cell_area"

    two_grids = xr.merge([regular_dataset(), named_grid_dataset(36.0, 30.0, ("lat2", "lon2"), "u")])
    ds_out = grid_box_areas_xarray(two_grids)
    assert set(ds_out.data_vars) == {"grid_box_area_t", "grid_box_area_u"}
    for name in ds_out.data_vars:
        assert ds_out[name].attrs["units"] == "m2"
        assert ds_out[name].attrs["standard_name"] == "cell_area"
