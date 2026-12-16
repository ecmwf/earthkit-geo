# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#


"""Unit tests for the CF HEALPix helpers.

No downloads: every grid is built from eckit, and the CF metadata a file
would hold (the ``healpix`` grid mapping and the ``healpix_index``
coordinate) is assembled synthetically around those grids.
"""

import numpy as np
import pytest

from earthkit.geo.grids.xarray.grid import HealpixGrid, SelectiveHealpixGrid
from earthkit.geo.grids.xarray.healpix import (
    FULL,
    SUBSET,
    _analytic_centres,
    cf_healpix_grid,
    cf_healpix_subset,
)
from earthkit.geo.grids.xarray.loader import variables as get_variables

eckit_geo = pytest.importorskip("eckit.geo")
xr = pytest.importorskip("xarray")

SCHEMES = ["ring", "nested"]

SPHERE = {"earth_radius": 6371229.0}


def _mapping(scheme="nested", level=2, **kwargs):
    return {
        "grid_mapping_name": "healpix",
        "indexing_scheme": scheme,
        "refinement_level": level,
        **SPHERE,
        **kwargs,
    }


def _spec(scheme, level):
    grid = f"H{2**level}"
    return {"grid": grid} if scheme == "ring" else {"grid": grid, "order": "nested"}


def _full_points(scheme, level):
    """The centres of every cell of the sphere, in the eckit order of the scheme."""
    lat, lon = eckit_geo.Grid(_spec(scheme, level)).to_latlons()
    return tuple(np.asarray(a, dtype=np.float64).reshape(-1) for a in (lat, lon))


# --------------------------------------------------------------------------------------
# cf_healpix_grid: the grid the mapping names
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("scheme", SCHEMES)
@pytest.mark.parametrize("level", [0, 1, 2, 3, 10])
def test_grid(scheme, level):
    mapping = cf_healpix_grid(_mapping(scheme, level))

    assert mapping is not None
    assert mapping.scheme == scheme
    assert mapping.level == level
    assert mapping.nside == 2**level
    assert mapping.grid == f"H{2**level}"
    assert mapping.total == 12 * 4**level
    assert mapping.spec == _spec(scheme, level)


@pytest.mark.parametrize("scheme", SCHEMES)
def test_grid_normalises_the_scheme(scheme):
    # the attribute value is what netCDF hands over: any case, padded, or bytes
    for spelling in (scheme.upper(), f"  {scheme} ", scheme.encode()):
        mapping = cf_healpix_grid(_mapping(spelling))
        assert mapping is not None and mapping.scheme == scheme


@pytest.mark.parametrize("scheme", ["nuniq", "zuniq", "ring nested", "", "heapring", None, 42])
def test_grid_needs_a_fixed_scheme(scheme):
    # the level-mixing schemes hold no grid of a fixed cell count, and eckit
    # builds neither: only ring and nested name a grid here
    assert cf_healpix_grid(_mapping(scheme)) is None


@pytest.mark.parametrize("level", [-1, -0.5, 1.5, "two", np.array([2, 3]), None, float("nan"), [2]])
def test_grid_rejects_refinement_level(level):
    assert cf_healpix_grid(_mapping("ring", refinement_level=level)) is None


def test_grid_requires_the_refinement_level():
    # CF makes it mandatory for the nested and ring schemes
    attrs = {"grid_mapping_name": "healpix", "indexing_scheme": "nested", **SPHERE}
    assert cf_healpix_grid(attrs) is None


@pytest.mark.parametrize(
    "attrs",
    [
        None,
        "not a mapping",
        42,
        {},
        {"indexing_scheme": "nested", "refinement_level": 2},
        {"grid_mapping_name": "reduced_gaussian", "indexing_scheme": "nested", "refinement_level": 2},
    ],
)
def test_grid_needs_the_cf_mapping(attrs):
    assert cf_healpix_grid(attrs) is None


@pytest.mark.parametrize(
    "figure",
    [
        dict(semi_major_axis=6378137.0, inverse_flattening=298.257223563),  # WGS 84
        dict(semi_major_axis=6378137.0, semi_minor_axis=6356752.314),  # the same by its axes
        dict(semi_major_axis=6378137.0, inverse_flattening="none"),  # unreadable
        dict(earth_radius=0.0),
    ],
)
def test_grid_rejects_an_ellipsoid(figure):
    # eckit's HEALPix divides the sphere, where the authalic latitudes CF's
    # ellipsoid case and the geodetic ones of the file are not the same
    assert cf_healpix_grid(_mapping("nested", **figure)) is None


@pytest.mark.parametrize(
    "figure",
    [
        {},  # no figure named: the sphere eckit builds on
        dict(earth_radius=6371229.0),
        dict(earth_radius=6378137.0),  # the radius does not move a cell centre
        dict(semi_major_axis=6371229.0, semi_minor_axis=6371229.0),
        dict(semi_major_axis=6371229.0, inverse_flattening=0.0),
    ],
)
def test_grid_accepts_a_sphere(figure):
    assert cf_healpix_grid(_mapping("nested", **figure)) is not None


# --------------------------------------------------------------------------------------
# cf_healpix_subset: what the index makes of the sphere
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("scheme", SCHEMES)
@pytest.mark.parametrize("level", [0, 2])
def test_subset_full(scheme, level):
    mapping = cf_healpix_grid(_mapping(scheme, level))
    result = cf_healpix_subset(mapping, np.arange(mapping.total))

    assert result.kind == FULL
    assert result.grid == mapping.grid
    assert result.spec == mapping.spec
    assert result.lats is None and result.lons is None


@pytest.mark.parametrize("scheme", SCHEMES)
@pytest.mark.parametrize("runs", [(100, 260), (0, 12), (400, 768)])
def test_subset_partial(scheme, runs):
    level = 3
    mapping = cf_healpix_grid(_mapping(scheme, level))
    index = np.arange(*runs, dtype=np.int64)

    result = cf_healpix_subset(mapping, index)

    assert result.kind == SUBSET
    assert result.spec is None
    assert result.lats.dtype == np.float64 and result.lons.dtype == np.float64

    # the per-point coordinates are the cells of the full grid, at the index
    full_lat, full_lon = _full_points(scheme, level)
    assert np.array_equal(result.lats, full_lat[index])
    assert np.array_equal(result.lons, full_lon[index])

    # the arrays the subset hands out are its own, writable
    assert result.lats.flags.writeable and result.lons.flags.writeable


@pytest.mark.parametrize("scheme", SCHEMES)
def test_subset_is_writable_across_the_cached_grid(scheme):
    # the points of one subset are a gather of the cached whole sphere: writing
    # into it leaves the next subset of the same grid as it was
    mapping = cf_healpix_grid(_mapping(scheme, 2))
    first = cf_healpix_subset(mapping, np.arange(10))
    first.lats[0] += 1.0
    first.lons[0] += 1.0

    second = cf_healpix_subset(mapping, np.arange(10))
    full_lat, full_lon = _full_points(scheme, 2)
    assert np.array_equal(second.lats, full_lat[:10])
    assert np.array_equal(second.lons, full_lon[:10])


@pytest.mark.parametrize("scheme", SCHEMES)
def test_subset_rejects_index(scheme):
    mapping = cf_healpix_grid(_mapping(scheme, 2))
    total = mapping.total

    cases = {
        "not increasing": np.array([5, 3, 1]),
        "decreasing": np.arange(10, 0, -1),
        "duplicates": np.array([1, 2, 2, 3]),
        "negative": np.array([-1, 0, 5]),
        "beyond the grid": np.array([total - 1, total]),
        "not integers": np.array([1.5, 2.5]),
        "floats with a fraction": np.arange(10) + 0.5,
        "empty": np.array([], dtype=np.int64),
        "two dimensional": np.arange(6).reshape(2, 3),
        "strings": np.array(["1", "2"]),
        "booleans": np.array([True, False]),
        "None": None,
    }
    for label, index in cases.items():
        assert cf_healpix_subset(mapping, index) is None, label


def test_subset_rejects_the_wrong_refinement_level():
    # cells 100 to 259 number nothing on the 192 cells of a level-2 sphere: the
    # index belongs to a finer grid than the mapping names
    mapping = cf_healpix_grid(_mapping("nested", 2))
    assert cf_healpix_subset(mapping, np.arange(100, 260)) is None

    # on the level-3 grid the mapping should have named, it is a valid subset
    mapping = cf_healpix_grid(_mapping("nested", 3))
    assert cf_healpix_subset(mapping, np.arange(100, 260)).kind == SUBSET


@pytest.mark.parametrize("mapping", [None, "H4", 42, {}, cf_healpix_grid(_mapping("nuniq"))])
def test_subset_rejects_no_grid(mapping):
    assert cf_healpix_subset(mapping, np.arange(10)) is None


# --------------------------------------------------------------------------------------
# the cell-centre formulae behind the subset of a grid too large to build
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("scheme", SCHEMES)
@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_analytic_centres_match_eckit(scheme, level):
    # the guard of the subset path: the formulae of the scheme place every
    # cell of a grid eckit can build where eckit places it
    nside = 2**level
    index = np.arange(12 * nside * nside, dtype=np.int64)

    lat, lon = _analytic_centres(nside, scheme, index)
    ref_lat, ref_lon = _full_points(scheme, level)

    assert np.all(np.abs(lat - ref_lat) < 1e-9)
    assert np.all(np.abs((lon - ref_lon + 180.0) % 360.0 - 180.0) < 1e-9)


@pytest.mark.parametrize("scheme", SCHEMES)
@pytest.mark.parametrize("level", [10, 12])
def test_subset_of_a_large_grid_uses_the_formulae(scheme, level):
    # a grid past the built-cell bound is located without eckit, by the very
    # formulae that agree with it on every grid small enough to build
    mapping = cf_healpix_grid(_mapping(scheme, level))
    rng = np.random.default_rng(42)
    index = np.sort(rng.choice(mapping.total, size=200, replace=False)).astype(np.int64)

    result = cf_healpix_subset(mapping, index)

    assert result.kind == SUBSET
    assert np.array_equal(result.lats, _analytic_centres(mapping.nside, scheme, index)[0])
    assert np.array_equal(result.lons, _analytic_centres(mapping.nside, scheme, index)[1])


@pytest.mark.parametrize("scheme", SCHEMES)
def test_analytic_centres_match_healpy(scheme):
    # an independent reference for the formulae, on a grid no eckit build is
    # asked for: healpy's own cell centres, ring and nested
    hp = pytest.importorskip("healpy")

    level = 10
    mapping = cf_healpix_grid(_mapping(scheme, level))
    rng = np.random.default_rng(7)
    index = np.sort(rng.choice(mapping.total, size=500, replace=False)).astype(np.int64)

    theta, phi = hp.pix2ang(mapping.nside, index, nest=scheme == "nested")
    result = cf_healpix_subset(mapping, index)

    assert np.all(np.abs(result.lats - (90.0 - np.degrees(theta))) < 1e-9)
    assert np.all(np.abs((result.lons - np.degrees(phi) + 180.0) % 360.0 - 180.0) < 1e-9)


# --------------------------------------------------------------------------------------
# the loader: detecting a synthetic CF HEALPix dataset end to end
# --------------------------------------------------------------------------------------


def _dataset(scheme="nested", level=2, index=None, mapping=None, with_latlon=True, points_level=None):
    """A dataset like the CF HEALPix files: a mapping, an index, and the cells it numbers.

    The latitudes and longitudes are the centres of the cells the index names
    on a grid of ``points_level`` (the mapping's own level, by default — raise
    it to write a file whose index outgrows its mapping), as the test files
    hold them; ``mapping`` may replace the CF attributes to test one that
    names no grid.
    """
    attrs = _mapping(scheme, level) if mapping is None else mapping

    if index is None:
        index = np.arange(12 * 4**level, dtype=np.int32)
    index = np.asarray(index)

    if with_latlon:
        full_lat, full_lon = _full_points(scheme, level if points_level is None else points_level)
        lat = full_lat[index]
        lon = full_lon[index]
    else:
        lat = lon = None

    coords = {"healpix_index": ("healpix_index", index, {"standard_name": "healpix_index", "units": "index"})}
    if with_latlon:
        coords["latitude"] = ("healpix_index", lat, {"standard_name": "latitude", "units": "degrees_north"})
        coords["longitude"] = ("healpix_index", lon, {"standard_name": "longitude", "units": "degrees_east"})

    attrs_var = {"grid_mapping": "healpix"}
    if with_latlon:
        attrs_var["coordinates"] = "latitude longitude"

    ds = xr.Dataset(
        {
            "healpix": xr.DataArray(0, attrs=dict(attrs)),
            "a": (("healpix_index",), np.arange(index.size, dtype=np.float64), attrs_var),
        },
        coords=coords,
    )

    return ds


@pytest.mark.parametrize("scheme", SCHEMES)
def test_loader_full_sphere(scheme):
    ds = _dataset(scheme, 2)
    (v,) = get_variables(ds)

    assert isinstance(v.xr_grid, HealpixGrid)
    assert v.xr_grid.grid_spec == _spec(scheme, 2)
    assert v.ek_grid.type == "HEALPix"
    assert v.ek_grid.shape == (192,)
    assert v.geo_dims == ("healpix_index",)
    assert v.point_order is None

    lat, lon = v.xr_grid.latlons
    ref_lat, ref_lon = _full_points(scheme, 2)
    assert np.all(np.abs(lat - ref_lat) < 1e-9)
    assert np.all(np.abs((lon - ref_lon + 180.0) % 360.0 - 180.0) < 1e-9)


@pytest.mark.parametrize("scheme", SCHEMES)
def test_loader_latlons_are_reusable(scheme):
    # the cached latlons of a HEALPix grid are arrays of the points, not a
    # one-shot generator: every read hands out the whole sphere again, and a
    # bbox computed over them works as often as it is asked for
    ds = _dataset(scheme, 2)
    (v,) = get_variables(ds)
    grid = v.xr_grid

    latlons = grid.latlons
    assert isinstance(latlons, tuple) and len(latlons) == 2
    assert all(isinstance(a, np.ndarray) for a in latlons)

    ref_lat, ref_lon = _full_points(scheme, 2)
    for _ in range(3):
        lat, lon = grid.latlons
        assert np.array_equal(lat, ref_lat)
        assert np.array_equal(lon, ref_lon)

        north, south, east, west = grid.bbox
        assert north == pytest.approx(ref_lat.max())
        assert south == pytest.approx(ref_lat.min())
        assert east == pytest.approx(ref_lon.max())
        assert west == pytest.approx(ref_lon.min())


def test_loader_full_sphere_without_latlon_coordinates():
    # the mapping and the index place the cells on their own: a file holding no
    # latitude and longitude of its own is detected the same way
    ds = _dataset("nested", 2, with_latlon=False)
    (v,) = get_variables(ds)

    assert isinstance(v.xr_grid, HealpixGrid)
    assert v.ek_grid.type == "HEALPix"


def test_loader_subset():
    ds = _dataset("nested", 3, index=np.arange(100, 260, dtype=np.int32))
    (v,) = get_variables(ds)

    assert isinstance(v.xr_grid, SelectiveHealpixGrid)
    assert v.xr_grid.grid_spec is None
    assert v.ek_grid.type == "unstructured_ll"
    assert v.ek_grid.shape == (160,)

    lat, lon = v.xr_grid.latlons
    full_lat, full_lon = _full_points("nested", 3)
    index = np.arange(100, 260)
    assert np.array_equal(lat, full_lat[index])
    assert np.array_equal(lon, full_lon[index])


@pytest.mark.parametrize(
    "index,points_level",
    [
        (np.array([5, 3, 1, 7], dtype=np.int32), None),  # not increasing
        (np.arange(100, 260, dtype=np.int32), 3),  # cells of a finer grid than the level-2 mapping names
    ],
    ids=["not-increasing", "wrong-refinement-level"],
)
def test_loader_falls_back_to_the_coordinates(index, points_level):
    # an index which is not increasing (or numbers cells of a finer grid than
    # the mapping names) locates nothing: the variable keeps the unstructured
    # points of its own coordinates, in the order of the data
    ds = _dataset("nested", 2, index=index, points_level=points_level)
    (v,) = get_variables(ds)

    assert not isinstance(v.xr_grid, (HealpixGrid, SelectiveHealpixGrid))
    assert v.xr_grid.grid_spec is None
    assert v.ek_grid.type == "unstructured_ll"
    assert v.ek_grid.shape == (index.size,)

    lat, lon = v.xr_grid.latlons
    assert np.array_equal(lat, np.asarray(ds["latitude"].values))
    assert np.array_equal(lon, np.asarray(ds["longitude"].values))


def test_loader_skips_index_only_data_with_an_unusable_mapping():
    # without coordinates to fall back on, a variable the mapping cannot place
    # is no variable at all — as a reduced Gaussian one with broken tables is
    ds = _dataset("nested", 2, index=np.array([5, 3, 1, 7]), with_latlon=False)
    assert get_variables(ds) == []

    ds = _dataset("nested", 2, mapping={"grid_mapping_name": "healpix", "indexing_scheme": "nuniq"}, with_latlon=False)
    assert get_variables(ds) == []


def test_loader_caches_the_detection_per_grid():
    # the mapping and the index say all there is: two variables on one grid
    # share the grid, checked once
    ds = _dataset("ring", 2)
    ds["b"] = ds["a"].copy()

    variables = {v.name: v for v in get_variables(ds)}
    assert set(variables) == {"a", "b"}
    assert variables["a"].xr_grid is variables["b"].xr_grid


def test_loader_multidimensional_variable():
    # the values of a variable with more than the cells to index are numbered
    # by the cell dimension alone
    ds = _dataset("nested", 2)
    ds = ds.expand_dims("time")

    (v,) = get_variables(ds)

    assert v.ek_grid.type == "HEALPix"
    assert v.geo_dims == ("healpix_index",)


def test_loader_leaves_other_grids_alone():
    # a dataset without a healpix mapping is not seen by the HEALPix reader
    lat = np.arange(-60.0, 61.0, 30.0)
    lon = np.arange(0.0, 360.0, 90.0)
    ds = xr.Dataset(
        {
            "a": (("latitude", "longitude"), np.arange(5 * 4, dtype=np.float64).reshape(5, 4)),
            "crs": xr.DataArray(0, attrs={"grid_mapping_name": "latitude_longitude"}),
        },
        coords={"latitude": lat, "longitude": lon},
    )
    ds["a"].attrs["grid_mapping"] = "crs"

    (v,) = get_variables(ds)

    assert v.ek_grid.type == "regular_ll"
    assert v.xr_grid.grid_spec is not None
