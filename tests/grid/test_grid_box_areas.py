# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

"""Tests for :func:`earthkit.geo.grids.grid_box_areas`.

The function delegates to :func:`mir.grid_box_areas`, so every test needs MIR and the
whole module carries a module-level skip when MIR is missing. What is asserted here is
the contract of the Python wrapper, not a re-derivation of the MIR geometry:

* a global grid's areas sum to the surface of the MIR sphere, 4 * pi * R^2 with
  R = 6371229 m, and every area is positive;
* the array shape follows the grid: ``(19, 36)`` for a 10x10 lat/lon, flat for the
  point-list grids "O20" and "H4", ``(32, 64)`` for "F16", and a sub-area grid is
  cut accordingly;
* a spec input (dict, named grid string or JSON string) and a ``Grid`` object both
  return the array only, the two arrays being equal; the arrays-only function
  ``earthkit.geo.grids.array.grid_box_areas`` gives the same array, and raises
  ``TypeError`` for anything but a ``Grid`` or a spec;
* an ``earthkit.data`` Field or FieldList, and an ``xarray`` DataArray or Dataset, are
  dispatched by type to the branch which measures them (the Xarray wiring is tested at
  the bottom of this file, skipped when the package is missing, and the earthkit-data
  wiring in test_grid_box_areas_fieldlist.py); the branches themselves have their own
  test files;
* an input which is none of the supported types raises ``TypeError``, and recognising
  fields or Xarray objects never imports ``earthkit.data`` or ``xarray``;
* both public functions are marked ``@experimental``: their docstrings carry the
  ``.. warning::`` block of the decorator, and one user call gives exactly one
  ``ExperimentalWarning`` whatever the input type -- the branches and the undecorated
  array step behind a DataArray, Dataset or FieldList input add no warning of their
  own (the FieldList wiring test is in test_grid_box_areas_fieldlist.py);
* regridding with ``"grid-box-average"`` does NOT give the areas (see
  :func:`test_regrid_grid_box_average_gives_ones_not_areas`), which is why the
  function asks MIR directly instead of going through ``regrid``;
* a nested HEALPix spec gives one area per pixel, and its areas are the
  ring areas of the same pixels permuted (see the comment in
  :func:`test_healpix_nested_areas_are_the_ring_areas_reordered` for the matching
  method);
* the areas belong to the points of the grid whatever scanning order the grid has
  (MIR always lists the boxes of a regular lat/lon or Gaussian grid north to south
  and west to east) and whatever part of a bigger grid it is: a scanned grid is
  reordered, a grid whose spec eckit normalises to the whole grid (regional
  latitudes on a full circle of longitudes) and a sub-area of a reduced Gaussian
  grid are measured on the whole grid and gathered by position (the regression
  tests of the three review findings, against the analytic spherical-zone areas
  and a nearest-position sweep of Gaussian sub-areas crossing Greenwich and the
  180th meridian, whose points some eckit builds compute with tiny negative
  longitudes; the fold-after-rounding rule of the position lookup is also pinned
  with hand-made points, independently of the platform).

All observed values (shapes, normalised specs, the 0/360 longitude behaviour of the
HEALPix points) are from the installed eckit/MIR build.
"""

import subprocess
import sys
import warnings

import numpy as np
import pytest
from earthkit.utils.decorators import ExperimentalWarning

from earthkit.geo.grids import Grid, grid_box_areas
from earthkit.geo.grids import array as grids_array
from earthkit.geo.grids.array import regrid
from earthkit.geo.utils.testing import NO_MIR

pytestmark = pytest.mark.skipif(NO_MIR, reason="No mir available")

# The MIR Earth radius; the areas of a global grid sum to its sphere (grid_box_areas docstring).
R = 6371229.0
SPHERE_AREA = 4 * np.pi * R**2

# One spec per supported grid family: regular_ll as a dict, and the named grids octahedral
# (flat output), HEALPix with Nside=4 (flat, 12 * 4**2 = 192 pixels) and the regular Gaussian grid F16 (2D).
GLOBAL_SPECS = [{"grid": [10, 10]}, "O20", "H4", "F16"]


def _positions(grid):
    """The (lat, lon mod 360) of a grid's points, rounded to 6 decimals, as hashable keys.

    ``lon % 360`` folds the 0/360 spelling difference so points can be matched across two
    grids. On the grids used here (HEALPix H4) the keys are distinct per point.
    """
    lats, lons = grid.to_latlons()
    lats = np.asarray(lats, dtype=np.float64).flatten()
    lons = np.asarray(lons, dtype=np.float64).flatten()
    return [(round(float(la), 6), round(float(lo) % 360.0, 6)) for la, lo in zip(lats, lons)]


def _box_areas(lats, lons, dlat, dlon, area=None):
    """The analytic grid box area of every point, in m2, as a spherical zone.

    The box of a point of a regular lat/lon grid spans half the step to each
    neighbouring latitude (clamped to the poles) and half the step to each
    neighbouring longitude; for a sub-area ``[N, W, S, E]`` the edges are also
    clamped to the edges of the area, which is what MIR does (a zone between
    latitudes ``a`` and ``b`` and longitudes ``w`` and ``e`` has the area
    ``R**2 * radians(e - w) * (sin(radians(b)) - sin(radians(a)))``).

    ``lats`` and ``lons`` are arrays of the point latitudes and longitudes, of any
    broadcastable shape; the result has their shape.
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


def _point_latlons(grid):
    """The latitudes and longitudes of a grid's points, shaped as the grid."""
    lats, lons = grid.to_latlons()
    lats = np.asarray(lats, dtype=np.float64).reshape(grid.shape)
    lons = np.asarray(lons, dtype=np.float64).reshape(grid.shape)
    return lats, lons


@pytest.mark.parametrize("spec", GLOBAL_SPECS)
def test_global_grids_sum_to_the_sphere(spec):
    area = grid_box_areas(spec)

    assert isinstance(area, np.ndarray)
    assert area.dtype == np.float64

    # The array has the shape of the Grid built from the spec.
    assert area.shape == Grid(spec).shape

    assert np.all(area > 0)
    assert area.sum() == pytest.approx(SPHERE_AREA, rel=1e-6)


def test_sub_area_covers_only_part_of_the_sphere():
    # N 60, W 0, S 30, E 40 on a 10x10 global grid: rows 60/50/40/30 (4) and columns
    # 0/10/20/30/40 (5), both ends inclusive.
    spec = {"grid": [10, 10], "area": [60, 0, 30, 40]}
    area = grid_box_areas(spec)

    assert area.shape == (4, 5) == Grid(spec).shape
    assert np.all(area > 0)
    # 20 boxes out of 684: a small part of the sphere, but not nothing.
    assert 0 < area.sum() < SPHERE_AREA
    assert area.sum() == pytest.approx(0.02 * SPHERE_AREA, rel=0.5)


def test_spec_and_grid_object_return_the_equal_array_only():
    grid = Grid({"grid": [10, 10]})

    area_from_grid = grid_box_areas(grid)
    area_from_spec = grid_box_areas({"grid": [10, 10]})

    # the array only, for a Grid object and for a spec alike: no tuple
    assert isinstance(area_from_grid, np.ndarray)
    assert isinstance(area_from_spec, np.ndarray)
    np.testing.assert_array_equal(area_from_grid, area_from_spec)


@pytest.mark.parametrize("spec", ["O20", {"grid": "O20"}])
def test_named_string_spec(spec):
    area = grid_box_areas(spec)

    assert area.shape == (2320,) == Grid("O20").shape
    np.testing.assert_array_equal(area, grid_box_areas(Grid("O20")))
    assert area.sum() == pytest.approx(SPHERE_AREA, rel=1e-6)


def test_json_string_spec():
    area = grid_box_areas('{"grid": [10, 10]}')

    assert isinstance(area, np.ndarray)
    np.testing.assert_array_equal(area, grid_box_areas({"grid": [10, 10]}))


@pytest.mark.parametrize("bad", [1, None, [10, 10], np.zeros(19 * 36)])
def test_bad_types_raise_type_error(bad):
    """The TypeError lists every supported input type, the field and Xarray branches included."""
    with pytest.raises(TypeError, match="grid_box_areas expects"):
        grid_box_areas(bad)


def test_regrid_grid_box_average_gives_ones_not_areas():
    """The invalid shortcut the grid_box_areas docstring warns about, shown by test.

    One might expect ``regrid(ones, ..., interpolation="grid-box-average")`` to return
    the grid box areas: conservative (grid-box-average) regridding works through the
    box overlap fractions, and an input of ones should integrate to the output box
    areas. It does not. Regridding a global grid onto itself preserves the VALUES, so
    it returns ones: the MIR backend normalises each output row of weights by the
    output box area, which cancels exactly the areas a sum of overlaps would give. The
    areas (in m2) are only available from :func:`mir.grid_box_areas` directly, which
    is what :func:`grid_box_areas` calls; this test pins that ``regrid`` is not a way
    to obtain them.
    """
    spec = {"grid": [10, 10]}
    ones = np.ones(Grid(spec).shape)

    result, out_spec = regrid(ones, in_grid=spec, out_grid=spec, interpolation="grid-box-average")

    assert out_spec == spec
    np.testing.assert_allclose(np.asarray(result), 1.0)  # ones in, ones out, not the areas

    area = grid_box_areas(spec)
    assert not np.allclose(area, 1.0)  # the areas are in m2, and nowhere near 1


def test_healpix_nested_areas_are_the_ring_areas_reordered():
    ring_spec = {"grid": "H4"}
    nested_spec = {"grid": "H4", "order": "nested"}

    area_ring = grid_box_areas(ring_spec)
    area_nested = grid_box_areas(nested_spec)

    assert area_nested.shape == area_ring.shape == (192,) == Grid(nested_spec).shape

    # Ring and nested are two enumerations of the SAME HEALPix pixels, so the nested
    # areas must be the ring areas permuted. Comparing the sorted arrays would only
    # show the same multiset; matching the points of the two Grids by (lat, lon mod 360)
    # -- chosen over sorted() because it is exact and over a HEALPix index formula
    # because it needs no third-party assumptions about the pixelisation -- gives the
    # permutation itself, so each area can be checked against the area of its own
    # pixel. The coordinates are distinct per pixel (probed), which makes the match
    # well defined, and the permutation is asserted non-trivial so the check cannot
    # pass vacuously if the two grids happened to share an order.
    ring_positions = _positions(Grid(ring_spec))
    nested_positions = _positions(Grid(nested_spec))
    assert len(set(ring_positions)) == len(ring_positions)  # one distinct key per pixel
    index_of = {position: i for i, position in enumerate(ring_positions)}

    permutation = np.array([index_of[position] for position in nested_positions])
    assert len(set(permutation.tolist())) == permutation.size  # a true permutation
    np.testing.assert_array_equal(area_nested, area_ring[permutation])
    assert not np.array_equal(permutation, np.arange(permutation.size))  # the orders differ
    np.testing.assert_allclose(np.sort(area_nested), np.sort(area_ring))

    assert area_nested.sum() == pytest.approx(SPHERE_AREA, rel=1e-6)


# ---------------------------------------------------------------------------
# The area-to-point orderings MIR does not get right by itself (the two review
# findings): the scanning order of regular lat/lon and Gaussian grids, which it
# always answers north to south and west to east, and grids whose spec eckit
# normalises to a bigger one -- regional latitudes on a full circle of
# longitudes, and sub-areas of reduced Gaussian grids.
# ---------------------------------------------------------------------------

# The asymmetric sub-area the ordering tests use: N 60, W 0, S 30, E 40 of the
# 10 degree global grid. Its edge rows and columns are clamped by MIR, so no two
# of its four corner boxes are equal: an area which lands on the wrong point is
# seen by the analytic reference below.
SCAN_AREA = [60, 0, 30, 40]


@pytest.mark.parametrize("order", [None, "i+j-", "i-j-", "i+j+", "i-j+"])
def test_regular_ll_sub_area_boxes_belong_to_their_points_in_every_scan(order):
    """Bug 1, every scanning order of a regular lat/lon sub-area: ``area[i, j]`` is
    the box of the point ``(lat[i, j], lon[i, j])``, checked against the analytic
    zone cut at the edges of the area.
    """
    spec = {"grid": [10, 10], "area": SCAN_AREA}
    if order is not None:
        spec = {**spec, "order": order}
    grid = Grid(spec)

    area = grid_box_areas(grid)

    lats, lons = _point_latlons(grid)
    expected = _box_areas(lats, lons, 10.0, 10.0, area=SCAN_AREA)
    np.testing.assert_allclose(area, expected, rtol=1e-9)
    assert np.all(area > 0)


def test_ascending_latitude_areas_are_the_descending_ones_flipped():
    """The visible half of bug 1: an ascending grid no longer carries the
    north-to-south answer MIR gave, it carries it flipped. The sub-area is
    asymmetric in latitude, so the flip changes the array.
    """
    descending = grid_box_areas(Grid({"grid": [10, 10], "area": SCAN_AREA}))
    ascending = grid_box_areas(Grid({"grid": [10, 10], "area": SCAN_AREA, "order": "i+j+"}))

    assert not np.array_equal(ascending, descending)
    np.testing.assert_array_equal(ascending, np.flipud(descending))


def test_scanned_global_regular_ll_boxes_belong_to_their_points():
    """Bug 1 on a global grid without an area key: the pole row lands last for an
    ascending grid, and the check is the analytic zone (poles clamped at +-90).
    """
    grid = Grid({"grid": [20, 20], "order": "i+j+"})

    area = grid_box_areas(grid)

    lats, lons = _point_latlons(grid)
    assert lats[0, 0] == -80.0 and lats[-1, 0] == 80.0  # the scan really is ascending
    np.testing.assert_allclose(area, _box_areas(lats, lons, 20.0, 20.0), rtol=1e-9)
    assert np.all(area > 0)
    assert area.sum() == pytest.approx(SPHERE_AREA, rel=1e-6)


def test_scanned_regular_gaussian_boxes_belong_to_their_points():
    """Bug 1 extends to the regular Gaussian grids: F16 with ``order`` i+j+
    iterates its points from the south, and the areas must follow.
    """
    whole = Grid("F16")
    scanned = Grid({"grid": "F16", "order": "i+j+"})
    whole_areas = grid_box_areas(whole).reshape(-1)

    area = grid_box_areas(scanned)

    assert area.shape == scanned.shape == whole.shape
    index_of = {position: i for i, position in enumerate(_positions(whole))}
    expected = np.array([whole_areas[index_of[position]] for position in _positions(scanned)])
    np.testing.assert_allclose(area.reshape(-1), expected, rtol=1e-12)
    # the reorder was not a no-op: MIR answers north to south, the ascending grid
    # iterates south to north, so its areas are the whole-grid ones flipped
    np.testing.assert_array_equal(area, np.flipud(whole_areas.reshape(whole.shape)))


def test_reduced_gaussian_sub_area_gets_the_whole_grid_boxes():
    """A sub-area of a reduced Gaussian grid: MIR returns fewer boxes than the area
    has points, so every point gets the whole-grid box of its position (this raised
    a reshape error through the public function before the fix).
    """
    part = Grid({"grid": "O4", "area": [60, 300, 30, 60]})
    whole = Grid("O4")
    whole_areas = grid_box_areas(whole).reshape(-1)

    area = grid_box_areas(part)

    assert area.shape == part.shape
    index_of = {position: i for i, position in enumerate(_positions(whole))}
    expected = np.array([whole_areas[index_of[position]] for position in _positions(part)])
    np.testing.assert_allclose(area.reshape(-1), expected, rtol=1e-12)
    assert np.all(area > 0)


def _whole_grid_index_by_position(part, whole, tolerance=1e-3):
    """The position in ``whole``'s points of every point of ``part``, by nearest match.

    Longitudes are compared as a difference folded onto ``[-180, 180)``, so a
    meridian that ``part`` reads as -60 and ``whole`` as 300 is one meridian. The
    match is deliberately independent of the quantised keys the implementation
    uses: eckit computes the Gaussian latitudes of a sub-area slightly
    differently from those of the whole grid (up to ~1e-6 degrees), which an exact
    key comparison in the test would trip over. A point with no whole-grid point
    within ``tolerance`` degrees makes the test fail loudly.
    """
    part_lats, part_lons = part.to_latlons()
    whole_lats, whole_lons = whole.to_latlons()
    part_lats = np.asarray(part_lats, dtype=np.float64).reshape(-1)
    part_lons = np.asarray(part_lons, dtype=np.float64).reshape(-1)
    whole_lats = np.asarray(whole_lats, dtype=np.float64).reshape(-1)
    whole_lons = np.asarray(whole_lons, dtype=np.float64).reshape(-1)

    index = np.empty(part_lats.size, dtype=np.int64)
    for i, (lat, lon) in enumerate(zip(part_lats, part_lons)):
        distance = np.maximum(np.abs(whole_lats - lat), np.abs(((whole_lons - lon + 180.0) % 360.0) - 180.0))
        j = int(np.argmin(distance))
        assert distance[j] <= tolerance, (
            f"point ({lat}, {lon}) of the sub-area has no whole-grid point within "
            f"{tolerance} degrees (closest is {whole_lats[j]}, {whole_lons[j]})"
        )
        index[i] = j
    return index


# Sub-areas for the position-matching sweep: [60, 300, 30, 60] crosses Greenwich
# widely (eckit normalises it to W -60, E 60 and its 0-meridian points come out of
# to_latlons as -1e-15 on some builds and exactly 0 and -60/300 on others, the case that broke the fold-before-
# round keys), the other two are narrow boxes straddling Greenwich and the 180th
# meridian. O4/O8 cannot build the narrow ones (an eckit assertion on a crop too
# fine for their lattice) and F32 is MIR's own point-by-point answer (no lookup),
# so those combinations are left out; both were probed on the installed build.
SUB_AREA_SWEEP = [
    (name, area)
    for area in ([60, 300, 30, 60], [60, 350, 30, 10], [60, 170, 30, 190])
    for name in (["O8"] if area == [60, 300, 30, 60] else ["O16", "O20", "O32"]) + ["N16", "N32", "F16"]
]


@pytest.mark.parametrize("name, area", SUB_AREA_SWEEP)
def test_gaussian_sub_area_points_find_their_whole_grid_boxes(name, area):
    """One area per point, each the whole-grid box of the point at the same
    (latitude, longitude mod 360), on grids and sub-areas whose points eckit
    computes with (or without) wrap-around and negative longitudes.
    """
    part = Grid({"grid": name, "area": area})
    whole = Grid(name)

    areas = grid_box_areas(part)

    assert areas.shape == part.shape
    assert np.all(areas > 0)
    index = _whole_grid_index_by_position(part, whole)
    whole_areas = grid_box_areas(whole).reshape(-1)
    np.testing.assert_allclose(areas.reshape(-1), whole_areas[index], rtol=1e-12)


def test_O20_greenwich_crossing_sub_area_returns_one_area_per_point():
    """The regression the review found: some builds of eckit (seen on macOS arm64)
    give three points of this sub-area on the Greenwich meridian as about -1e-15
    degrees, others (Linux x86_64 CI) as exactly 0. The key used to fold the
    negative to nearly 360 and could not match it to the whole grid's 0, so
    grid_box_areas raised instead of answering the 133 points. Each area must be
    the whole-grid box of its point, whichever way the build writes the meridian.
    The -1e-15 case itself is pinned independently of the platform by
    :func:`test_point_index_folds_the_longitudes_after_rounding`.
    """
    part = Grid({"grid": "O20", "area": [60, 300, 30, 60]})
    whole = Grid("O20")

    areas = grid_box_areas(part)

    assert part.shape == (133,) == areas.shape
    assert np.all(areas > 0)
    index = _whole_grid_index_by_position(part, whole)
    np.testing.assert_allclose(areas.reshape(-1), grid_box_areas(whole).reshape(-1)[index], rtol=1e-12)


class _FakePoints:
    """A grid reduced to what ``_point_index`` reads of it: ``to_latlons()``."""

    def __init__(self, lats, lons):
        self._latlons = (np.asarray(lats, dtype=np.float64), np.asarray(lons, dtype=np.float64))

    def to_latlons(self):
        return self._latlons


def test_point_index_folds_the_longitudes_after_rounding():
    """Longitudes written with floating-point noise find the whole grid's meridian.

    This pins the fold-after-rounding rule of the point lookup independently of the
    platform (and of eckit and MIR): -1e-15 is the meridian 0, a noisy negative
    -60.000000000000014 the meridian 300 and 359.9999999999999 the meridian 0 again.
    Folding onto [0, 360) before rounding would send -1e-15 to 360, a whole
    rounding step away from 0, and the lookup would fail.
    """
    from earthkit.geo.grids._grid_box_areas.array import _point_index

    whole = _FakePoints(
        [50.0, 40.0, 50.0, 50.0, 50.0],
        [0.0, 0.0, 300.0, 180.0, 120.0],
    )
    part = _FakePoints(
        [50.0, 40.0, 50.0, 50.0],
        [-1e-15, 359.9999999999999, -60.000000000000014, -180.00000000000011],
    )

    index = _point_index(whole, part)

    np.testing.assert_array_equal(index, [0, 1, 2, 3])


@pytest.mark.parametrize("order", [None, "i+j+"])
def test_regional_latitudes_on_a_grid_gone_round_the_earth(order):
    """Bug 2, grid form: eckit normalises regional latitudes on a full circle of
    longitudes to the whole grid spec, MIR answers the whole grid's 56 boxes and
    the grid holds 40 points; each point must get its own whole-grid box, and the
    scan must not move them.
    """
    spec = {"grid": [45, 30], "area": [60, 0, -60, 315]}
    if order is not None:
        spec = {**spec, "order": order}
    grid = Grid(spec)
    assert grid.shape == (5, 8)

    area = grid_box_areas(grid)

    lats, lons = _point_latlons(grid)
    # the whole-grid convention: zones between the midpoints of the 30 degree
    # Gaussian-free lattice, no clamping to the edges of the (lost) area
    np.testing.assert_allclose(area, _box_areas(lats, lons, 30.0, 45.0), rtol=1e-9)
    assert np.all(area > 0)
    if order is not None:
        descending = grid_box_areas(Grid({"grid": [45, 30], "area": [60, 0, -60, 315]}))
        np.testing.assert_array_equal(area, np.flipud(descending))


# ---------------------------------------------------------------------------
# The arrays-only function earthkit.geo.grids.array.grid_box_areas.
# ---------------------------------------------------------------------------


def test_array_function_is_exported_next_to_regrid():
    assert grids_array.__all__ == ["regrid", "grid_box_areas"]
    assert grids_array.regrid is regrid


@pytest.mark.parametrize(
    "spec, grid_spec, shape",
    [
        ({"grid": [10, 10]}, {"grid": [10, 10]}, (19, 36)),
        ("O20", {"grid": "O20"}, (2320,)),
        ('{"grid": [10, 10]}', {"grid": [10, 10]}, (19, 36)),
        ({"grid": [10, 10], "area": SCAN_AREA}, {"grid": [10, 10], "area": SCAN_AREA}, (4, 5)),
    ],
)
def test_array_function_on_a_grid_object_or_a_spec(spec, grid_spec, shape):
    from_spec = grids_array.grid_box_areas(spec)

    assert isinstance(from_spec, np.ndarray)
    assert from_spec.dtype == np.float64
    assert from_spec.shape == shape
    assert np.all(from_spec > 0)

    # a Grid object gives the same array as the spec it was built from
    np.testing.assert_array_equal(grids_array.grid_box_areas(Grid(grid_spec)), from_spec)
    # and the rich function gives the same array too
    np.testing.assert_array_equal(grid_box_areas(spec), from_spec)


def test_array_function_global_grid_sums_to_the_sphere():
    area = grids_array.grid_box_areas(Grid({"grid": [10, 10]}))

    assert area.shape == (19, 36)
    assert area.sum() == pytest.approx(SPHERE_AREA, rel=1e-6)


def test_array_function_areas_are_in_the_point_order_of_the_grid():
    grid = Grid({"grid": [10, 10], "area": SCAN_AREA, "order": "i+j+"})

    area = grids_array.grid_box_areas(grid)

    lats, lons = _point_latlons(grid)
    np.testing.assert_allclose(area, _box_areas(lats, lons, 10.0, 10.0, area=SCAN_AREA), rtol=1e-9)


@pytest.mark.parametrize("bad", [1, None, [10, 10], np.zeros(19 * 36)])
def test_array_function_bad_types_raise_type_error(bad):
    with pytest.raises(TypeError, match=r"earthkit\.geo\.grids\.grid_box_areas") as excinfo:
        grids_array.grid_box_areas(bad)

    assert "earthkit.geo.grids.array.grid_box_areas(earthkit.geo.grids.grid_object(data))" in str(excinfo.value)


# ---------------------------------------------------------------------------
# The experimental decoration of the two public functions: the docstring block
# and the one ExperimentalWarning per user call.
# ---------------------------------------------------------------------------


def _experimental_warnings(func, *args):
    """The ``ExperimentalWarning``s raised by ``func(*args)`` with de-duplication off.

    ``simplefilter("always")`` inside ``catch_warnings(record=True)`` switches off
    Python's de-duplication of repeated warnings, so a nested call which warned
    (a decorated branch behind a single user call) is recorded too instead of
    being hidden behind the first one; the count the caller asserts is the true
    number of warnings the call raised.
    """
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        func(*args)
    return [w for w in caught if issubclass(w.category, ExperimentalWarning)]


def test_public_function_is_experimental():
    """One user call on the rich function: exactly one ExperimentalWarning, naming it."""
    recorded = _experimental_warnings(grid_box_areas, {"grid": [10, 10]})

    assert len(recorded) == 1
    message = str(recorded[0].message)
    assert message.startswith("earthkit experimental:")
    assert "grid_box_areas" in message


def test_array_function_is_experimental():
    """One user call on the arrays-only function: exactly one ExperimentalWarning too."""
    recorded = _experimental_warnings(grids_array.grid_box_areas, {"grid": [10, 10]})

    assert len(recorded) == 1
    message = str(recorded[0].message)
    assert message.startswith("earthkit experimental:")
    assert "grid_box_areas" in message


def test_public_docstrings_carry_the_experimental_warning_block():
    """The decorator's Sphinx ``.. warning::`` block is in front of both docstrings."""
    for func in (grid_box_areas, grids_array.grid_box_areas):
        doc = func.__doc__ or ""
        assert doc.startswith(".. warning::")
        assert "Experimental API" in doc


# ---------------------------------------------------------------------------
# Wiring: the public function dispatches DataArrays/Datasets to the Xarray branch
# (fields go to the earthkit-data branch, whose wiring tests are in
# test_grid_box_areas_fieldlist.py). The branches themselves are tested in
# test_grid_box_areas_fieldlist.py and test_grid_box_areas_xarray.py; what is
# pinned here is that grid_box_areas() reaches them and hands their result back.
# ---------------------------------------------------------------------------


def _regular_latlon_data_array():
    """The xarray module and a global regular lat/lon DataArray (7 x 8 points), in memory.

    The steps are 30 and 45 degrees, which leaves an even number (8) of longitude
    columns: MIR's grid boxes need that of a periodic regular lat/lon grid.
    """
    xr = pytest.importorskip("xarray")
    latitudes = np.arange(90, -91, -30.0)
    longitudes = np.arange(0, 360, 45.0)
    da = xr.DataArray(
        np.zeros((latitudes.size, longitudes.size)),
        dims=["latitude", "longitude"],
        coords={"latitude": latitudes, "longitude": longitudes},
        name="t2m",
    )
    return xr, da


def test_data_array_input_gives_a_named_data_array():
    """A DataArray in gives a DataArray named "grid_box_area" on the input's dims."""
    xr, da = _regular_latlon_data_array()

    out = grid_box_areas(da)

    assert isinstance(out, xr.DataArray)
    assert out.name == "grid_box_area"
    assert out.dims == ("latitude", "longitude")
    assert out.shape == (7, 8)
    assert float(out.sum()) == pytest.approx(SPHERE_AREA, rel=1e-6)


def test_dataset_input_gives_a_dataset_with_the_area_variable():
    """A Dataset on one grid gives a Dataset whose only variable is "grid_box_area"."""
    xr, da = _regular_latlon_data_array()
    ds = da.to_dataset()

    out = grid_box_areas(ds)

    assert isinstance(out, xr.Dataset)
    assert list(out.data_vars) == ["grid_box_area"]
    assert float(out["grid_box_area"].sum()) == pytest.approx(SPHERE_AREA, rel=1e-6)


def _multi_grid_dataset():
    """The xarray module and a Dataset of two variables on two different grids.

    The construction of the multi-grid Datasets of test_grid_box_areas_xarray.py:
    a global 30 x 45 degree variable and one on a 30 x 36 degree grid under its
    own dimension names with CF attributes, merged into one Dataset so the branch
    detects two grids. Both have an even number of longitude columns, which MIR's
    grid boxes need of a periodic regular lat/lon grid.
    """
    xr = pytest.importorskip("xarray")
    latitudes = np.arange(90, -91, -30.0)
    whole = xr.Dataset(
        {"t2m": (("latitude", "longitude"), np.zeros((latitudes.size, 8)))},
        coords={
            "latitude": ("latitude", latitudes),
            "longitude": ("longitude", np.arange(0, 360, 45.0)),
        },
    )
    other = xr.Dataset(
        {"u": (("lat2", "lon2"), np.zeros((latitudes.size, 10)))},
        coords={
            "lat2": ("lat2", latitudes, {"standard_name": "latitude", "units": "degrees_north"}),
            "lon2": ("lon2", np.arange(0, 360, 36.0), {"standard_name": "longitude", "units": "degrees_east"}),
        },
    )
    return xr, xr.merge([whole, other])


def test_data_array_call_warns_once():
    """One user call on a DataArray: one ExperimentalWarning, none from the branch."""
    _xr, da = _regular_latlon_data_array()

    recorded = _experimental_warnings(grid_box_areas, da)

    assert len(recorded) == 1
    message = str(recorded[0].message)
    assert message.startswith("earthkit experimental:")
    assert "grid_box_areas" in message


def test_multi_grid_dataset_call_warns_once():
    """A Dataset of two variables on two grids: one warning, not one per variable."""
    _xr, ds = _multi_grid_dataset()

    recorded = _experimental_warnings(grid_box_areas, ds)

    assert len(recorded) == 1
    message = str(recorded[0].message)
    assert message.startswith("earthkit experimental:")
    assert "grid_box_areas" in message

    # the input really is two grids: the branch answers one area variable per grid
    out = grid_box_areas(ds)
    assert sorted(out.data_vars) == ["grid_box_area_t2m", "grid_box_area_u"]


@pytest.mark.parametrize("name", ["earthkit.data", "xarray"])
def test_dispatch_with_a_blocked_optional_package_raises_type_error(monkeypatch, name):
    """A loaded package whose import is blocked counts as not loaded: the ImportError is guarded."""
    monkeypatch.setitem(sys.modules, name, None)

    with pytest.raises(TypeError, match="grid_box_areas expects"):
        grid_box_areas(np.zeros(4))


def test_dispatch_never_imports_the_optional_packages():
    """Dispatching only looks for earthkit.data and xarray when loaded, it does not import them.

    The two are optional dependencies (and earthkit-data depends on earthkit-geo, so
    importing it at dispatch time would risk a cycle), and an object of theirs can only
    be in hand when its package is already loaded. Checked in a fresh interpreter, as in
    tests/test_imports.py: the pytest session itself has imported both by then.
    """
    code = "\n".join([
        "import sys",
        "import numpy as np",
        "from earthkit.geo.grids import Grid, grid_box_areas",
        "from earthkit.geo.grids import array",
        "grid_box_areas({'grid': [10, 10]})",
        "grid_box_areas(Grid('O20'))",
        "array.grid_box_areas({'grid': [10, 10]})",
        "try:",
        "    grid_box_areas(np.zeros(4))",
        "except TypeError:",
        "    pass",
        "bad = sorted(",
        "    m",
        "    for m in sys.modules",
        "    if m in ('earthkit.data', 'xarray') or m.startswith(('earthkit.data.', 'xarray.'))",
        ")",
        "print(','.join(bad))",
        "sys.exit(1 if bad else 0)",
    ])

    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=300)

    assert result.returncode == 0, (
        "grid_box_areas dispatched without importing earthkit.data or xarray; "
        f"the subprocess loaded: {result.stdout}\nstderr:\n{result.stderr}"
    )
