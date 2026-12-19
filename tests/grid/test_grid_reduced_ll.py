# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

"""Tests for the eckit grid type ``reduced_ll``: a reduced latitude-longitude grid --
equally spaced latitudes spanning exactly -90..+90, with ``pl[j]`` points on a full
360 degree circle of ``360/pl[j]`` longitudes in latitude row ``j``.

``earthkit.geo.grids.Grid`` *is* ``eckit.geo.Grid``, so everything here is the eckit
grid itself plus ``to_unstructured_ll()``; no earthkit-geo workaround is asserted or
tested, and the GRIB/xarray paths (which read a typeless ecCodes spec) are out of
scope here. The expectations are derived from the grid's definition (``180/(rows-1)``
latitude steps, one circle of ``360/pl[j]`` longitudes per row, ``sum(pl)`` points),
never copied out of the library; only the observed eckit error texts and the uid-form
spec of a conversion are locked as they are. All facts are from the probe in
``.ecmwf-multi-agents/notes/reduced-ll-probe.md``, re-verified on eckit 2.5.1.38.

Two kinds of test live here:

* plain tests of what works, including the canonical spec echo ``{"pl": [...]}`` (which
  drops ``type``) and the catchable error messages of the degenerate ``pl`` cases;
* regression tests of what does not work, one per upstream defect (E1..E6 of the probe).
  A defect that raises or answers wrongly is ``xfail(strict=True, reason="eckit 2.5.1.38:
  ...")`` and asserts the CORRECT behaviour, so a fixed eckit makes it XPASS and the mark
  must be removed; a defect that aborts the interpreter (SIGABRT, rc=134) is
  ``xfail(run=False, reason="BROKEN: ...")`` and is never executed in the pytest process,
  like the F1/F4 cases of ``test_grid_types.py``. Each of them carries the complete data
  its check needs. No test reads ``shape``, ``size()`` or ``to_latlons()`` of a grid with a
  row of 1 or a negative ``pl`` (the two shapes that abort, E3/E4); ``pl=0`` rows are safe
  and hold no point, so their latitude is simply not read from the coordinate arrays.
"""

import json

import numpy as np
import pytest

from earthkit.geo.grids import Grid
from earthkit.geo.grids.array import regrid
from earthkit.geo.utils.testing import NO_MIR

# The reference grid: 7 rows, 32 points (probe section 1).
PL = [2, 4, 6, 8, 6, 4, 2]
SPEC = {"type": "reduced_ll", "pl": PL}

# The pl of the O4/N4 octahedral grid, which this build expands to for both names.
O4_PL = [20, 24, 28, 32, 32, 28, 24, 20]

# A regional reduced_ll: the latitudes are re-spaced inside the area, longitudes full circle.
AREA = [85, 0, -85, 360]

GLOBAL_BBOX = (90.0, 0.0, -90.0, 360.0)

# The reasons, one per probe defect, quoted with the version they were verified on.
E1 = (
    "eckit 2.5.1.38: E1 the canonical spec of a reduced_ll drops 'type', and a typeless "
    "pl spec is the reduced_gg spelling, so Grid(g.spec)/Grid(g.spec_str) build a reduced "
    "Gaussian and die with 'Assertion failed: lats.size() == pl_.size() (ReducedGaussian.cc:29)' "
    "even though the build was given a valid reduced_ll. docs/concepts/grid/spec.rst makes the "
    "round trip of the canonical spec a property to rely on"
)
E1B = (
    "eckit 2.5.1.38: E1b Grid({'uid': ...}) is broken for reduced_ll for the same reason as E1: "
    "the uid registry stores the typeless canonical spec, so reading back a reduced_ll uid builds "
    "a reduced Gaussian and raises 'Assertion failed: lats.size() == pl_.size()'. Other grids "
    "rebuild from their own uid (see test_build_from_own_uid in test_grid_types.py)"
)
E2 = (
    "eckit 2.5.1.38: E2 'order' is accepted and silently ignored on reduced_ll -- .order reads "
    "'i+j-' back, the spec drops the key and the uid equals the default grid's -- and it is not "
    "even validated: 'unknown' builds too, while regular_ll refuses it with OrderError. Same "
    "family as reduced_gg's F3, without the validation"
)
E3 = (
    "BROKEN: E3 (SIGABRT) pl=[1,1] builds, echoes {'pl': [1, 1]} and reports a bounding box, but "
    "reading .shape/.size()/to_latlons() ABORTS the whole Python process (uncaught C++ "
    "eckit::AssertionFailed 'Assertion failed: 2 <= Ni (ReducedLonLat.cc:32 make_lon_range)', "
    "rc=134 verified in a subprocess; only to_unstructured_ll() translates it into a RuntimeError). "
    "The row-length check belongs in the build, as a catchable error; run=False is load-bearing "
    "here: in process it kills the test run"
)
E4 = (
    "BROKEN: E4 (SIGABRT) a negative pl builds -- Grid({'pl': [-2, 4, -2]}) succeeds and the "
    "canonical spec echoes the negatives -- and .shape/.size()/to_latlons() then ABORT the whole "
    "Python process (uncaught C++ eckit::BadCast 'Negative value cannot be cast to unsigned "
    "type (SafeCasts.h:25 into_unsigned)', rc=134 verified in a subprocess). The spec reader "
    "must reject pl < 0 at the build; run=False is load-bearing here"
)
E5 = (
    "eckit 2.5.1.38: E5 a reduced_ll whose area does not span the full 360 degrees its rows need "
    "dies on an arithmetic assertion -- 'Assertion failed: (a < b) == (a_ < b_) "
    "(eckit/geo/range/Regular.cc:131)', catchable but meaningless. The build should refuse the "
    "inconsistent longitude range by name (reduced_ll rows are one full circle)"
)
E6 = (
    "eckit 2.5.1.38: E6 a rejected grid name quotes the wrong table: "
    "Grid({'type': 'reduced_ll', 'grid': 'N8'}) says 'Bad value: reduced_classical_pl: unknown "
    "N=8' -- the user asked for an equally spaced grid and the message cites the classical "
    "Gaussian pl table (cosmetic, but error matching then looks for the wrong grid type)"
)


def row_of(pl, lat, lon, j):
    """The (latitude, longitudes) of row ``j`` of a grid with ``pl`` points per row, i+j- order."""
    start = sum(pl[:j])
    return float(lat[start]), [float(v) for v in lon[start : start + pl[j]]]


def row_latitudes(pl, lat):
    """The latitude of every non-empty row, read off the flat i+j- latitude array."""
    return [float(lat[sum(pl[:j])]) for j in range(len(pl)) if pl[j]]


def grid_latlons(spec):
    """``to_latlons()`` as plain float arrays (the i+j- scan: north row first)."""
    lat, lon = Grid(spec).to_latlons()
    return np.asarray(lat, dtype=float), np.asarray(lon, dtype=float)


def expected_row_longitudes(n):
    """The ``n`` longitudes of one row: a full circle, starting at 0, ``360/n`` apart."""
    return [k * 360.0 / n for k in range(n)]


def expected_latitudes(pl, north=90.0, south=-90.0):
    """The ``len(pl)`` equally spaced latitudes, north to south, spanning north..south."""
    steps = len(pl) - 1
    return [north + (south - north) * j / steps for j in range(steps + 1)]


# --------------------------------------------------------------------------
# what works: building, members, points, specs and the working conversion
# --------------------------------------------------------------------------


def test_build_from_pl_members():
    grid = Grid(SPEC)

    assert grid.type == "reduced_ll"
    # flat, like reduced_gg: one dimension of sum(pl) points
    assert tuple(grid.shape) == (32,)
    assert grid.size() == sum(PL) == 32
    assert grid.size() == np.prod(grid.shape)
    # i+j- is the default order, and the only one this type ever reports (see E2)
    assert grid.order == "i+j-"
    assert isinstance(grid.uid, str)
    assert len(grid.uid) == 32
    assert Grid(SPEC) == grid


def test_to_latlons_rows_latitudes_and_longitudes():
    grid = Grid(SPEC)
    lat, lon = grid_latlons(SPEC)
    assert len(lat) == len(lon) == sum(PL)

    # the row latitudes are the equally spaced ones of the grid definition, north to south
    # (180/(rows-1) = 30 degrees apart here), and their actual differences are 30 degrees
    lats = expected_latitudes(PL)
    distinct = sorted({round(float(v), 9) for v in lat}, reverse=True)
    assert distinct == pytest.approx(lats, abs=1e-9)
    assert [b - s for b, s in zip(distinct, distinct[1:])] == pytest.approx([30.0] * (len(PL) - 1))
    assert list(grid.distinct_latitudes()) == pytest.approx(lats, abs=1e-9)

    for j, n in enumerate(PL):
        row_lat, row_lons = row_of(PL, lat, lon, j)
        assert row_lat == pytest.approx(lats[j], abs=1e-9)
        # one full circle of 360/n longitudes, starting at 0, in the row's own increment
        assert row_lons == pytest.approx(expected_row_longitudes(n)), f"row {j}"

    # north row first, and the pl=2 pole rows hold the classic duplicated pole point
    assert lat[0] == pytest.approx(90.0, abs=1e-9)
    assert row_of(PL, lat, lon, 0)[1] == pytest.approx([0.0, 180.0])
    assert row_of(PL, lat, lon, len(PL) - 1)[0] == pytest.approx(-90.0, abs=1e-9)
    assert row_of(PL, lat, lon, len(PL) - 1)[1] == pytest.approx([0.0, 180.0])


# pl needs no mirror symmetry and rows may be empty; the latitudes always span -90..+90,
# and an edge row of pl > 2 puts that many coincident points ON the pole.
GEOMETRY_CASES = [
    pytest.param([4, 8, 12], id="asymmetric-pl"),
    pytest.param([0, 4, 0], id="empty-pole-rows"),
    pytest.param([8, 8, 8, 8], id="equal-rows-on-the-poles"),
    pytest.param([3, 5, 7, 9, 7, 5, 3], id="odd-row-counts"),
]


@pytest.mark.parametrize("pl", GEOMETRY_CASES)
def test_geometry_follows_pl(pl):
    spec = {"type": "reduced_ll", "pl": pl}
    grid = Grid(spec)
    assert grid.type == "reduced_ll"
    assert tuple(grid.shape) == (sum(pl),)
    assert grid.size() == sum(pl)

    lat, lon = grid_latlons(spec)
    assert len(lat) == len(lon) == sum(pl)
    for j, n in enumerate(pl):
        # every row, empty ones included (they contribute no point), is one full circle
        assert [float(v) for v in lon[sum(pl[:j]) : sum(pl[:j]) + n]] == pytest.approx(expected_row_longitudes(n))
    # the non-empty rows sit on the equally spaced latitudes, north row first
    assert row_latitudes(pl, lat) == pytest.approx([x for j, x in enumerate(expected_latitudes(pl)) if pl[j]], abs=1e-9)
    # an empty row is still a latitude of the grid: distinct_latitudes() has len(pl) of them
    assert list(grid.distinct_latitudes()) == pytest.approx(expected_latitudes(pl), abs=1e-9)
    assert tuple(grid.bounding_box()) == GLOBAL_BBOX


def test_empty_pole_rows_keep_their_latitude():
    # pl=0 rows hold no point but are still latitudes of the grid: 4 points, 3 rows
    grid = Grid({"type": "reduced_ll", "pl": [0, 4, 0]})
    assert grid.size() == 4
    lat, lon = grid_latlons({"type": "reduced_ll", "pl": [0, 4, 0]})
    assert list(lat) == pytest.approx([0.0] * 4)
    assert list(lon) == pytest.approx(expected_row_longitudes(4))
    assert list(grid.distinct_latitudes()) == pytest.approx([90.0, 0.0, -90.0])


def test_pole_rows_hold_their_whole_pl_of_coincident_points():
    # a pole row of pl=2 is the classic duplicated pole; a pole row of pl=8 puts every one
    # of its 8 points ON the pole -- the count of distinct latitudes is len(pl) either way
    for pl, at_the_pole in ([2, 4, 2], 2), ([8, 8, 8], 8):
        lat, _ = grid_latlons({"type": "reduced_ll", "pl": pl})
        assert int(np.isclose(lat, 90.0).sum()) == at_the_pole
        assert int(np.isclose(lat, -90.0).sum()) == at_the_pole
        assert len(set(np.round(lat, 9))) == len(pl)


def test_bounding_box_is_global_by_default():
    assert tuple(Grid(SPEC).bounding_box()) == GLOBAL_BBOX


def test_area_is_echoed_and_the_latitudes_respace_inside_it():
    grid = Grid({**SPEC, "area": AREA})

    assert grid.spec == {"area": AREA, "pl": PL}  # the typeless echo again (E1), area kept as given
    assert tuple(grid.bounding_box()) == (85.0, 0.0, -85.0, 360.0)
    assert grid.size() == sum(PL)  # the area re-spaces the rows, it does not clip them

    # 170/(7-1) = 28.333... apart, north row first; the row longitudes are unaffected by
    # the latitude snap, and the point count is unchanged
    lats = expected_latitudes(PL, north=85.0, south=-85.0)
    lat, lon = grid_latlons({**SPEC, "area": AREA})
    assert row_latitudes(PL, lat) == pytest.approx(lats, abs=1e-9)
    assert list(grid.distinct_latitudes()) == pytest.approx(lats)
    for j, n in enumerate(PL):
        assert [float(v) for v in lon[sum(PL[:j]) : sum(PL[:j]) + n]] == pytest.approx(expected_row_longitudes(n))


def test_canonical_spec_echo_drops_the_type():
    # docs: a canonical spec normally names its grid; here 'type' is missing from both
    # echoes, which is the cause of the E1/E1b round trips below. Locked as it is, so
    # that the round-trip xfail marks can be removed against a fixed echo.
    grid = Grid(SPEC)
    assert grid.spec == {"pl": PL}
    assert json.loads(grid.spec_str) == {"pl": PL}


def test_a_name_is_dropped_from_the_spec():
    grid = Grid(SPEC)
    named = Grid({**SPEC, "name": "EARTHKIT-GEO-T6-RLL"})
    assert named.spec == {"pl": PL}  # name is not part of the canonical spec
    assert named == grid
    assert named.uid == grid.uid


@pytest.mark.parametrize(
    "spec", [{"type": "reduced_ll", "N": 4}, {"type": "reduced_ll", "grid": "O4"}], ids=["N4", "O4"]
)
def test_n_and_grid_name_expand_to_a_pl(spec):
    # both names are honoured without a pl and expanded into it; the echo is pl only
    grid = Grid(spec)
    assert grid.type == "reduced_ll"
    assert grid.spec == {"pl": O4_PL}
    assert grid.size() == sum(O4_PL) == 4 * 4**2 + 36 * 4  # octahedral count: 4N^2 + 36N
    assert grid == Grid({"type": "reduced_ll", "pl": O4_PL})
    assert grid.distinct_latitudes()[0] == pytest.approx(90.0)
    assert len(grid.distinct_latitudes()) == len(O4_PL)


def test_pl_wins_when_both_are_given():
    grid = Grid({**SPEC, "N": 4})
    assert grid.spec == {"pl": PL}
    assert grid.size() == sum(PL)
    assert grid.uid == Grid(SPEC).uid  # N is ignored, not merged


def test_grid_spacing_is_not_a_reduced_ll_name():
    # F016 and [dx, dy] are regular_gg/regular_ll spellings: without a pl they leave the
    # spec with nothing this builder uses
    for name in ("F016", [2, 2]):
        with pytest.raises(RuntimeError, match=r"SpecError: \[pl\]"):
            Grid({"type": "reduced_ll", "grid": name})


def test_to_unstructured_ll_carries_the_points_out():
    # the documented lossless conversion, and the only spec form of a reduced_ll that
    # reads back today: unstructured_ll keeps type and uid in its canonical spec
    grid = Grid(SPEC)
    uns = grid.to_unstructured_ll()

    assert uns.type == "unstructured_ll"
    assert uns.size() == grid.size() == 32
    assert tuple(uns.bounding_box()) == GLOBAL_BBOX
    for a, b in zip(uns.to_latlons(), grid.to_latlons()):
        np.testing.assert_allclose(np.asarray(a, dtype=float), np.asarray(b, dtype=float), rtol=0, atol=1e-12)

    assert set(uns.spec) == {"type", "uid"}
    assert uns.spec["type"] == "unstructured_ll"
    assert uns.spec["uid"] == uns.uid
    assert Grid(uns.spec).uid == uns.uid
    assert Grid({"uid": uns.uid}) == uns


# --------------------------------------------------------------------------
# catchable errors of the degenerate specs (message texts locked)
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "spec",
    [
        pytest.param({"type": "reduced_ll"}, id="no-pl"),
        pytest.param({"type": "reduced_ll", "pl": "2,4,2"}, id="pl-string"),
        pytest.param({"type": "reduced_ll", "pl": [2.5, 4.0, 2.5]}, id="pl-floats"),
    ],
)
def test_pl_must_be_a_list_of_ints(spec):
    with pytest.raises(RuntimeError, match=r"SpecError: \[pl\]"):
        Grid(spec)


def test_empty_pl_is_refused():
    with pytest.raises(RuntimeError, match=r"Assertion failed: !list\.empty\(\)"):
        Grid({"type": "reduced_ll", "pl": []})


def test_a_single_row_pl_is_refused_at_the_build():
    # pl=[1] is one latitude row of one point: caught by the latitude count at the build,
    # unlike pl=[1,1] (E3), whose row-length check is deferred to a call that aborts
    with pytest.raises(RuntimeError, match=r"Assertion failed: 2 <= Nj"):
        Grid({"type": "reduced_ll", "pl": [1]})


def test_a_flipped_area_is_refused():
    with pytest.raises(RuntimeError, match=r"Assertion failed: south\(\) <= north\(\)"):
        Grid({**SPEC, "area": [-85, 0, 85, 360]})


def test_a_rotation_must_be_lat_lon():
    with pytest.raises(RuntimeError, match=r"Rotation: expected 'rotation' as \[lat, lon\]"):
        Grid({**SPEC, "rotation": [30, 40, 50]})


def test_an_unknown_type_alias_is_refused():
    with pytest.raises(RuntimeError, match=r"has no builder for"):
        Grid({"type": "reduced_lat_lon", "pl": PL})


# --------------------------------------------------------------------------
# eckit defects: E1, E1b, E2, E5, E6 raise or answer wrongly, so they are
# strict xfails asserting the correct behaviour; E3, E4 abort the process.
# --------------------------------------------------------------------------


@pytest.mark.xfail(strict=True, reason=E1)
def test_canonical_spec_roundtrip_broken():
    # docs: building from the canonical spec gives an equal grid with the same points
    grid = Grid(SPEC)
    assert grid.spec == {"type": "reduced_ll", "pl": PL}  # the echo must name its type
    assert Grid(grid.spec) == grid
    assert Grid(grid.spec).uid == grid.uid
    assert Grid(grid.spec_str) == grid


@pytest.mark.xfail(strict=True, reason=E1B)
def test_own_uid_roundtrip_broken():
    grid = Grid(SPEC)
    rebuilt = Grid({"uid": grid.uid})
    assert rebuilt.type == "reduced_ll"
    assert rebuilt == grid
    assert rebuilt.uid == grid.uid


VALID_ORDERS = [pytest.param(o, id=o) for o in ("i+j+", "i-j+", "j+i+")]


@pytest.mark.xfail(strict=True, reason=E2)
@pytest.mark.parametrize("order", VALID_ORDERS)
def test_order_is_honoured_broken(order):
    grid = Grid({**SPEC, "order": order})
    assert grid.order == order
    assert grid.uid != Grid(SPEC).uid  # a different scan is a different grid
    assert grid.spec == {"pl": PL, "order": order}


@pytest.mark.xfail(strict=True, reason=E2)
def test_a_nonsense_order_is_refused_broken():
    # regular_ll refuses an invalid order with OrderError (test_bad_order_raises);
    # reduced_ll builds it as the default grid instead of saying so
    with pytest.raises(RuntimeError, match=r"[Oo]rder"):
        Grid({**SPEC, "order": "unknown"})


@pytest.mark.xfail(strict=True, reason=E5)
def test_an_area_shorter_than_a_full_circle_is_refused_by_name_broken():
    # reduced_ll rows are full circles; an area spanning 30 degrees of longitude is an
    # input error, and the refusal must not be an arithmetic assertion of the range snap
    with pytest.raises(RuntimeError) as excinfo:
        Grid({"type": "reduced_ll", "pl": [8, 8, 8], "area": [75, 0, -75, 30]})
    assert "(a < b)" not in str(excinfo.value)


@pytest.mark.xfail(strict=True, reason=E6)
def test_a_rejected_grid_name_quotes_its_own_grid_type_broken():
    with pytest.raises(RuntimeError) as excinfo:
        Grid({"type": "reduced_ll", "grid": "N8"})
    assert "reduced_classical_pl" not in str(excinfo.value)
    assert "reduced_ll" in str(excinfo.value)


@pytest.mark.xfail(run=False, reason=E3)
def test_a_pl_row_of_one_is_refused_at_the_build_broken():
    # NEVER RUN THIS IN THE PYTEST PROCESS: the build succeeds today and the first read
    # of .shape/.size()/to_latlons() aborts it (rc=134)
    with pytest.raises(RuntimeError):
        Grid({"type": "reduced_ll", "pl": [1, 1]})


@pytest.mark.xfail(run=False, reason=E4)
def test_a_negative_pl_is_refused_at_the_build_broken():
    # NEVER RUN THIS IN THE PYTEST PROCESS: the build succeeds today, echoes the negatives
    # in the spec and aborts on the first geometry call (rc=134)
    with pytest.raises(RuntimeError):
        Grid({"type": "reduced_ll", "pl": [-2, 4, -2]})


# --------------------------------------------------------------------------
# the MIR array path: only the cheap, stable fact -- reduced_ll has no MIR
# parametrisation. Every other regrid route is out of scope (probe section 3).
# --------------------------------------------------------------------------


@pytest.mark.skipif(NO_MIR, reason="No mir available")
@pytest.mark.parametrize("interpolation", ["linear", "nearest-neighbour"])
def test_mir_regrid_rejects_a_reduced_ll_input_spec(interpolation):
    with pytest.raises(RuntimeError, match=r"unsupported grid type: 'reduced_ll'"):
        regrid(
            np.zeros(sum(PL)),
            in_grid=dict(SPEC),  # a copy: the module-level SPEC must stay pristine for other tests
            out_grid={"type": "regular_ll", "grid": [20, 20]},
            interpolation=interpolation,
        )
