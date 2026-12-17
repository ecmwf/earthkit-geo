# (C) Copyright 2025- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

"""Spherical harmonics: the ``sh`` "grid" and its ``T<T>`` names.

``sh`` is not a real grid: a ``T<T>`` spec describes a triangular spectral
truncation, i.e. the coefficients of a spherical harmonics expansion, and has no
points (``docs/concepts/grid/types/spectral.rst``). Metadata still works, point
operations do not; both are asserted here exactly as observed (probed in
``.ecmwf-multi-agents/notes/grid-probe.md``, re-verified on eckit 2.5.1.38 and
2.5.0.32 for the audit in ``.ecmwf-multi-agents/notes/triage-xfail-audit.md``). The
errors raised by the point operations which ARE bound are EXPECTED behaviour for a
grid without points, not bugs.

Two things are not. Seven of the operations this file used to assert error messages
for (``to_points``, ``to_xyz``, ``point_coordinates``, ``search``, ``crop``,
``cropped``, ``reorder``) are not members of the ``_eckit_geo.Grid`` binding at all,
for any grid type: calling one is an ``AttributeError`` from Python, never an eckit
message (finding L-N in ``.ecmwf-multi-agents/notes/triage-long.md``). And two reads
abort the interpreter instead of raising: :attr:`Grid.order` (an uncaught
``eckit::NotImplemented``) and ``to_latlons()`` (an uncaught
``GridError: [SphericalHarmonics does not support gridded functionality]``). Both are
SIGABRT, uncatchable from Python (findings F1 and L-O), so they can never be read
inside a test run; :class:`TestSHOrder` and
:meth:`TestSHUnsupportedPointOperations.test_to_latlons_abort_confined_to_a_child_process`
document them from a child process which is allowed to die.
"""

import re
import signal
import subprocess
import sys
from math import prod

import pytest

from earthkit.geo.grids import Grid

pytestmark = pytest.mark.long_test

# Truncations that build and give correct metadata (all probed; T1 works too, T0 is
# rejected because the truncation must be positive).
TRUNCATIONS = [10, 21, 42, 63, 85, 159, 319, 639]

# The truncation the point operations were probed on (notes/grid-probe.md, sh table).
PROBED_TRUNCATION = 21

# Whole-earth placeholder. ``bounding_box()`` does not raise for ``sh`` and does not
# describe an extent either: it is the nominal global area (probe finding F5).
WHOLE_EARTH = (90.0, 0.0, -90.0, 360.0)

# Exception texts, as observed.
NOT_GRIDDABLE = "GridError: [SphericalHarmonics does not support gridded functionality]"
NO_LAT = "Not implemented: Grid: lat() is not implemented for type 'sh'"
NO_LON = "Not implemented: Grid: lon() is not implemented for type 'sh'"
NO_BOXES = "Serious bug: Representation::gridBoxes() not implemented for SphericalHarmonics"

# The operations the raw eckit binding does not expose at all (finding L-N): Python
# answers the attribute lookup, so this is the message, whatever the grid type.
NO_BINDING = "'_eckit_geo.Grid' object has no attribute '{name}'"

# The eckit message a bound reorder() would give for a grid without points. It is not
# asserted (reorder is not bound, see NO_BINDING); it is what the upstream report asks
# for once the binding exists.
NO_REORDER = "Not implemented: Grid: reorder() is not implemented for type 'sh'"

# The ways of building the same T<T> grid, all equivalent.
WAYS = ["name", "truncation", "positional", "spec"]


def build(way: str, truncation: int) -> Grid:
    """Build ``T<truncation>`` in one of the equivalent ways."""
    name = f"T{truncation}"
    if way == "name":
        return Grid(grid=name)
    if way == "truncation":
        return Grid(type="sh", truncation=truncation)
    if way == "positional":
        return Grid(name)
    if way == "spec":
        return Grid({"grid": name})
    raise AssertionError(f"unknown build way: {way}")


def expected_size(truncation: int) -> int:
    """Number of real spherical harmonics coefficients of a triangular truncation.

    Degrees ``n = 0..T`` carry ``n + 1`` orders each, so ``(T + 1)(T + 2) / 2``
    complex coefficients, i.e. twice as many real numbers. That is the
    ``(T + 1)(T + 2)`` of ``docs/concepts/grid/types/spectral.rst``.
    """
    return 2 * sum(n + 1 for n in range(truncation + 1))


def _child_reading(truncation: int, member: str) -> subprocess.CompletedProcess:
    """Read ``member`` of ``T<truncation>`` in a child process, which may die.

    The two members which let a C++ exception escape the bindings (``order`` and
    ``to_latlons()``) abort the interpreter, which no in-process test can survive;
    the child brackets the read with two markers so that the caller can see how far
    it got.
    """
    code = (
        "from earthkit.geo.grids import Grid\n"
        f"grid = Grid(grid='T{truncation}')\n"
        "print('BEFORE-MEMBER', flush=True)\n"
        f"print(grid.{member})\n"
        "print('AFTER-MEMBER', flush=True)\n"
    )
    return subprocess.run(
        [sys.executable, "-u", "-c", code],
        capture_output=True,
        text=True,
        timeout=120,
    )


class TestSHSpec:
    """The spec of an ``sh`` grid, and its canonical ``T<T>`` name."""

    @pytest.mark.parametrize("truncation", TRUNCATIONS)
    def test_canonical_spec_is_the_name(self, truncation):
        for way in WAYS:
            assert build(way, truncation).spec == {"grid": f"T{truncation}"}

    @pytest.mark.parametrize("truncation", TRUNCATIONS)
    def test_type(self, truncation):
        for way in WAYS:
            assert build(way, truncation).type == "sh"

    @pytest.mark.parametrize("truncation", TRUNCATIONS)
    def test_all_ways_are_equal(self, truncation):
        grids = [build(way, truncation) for way in WAYS]
        assert all(grid == grids[0] for grid in grids)

    @pytest.mark.parametrize("truncation", TRUNCATIONS)
    def test_round_trip_through_the_spec(self, truncation):
        grid = build("name", truncation)
        assert Grid(grid.spec) == grid

    def test_truncations_differ(self):
        a, b = Grid(grid="T42"), Grid(grid="T63")
        assert a != b
        assert a.spec != b.spec
        assert a.uid != b.uid
        assert a.size() != b.size()


class TestSHMetadata:
    """Metadata that works for ``sh``, checked against the truncation formula."""

    @pytest.mark.parametrize("truncation", TRUNCATIONS)
    def test_shape_is_the_flat_coefficient_count(self, truncation):
        assert build("name", truncation).shape == (expected_size(truncation),)

    @pytest.mark.parametrize("truncation", TRUNCATIONS)
    def test_size_matches_the_formula(self, truncation):
        assert expected_size(truncation) == (truncation + 1) * (truncation + 2)  # docs' closed form
        grid = build("name", truncation)
        assert grid.size() == expected_size(truncation)
        assert grid.size() == prod(grid.shape)

    @pytest.mark.parametrize("truncation", TRUNCATIONS)
    def test_bounding_box_is_the_whole_earth_placeholder(self, truncation):
        assert build("name", truncation).bounding_box() == WHOLE_EARTH

    @pytest.mark.parametrize("truncation", TRUNCATIONS)
    def test_spec_str(self, truncation):
        assert build("name", truncation).spec_str == f'{{"grid":"T{truncation}"}}'

    @pytest.mark.parametrize("truncation", TRUNCATIONS)
    def test_uid_is_stable(self, truncation):
        # Same uid for every build way, and for a repeated build in the same process.
        # (It is also stable across processes: these uids match the ones written down
        # in the probe notes, which ran in a separate interpreter.)
        uids = {build(way, truncation).uid for way in WAYS} | {build("name", truncation).uid}
        assert len(uids) == 1, uids
        (uid,) = uids
        assert re.fullmatch(r"[0-9a-f]{32}", uid), uid

    def test_uids_differ_between_truncations(self):
        uids = {build("name", truncation).uid for truncation in TRUNCATIONS}
        assert len(uids) == len(TRUNCATIONS)

    def test_projection_and_figure_are_reachable(self):
        # Not meaningful for sh (there is nothing to project): eckit hands back its
        # default projection and figure. Checked to exist, not for their values.
        grid = Grid(grid="T63")
        assert grid.projection is not None
        assert grid.figure is not None


class TestSHUnsupportedPointOperations:
    """Point operations: ``sh`` has no points, so these raise.

    Expected behaviour, not a bug: there is nothing to answer them with. Recorded
    here with the exact exception class (``RuntimeError`` carrying the eckit error
    text) and message. Every member which IS bound works on a point grid such as
    ``Grid(grid=[1, 1])`` (control-checked for these tests on eckit 2.5.1.38).

    Seven operations are not bound at all (finding L-N): ``to_points``, ``to_xyz``,
    ``point_coordinates``, ``search``, ``crop``, ``cropped`` and ``reorder`` are
    missing from ``_eckit_geo.Grid`` for every grid type, so they cannot be asked of
    ``sh`` or of anything else; :func:`test_operation_is_not_bound_to_the_grid` asserts
    the ``AttributeError`` which that lookup really raises. The eckit message a bound
    ``reorder`` would give is kept in :data:`NO_REORDER` for the upstream note.

    ``to_latlons`` is bound but aborts the interpreter, see
    :meth:`test_to_latlons_abort_confined_to_a_child_process`.
    """

    # fmt: off
    @pytest.mark.parametrize(
        "operation, message",
        [
            pytest.param(lambda g: g.to_unstructured_ll(), NOT_GRIDDABLE, id="to_unstructured_ll"),
            pytest.param(lambda g: g.lat(), NO_LAT, id="lat"),
            pytest.param(lambda g: g.distinct_latitudes(), NO_LAT, id="distinct_latitudes"),
            pytest.param(lambda g: g.y(), NO_LAT, id="y"),
            pytest.param(lambda g: g.lon(), NO_LON, id="lon"),
            pytest.param(lambda g: g.distinct_longitudes(), NO_LON, id="distinct_longitudes"),
            pytest.param(lambda g: g.x(), NO_LON, id="x"),
            pytest.param(lambda g: g.grid_box_areas(), NO_BOXES, id="grid_box_areas"),
        ],
    )
    # fmt: on
    def test_operation_is_not_supported(self, operation, message):
        # T21, the truncation the extra members were probed on; the messages name the
        # type, not the truncation, so they do not depend on it (except for
        # grid_box_areas(), checked separately below).
        grid = Grid(grid=f"T{PROBED_TRUNCATION}")
        with pytest.raises(RuntimeError, match=re.escape(message)):
            operation(grid)

    # The members the eckit Python bindings do not have: this is a property of the
    # binding, not of sh, so the same AttributeError comes from a point grid too.
    NOT_BOUND = ["to_points", "to_xyz", "point_coordinates", "search", "crop", "cropped", "reorder"]

    @pytest.mark.parametrize("name", NOT_BOUND)
    def test_operation_is_not_bound_to_the_grid(self, name):
        message = re.escape(NO_BINDING.format(name=name))
        grids = [Grid(grid=f"T{PROBED_TRUNCATION}"), Grid(grid=[1, 1])]
        for grid in grids:
            assert not hasattr(grid, name), f"{grid.type}: {name} unexpectedly exists"
            with pytest.raises(AttributeError, match=message):
                getattr(grid, name)

    @pytest.mark.xfail(
        run=False,
        reason="BROKEN: (F1 crash family, finding L-O) to_latlons() on an sh grid lets the C++ "
        "GridError '[SphericalHarmonics does not support gridded functionality]' "
        "(SphericalHarmonics.cc:62 cbegin) escape the bindings UNCAUGHT: the interpreter aborts with SIGABRT "
        "(rc -6, identical at eckit 2.5.0.32 and 2.5.1.38), so no Python exception is ever raised and the "
        "text below cannot be asserted in process; "
        "test_to_latlons_abort_confined_to_a_child_process documents the abort from a child",
    )
    def test_to_latlons_is_not_supported(self):
        # What a catchable implementation would give (the message of NOT_GRIDDABLE, as
        # to_unstructured_ll() still does above).
        grid = Grid(grid=f"T{PROBED_TRUNCATION}")
        with pytest.raises(RuntimeError, match=re.escape(NOT_GRIDDABLE)):
            grid.to_latlons()

    def test_to_latlons_abort_confined_to_a_child_process(self):
        # to_latlons() is in the same family as .order (see TestSHOrder): a member which
        # cannot answer kills the process instead of raising. Documented in a child that
        # is allowed to die. If eckit starts reporting it as a catchable Python exception
        # this test fails, which is the signal to turn the xfail above into a normal test.
        result = _child_reading(PROBED_TRUNCATION, "to_latlons()")
        reached = [line for line in result.stdout.splitlines() if line in ("BEFORE-MEMBER", "AFTER-MEMBER")]
        assert reached == ["BEFORE-MEMBER"], (
            f"expected the child to die while calling to_latlons(), it printed {reached} and exited with "
            f"{result.returncode}; stderr: {result.stderr[-300:]}"
        )
        assert result.returncode == -signal.SIGABRT, (
            f"expected the child to abort (SIGABRT), exit status was {result.returncode}; "
            f"stderr: {result.stderr[-300:]}"
        )

    def test_grid_box_areas_message_names_the_truncation(self):
        for truncation in (10, PROBED_TRUNCATION):
            message = f"{NO_BOXES}[truncation={truncation}]"
            with pytest.raises(RuntimeError, match=re.escape(message)):
                Grid(grid=f"T{truncation}").grid_box_areas()


class TestSHSpecErrors:
    """``truncation`` is required and must be positive (reference/grids.rst)."""

    @pytest.mark.parametrize(
        "kwargs, message",
        [
            ({"type": "sh"}, "SpecError: [truncation]"),
            ({"type": "sh", "truncation": 0}, "SpecError: [SphericalHarmonics: truncation must be positive]"),
            ({"type": "sh", "truncation": -1}, "SpecError: [Bad cast: Negative value cannot be cast to unsigned type]"),
        ],
    )
    def test_invalid_spec(self, kwargs, message):
        with pytest.raises(RuntimeError, match=re.escape(message)):
            Grid(**kwargs)

    # The name form is deliberately not checked: `Grid(grid="T0")` is rejected with
    # the misleading "Grid: cannot build grid without 'type'" (probe finding F6),
    # after eckit has dumped a list of all factories to stderr.


class TestSHOrder:
    """:attr:`Grid.order` aborts the interpreter for ``sh`` (finding F1)."""

    @pytest.mark.xfail(
        run=False,
        reason="BROKEN: reading .order aborts the interpreter (SIGABRT, uncaught C++ eckit::NotImplemented)",
    )
    def test_order_is_not_implemented(self):
        # Kept as a marker so the gap is listed by `-E long` without ever risking the
        # run: run=False means this body is never executed. It would abort Python.
        assert Grid(grid="T63").order == "i+j-"

    def test_order_abort_confined_to_a_child_process(self):
        # What actually documents the behaviour: reading .order kills the process.
        # Deliberately done in a child that is allowed to die. If eckit starts
        # reporting this as a catchable Python exception this test fails, which is the
        # signal to turn the xfail above into a normal test.
        result = _child_reading(10, "order")
        reached = [line for line in result.stdout.splitlines() if line in ("BEFORE-MEMBER", "AFTER-MEMBER")]
        assert reached == ["BEFORE-MEMBER"], (
            f"expected the child to die while reading .order, it printed {reached} and exited "
            f"with {result.returncode}; stderr: {result.stderr[-300:]}"
        )
        assert result.returncode == -signal.SIGABRT, (
            f"expected the child to abort (SIGABRT), exit status was {result.returncode}; "
            f"stderr: {result.stderr[-300:]}"
        )
