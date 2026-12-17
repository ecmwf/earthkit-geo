# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

"""Unit tests for the two xfail guards of ``regrid_common``.

``expect_upstream_bug`` (the registry marks, ``xfail(raises=RuntimeError)``) and
``expect_grib_compare_drift`` (the GRIB matrix's L-K marks,
``xfail(raises=GribCompareDrift)``) decide which failure an xfail mark may
swallow and which one must stay a real failure. They are pure Python -- a
callable, an exception and the xfail marks on a test node -- so this module
checks them directly, with no mir, no earthkit-data and no data files. The
fake ``request`` below only has to answer ``node.iter_markers("xfail")``,
which is all both guards read from a ``pytest.FixtureRequest``.
"""

import types

import pytest
from regrid_common import (
    GRIB_COMPARE_DRIFT_PREFIX,
    KNOWN_UPSTREAM_BUGS,
    GribCompareDrift,
    expect_grib_compare_drift,
    expect_upstream_bug,
    grib_compare_drift_segments,
    known_upstream_xfail,
)


class _Request:
    """A stand-in for ``pytest.FixtureRequest`` carrying the given xfail marks."""

    def __init__(self, *decorators):
        self._marks = [types.SimpleNamespace(name="xfail", kwargs=dict(decorator.kwargs)) for decorator in decorators]
        marks = self._marks
        self.node = types.SimpleNamespace(iter_markers=lambda name: [mark for mark in marks if mark.name == name])


def _raiser(error):
    """A callable that raises ``error``."""

    def backend(*args, **kwargs):
        raise error

    return backend


def _raised(call):
    """Run ``call``, return the exception it raised (for identity checks)."""
    try:
        call()
    except BaseException as error:  # noqa: BLE001  -- catching is the point of this probe
        return error
    raise AssertionError("the guarded call did not raise")


# ---------------------------------------------------------------------------
# expect_upstream_bug
# ---------------------------------------------------------------------------


def test_registered_error_is_re_raised_unchanged():
    """The registered RuntimeError passes through as the SAME object: the mark matches it."""
    request = _Request(known_upstream_xfail("G4"))
    error = RuntimeError(KNOWN_UPSTREAM_BUGS["G4"][1])
    assert _raised(lambda: expect_upstream_bug(request, _raiser(error))) is error


def test_unexpected_runtime_error_becomes_assertion_error():
    """Another RuntimeError -- a new breakage, a bug that moved -- is NOT what the mark takes."""
    request = _Request(known_upstream_xfail("G4"))
    unexpected = RuntimeError("UserError: something else broke entirely")
    with pytest.raises(AssertionError) as caught:
        expect_upstream_bug(request, _raiser(unexpected))
    assert caught.value.__cause__ is unexpected
    assert "something else broke entirely" in str(caught.value)
    assert KNOWN_UPSTREAM_BUGS["G4"][1] in str(caught.value)


def test_missing_reference_error_passes_through_unchanged():
    """A FileNotFoundError (a reference npz that is not there) is never swallowed."""
    request = _Request(known_upstream_xfail("G4"))
    error = FileNotFoundError("Regrid test data file .../O32/ll-10x10.npz does not exist")
    raised = _raised(lambda: expect_upstream_bug(request, _raiser(error)))
    assert raised is error


def test_multiple_marks_accept_every_registered_text():
    """A node can carry two bug ids (the G3 round trips); either text passes, nothing else does."""
    request = _Request(known_upstream_xfail("G3-in"), known_upstream_xfail("G3-out"))
    for bug in ("G3-in", "G3-out"):
        error = RuntimeError(KNOWN_UPSTREAM_BUGS[bug][1])
        assert _raised(lambda: expect_upstream_bug(request, _raiser(error))) is error
    unexpected = RuntimeError("Assertion failed: some third assert")
    with pytest.raises(AssertionError) as caught:
        expect_upstream_bug(request, _raiser(unexpected))
    assert caught.value.__cause__ is unexpected
    assert KNOWN_UPSTREAM_BUGS["G3-in"][1] in str(caught.value)
    assert KNOWN_UPSTREAM_BUGS["G3-out"][1] in str(caught.value)


def test_successful_return_value_passes_through():
    """No exception: the guard returns what its call returned (the strict mark turns a fixed bug into an XPASS)."""
    request = _Request(known_upstream_xfail("L-I"))
    sentinel = object()
    assert expect_upstream_bug(request, lambda: sentinel) is sentinel


def test_no_registry_mark_runs_unguarded():
    """Without a registry id on the node the call is unguarded: any error type propagates unchanged."""
    unmarked = _Request()
    error = RuntimeError("anything at all")
    assert _raised(lambda: expect_upstream_bug(unmarked, _raiser(error))) is error
    assert expect_upstream_bug(unmarked, lambda: 42) == 42

    # an xfail mark that names no registry bug (the GRIB builder's own, §L-L/§L-M style)
    other = _Request(pytest.mark.xfail(raises=RuntimeError, strict=True, reason="BROKEN: ..."))
    assert _raised(lambda: expect_upstream_bug(other, _raiser(error))) is error


# ---------------------------------------------------------------------------
# expect_grib_compare_drift
# ---------------------------------------------------------------------------

_LK_REASON = GRIB_COMPARE_DRIFT_PREFIX + "the reference has (6, 19) | 73 of 73 values differ || drifted npz"


def _lk_request():
    return _Request(pytest.mark.xfail(raises=GribCompareDrift, strict=True, reason=_LK_REASON))


def test_grib_compare_drift_guard():
    """Only the recorded comparison failure becomes the GribCompareDrift the L-K mark accepts."""
    request = _lk_request()

    # every segment in the message -> the mark's exception, with the original as cause
    recorded = AssertionError("field 0: the reference has (6, 19), 73 of 73 values differ from it")
    raised = _raised(lambda: expect_grib_compare_drift(request, _raiser(recorded)))
    assert isinstance(raised, GribCompareDrift)
    assert raised.__cause__ is recorded

    # the segments spread over the exception chain (the nearest case: the tie-check guard names
    # the field, the strict comparison underneath carries the numbers) still match
    inner = AssertionError("73 of 73 values differ from the reference")
    outer = AssertionError("field 0 input: the reference has (6, 19)")
    outer.__context__ = inner
    raised = _raised(lambda: expect_grib_compare_drift(request, _raiser(outer)))
    assert isinstance(raised, GribCompareDrift)
    assert raised.__cause__ is outer

    # one segment missing -> the plain AssertionError stays (the mark cannot take it down)
    different = AssertionError("the reference has (6, 20), 73 of 73 values differ")
    raised = _raised(lambda: expect_grib_compare_drift(request, _raiser(different)))
    assert type(raised) is AssertionError

    # a missing reference fails for real, the record cannot hide it
    missing = FileNotFoundError("Regrid test data file .../rotated_ll_subarea.grib2/10x10.npz does not exist")
    assert _raised(lambda: expect_grib_compare_drift(request, _raiser(missing))) is missing

    # a case that compares clean returns from the guard; its strict mark turns it into the
    # XPASS failure that alerts to the re-record
    assert expect_grib_compare_drift(request, lambda: None) is None

    # an unmarked (normal) triple runs unguarded
    sentinel = object()
    assert expect_grib_compare_drift(_Request(), lambda: sentinel) is sentinel


def test_grib_compare_drift_segments_parse():
    """The segment reader only recognises the L-K form and takes the note out."""
    assert grib_compare_drift_segments(_LK_REASON) == (
        "the reference has (6, 19)",
        "73 of 73 values differ",
    )
    assert grib_compare_drift_segments("KNOWN MIR BUG: Not implemented -- ... [G4]") == ()
    assert grib_compare_drift_segments("") == ()
    assert grib_compare_drift_segments(GRIB_COMPARE_DRIFT_PREFIX + " || only a note") == ()
