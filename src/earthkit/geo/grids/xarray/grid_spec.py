# (C) Copyright 2024 Anemoi contributors.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.


"""Functions building gridspecs from distinct coordinate values.

See :ref:`gridspec <grid-spec>` for the gridspec format.
"""

import math
import warnings
from fractions import Fraction
from functools import lru_cache
from typing import Any, Optional

import numpy as np


def _offset(value: float, increment: float, atol: float = 1e-9) -> float:
    """Get ``value`` modulo ``increment``, snapping values near 0 or ``increment`` to 0."""
    offset = value % increment
    if np.isclose(offset, 0, atol=atol) or np.isclose(offset, increment, atol=atol):
        return 0.0
    return offset


def _is_single_precision(values: np.ndarray) -> bool:
    """Whether ``values`` is stored with float32 or coarser precision."""
    return np.issubdtype(values.dtype, np.floating) and np.finfo(values.dtype).eps >= np.finfo(np.float32).eps


def _round6(value: float) -> float:
    """Re-read ``value`` at 6 significant digits, the reliable precision of a float32."""
    return float(f"{value:.6g}")


def _round12(value: float) -> float:
    """Re-read ``value`` at 12 decimals, the precision a gridspec carries its increments at."""
    return float(f"{value:.12f}")


# how far a point of a float32 axis may sit from the lattice its cleaned increment and ends
# describe, in ulps of the coordinate magnitude. Axes built by arange, by linspace or in
# float32 stay within 1.4 ulps of it, over grids of up to 3600 points; an axis that is only
# regular on average, its points wandering from side to side, is off by orders of magnitude
# more, and is not a grid
_LATTICE_ULPS = 4.0

# the cleaned increment and ends are only used when the area they describe spans exactly the
# points of the axis: eckit counts the increments that fit in the area, so an area a fraction
# of an increment too short loses a line of points
_SPAN_ATOL = 1e-9

# an increment with more than 6 significant digits, such as the 1/12 degree of a 5-minute
# ocean grid, is beyond what rounding a float32 axis recovers: it is recovered by snapping
# the mean step to the fraction k/n it sits on, denominators up to this bound
_SNAP_MAX_DENOM = 240

# the mean step of a float32 axis is biased by the quantisation of its two ends, spread over
# all its steps; a fraction further than this relative distance from the mean step was not
# the increment the axis was built on, and is not offered to the axis check
_SNAP_RTOL = 1e-6

# a longitude axis which holds both edges of the globe repeats its first meridian as its
# last point, written as -180 rather than 360 degrees east of itself; the two are the same
# meridian within this tolerance in degrees
_WRAP_360_ATOL = 1e-9


def _max_drift(values: np.ndarray, first: float, step: float) -> float:
    """How far the points in ``values`` are from the regular axis starting at ``first`` with increment ``step``."""
    lattice = first + step * np.arange(len(values))
    return float(np.max(np.abs(np.asarray(values, dtype=np.float64) - lattice)))


def _axis_atol(values: np.ndarray, eps: Optional[float] = None) -> float:
    """How far the points of a single-precision axis may sit from the lattice they belong to.

    A coordinate stored in float32 is quantised to an ulp of its magnitude, about 1e-5 degrees
    at the size of the Earth and much coarser than the absolute tolerance ``np.allclose`` uses.
    For magnitudes below one degree the ulp of a degree is used instead, a floor that no real
    coordinate reaches. ``eps`` replaces the ulp of the axis' own dtype: the float32 eps is the
    bar a float64 axis is held to when it is tidied onto a fraction's lattice, see
    :func:`_regular_axis`.
    """
    if eps is None:
        eps = np.finfo(values.dtype).eps
    return _LATTICE_ULPS * eps * max(float(np.max(np.abs(values))), 1.0)


def _reproduces_axis(
    values: np.ndarray,
    step: float,
    low: float,
    high: float,
    span_atol: float = _SPAN_ATOL,
    atol: Optional[float] = None,
) -> bool:
    """Whether the increment ``step`` and the ends ``low``/``high`` describe ``values``.

    The ends must span exactly ``len(values) - 1`` increments, so that the grid built from
    them has as many points as the axis, and the axis rebuilt from the end the increment
    starts at must match the points. ``span_atol`` is how far the span may sit from those
    increments; a snapped axis is re-read at 12 decimals, which loosens it, see
    :func:`_snapped_axis`. ``atol`` replaces the :func:`_axis_atol` drift bar.
    """
    if abs((high - low) - (len(values) - 1) * abs(step)) > span_atol:
        return False
    if atol is None:
        atol = _axis_atol(values)
    return _max_drift(values, low if step > 0 else high, step) <= atol


def _within_bounds(values: np.ndarray, bounds: tuple) -> bool:
    """Whether a single-precision coordinate stays within ``bounds``, allowing for its precision.

    Integer and float64 coordinates are not checked: their values are taken as they are.
    """
    if not _is_single_precision(values):
        return True
    low, high = bounds
    atol = _axis_atol(values)
    return float(np.min(values)) >= low - atol and float(np.max(values)) <= high + atol


def _wrapped_lon_edge(values: np.ndarray) -> Optional[float]:
    """The edge point with which an ascending longitude axis repeats its first meridian, or ``None``.

    A grid which spans the whole globe with both edges inclusive holds one more longitude
    than it has steps across: its trailing column sits on the same meridian as its first
    one, so the file repeats that meridian rather than stating it 360 degrees east of
    itself. The repeated value names that edge only when the axis ascends and the last
    value really is the first meridian again, modulo 360 within :data:`_WRAP_360_ATOL`;
    any other last value, a descending axis, or an axis too short to tell, gives ``None``.
    The edge is the point the axis' own mean step runs into, not the exact meridian: the
    rest of the axis may carry noise, and a point snapped onto the round number would
    leave one step out of line with all the others and cost the axis its regularity.

    A descending axis which closes its circle westward, repeating its easternmost
    meridian as its first point rather than its last, is not a wrap candidate: eckit
    holds a full turn of the globe as the meridians from its west edge to one step short
    of its east edge, whichever way it scans them, so the column its descending grid
    leaves out is the head of such an axis, not its repeated tail. No cut of the values'
    last column can follow that grid, and a descending wrapped axis keeps its
    unstructured treatment (see :attr:`~.grid.MeshedGrid._detection`).
    """
    if len(values) < 3:
        return None

    as64 = np.asarray(values, dtype=np.float64)
    first = float(as64[0])
    last = float(as64[-1])
    if float(as64[1]) <= first:
        # the axis does not run east from its first meridian: no wrap candidate, as the
        # docstring says
        return None

    edge = first + 360.0
    if abs((last - edge + 180.0) % 360.0 - 180.0) > _WRAP_360_ATOL:
        # the last point is no repeat of the first meridian: the axis stands as it is
        return None

    step = float(np.mean(np.diff(as64[:-1])))
    return first + (len(values) - 1) * step


def _inclusive_east_edge(values: np.ndarray) -> np.ndarray:
    """A longitude axis whose last point repeats its first one, with that point read as an edge.

    The repeated value is taken as the eastern edge of the axis when it really is the
    first meridian again, and written as the point the axis' own mean step runs into
    (see :func:`_wrapped_lon_edge`); any other last value leaves the axis untouched,
    dtype included, and the fitting which follows holds it to its own bar. The fit
    still has to find a regular axis, and is what rejects a remainder which is not one.
    """
    edge_point = _wrapped_lon_edge(values)
    if edge_point is None:
        return values

    return np.concatenate((values[:-1], np.array([edge_point], dtype=values.dtype)))


def lon_axis_wraps(lons: Any) -> bool:
    """Whether an ascending longitude axis repeats its first meridian as its last point.

    Parameters
    ----------
    lons : Any
        The distinct longitudes of a grid, as :func:`regular_ll_grid_spec` takes them.

    Returns
    -------
    bool
        True if the last longitude is the first meridian again (see
        :func:`_wrapped_lon_edge`), the way a grid which holds both edges of the
        globe closes its circle. :func:`regular_ll_grid_spec` reads such a column as
        the eastern edge of the axis, and the eckit grid of the spec it returns counts
        that edge as the first meridian again: it has one fewer longitude than the
        axis has points, and the values of the grid have to leave the repeated column
        out to number its points.

    See Also
    --------
    :func:`_inclusive_east_edge`, :func:`lon_axis_wraps_westward`

    Notes
    -----
    Only an axis which runs east from its first meridian is reported: a descending
    one which closes its circle westward is not a wrap candidate, because eckit
    leaves the head of such an axis out of its grid rather than the repeated tail
    (see :func:`_wrapped_lon_edge`), so no cut of the last column numbers its points.
    """
    return _wrapped_lon_edge(np.asarray(lons)) is not None


def lon_axis_wraps_westward(lons: Any) -> bool:
    """Whether a westward-scan longitude axis ends on the meridian it started from.

    Parameters
    ----------
    lons : Any
        The distinct longitudes of a grid, as :func:`regular_ll_grid_spec` takes them.

    Returns
    -------
    bool
        True if the axis runs west from its first point, without turning back, and
        its last longitude is the first meridian again modulo 360 — a westward scan
        which holds both edges of the globe, ``[180, 170, ..., -170, 180]`` or
        ``[180, ..., -180]``. Such an axis is no wrap candidate for
        :func:`lon_axis_wraps`, which reads the repeated column as an eastern edge
        of an eastward scan only; dropping its last column instead leaves every
        remaining longitude distinct, which is how the unstructured fallback of
        grid.py still counts its points (see :attr:`MeshedGrid._detection`).
    """
    if len(lons) < 3:
        return False

    try:
        as64 = np.asarray(lons, dtype=np.float64)
    except (TypeError, ValueError):
        return False

    if not np.isfinite(as64).all():
        return False

    first = float(as64[0])
    last = float(as64[-1])

    # the columns which would remain must run west from the first meridian, each
    # step of them taking them further from it: an axis which turns back, or which
    # starts out eastward, keeps a duplicated meridian inside the cut
    if not (np.diff(as64[:-1]) < 0).all():
        return False

    # the last column repeats the first meridian, modulo 360
    return abs((last - first + 180.0) % 360.0 - 180.0) <= _WRAP_360_ATOL


def _snapped_axis(values: np.ndarray, step64: float, atol: Optional[float] = None) -> Optional[tuple]:
    """Fit a regular axis whose increment is a simple fraction of a degree.

    Returns ``(step, low, high, unit)``, or ``None`` when no fraction reproduces the axis;
    ``unit`` is the fraction as a float64, the step the axis was walked with, which the
    offset of the corners is taken modulo.

    An increment with more than 6 significant digits, such as the 1/12 degree of a
    5-minute ocean grid, is lost by the 6-digit cleaning of :func:`_regular_axis`: the
    cleaning rounds it to 0.083333, whose multiples are so far from the true lattice that
    they miss the far end of the axis by hundreds of ulps. It is recovered here instead by
    snapping the mean step to the closest fraction k/n with a small denominator. Two
    anchors are offered for the near end of the axis (its first point, or its last when
    descending): the multiple of that fraction the end sits on, the lattice of a grid
    aligned on the meridian and the equator; and, for a grid offset from that lattice (a
    cell-centred grid, say, whose corners fall between the fraction's marks), the nearest
    multiple of 1/_SNAP_MAX_DENOM of a degree, the finest offset an axis snapped here can
    carry. The high end is the point exactly ``len(values) - 1`` increments beyond the
    anchored one. Step and ends are re-read at the 12 decimals a gridspec carries its
    increments at, which is what eckit round-trips them through. As for the cleaned axis,
    a candidate is only kept when :func:`_reproduces_axis` finds it describes the axis: an
    axis which merely averages out near a simple fraction while its points wander off its
    lattice is rejected. The span check is loosened by an ulp of the 12-decimal rounding
    per increment, the price of re-reading step and ends. ``atol`` replaces the drift bar
    of :func:`_axis_atol`; see :func:`_regular_axis` for the float64 axes tidied through it.
    """
    if not np.isfinite(step64) or step64 == 0.0:
        return None

    magnitude = abs(step64)
    candidates = set()
    for denom in range(2, _SNAP_MAX_DENOM + 1):
        # k/n is only worth reducing when k is the multiple of 1/n the mean step sits on
        fraction = Fraction(round(magnitude * denom), denom)
        if fraction.numerator and abs(float(fraction) - magnitude) <= magnitude * _SNAP_RTOL:
            candidates.add(fraction)

    start = float(values[0]) if step64 > 0 else float(values[-1])
    grid = round(start * _SNAP_MAX_DENOM) / _SNAP_MAX_DENOM
    for fraction in sorted(candidates, key=lambda f: abs(float(f) - magnitude)):
        unit = float(fraction)
        step = _round12(unit) if step64 > 0 else -_round12(unit)
        span_atol = _SPAN_ATOL + len(values) * 1e-12
        for lattice in (round(start / unit) * unit, grid):
            low = _round12(lattice)
            high = _round12(lattice + (len(values) - 1) * unit)
            if _reproduces_axis(values, step, low, high, span_atol=span_atol, atol=atol):
                return step, low, high, abs(unit)

    return None


def _regular_axis(values: np.ndarray) -> Optional[tuple]:
    """Fit a regular axis to the coordinate ``values``.

    Returns ``(step, low, high, offset_unit)``: the signed increment and the two ends of
    the axis, plus the simple fraction of a degree the increment was snapped to as a
    float64, or ``None`` when it was not (see :func:`_snapped_axis`); or ``None`` when
    ``values`` does not describe a regular axis.

    A coordinate stored in float32 (e.g. read from a netCDF file) is quantised to an ulp of its
    magnitude, about 1e-5 degrees at the size of the Earth, so its steps are uniform only to
    within a few of those ulps and it does not meet the bar a float64 axis is held to: np.allclose
    with its default tolerances. Its increment and its ends carry about 7 significant decimal
    digits, so they are re-read at 6: this drops the last digit of quantisation noise and recovers
    the nominal values the file was meant to hold (0.2, 89.8, ...). Without it, an increment such
    as ``float32(0.2)`` = 0.20000000298... leaves the ends off the increment lattice by a few ulps,
    which makes the gridspec round-trip through eckit into a different, shifted grid. Those cleaned
    values are only used when they still describe the axis, which :func:`_reproduces_axis` checks:
    the same number of points, and every point of the axis within a few ulps of the lattice they
    build. An axis that is only regular on average, one whose points wander from side to side
    along it, fails that check, and so does one whose ends really are off the increment lattice
    (10.03125, say).

    A nominal value with more than 6 significant digits, the increment of a simple fraction such
    as the 1/12 degree of a 5-minute grid, survives neither that rounding nor the strict bar;
    :func:`_snapped_axis` recovers it from the lattice of the closest small fraction instead, and
    is held to the same check.

    Both of those keep the raw increment and ends, but only when the steps are uniform to
    np.allclose's default tolerances: that is the bar this fitting was held to before single
    precision was taken into account, so an axis that used to be detected still is, with the very
    same gridspec. An axis that neither cleans up nor snaps onto a simple fraction nor meets it
    is not a regular axis.

    A float64 axis which meets that strict bar is still offered to :func:`_snapped_axis`, with the
    float32 ulp as its drift bar: an axis whose steps are uniform but which carries the residue of
    a coarser precision — a 1/30 degree axis quantised once in float32 and handed on as float64
    steps by 0.03333333329999... and ends 1e-7 of a degree away from the lattice, which a gridspec
    would otherwise carry as noise forever — is tidied onto the lattice of the fraction it means
    to step by. The tidied axis has to describe the points as well as the raw one does, so a
    genuine float64 lattice only sees the 12-decimal rounding of its own values, and an axis which
    snaps onto no fraction, or only onto a lattice its points do not follow, keeps its raw ones.
    """
    steps = np.diff(values)
    step = float(np.mean(steps))
    low = float(np.min(values))
    high = float(np.max(values))

    # the bar this fitting was held to before single precision: np.allclose's defaults
    strict = bool(np.allclose(steps, step))

    if _is_single_precision(values):
        # the increment counts the points of the grid, so it is averaged in float64: a float32
        # step carries too few digits for that average to be reliable over a whole axis
        step64 = float(np.mean(np.diff(values.astype(np.float64))))
        cleaned = (_round6(step64), _round6(low), _round6(high))
        if _reproduces_axis(values, *cleaned):
            return (*cleaned, None)
        snapped = _snapped_axis(values, step64)
        if snapped is not None:
            return snapped

        if not strict:
            return None
        return step, low, high, None

    if not strict:
        return None

    tidied = _snapped_axis(values, step, atol=_axis_atol(values, np.finfo(np.float32).eps))
    if tidied is not None:
        return tidied

    return step, low, high, None


def regular_ll_grid_spec(lats: Any, lons: Any) -> Optional[dict]:
    """Build the gridspec for a regular latitude-longitude grid.

    Parameters
    ----------
    lats : Any
        The distinct latitudes.
    lons : Any
        The distinct longitudes.

    Returns
    -------
    dict or None
        The gridspec as a dict, or ``None`` if ``lats``/``lons`` do not
        describe a regular latitude-longitude grid.

    Notes
    -----
    A longitude axis whose last point repeats its first one as the meridian
    360 degrees east of it (a grid which holds both edges of the globe, and
    closes the circle by repeating Greenwich as -180) is read with that last
    point as the eastern edge, see :func:`_inclusive_east_edge`; the eckit
    grid of the spec then counts the edge as the first meridian again and has
    one fewer longitude than the axis has points. :func:`lon_axis_wraps` tells
    a caller which axis that is, and holds for ascending axes only: a
    descending wrapped axis fits no regular grid of this reading at all.

    An axis which runs westward from its first point, or southward, is stated
    as it is scanned: the spec carries the matching ``"order"`` and eckit
    numbers its points with the longitudes descending (``i-j-``, ``i-j+``),
    where the default ``i+j-`` scans them eastward from the western edge.
    """
    lats = np.asarray(lats)
    lons = np.asarray(lons)

    if len(lats) < 2 or len(lons) < 2:
        return None

    # a grid holding both edges of the globe repeats its first meridian as its last
    # longitude: read that column as the eastern edge of the axis, keeping its point count
    lons = _inclusive_east_edge(lons)

    # the increment of each axis is the average of all its steps, which smooths out the
    # per-step floating-point noise a single step (e.g. the first) can carry; see
    # _regular_axis for how the float32 quantisation noise is dealt with
    lat_fit = _regular_axis(lats)
    lon_fit = _regular_axis(lons)

    if lat_fit is None or lon_fit is None:
        return None

    # a float32 latitude axis reaching past the poles is not one: the gridspec that fits it
    # would be clamped by eckit into a grid with fewer points than the axis has. Float64
    # axes are taken as they are, as they always have been
    if not _within_bounds(lats, (-90.0, 90.0)):
        return None

    dlat_step, south, north, lat_unit = lat_fit
    dlon_step, west, east, lon_unit = lon_fit
    dlat = abs(dlat_step)
    dlon = abs(dlon_step)

    spec = {
        "grid": [dlon, dlat],
        "area": [north, west, south, east],
    }

    if dlat_step > 0 or dlon_step < 0:
        # eckit scans its default grid ("i+j-") north to south with every row run
        # west to east: state the order whenever the data runs the other way about
        # either axis, so that the points of the eckit grid number the values in
        # the order the data holds them (i scans the longitudes and j the latitudes,
        # each with the direction its sign names)
        spec["order"] = f"i{'-' if dlon_step < 0 else '+'}j{'+' if dlat_step > 0 else '-'}"

    # the offset of the corners from the default (0, 0) reference is only snapped to 0
    # when it really is 0: snapping a small but genuine residual, a few ulps of the
    # coordinate, would move the lattice off the corner, which is enough for eckit to
    # drop a line of points. The cleaned corners of a float32 axis are on the lattice to
    # within float64 rounding, so they still end up with no "reference". An axis snapped
    # onto a simple fraction takes its offset modulo that fraction rather than the
    # 12-decimal increment, and re-reads it at the same 12 decimals as the corners: the
    # rounded increment is a little short or long of the fraction, and over the thousand
    # steps from the meridian that residue grows past the last digit of the reference
    lon_offset = _offset(west, lon_unit or dlon)
    lat_offset = _offset(north, lat_unit or dlat)
    if lon_unit is not None:
        lon_offset = _round12(lon_offset)
    if lat_unit is not None:
        lat_offset = _round12(lat_offset)
    if lon_offset or lat_offset:
        spec["reference"] = [lon_offset, lat_offset]

    return spec


# how far the points of a candidate regular Gaussian axis may sit from the lattice or the
# Gaussian latitudes they are compared to, in degrees: the floor of the tolerance, which a
# single-precision axis exceeds by its own quantisation (see :func:`_axis_atol`). A latitude
# line of a grid is at least a hundredth of a degree from its neighbours up to N5000, so a
# genuinely different axis misses by far more
_GAUSSIAN_AXIS_ATOL = 1e-6


@lru_cache(maxsize=16)
def _gaussian_latitudes(n: int) -> Optional[np.ndarray]:
    """The ``2 * n`` latitudes of the regular Gaussian grid ``F<n>``, north to south.

    They are read off eckit itself, as the distinct latitudes of the global grid
    ``F<n>``. Only the latitude lines are generated, not the whole mesh, and the
    values are the same ones a cropped grid would produce. ``None`` when eckit
    does not answer with 2n latitudes strictly decreasing from north to south.
    The result is cached per resolution and read-only.
    """
    try:
        from eckit.geo import Grid as EckitGrid

        # (the one-column area this used to ask for, [90, 0, -90, 45/n], trips an
        # assertion in eckit's longitude-range cropping; the global grid is just
        # as cheap here, as only the latitudes are generated)
        lats = np.asarray(EckitGrid({"grid": f"F{n}"}).distinct_latitudes(), dtype=np.float64)
    except Exception:
        return None

    if lats.size != 2 * n or not bool(np.all(np.diff(lats) < 0)):
        return None

    lats.flags.writeable = False
    return lats


def regular_gg_grid_spec(lats: Any, lons: Any) -> Optional[dict]:
    """Build the gridspec for a global regular Gaussian grid.

    Parameters
    ----------
    lats : Any
        The distinct latitudes.
    lons : Any
        The distinct longitudes.

    Returns
    -------
    dict or None
        The gridspec ``{"grid": "F<N>"}`` as a dict, or ``None`` if ``lats``/``lons``
        do not describe a whole regular Gaussian grid.

    Notes
    -----
    The axes are those of the grid ``F<N>``: ``2 * N`` Gaussian latitudes, as eckit
    computes them, and ``4 * N`` longitudes ``90 / N`` degrees apart. The
    latitudes may run north to south (the eckit default) or south to north, in
    which case the spec carries ``"order": "i+j+"``; the longitudes must ascend from
    0 or from -180 degrees, and the spec carries an ``"area"`` starting at -180 for
    the latter. A part of such a grid, a rotated one, descending longitudes or any
    other axes give ``None``.

    Only the axes are looked at, cheapest checks first, and the Gaussian latitudes
    of the candidate ``N`` are only asked of eckit once the lengths, the longitude
    lattice and the symmetry of the latitudes agree. A caller still has to check
    the points of the eckit grid of the returned spec against the data (see
    :func:`~.grid._grid_spec_matches`).
    """
    try:
        lats = np.asarray(lats)
        lons = np.asarray(lons)
        if lats.ndim != 1 or lons.ndim != 1:
            return None
        lats64 = lats.astype(np.float64)
        lons64 = lons.astype(np.float64)
    except (TypeError, ValueError):
        return None

    nlat = len(lats)
    if nlat < 2 or nlat % 2 or len(lons) != 2 * nlat:
        return None
    n = nlat // 2

    if not (np.isfinite(lats64).all() and np.isfinite(lons64).all()):
        return None

    # longitudes: 4N points 90/N degrees apart, from Greenwich or from the antimeridian
    step = 90.0 / n
    lon_atol = max(_GAUSSIAN_AXIS_ATOL, _axis_atol(lons) if _is_single_precision(lons) else 0.0)
    start = float(lons64[0])
    if abs(start) <= lon_atol:
        west = 0.0
    elif abs(start + 180.0) <= lon_atol:
        west = -180.0
    else:
        return None
    if float(np.max(np.abs(lons64 - (west + step * np.arange(len(lons64)))))) > lon_atol:
        return None

    # latitudes: monotonic, and mirrored about the equator
    south_to_north = bool(lats64[1] > lats64[0])
    ascending = lats64 if south_to_north else lats64[::-1]
    if not bool(np.all(np.diff(ascending) > 0)):
        return None
    lat_atol = max(_GAUSSIAN_AXIS_ATOL, _axis_atol(lats) if _is_single_precision(lats) else 0.0)
    if float(np.max(np.abs(ascending + ascending[::-1]))) > lat_atol:
        return None

    gaussian = _gaussian_latitudes(n)
    if gaussian is None:
        return None
    if float(np.max(np.abs(lats64 - (gaussian[::-1] if south_to_north else gaussian)))) > lat_atol:
        return None

    spec: dict = {"grid": f"F{n}"}
    if south_to_north:
        spec["order"] = "i+j+"
    if west != 0.0:
        spec["area"] = [90.0, west, -90.0, west + 360.0 - step]

    return spec


def rotation_projection(mapping: Any) -> Optional[dict]:
    """Build the eckit-geo rotation projection of a CF rotated latitude-longitude grid.

    Parameters
    ----------
    mapping : Any
        The CF grid mapping attributes of the variable, e.g. the attributes
        of its ``grid_mapping`` variable.

    Returns
    -------
    dict or None
        The ``projection`` entry for a gridspec, or ``None`` if ``mapping``
        is not a usable ``rotated_latitude_longitude`` description.

    Notes
    -----
    eckit describes the rotation by its south pole. In this eckit the
    ``south_pole`` pair is ``[longitude, latitude]`` (verified numerically
    against the points of a rotated grid), the antipode of the CF north
    pole: ``grid_north_pole_longitude + 180``, ``-grid_north_pole_latitude``.
    A non-zero ``north_pole_grid_longitude`` (rotating the grid about its
    own pole, an angle eckit's rotation projection cannot carry) is
    rejected.
    """
    if not isinstance(mapping, dict):
        return None

    if mapping.get("grid_mapping_name") != "rotated_latitude_longitude":
        return None

    try:
        pole_latitude = float(mapping["grid_north_pole_latitude"])
        pole_longitude = float(mapping["grid_north_pole_longitude"])
        # absent means 0.0, the CF default
        angle = float(mapping.get("north_pole_grid_longitude", 0.0) or 0.0)
    except (KeyError, TypeError, ValueError):
        return None

    if not np.isfinite(angle) or not np.isclose(angle, 0.0):
        return None

    south_pole_longitude = (pole_longitude + 180.0) % 360.0
    return {"type": "rotation", "south_pole": [south_pole_longitude, -pole_latitude]}


def _proj_string(value: Any) -> Optional[str]:
    """The PROJ definition in ``value``, a CF attribute holding one, or ``None`` if it holds none."""
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    if isinstance(value, str) and value.strip():
        return value.strip()
    return None


def cf_mapping_attributes(mapping: Any) -> Any:
    """The CF grid mapping attributes, as pyproj's :meth:`~pyproj.CRS.from_cf` can read them.

    Parameters
    ----------
    mapping : Any
        The CF grid mapping attributes of a variable, or anything else.

    Returns
    -------
    Any
        ``mapping``, or a copy of it with the one attribute pyproj still asks for
        but current CF files omit: ``polar_stereographic`` is the mapping CF 1.8
        spelled with the deprecated ``straight_vertical_longitude_from_pole``, and
        pyproj only reads that name, while CF 1.9 and later spell the same meridian
        ``longitude_of_projection_origin``. A file using the modern name alone is
        given the value a second time under the old one, which is exactly what the
        CF tables say the two attributes mean; a file holding both, or neither, is
        handed over untouched, as anything else.

    Notes
    -----
    Only the attributes of a dict are fixed up; anything else is returned as it is.
    """
    if not isinstance(mapping, dict):
        return mapping

    if mapping.get("grid_mapping_name") != "polar_stereographic":
        return mapping

    if "straight_vertical_longitude_from_pole" in mapping or "longitude_of_projection_origin" not in mapping:
        return mapping

    return dict(mapping, straight_vertical_longitude_from_pole=mapping["longitude_of_projection_origin"])


def _proj_string_from_wkt(value: Any) -> Optional[str]:
    """The PROJ definition of a CF ``crs_wkt`` attribute, read with pyproj, or ``None``.

    Anything pyproj makes of it that is not a usable definition (an unreadable WKT, a CRS
    whose PROJ translation PROJ itself refuses, ...) yields ``None``, as detection has
    nothing to check the grid's points against then.

    pyproj warns that a PROJ string cannot carry all a WKT says (its datum, mainly). That
    loss is what the point check of
    :meth:`~.grid.UnstructuredGrid._projected_xy_grid_spec` is there to catch, so the
    general warning is silenced here; the grid keeps its unstructured treatment if the
    translated definition does not reproduce the dataset's own coordinates.
    """
    wkt = _proj_string(value)
    if wkt is None:
        return None

    try:
        from pyproj import CRS

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return _proj_string(CRS.from_wkt(wkt).to_proj4())
    except Exception:
        return None


def _proj_string_from_crs(value: Any) -> Optional[str]:
    """The PROJ definition pyproj makes of ``value``, any CRS description it can read, or ``None``.

    A definition string is normalised through pyproj so that it holds the projection
    parameters eckit's PROJ can parse: a file which writes its sphere as a matching
    ``+a``/``+b`` pair, say, is read back with the single ``+R`` PROJ expects. A
    string pyproj makes nothing of yields ``None``, which leaves a grid no PROJ
    description to build a gridspec from.
    """
    crs = _proj_string(value)
    if crs is None:
        return None

    try:
        from pyproj import CRS

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return _proj_string(CRS(crs).to_proj4())
    except Exception:
        return None


def _proj_string_from_cf(mapping: dict) -> Optional[str]:
    """The PROJ definition of a CF grid mapping, assembled by pyproj from its attributes, or ``None``.

    pyproj reads the projection of a mapping which spells its parameters as CF
    attributes (an :func:`ellipsoid <pyproj.CRS.from_cf>`-compatible
    ``grid_mapping_name`` and its parameters); a mapping whose description it
    cannot make a CRS of (a projection without the parameters pyproj needs, a
    mapping name it does not know) yields ``None``, which is the signal to keep
    the grid's unstructured treatment.
    """
    try:
        from pyproj import CRS

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return _proj_string(CRS.from_cf(cf_mapping_attributes(mapping)).to_proj4())
    except Exception:
        return None


# the grid_mapping_name values with which fieldextra names the Swiss grids in its
# NetCDF output (not CF names), to the eckit named projection of the grid and the
# EPSG code of its CRS. fieldextra identifies its own files by this name alone
# (lowercased, as :func:`swiss_projection` reads it); the files carry no crs_wkt,
# no proj4_params and no EPSG code, and the CF oblique_mercator spelling is not
# here: converting the Swiss parameters to CF loses the angle of the rectified
# grid and gives a grid rotated by 90 degrees
_SWISS_GRID_MAPPINGS = {
    "oblique mercator (lv95)": ("swisslv95", 2056),
    "oblique mercator (lv03)": ("swisslv03", 21781),
    "oblique mercator (ch1903)": ("swisslv03", 21781),
}

# the EPSG codes of the Swiss CRSs, to the eckit named projection of their grid.
# A mapping which holds no fieldextra name is recognised by its crs_wkt resolving
# to one of these codes (see :func:`swiss_projection`): that WKT is the complete
# definition of the CRS, which its CF oblique_mercator parameters, the ones
# pyproj's CRS.to_cf() writes beside it, are not (the note above)
_SWISS_EPSG = {2056: "swisslv95", 21781: "swisslv03"}


@lru_cache(maxsize=64)
def _swiss_from_crs_wkt(wkt: Optional[str]) -> Optional[tuple]:
    """The named projection and EPSG code behind a CF ``crs_wkt``, if it is a Swiss CRS.

    Anything which is not readable as a WKT, or whose CRS resolves to no EPSG
    code, or to a code which is not one of :data:`_SWISS_EPSG`, gives ``None``.
    The authority lookup is cached per WKT: a dataset asks its variables, and a
    gridspec its points, repeatedly.
    """
    if wkt is None:
        return None

    try:
        from pyproj import CRS

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            epsg = CRS.from_wkt(wkt).to_epsg()
    except Exception:
        return None

    projection = _SWISS_EPSG.get(epsg)
    if projection is None:
        return None

    return (projection, int(epsg))


def swiss_projection(mapping: Any) -> Optional[tuple]:
    """The named projection and EPSG code of a Swiss grid mapping.

    Parameters
    ----------
    mapping : Any
        The CF grid mapping attributes of a variable, or anything else.

    Returns
    -------
    tuple or None
        ``(projection, epsg)``: the eckit named projection of the grid
        (``"swisslv95"`` or ``"swisslv03"``) and the EPSG code of its CRS
        (2056 for LV95, 21781 for LV03, which CH1903 names too), or ``None``
        when ``mapping`` does not describe a Swiss grid.

    Notes
    -----
    A fieldextra mapping is recognised from its ``grid_mapping_name`` alone,
    stripped and lowercased as fieldextra normalises it on import: the files
    carry no crs_wkt and no PROJ string, and :func:`pyproj.CRS.from_cf` fails
    on the name. Any other mapping is recognised by its ``crs_wkt``, read with
    pyproj: the one which resolves to EPSG 2056 or 21781 is that Swiss CRS
    whatever CF parameters it spells beside the WKT — the oblique_mercator
    parameters pyproj's :meth:`~pyproj.CRS.to_cf` writes lose the angle of the
    rectified grid, so only the CRS named by the WKT's authority can vouch for
    the grid. In either case :func:`proj_projection` spells the gridspec's
    projection as the ``target`` of that EPSG code (eckit takes neither the
    named projection string nor the old ``source`` key), and the EPSG code is
    what turns the grid's x/y axes into lat/lon points.
    """
    if not isinstance(mapping, dict):
        return None

    name = mapping.get("grid_mapping_name")
    if isinstance(name, str):
        found = _SWISS_GRID_MAPPINGS.get(name.strip().lower())
        if found is not None:
            return found

    return _swiss_from_crs_wkt(_proj_string(mapping.get("crs_wkt")))


def proj_projection(mapping: Any) -> Optional[dict]:
    """Build the eckit-geo PROJ projection of a CF grid mapping.

    Parameters
    ----------
    mapping : Any
        The CF grid mapping attributes of the variable, e.g. the attributes
        of its ``grid_mapping`` variable, or a plain PROJ definition string
        (as a rioxarray ``crs`` attribute holds one).

    Returns
    -------
    dict or None
        The ``projection`` entry for a gridspec, or ``None`` if ``mapping``
        carries no usable PROJ description of the projection.

    Notes
    -----
    The entry is always a ``{"type": "proj"}`` dict whose ``target`` is the
    definition of the projection: the EPSG code when pyproj resolves the
    definition to one (see :func:`_proj_target`), the PROJ string otherwise.
    A Swiss grid mapping is recognised by its fieldextra name, or by a
    ``crs_wkt`` which resolves to one of the Swiss EPSG codes, and gives the
    ``target`` of that code (see :func:`swiss_projection`); nothing else is
    read from it. eckit takes neither the old ``source`` key nor a named
    projection string, so neither is ever emitted here. Any other mapping
    gives a dict whose definition is read from the CF
    ``proj4_params`` attribute, then from ``crs_wkt`` and ``proj4_string``
    translated with pyproj, and, when the mapping holds none of those,
    assembled from its individual CF attributes with :func:`pyproj.CRS.from_cf`
    (through :func:`cf_mapping_attributes`, which gives pyproj the attribute
    names it still reads). A mapping pyproj cannot make a CRS of yields
    ``None``, as detection has nothing to check the grid's points against then;
    the point check of
    :meth:`~.grid.UnstructuredGrid._projected_xy_grid_spec` is what vetoes a
    definition which disagrees with the data, whatever it was read from. A
    ``rotated_latitude_longitude`` mapping is left to :func:`rotation_projection`.
    """
    if isinstance(mapping, str):
        source = _proj_string_from_crs(mapping)
        if source is None:
            return None
        if _is_geographic_definition(source):
            return None
        return {"type": "proj", "target": _proj_target(source)}

    if not isinstance(mapping, dict):
        return None

    if mapping.get("grid_mapping_name") == "rotated_latitude_longitude":
        return None

    swiss = swiss_projection(mapping)
    if swiss is not None:
        return {"type": "proj", "target": f"EPSG:{swiss[1]}"}

    source = _proj_string(mapping.get("proj4_params"))
    if source is None:
        source = _proj_string_from_wkt(mapping.get("crs_wkt"))
    if source is None:
        source = _proj_string(mapping.get("proj4_string"))
    if source is None:
        source = _proj_string_from_cf(mapping)
    if source is None:
        return None

    if _is_geographic_definition(source):
        # a geographic definition (a plain or rotated lat/lon CRS, as ORCA's
        # crs_wkt holds one): eckit's regular_xy scans a plane in metres, and
        # a grid of the sphere's angles stated as one takes the interpreter
        # down with an assertion no Python except can catch
        return None

    return {"type": "proj", "target": _proj_target(source)}


def _is_geographic_definition(source: str) -> bool:
    """Whether a projection definition spells the sphere's angles, not a plane.

    Parameters
    ----------
    source : str
        A normalised PROJ definition string.

    Returns
    -------
    bool
        True when pyproj reads ``source`` as a geographic (lat/lon) CRS and
        not as a projected one. A definition pyproj makes nothing of is not
        reported as geographic: the point check of the detection has the last
        word on definitions the builders cannot judge here.
    """
    try:
        from pyproj import CRS

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            crs = CRS(source)
    except Exception:
        return False
    return bool(crs.is_geographic) and not crs.is_projected


@lru_cache(maxsize=256)
def _proj_target(source: str) -> str:
    """The ``target`` definition of a projection, preferred as an EPSG code.

    Parameters
    ----------
    source : str
        A normalised PROJ definition string, as :func:`_proj_string_from_crs`
        and friends give one.

    Returns
    -------
    str
        ``"EPSG:<code>"`` when pyproj resolves the definition to an EPSG code
        (the form eckit's canonical specs carry, and one which survives every
        way of handing a gridspec to eckit), the PROJ string itself otherwise.
        A definition pyproj makes nothing of is passed through: eckit is the
        judge of what it can build, and the point check of the detection has
        the last word on what describes the data.

    Notes
    -----
    eckit 2.5.1 reads a ``{"type": "proj"}`` entry's definition under the
    ``target`` key, as a PROJ string, an EPSG code or any other authority
    string; it no longer takes the ``source`` key (the stream parser reads it
    as the start of a new entry) nor a named projection string (which trips an
    assertion and aborts the interpreter).

    An EPSG code means what the PROJ database it is read from says it means,
    and pyproj's and eckit's databases do not always agree: the lambert
    azimuthal grid of the OSI SAF sea ice files resolves to EPSG:6931 in
    pyproj, which is that projection, while the PROJ behind eckit reads the
    same code as a polar stereographic turned forty-five degrees about the
    pole. A code is therefore only kept when the eckit grid it builds puts a
    handful of sample points of the plane where the source definition puts
    them; a code which disagrees, which eckit cannot resolve, or which agrees
    nowhere the samples can see, is dropped and the definition itself is
    handed on.
    """
    try:
        from pyproj import CRS

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            crs = CRS(source)
            # only a projected definition has an EPSG plane to vouch for; a
            # geographic one is passed through for whatever reads it next
            code = crs.to_epsg() if crs.is_projected else None
    except Exception:
        code = None
    if code is not None and not _eckit_target_agrees(f"EPSG:{code}", crs):
        code = None
    if code is None:
        return source
    return f"EPSG:{code}"


# the sample points of the projection plane the guessed EPSG code is checked
# against the source definition at: eastings and northings on the axes and a
# thousand kilometres off them, spanning a hemisphere. The origin itself can
# be degenerate (an azimuthal projection's centre, a meridian's vanishing
# pole); it is kept because the two definitions must agree there too, or be
# silent together
_PROJ_TARGET_SAMPLES = tuple((x, y) for y in (0.0, 1e6) for x in (0.0, 1e6, 2e6))

# how far a sample may move between the eckit grid of the code and the source
# definition, in degrees: ten metres, loose enough for two PROJ versions to
# converge by and some four orders tighter than the disagreement this guards
# against
_PROJ_TARGET_ATOL = 1e-5


def _eckit_target_agrees(target: str, crs: Any) -> bool:
    """Whether eckit's reading of ``target`` projects the plane like ``crs``.

    A small ``regular_xy`` grid of the sample points is built through eckit
    with ``target`` as its projection, and its latitudes and longitudes are
    compared, modulo 360, against :class:`pyproj.crs.CRS` ``crs`` transforming
    the same plane points. The definitions agree when at least one sample
    lands inside both of them and every sample either of them sees lands
    within :data:`_PROJ_TARGET_ATOL` degrees of the other's point. A target
    eckit cannot build, or whose grid yields no coordinates at all, does not
    agree: the caller drops the code and states the definition itself.
    """
    try:
        from pyproj import Transformer

        from earthkit.geo.grids.utils.spec_form import eckit_grid_from_spec

        spec = {
            "type": "regular_xy",
            "grid": [1e6, 1e6],
            "bounding_box_xy": [
                0.0,
                0.0,
                (len({x for x, _ in _PROJ_TARGET_SAMPLES}) - 1 + 0.5) * 1e6,
                (len({y for _, y in _PROJ_TARGET_SAMPLES}) - 1 + 0.5) * 1e6,
            ],
            # scan northward so that the points come in the order of the samples
            "order": "i+j+",
            "projection": {"type": "proj", "target": target},
        }
        grid = eckit_grid_from_spec(spec)
        ek_lats, ek_lons = grid.to_latlons()
        ek_lats = np.asarray(ek_lats, dtype=np.float64).reshape(-1)
        ek_lons = np.asarray(ek_lons, dtype=np.float64).reshape(-1)

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            to_latlon = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
            samples = [to_latlon.transform(x, y) for x, y in _PROJ_TARGET_SAMPLES]

        compared = 0
        for k, (x, y) in enumerate(_PROJ_TARGET_SAMPLES):
            a_lon, a_lat = float(samples[k][0]), float(samples[k][1])
            b_lon, b_lat = float(ek_lons[k]), float(ek_lats[k])
            a_ok = np.isfinite(a_lon) and np.isfinite(a_lat)
            b_ok = np.isfinite(b_lon) and np.isfinite(b_lat)
            if not (a_ok or b_ok):
                continue
            if a_ok != b_ok:
                return False
            # the pole: the meridian it falls on has no longitude to agree about
            if abs(a_lat) > 90.0 - 1e-9 and abs(b_lat) > 90.0 - 1e-9:
                continue
            if abs((a_lon - b_lon + 180.0) % 360.0 - 180.0) > _PROJ_TARGET_ATOL:
                return False
            if abs(a_lat - b_lat) > _PROJ_TARGET_ATOL:
                return False
            compared += 1

        return compared > 0
    except Exception:
        return False


# the ending corner of a ``regular_xy`` bounding box is stated halfway between
# the last point of the axis and the next lattice point beyond it. eckit
# anchors each axis at the corner its scan starts from (which the builders
# state as the axis's own end, exactly) and counts the whole increments which
# fit the box to the corner it ends at, over rationals approximating the
# doubles it is given (its continued-fraction conversion is good to a few
# parts in 1e9, and its counting floors onto the anchored lattice), so an edge
# stated to the last point itself could round down short of it and lose a line
# of points. Half an increment is far past any such rounding and far short of
# the next point
_XY_EDGE_SLACK = 0.5

# the cap eckit puts on the numerator and the denominator of the continued
# fraction it makes of a double (``isqrt`` of the largest ``long long``): past
# it both are halved with truncation, which can move a large ugly number of
# metres by hundreds of metres — or turn it to nothing, which is the "Cannot
# compute fraction from 1.3e12" a geostationary grid used to answer with, and
# the sign it can flip trips an assertion no Python can catch. Every number of
# a plane spec is therefore stated on a quantum of the metre which leaves the
# fraction nothing to truncate: a dyadic one (a decimal quantum is no better
# than the raw double, since a metre over a power of ten is not a binary
# fraction), with a numerator the fraction reads whole.
_FRACTION_CAP = 3037000499.0

# the headroom kept under the cap for an increment: eckit takes products of the
# numerators of the lattice ratios, which stay exact while they fit a
# ``long long`` and fall back to the continued fraction when they do not
_FRACTION_HEADROOM = 16.0

# the finest quantum a plane is stated on: no projection plane on Earth asks
# for a finer division of the metre than this
_PLANE_QUANTUM_MAX = 18

# how many quanta an increment is worth at the least, so that the rounding
# never vanishes a step and its own error stays below two percent of it
_PLANE_QUANTUM_FLOOR_STEPS = 64.0


def _plane_quantum(*increments: float) -> float:
    """The quantum of the metre on which a ``regular_xy`` spec states its plane.

    Parameters
    ----------
    *increments : float
        The positive increments of the plane's axes.

    Returns
    -------
    float
        ``2 ** -k`` for the ``k`` which keeps every increment a whole number of
        quanta with a numerator under the cap eckit's continued fraction reads
        whole (so the lattice never drifts along the axis), at most
        :data:`_PLANE_QUANTUM_MAX` binary places fine and never so coarse that
        an increment rounds to a handful of quanta: see
        :func:`_plane_quantised` for what the quantum is worth.
    """
    steps = [abs(float(value)) for value in increments if np.isfinite(value) and float(value) > 0.0]
    if not steps:
        return 1.0

    # the numerator of the largest increment stays under the cap with headroom,
    # so the fraction reads every step exactly and the lattice never drifts
    k = min(int(math.floor(math.log2(_FRACTION_CAP / (_FRACTION_HEADROOM * max(steps))))), _PLANE_QUANTUM_MAX)
    # an increment as coarse as a continent is stated in whole metres
    k = max(k, 0)
    # and no increment may round away: a step of a few quanta is a step lost.
    # A finer quantum costs nothing of the headroom above: an increment of a
    # few dozen quanta has a numerator of a few dozen, wherever the cap sits
    while min(steps) < _PLANE_QUANTUM_FLOOR_STEPS * 2.0**-k:
        k += 1
    return 2.0**-k


def _plane_quantised(value: float, quantum: float) -> float:
    """``value``, the nearest multiple of ``quantum``, exactly representable.

    Parameters
    ----------
    value : float
        A coordinate of the projection plane, in metres.
    quantum : float
        The quantum of :func:`_plane_quantum` the spec is stated on.

    Returns
    -------
    float
        ``value`` rounded to the quantum, as the double which states that
        multiple of it exactly. eckit's continued fraction reads such a number
        to the metre-scale error of its numerator's halving at worst — no more
        than a few steps of the quantum, far below any tolerance the points of
        a grid are checked at, and with the increment exact the lattice eckit
        lays from it no longer drifts along the axis.
    """
    value = float(value)
    if not np.isfinite(value):
        return value
    return round(value / quantum) * quantum


def regular_xy_grid_spec(x: Any, y: Any, projection: Any) -> Optional[dict]:
    """Build the gridspec for a regular grid in the plane of a projection.

    Parameters
    ----------
    x : Any
        The distinct x coordinates of the grid, in the units of the projection plane.
    y : Any
        The distinct y coordinates of the grid, in the same units.
    projection : Any
        The ``projection`` entry the grid carries (see :func:`proj_projection`).

    Returns
    -------
    dict or None
        The gridspec as a dict, or ``None`` if ``x``/``y`` do not describe two
        regular axes.

    Notes
    -----
    The axes are fitted by :func:`_regular_axis`, the same fitting a regular
    lat/lon grid uses, so a single precision axis is cleaned the same way. Its
    tolerance is a few ulps of the coordinate, which for coordinates in metres
    is a couple of metres rather than the hundred-thousandths of a degree it
    means for latitudes and longitudes. The axes are expected in the metres of
    the plane, as :func:`projection_plane_scale` turns the values a file holds
    into; a caller which fits them in another unit would state a spec in that
    unit, which the eckit grid of the ``projection`` reads as metres.

    eckit's ``regular_xy`` grid is a spacing and the bounding box of the plane
    it scans: the spec carries ``grid`` (the increments, which eckit takes as
    positive) and ``bounding_box_xy`` (the two corners), and the direction each
    axis is scanned in — with its x axis fastest, as the values of a variable
    laid out on the grid run — is the ``order`` entry, named for the inner axis
    first and stated only when it is not eckit's own ``i+j-`` default.
    """
    x = np.asarray(x)
    y = np.asarray(y)

    if len(x) < 2 or len(y) < 2:
        return None

    x_fit = _regular_axis(x)
    y_fit = _regular_axis(y)

    if x_fit is None or y_fit is None:
        return None

    x_step, x_low, x_high = x_fit[:3]
    y_step, y_low, y_high = y_fit[:3]
    nx, ny = len(x), len(y)

    # state the plane on the quantum eckit's continued fraction reads whole
    # (see _plane_quantum): the increments exact, so the lattice it anchors at
    # the starting corner cannot drift along the axis, and the corners rounded
    # to the same quantum, which costs their reading at most a few steps of it
    quantum = _plane_quantum(abs(x_step), abs(y_step))
    dx, dy = _plane_quantised(abs(x_step), quantum), _plane_quantised(abs(y_step), quantum)

    # eckit anchors each axis at the corner its scan starts from and counts
    # whole increments towards the corner it ends at: state the starting
    # corner as the axis's own end, and the ending corner half an increment
    # the further way, so the counted lattice is the data's whatever rounding
    # the product took (see _XY_EDGE_SLACK)
    if x_step > 0:
        x_min = _plane_quantised(x_low, quantum)
        x_max = _plane_quantised(x_min + (nx - 1 + _XY_EDGE_SLACK) * dx, quantum)
    else:
        x_max = _plane_quantised(x_high, quantum)
        x_min = _plane_quantised(x_max - (nx - 1 + _XY_EDGE_SLACK) * dx, quantum)
    if y_step > 0:
        y_min = _plane_quantised(y_low, quantum)
        y_max = _plane_quantised(y_min + (ny - 1 + _XY_EDGE_SLACK) * dy, quantum)
    else:
        y_max = _plane_quantised(y_high, quantum)
        y_min = _plane_quantised(y_max - (ny - 1 + _XY_EDGE_SLACK) * dy, quantum)

    spec = {
        "type": "regular_xy",
        "grid": [dx, dy],
        "bounding_box_xy": [x_min, y_min, x_max, y_max],
        "projection": projection,
    }

    order = f"i{'-' if x_step < 0 else '+'}j{'+' if y_step > 0 else '-'}"
    if order != "i+j-":
        # eckit scans its default grid west to east with every row run north to
        # south, the inner axis named first: state the order whenever the data
        # runs the other way about either axis, so that the points of the eckit
        # grid number the values in the order the data holds them
        spec["order"] = order

    return spec


# the coordinate units which name a length, and the metres in one of them. CF
# projection coordinates are in metres; files which spell them in kilometres (the
# NDFD samples, the OSI SAF sea ice grids) are metred with this table. A unit it
# does not name is taken as the plane's metre, the way an unrecognised unit has
# always been read: nothing is invented from a guess, and the point check of
# :meth:`~.grid.UnstructuredGrid._projected_xy_grid_spec` has the last word
_UNITS_TO_METRES = {
    "": 1.0,
    "m": 1.0,
    "meter": 1.0,
    "meters": 1.0,
    "metre": 1.0,
    "metres": 1.0,
    "km": 1000.0,
    "kilometer": 1000.0,
    "kilometers": 1000.0,
    "kilometre": 1000.0,
    "kilometres": 1000.0,
}

# the coordinate units which name an angle; the angular projection coordinates of
# a geostationary grid are the scanning angles of the instrument, in radians (CF
# 1.9 and later under the projection_x/y_angular_coordinate standard names, the
# older files under projection_x/y_coordinate with the radian units CF 1.9 found
# they never fitted). Microradians, the unit some GOES products write, are the
# same angles a millionth of a radian at a time
_UNITS_TO_RADIANS = {
    "rad": 1.0,
    "radian": 1.0,
    "radians": 1.0,
    "microradian": 1e-6,
    "microradians": 1e-6,
}

# the CF standard names of the angular projection coordinates, which are radians
# even when the file leaves their units unstated
_ANGULAR_COORDINATE_NAMES = ("projection_x_angular_coordinate", "projection_y_angular_coordinate")


def projection_plane_scale(attributes: Any, mapping: Any) -> Optional[float]:
    """The factor which turns projection coordinate values into the metres of the plane.

    Parameters
    ----------
    attributes : Any
        The CF attributes of the coordinate: its ``units`` and ``standard_name``
        say what its values are.
    mapping : Any
        The CF grid mapping attributes of the variable, which supply the
        ``perspective_point_height`` an angular coordinate is scaled by.

    Returns
    -------
    float or None
        The factor to multiply the values by. Angles are scaled by the height of
        the perspective point, the way PROJ's geostationary projection defines
        its plane: an angular coordinate under a mapping which holds no usable
        height yields ``None``, as there is nothing to turn the angles into
        lengths with. A length unit is scaled by its table entry, and anything
        else — a plane coordinate in metres, or in units this function does not
        name — by one.
    """
    attrs = attributes if isinstance(attributes, dict) else getattr(attributes, "attrs", {}) or {}
    standard_name = str(attrs.get("standard_name", "")).strip().lower()
    units = str(attrs.get("units", "")).strip().lower()

    if units in _UNITS_TO_RADIANS:
        angle = _UNITS_TO_RADIANS[units]
    elif not units and standard_name in _ANGULAR_COORDINATE_NAMES:
        # CF states the angular coordinates in radians; a file leaving the units
        # off still means them
        angle = 1.0
    else:
        angle = None

    if angle is not None:
        height = mapping.get("perspective_point_height") if isinstance(mapping, dict) else None
        try:
            height = float(height)
        except (TypeError, ValueError):
            return None
        if not np.isfinite(height) or height <= 0.0:
            return None
        return angle * height

    return _UNITS_TO_METRES.get(units, 1.0)


def _unique_in_order(values: np.ndarray) -> np.ndarray:
    """Get the unique values in ``values``, in their order of first appearance."""
    _, index = np.unique(values, return_index=True)
    return values[np.sort(index)]


def regular_ll_grid_spec_from_points(lats: Any, lons: Any) -> Optional[dict]:
    """Detect a regular latitude-longitude grid from per-point coordinates.

    Unlike :func:`regular_ll_grid_spec`, ``lats`` and ``lons`` here hold one
    value per grid point (as for an unstructured grid), not the distinct
    latitudes/longitudes. They may be 1D or 2D (e.g. ``(values,)`` or
    ``(y, x)``), as long as they have the same shape.

    Parameters
    ----------
    lats : Any
        The latitude of every grid point.
    lons : Any
        The longitude of every grid point.

    Returns
    -------
    dict or None
        The gridspec as a dict, or ``None`` if ``lats``/``lons`` do not
        describe a regular latitude-longitude grid.
    """
    lats = np.asarray(lats).reshape(-1)
    lons = np.asarray(lons).reshape(-1)

    if lats.shape != lons.shape or lats.size < 4:
        return None

    lat_distinct = _unique_in_order(lats)
    lon_distinct = _unique_in_order(lons)

    if len(lat_distinct) < 2 or len(lon_distinct) < 2:
        return None

    if len(lat_distinct) * len(lon_distinct) != lats.size:
        return None

    # every (lat, lon) combination must appear exactly once for the points to
    # form a complete regular latitude-longitude grid
    num_distinct_points = len(set(zip(lats.tolist(), lons.tolist())))
    if num_distinct_points != lats.size:
        return None

    return regular_ll_grid_spec(lat_distinct, lon_distinct)


# For each supported Nside, the latitudes/longitudes of the first and last 10
# points of the "ring"- and "nested"-ordered grids, as (first_lat, first_lon,
# last_lat, last_lon). Used as a cheap fingerprint to identify a HEALPix grid
# without needing to build the full eckit.geo.Grid and its ~12 * Nside**2
# points, which gets expensive for the larger resolutions.
HEALPIX_REFERENCE_POINTS = {
    2: {
        "ring": (
            [
                66.4435356909,
                66.4435356909,
                66.4435356909,
                66.4435356909,
                41.8103148958,
                41.8103148958,
                41.8103148958,
                41.8103148958,
                41.8103148958,
                41.8103148958,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -41.8103148958,
                -41.8103148958,
                -41.8103148958,
                -41.8103148958,
                -41.8103148958,
                -41.8103148958,
                -66.4435356909,
                -66.4435356909,
                -66.4435356909,
                -66.4435356909,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                19.4712206345,
                41.8103148958,
                41.8103148958,
                66.4435356909,
                19.4712206345,
                41.8103148958,
                41.8103148958,
                66.4435356909,
                19.4712206345,
                41.8103148958,
            ],  # noqa: E501
            [45.0, 67.5, 22.5, 45.0, 135.0, 157.5, 112.5, 135.0, 225.0, 247.5],
            [
                -41.8103148958,
                -19.4712206345,
                -66.4435356909,
                -41.8103148958,
                -41.8103148958,
                -19.4712206345,
                -66.4435356909,
                -41.8103148958,
                -41.8103148958,
                -19.4712206345,
            ],  # noqa: E501
            [112.5, 135.0, 225.0, 247.5, 202.5, 225.0, 315.0, 337.5, 292.5, 315.0],
        ),
    },
    4: {
        "ring": (
            [
                78.2841476051,
                78.2841476051,
                78.2841476051,
                78.2841476051,
                66.4435356909,
                66.4435356909,
                66.4435356909,
                66.4435356909,
                66.4435356909,
                66.4435356909,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -66.4435356909,
                -66.4435356909,
                -66.4435356909,
                -66.4435356909,
                -66.4435356909,
                -66.4435356909,
                -78.2841476051,
                -78.2841476051,
                -78.2841476051,
                -78.2841476051,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                9.5940682269,
                19.4712206345,
                19.4712206345,
                30.0,
                30.0,
                41.8103148958,
                41.8103148958,
                54.3409123039,
                30.0,
                41.8103148958,
            ],  # noqa: E501
            [45.0, 56.25, 33.75, 45.0, 67.5, 78.75, 56.25, 75.0, 22.5, 33.75],
            [
                -41.8103148958,
                -30.0,
                -54.3409123039,
                -41.8103148958,
                -41.8103148958,
                -30.0,
                -30.0,
                -19.4712206345,
                -19.4712206345,
                -9.5940682269,
            ],  # noqa: E501
            [326.25, 337.5, 285.0, 303.75, 281.25, 292.5, 315.0, 326.25, 303.75, 315.0],
        ),
    },
    8: {
        "ring": (
            [
                84.1497329363,
                84.1497329363,
                84.1497329363,
                84.1497329363,
                78.2841476051,
                78.2841476051,
                78.2841476051,
                78.2841476051,
                78.2841476051,
                78.2841476051,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -78.2841476051,
                -78.2841476051,
                -78.2841476051,
                -78.2841476051,
                -78.2841476051,
                -78.2841476051,
                -84.1497329363,
                -84.1497329363,
                -84.1497329363,
                -84.1497329363,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                4.7801918472,
                9.5940682269,
                9.5940682269,
                14.4775121859,
                14.4775121859,
                19.4712206345,
                19.4712206345,
                24.6243183522,
                14.4775121859,
                19.4712206345,
            ],  # noqa: E501
            [45.0, 50.625, 39.375, 45.0, 56.25, 61.875, 50.625, 56.25, 33.75, 39.375],
            [
                -19.4712206345,
                -14.4775121859,
                -24.6243183522,
                -19.4712206345,
                -19.4712206345,
                -14.4775121859,
                -14.4775121859,
                -9.5940682269,
                -9.5940682269,
                -4.7801918472,
            ],  # noqa: E501
            [320.625, 326.25, 303.75, 309.375, 298.125, 303.75, 315.0, 320.625, 309.375, 315.0],
        ),
    },
    16: {
        "ring": (
            [
                87.0758196429,
                87.0758196429,
                87.0758196429,
                87.0758196429,
                84.1497329363,
                84.1497329363,
                84.1497329363,
                84.1497329363,
                84.1497329363,
                84.1497329363,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -84.1497329363,
                -84.1497329363,
                -84.1497329363,
                -84.1497329363,
                -84.1497329363,
                -84.1497329363,
                -87.0758196429,
                -87.0758196429,
                -87.0758196429,
                -87.0758196429,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                2.3880154633,
                4.7801918472,
                4.7801918472,
                7.1807557815,
                7.1807557815,
                9.5940682269,
                9.5940682269,
                12.0246991806,
                7.1807557815,
                9.5940682269,
            ],  # noqa: E501
            [45.0, 47.8125, 42.1875, 45.0, 50.625, 53.4375, 47.8125, 50.625, 39.375, 42.1875],
            [
                -9.5940682269,
                -7.1807557815,
                -12.0246991806,
                -9.5940682269,
                -9.5940682269,
                -7.1807557815,
                -7.1807557815,
                -4.7801918472,
                -4.7801918472,
                -2.3880154633,
            ],  # noqa: E501
            [317.8125, 320.625, 309.375, 312.1875, 306.5625, 309.375, 315.0, 317.8125, 312.1875, 315.0],
        ),
    },
    32: {
        "ring": (
            [
                88.5380288374,
                88.5380288374,
                88.5380288374,
                88.5380288374,
                87.0758196429,
                87.0758196429,
                87.0758196429,
                87.0758196429,
                87.0758196429,
                87.0758196429,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -87.0758196429,
                -87.0758196429,
                -87.0758196429,
                -87.0758196429,
                -87.0758196429,
                -87.0758196429,
                -88.5380288374,
                -88.5380288374,
                -88.5380288374,
                -88.5380288374,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                1.1937484371,
                2.3880154633,
                2.3880154633,
                3.5833216985,
                3.5833216985,
                4.7801918472,
                4.7801918472,
                5.9791567963,
                3.5833216985,
                4.7801918472,
            ],  # noqa: E501
            [45.0, 46.40625, 43.59375, 45.0, 47.8125, 49.21875, 46.40625, 47.8125, 42.1875, 43.59375],
            [
                -4.7801918472,
                -3.5833216985,
                -5.9791567963,
                -4.7801918472,
                -4.7801918472,
                -3.5833216985,
                -3.5833216985,
                -2.3880154633,
                -2.3880154633,
                -1.1937484371,
            ],  # noqa: E501
            [316.40625, 317.8125, 312.1875, 313.59375, 310.78125, 312.1875, 315.0, 316.40625, 313.59375, 315.0],
        ),
    },
    64: {
        "ring": (
            [
                89.2690292916,
                89.2690292916,
                89.2690292916,
                89.2690292916,
                88.5380288374,
                88.5380288374,
                88.5380288374,
                88.5380288374,
                88.5380288374,
                88.5380288374,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -88.5380288374,
                -88.5380288374,
                -88.5380288374,
                -88.5380288374,
                -88.5380288374,
                -88.5380288374,
                -89.2690292916,
                -89.2690292916,
                -89.2690292916,
                -89.2690292916,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                0.5968418305,
                1.1937484371,
                1.1937484371,
                1.7907846593,
                1.7907846593,
                2.3880154633,
                2.3880154633,
                2.9855060057,
                1.7907846593,
                2.3880154633,
            ],  # noqa: E501
            [45.0, 45.703125, 44.296875, 45.0, 46.40625, 47.109375, 45.703125, 46.40625, 43.59375, 44.296875],
            [
                -2.3880154633,
                -1.7907846593,
                -2.9855060057,
                -2.3880154633,
                -2.3880154633,
                -1.7907846593,
                -1.7907846593,
                -1.1937484371,
                -1.1937484371,
                -0.5968418305,
            ],  # noqa: E501
            [315.703125, 316.40625, 313.59375, 314.296875, 312.890625, 313.59375, 315.0, 315.703125, 314.296875, 315.0],  # noqa: E501
        ),
    },
    128: {
        "ring": (
            [
                89.6345165048,
                89.6345165048,
                89.6345165048,
                89.6345165048,
                89.2690292916,
                89.2690292916,
                89.2690292916,
                89.2690292916,
                89.2690292916,
                89.2690292916,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -89.2690292916,
                -89.2690292916,
                -89.2690292916,
                -89.2690292916,
                -89.2690292916,
                -89.2690292916,
                -89.6345165048,
                -89.6345165048,
                -89.6345165048,
                -89.6345165048,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                0.2984168675,
                0.5968418305,
                0.5968418305,
                0.8952829866,
                0.8952829866,
                1.1937484371,
                1.1937484371,
                1.4922462896,
                0.8952829866,
                1.1937484371,
            ],  # noqa: E501
            [45.0, 45.3515625, 44.6484375, 45.0, 45.703125, 46.0546875, 45.3515625, 45.703125, 44.296875, 44.6484375],
            [
                -1.1937484371,
                -0.8952829866,
                -1.4922462896,
                -1.1937484371,
                -1.1937484371,
                -0.8952829866,
                -0.8952829866,
                -0.5968418305,
                -0.5968418305,
                -0.2984168675,
            ],  # noqa: E501
            [
                315.3515625,
                315.703125,
                314.296875,
                314.6484375,
                313.9453125,
                314.296875,
                315.0,
                315.3515625,
                314.6484375,
                315.0,
            ],  # noqa: E501
        ),
    },
    256: {
        "ring": (
            [
                89.8172584848,
                89.8172584848,
                89.8172584848,
                89.8172584848,
                89.6345165048,
                89.6345165048,
                89.6345165048,
                89.6345165048,
                89.6345165048,
                89.6345165048,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -89.6345165048,
                -89.6345165048,
                -89.6345165048,
                -89.6345165048,
                -89.6345165048,
                -89.6345165048,
                -89.8172584848,
                -89.8172584848,
                -89.8172584848,
                -89.8172584848,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                0.1492079278,
                0.2984168675,
                0.2984168675,
                0.447627831,
                0.447627831,
                0.5968418305,
                0.5968418305,
                0.7460598782,
                0.447627831,
                0.5968418305,
            ],  # noqa: E501
            [
                45.0,
                45.17578125,
                44.82421875,
                45.0,
                45.3515625,
                45.52734375,
                45.17578125,
                45.3515625,
                44.6484375,
                44.82421875,
            ],  # noqa: E501
            [
                -0.5968418305,
                -0.447627831,
                -0.7460598782,
                -0.5968418305,
                -0.5968418305,
                -0.447627831,
                -0.447627831,
                -0.2984168675,
                -0.2984168675,
                -0.1492079278,
            ],  # noqa: E501
            [
                315.17578125,
                315.3515625,
                314.6484375,
                314.82421875,
                314.47265625,
                314.6484375,
                315.0,
                315.17578125,
                314.82421875,
                315.0,
            ],  # noqa: E501
        ),
    },
    512: {
        "ring": (
            [
                89.9086292714,
                89.9086292714,
                89.9086292714,
                89.9086292714,
                89.8172584848,
                89.8172584848,
                89.8172584848,
                89.8172584848,
                89.8172584848,
                89.8172584848,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -89.8172584848,
                -89.8172584848,
                -89.8172584848,
                -89.8172584848,
                -89.8172584848,
                -89.8172584848,
                -89.9086292714,
                -89.9086292714,
                -89.9086292714,
                -89.9086292714,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                0.0746039007,
                0.1492079278,
                0.1492079278,
                0.2238122079,
                0.2238122079,
                0.2984168675,
                0.2984168675,
                0.373022033,
                0.2238122079,
                0.2984168675,
            ],  # noqa: E501
            [
                45.0,
                45.087890625,
                44.912109375,
                45.0,
                45.17578125,
                45.263671875,
                45.087890625,
                45.17578125,
                44.82421875,
                44.912109375,
            ],  # noqa: E501
            [
                -0.2984168675,
                -0.2238122079,
                -0.373022033,
                -0.2984168675,
                -0.2984168675,
                -0.2238122079,
                -0.2238122079,
                -0.1492079278,
                -0.1492079278,
                -0.0746039007,
            ],  # noqa: E501
            [
                315.087890625,
                315.17578125,
                314.82421875,
                314.912109375,
                314.736328125,
                314.82421875,
                315.0,
                315.087890625,
                314.912109375,
                315.0,
            ],  # noqa: E501
        ),
    },
    1024: {
        "ring": (
            [
                89.9543146393,
                89.9543146393,
                89.9543146393,
                89.9543146393,
                89.9086292714,
                89.9086292714,
                89.9086292714,
                89.9086292714,
                89.9086292714,
                89.9086292714,
            ],  # noqa: E501
            [45.0, 135.0, 225.0, 315.0, 22.5, 67.5, 112.5, 157.5, 202.5, 247.5],
            [
                -89.9086292714,
                -89.9086292714,
                -89.9086292714,
                -89.9086292714,
                -89.9086292714,
                -89.9086292714,
                -89.9543146393,
                -89.9543146393,
                -89.9543146393,
                -89.9543146393,
            ],  # noqa: E501
            [112.5, 157.5, 202.5, 247.5, 292.5, 337.5, 45.0, 135.0, 225.0, 315.0],
        ),
        "nested": (
            [
                0.0373019424,
                0.0746039007,
                0.0746039007,
                0.1119058905,
                0.1119058905,
                0.1492079278,
                0.1492079278,
                0.1865100283,
                0.1119058905,
                0.1492079278,
            ],  # noqa: E501
            [
                45.0,
                45.0439453125,
                44.9560546875,
                45.0,
                45.087890625,
                45.1318359375,
                45.0439453125,
                45.087890625,
                44.912109375,
                44.9560546875,
            ],  # noqa: E501
            [
                -0.1492079278,
                -0.1119058905,
                -0.1865100283,
                -0.1492079278,
                -0.1492079278,
                -0.1119058905,
                -0.1119058905,
                -0.0746039007,
                -0.0746039007,
                -0.0373019424,
            ],  # noqa: E501
            [
                315.0439453125,
                315.087890625,
                314.912109375,
                314.9560546875,
                314.8681640625,
                314.912109375,
                315.0,
                315.0439453125,
                314.9560546875,
                315.0,
            ],  # noqa: E501
        ),
    },
}

# the supported HEALPix resolutions, each with 12 * Nside**2 points
HEALPIX_NSIDES = sorted(HEALPIX_REFERENCE_POINTS)


def healpix_grid_spec_from_points(lats: Any, lons: Any) -> Optional[dict]:
    """Detect a HEALPix grid from per-point coordinates.

    ``lats`` and ``lons`` hold one value per grid point, with no further
    information about the grid (e.g. ``Nside`` or point ordering). A HEALPix
    grid is always stored as a 1D array of points, so ``lats``/``lons`` must
    be 1D. The points' count is used to guess the ``Nside``, and for each
    candidate ``order`` (``"ring"`` or ``"nested"``) the first and last 10
    points are compared against :data:`HEALPIX_REFERENCE_POINTS`. This avoids
    building the full ``eckit.geo.Grid``, which for the larger resolutions
    means generating and comparing millions of points.

    Parameters
    ----------
    lats : Any
        The latitude of every grid point, as a 1D array.
    lons : Any
        The longitude of every grid point, as a 1D array.

    Returns
    -------
    dict or None
        The gridspec as a dict, or ``None`` if ``lats``/``lons`` do not
        describe a HEALPix grid.
    """
    lats = np.asarray(lats)
    lons = np.asarray(lons)

    if lats.ndim != 1 or lons.ndim != 1 or lats.shape != lons.shape or lats.size < 10:
        return None

    nside = round((lats.size / 12) ** 0.5)
    if nside not in HEALPIX_REFERENCE_POINTS or 12 * nside * nside != lats.size:
        return None

    first_lat, first_lon = lats[:10], lons[:10]
    last_lat, last_lon = lats[-10:], lons[-10:]

    for order, (ref_first_lat, ref_first_lon, ref_last_lat, ref_last_lon) in HEALPIX_REFERENCE_POINTS[nside].items():
        if (
            np.allclose(first_lat, ref_first_lat)
            and np.allclose(first_lon, ref_first_lon)
            and np.allclose(last_lat, ref_last_lat)
            and np.allclose(last_lon, ref_last_lon)
        ):
            spec = {"grid": f"H{nside}"}
            if order != "ring":
                spec["order"] = order
            return spec

    return None


# For each supported reduced Gaussian grid ("O" for octahedral, "N" for classical,
# followed by the Gaussian number N), keyed by its point count: the grid name and the
# latitudes/longitudes of its first and last 10 points. Used as a cheap fingerprint to
# identify a reduced Gaussian grid without needing to build the full eckit.geo.Grid.
REDUCED_GG_REFERENCE_POINTS = {
    1600: (
        "O16",
        [
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    1688: (
        "N16",
        [
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
            85.7605871204,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
            -85.7605871204,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    3168: (
        "O24",
        [
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    3528: (
        "N24",
        [
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
            87.1590945559,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
            -87.1590945559,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    5248: (
        "O32",
        [
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    6114: (
        "N32",
        [
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
            87.8637988392,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
            -87.8637988392,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    10944: (
        "O48",
        [
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    13280: (
        "N48",
        [
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
            88.572168514,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
            -88.572168514,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    18688: (
        "O64",
        [
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    23112: (
        "N64",
        [
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
            88.9277353523,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
            -88.9277353523,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    28480: (
        "O80",
        [
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    35718: (
        "N80",
        [
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
            89.1415194265,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
            -89.1415194265,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    40320: (
        "O96",
        [
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    50662: (
        "N96",
        [
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
            89.2842275325,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
            -89.2842275325,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    70144: (
        "O128",
        [
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    88838: (
        "N128",
        [
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
            89.4628215686,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
            -89.4628215686,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    108160: (
        "O160",
        [
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    138346: (
        "N160",
        [
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
            89.5700895506,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
            -89.5700895506,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    167200: (
        "O200",
        [
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    213988: (
        "N200",
        [
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
            89.6559642469,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
            -89.6559642469,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    271360: (
        "O256",
        [
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    348528: (
        "N256",
        [
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
            89.7311486184,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
            -89.7311486184,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    421120: (
        "O320",
        [
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    542080: (
        "N320",
        [
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
            89.7848769072,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
            -89.7848769072,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    654400: (
        "O400",
        [
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    843490: (
        "N400",
        [
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
            89.8278746459,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
            -89.8278746459,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    1067008: (
        "O512",
        [
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    1373624: (
        "N512",
        [
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
            89.8655086877,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
            -89.8655086877,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    1661440: (
        "O640",
        [
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    2140702: (
        "N640",
        [
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
            89.8923964456,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
            -89.8923964456,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    2588800: (
        "O800",
        [
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    3336946: (
        "N800",
        [
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
            89.9139104326,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
            -89.9139104326,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    4231168: (
        "O1024",
        [
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    5447118: (
        "N1024",
        [
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
            89.9327379285,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
            -89.9327379285,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    6599680: (
        "O1280",
        [
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    8505906: (
        "N1280",
        [
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
            89.9461877157,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
            -89.9461877157,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    10297600: (
        "O1600",
        [
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    13260400: (
        "N1600",
        [
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
            89.9569484911,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
            -89.9569484911,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
    16072000: (
        "O2000",
        [
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
        ],  # noqa: E501
        [0.0, 18.0, 36.0, 54.0, 72.0, 90.0, 108.0, 126.0, 144.0, 162.0],
        [
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
        ],  # noqa: E501
        [180.0, 198.0, 216.0, 234.0, 252.0, 270.0, 288.0, 306.0, 324.0, 342.0],
    ),
    20696844: (
        "N2000",
        [
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
            89.9655577166,
        ],  # noqa: E501
        [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0],
        [
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
            -89.9655577166,
        ],  # noqa: E501
        [160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 300.0, 320.0, 340.0],
    ),
}


def reduced_gg_grid_spec_from_points(lats: Any, lons: Any) -> Optional[dict]:
    """Detect a reduced Gaussian grid from per-point coordinates.

    ``lats`` and ``lons`` hold one value per grid point, with no further
    information about the grid. Unlike a regular lat/lon or HEALPix grid, a
    reduced Gaussian grid cannot be stored as a 2D array (each latitude row
    has a different number of longitude points), so ``lats``/``lons`` must
    be 1D. The points' count uniquely identifies a candidate grid (octahedral
    "O" or classical "N", at one of the supported Gaussian numbers), looked
    up in :data:`REDUCED_GG_REFERENCE_POINTS`, and the first/last 10 points
    are compared against that candidate's reference points to confirm the
    match.

    Parameters
    ----------
    lats : Any
        The latitude of every grid point, as a 1D array.
    lons : Any
        The longitude of every grid point, as a 1D array.

    Returns
    -------
    dict or None
        The gridspec as a dict, or ``None`` if ``lats``/``lons`` do not
        describe a reduced Gaussian grid.
    """
    lats = np.asarray(lats)
    lons = np.asarray(lons)

    if lats.ndim != 1 or lons.ndim != 1 or lats.shape != lons.shape or lats.size < 10:
        return None

    reference = REDUCED_GG_REFERENCE_POINTS.get(lats.size)
    if reference is None:
        return None

    grid_name, ref_first_lat, ref_first_lon, ref_last_lat, ref_last_lon = reference

    if (
        np.allclose(lats[:10], ref_first_lat)
        and np.allclose(lons[:10], ref_first_lon)
        and np.allclose(lats[-10:], ref_last_lat)
        and np.allclose(lons[-10:], ref_last_lon)
    ):
        return {"grid": grid_name}

    return None


def _scalar_number(value: Any) -> Optional[float]:
    """``value``, a single finite number, as a Python float, or ``None`` if it is not one.

    A netCDF attribute is read as a numpy scalar, which :func:`float` handles. A vector
    attribute, a string or a missing value is not the single number a grid parameter
    should be, and yields ``None`` rather than an exception.
    """
    try:
        number = np.asarray(value, dtype=np.float64)
    except (TypeError, ValueError):
        return None

    if number.ndim != 0 or not bool(np.isfinite(number)):
        return None

    return float(number)


def _whole_number(value: Any) -> Optional[int]:
    """``value``, a single finite number, as a Python int when it is a whole one, or ``None``."""
    number = _scalar_number(value)
    if number is None or number != float(int(number)):
        return None
    return int(number)


def _integer_row(values: Any) -> Optional[np.ndarray]:
    """``values`` as a 1D array of whole numbers in int64, or ``None`` if it is not one.

    Only numpy walks the values: the array a point index is held in has as many
    entries as the grid has points, over 6.5 million for an O1280, which no
    Python loop over its values should be asked to step through.
    """
    try:
        array = np.asarray(values)
    except Exception:
        return None

    if array.ndim != 1 or array.size == 0 or np.issubdtype(array.dtype, np.bool_):
        return None

    if np.issubdtype(array.dtype, np.integer):
        low, high = int(array.min()), int(array.max())
    elif np.issubdtype(array.dtype, np.floating):
        # a coordinate which packing or a float dtype turned into floats is still
        # usable as long as every value is a whole number
        if not bool(np.all(np.isfinite(array))) or not bool(np.all(array == np.floor(array))):
            return None
        low, high = int(array.min()), int(array.max())
    else:
        return None

    if low < np.iinfo(np.int64).min or high > np.iinfo(np.int64).max:
        return None

    return array.astype(np.int64, copy=False)


# an octahedral reduced Gaussian grid has 20 points on the latitude line closest to each
# pole, and 4 more on every line towards the equator, its southern half mirroring the
# northern one, so the table of points per latitude says which grid it is
_OCTAHEDRAL_FIRST_ROW = 20
_OCTAHEDRAL_ROW_STEP = 4


@lru_cache(maxsize=None)
def _classical_pl(rows: int) -> Optional[tuple]:
    """The points per latitude of the classical reduced Gaussian grid ``N<rows>``.

    A classical grid does not follow a rule a table can be checked against; the
    one eckit builds ``N<rows>`` from is read off the grid itself, whose points
    come west to east and north to south, each latitude line holding its points
    together. eckit only knows the classical resolutions of the ECMWF tables, so
    a ``rows`` that is not one of them raises: the result is then ``None``, as
    for a grid that cannot be built. Building the grid means generating all its
    points, which for the larger resolutions takes about a second, so the table
    is cached per resolution, and only asked for once a candidate table has the
    point count of the grid it claims.
    """
    try:
        from eckit.geo import Grid as EckitGrid

        lat, _ = EckitGrid({"grid": f"N{rows}"}).to_latlons()
    except Exception:
        return None

    lat = np.asarray(lat, dtype=np.float64)
    ends = np.flatnonzero(np.diff(lat) != 0) + 1
    return tuple(int(size) for size in np.diff(np.concatenate(([0], ends, [lat.size]))))


def _cf_reduced_gaussian_subtype(attrs: Any) -> Optional[str]:
    """The normalised grid subtype of a CF reduced Gaussian grid mapping, or ``None``.

    These are the checks a mapping answers on its own, whichever way it counts its
    points: it is a ``reduced_gaussian`` one naming an "octahedral" or "normal"
    grid, and its first meridian is Greenwich — an absent ``longitude_of_first_meridian``
    holds the CF default the eckit grids are built on, and any other meridian is one
    they start neither ``O<n>`` nor ``N<n>`` from.

    Returns
    -------
    str or None
        ``"octahedral"`` or ``"normal"``, or ``None`` when the attributes describe
        no reduced Gaussian mapping whose grid eckit can build.
    """
    if not isinstance(attrs, dict):
        return None

    if attrs.get("grid_mapping_name") != "reduced_gaussian":
        return None

    subtype = attrs.get("grid_subtype")
    if isinstance(subtype, bytes):
        subtype = subtype.decode("utf-8", errors="replace")
    if not isinstance(subtype, str):
        return None
    subtype = subtype.strip().lower()
    if subtype not in ("octahedral", "normal"):
        return None

    # an attribute the caller holds as None is an attribute the dataset does not carry,
    # whose CF default is the Greenwich meridian eckit builds
    meridian = attrs.get("longitude_of_first_meridian", 0.0)
    meridian = _scalar_number(0.0 if meridian is None else meridian)
    if meridian is None or not np.isclose(meridian, 0.0, rtol=0.0, atol=1e-9):
        return None

    return subtype


def _cf_reduced_gaussian_table(
    attrs: Any,
    pl: Any,
    accumulated: bool = False,
) -> Optional[tuple]:
    """Check a CF reduced Gaussian grid mapping and its global points-per-latitude table.

    These are the checks that a mapping and a table can answer on their own, before
    any of the file's points are looked at: the mapping is one
    :func:`_cf_reduced_gaussian_subtype` accepts, and the table is a 1D even number
    of mirrored lines of whole counts, following the octahedral rule when it claims
    to. The classical table of an ``N<n>`` grid follows no rule to check against, so
    it is only the mirroring that is settled here; the comparison against the table
    eckit builds ``N<n>`` from (a lookup that means generating that grid) is left to
    the caller, once the cheaper point counts and index checks have narrowed the
    candidates.

    Returns
    -------
    tuple or None
        ``(subtype, counts)``, the normalised grid subtype and the points per
        latitude (``pl`` un-accumulated when ``accumulated``), or ``None`` if the
        metadata does not describe the global table of a reduced Gaussian grid.
    """
    subtype = _cf_reduced_gaussian_subtype(attrs)
    if subtype is None:
        return None

    counts = _integer_row(pl)
    if counts is None or counts.size % 2:
        return None

    if accumulated:
        # the accumulated points per latitude is the cumulative sum of the points per
        # latitude, along the latitude dimension, whichever end of it it starts at
        counts = np.diff(np.concatenate(([0], counts)))

    rows = counts.size // 2
    if subtype == "octahedral":
        north = _OCTAHEDRAL_FIRST_ROW + _OCTAHEDRAL_ROW_STEP * np.arange(rows, dtype=np.int64)
        if not np.array_equal(counts, np.concatenate((north, north[::-1]))):
            return None
    elif not bool(np.array_equal(counts, counts[::-1])):
        # a classical table mirrors itself like an octahedral one, but its rows follow
        # no rule: which grid it belongs to, if any, is only known against the tables
        # eckit has, which the caller looks up once the cheap checks are exhausted
        return None

    return subtype, counts


def cf_reduced_gaussian_grid_spec(
    attrs: Any,
    pl: Any,
    n_points: Optional[int] = None,
    index_values: Any = None,
    accumulated: bool = False,
) -> Optional[dict]:
    """Build the gridspec of a reduced Gaussian grid from its CF grid mapping.

    The CF conventions describe a reduced Gaussian grid (Appendix F, "Reduced
    Gaussian") with a ``reduced_gaussian`` grid mapping whose parameters give the
    number of longitude points on every latitude line, and a
    ``reduced_gaussian_index`` coordinate numbering the points west to east and
    north to south, from 0 to the last point of the grid. A grid so described is
    named by its subtype: an "octahedral" one is the eckit grid ``O<n>``, a
    "normal", classical one the eckit grid ``N<n>``, ``n`` the number of latitude
    lines of one hemisphere, which is all the gridspec needs to carry::

        {"grid": "O<n>"}
        {"grid": "N<n>"}

    An ``O<n>`` grid has a rule for its rows, 20 on the line closest to each pole
    and 4 more on every line towards the equator, so any table following it is
    such a grid. A classical grid has no rule to follow: it is only recognised
    when its table is exactly the one eckit builds ``N<n>`` from, a table which
    merely looks Gaussian belongs to no grid eckit can name, and is not detected.
    A classical grid whose points are in the file can still be found from them,
    as :func:`reduced_gg_grid_spec_from_points` does.

    Parameters
    ----------
    attrs : Any
        The CF grid mapping attributes of the variable, e.g. the attributes of its
        ``grid_mapping`` variable. Only a ``reduced_gaussian`` mapping with an
        "octahedral" or a "normal" ``grid_subtype`` is a candidate for a gridspec.
    pl : Any
        The number of longitude points on each latitude line, along the dimension the
        ``latitude_dimension`` attribute names, as a 1D array. Pass the
        ``accumulated_points_per_latitude`` array the same way, with ``accumulated``
        set.
    n_points : Optional[int]
        The size of the dimension the points are indexed by, i.e. the number of points
        of the grid. Defaults to the size of ``index_values``.
    index_values : Any
        The ``reduced_gaussian_index`` of every point, as a 1D array.
    accumulated : bool
        Whether ``pl`` holds the accumulated points per latitude, the cumulative sum
        of the points per latitude, rather than those points per latitude themselves.

    Returns
    -------
    dict or None
        The gridspec as a dict, or ``None`` if the metadata does not describe a global
        reduced Gaussian grid, octahedral or classical.

    Notes
    -----
    A gridspec is only returned when every parameter is one the grid named by it
    carries: the table of points per latitude has an even number of lines and its
    southern half mirrors the northern one, following the rule of an ``O<n>`` grid
    or being exactly the table of the ``N<n>`` grid of the same number of lines,
    and summing up to ``n_points``; ``longitude_of_first_meridian`` is absent or 0,
    as eckit starts both grids at the Greenwich meridian; and the index is exactly
    0 to ``n_points`` - 1, which the index of a regional or land-only subset is
    not, as it keeps the numbers the points have on the global grid. Anything else
    yields ``None``, never an exception for data which turns out to be unusable,
    and never a gridspec which does not describe the points the file holds.

    The direction the table of points per latitude runs in is not checked, and does
    not matter: a Gaussian table reads the same from either end, and it is the
    index, not the table, which says in which order the points come.
    """
    table = _cf_reduced_gaussian_table(attrs, pl, accumulated)
    if table is None:
        return None
    subtype, counts = table
    rows = counts.size // 2

    index = _integer_row(index_values)
    if index is None:
        return None

    if n_points is None:
        n_points = int(index.size)
    else:
        n_points = _whole_number(n_points)
        if n_points is None:
            return None

    # the point count is checked before the index is built, so that a count which is not
    # one cannot send numpy looking for an array of points no file has; it is also checked
    # before any eckit grid is built, a table which does not even hold the points of the
    # grid it claims is no grid, and should not cost a grid build
    if n_points < 1 or index.size != n_points or int(counts.sum(dtype=np.int64)) != n_points:
        return None

    if not np.array_equal(index, np.arange(n_points, dtype=np.int64)):
        return None

    if subtype == "octahedral":
        return {"grid": f"O{rows}"}

    # the classical table of N<rows> says whether this is that grid: a table which is
    # well shaped and well counted but belongs to no resolution eckit knows describes
    # no grid a name can carry, and is left undetected
    reference = _classical_pl(rows)
    if reference is None or not np.array_equal(counts, reference):
        return None

    return {"grid": f"N{rows}"}
