# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Area of the grid boxes of a grid given as a grid object or a grid spec, computed with MIR.

:func:`grid_box_areas` is the arrays-only function: it takes a ``eckit.geo.Grid``
object or a grid spec (a dict, a named grid such as ``"O20"`` or the JSON string
of a spec) and returns the areas as a numpy array shaped as the grid. The
computation is delegated to :func:`mir.grid_box_areas`, which needs a ``Grid``
object, so a spec is turned into one first. MIR is imported lazily, only when
the function is called. Neither ``earthkit.data`` nor ``xarray`` is used here.

MIR does not always number the boxes of a grid as the points of the grid, so the
areas it returns are put in the order of the points here (see
:func:`_areas_of_grid`).
"""

from __future__ import annotations

from typing import Any, Iterator, List

from earthkit.utils.decorators import experimental
from eckit.geo import Grid

from .._regrid.data.utils import create_grid_object

# Latitudes and longitudes are compared to this many decimals (a degree is
# 111 km, so 1e-6 is about a decimetre) when the areas of a grid are looked up
# on another grid which holds its points.
_DECIMALS = 6

# The number of distinct longitude values a quantised key can hold: longitudes
# are quantised to 1e-6 degrees and folded onto the period on the quantised
# integer, which leaves at most 360e6 of them; the key multiplies by one more
# than that so that no (lat, lon) pair shares a key with another.
_LONGITUDE_STEPS = 360 * 10**_DECIMALS + 1

# The spec keys which make a grid a part of a bigger one: "area" cuts the grid
# out of it; "shape" and "bounding_box_xy" hold the shape of a cut projected
# grid. Stripped, they leave the grid the part was taken from.
_AREA_KEYS = ("area", "shape", "bounding_box_xy")


def _is_scan(order: Any) -> bool:
    """Whether a spec ``"order"`` value is a scanning order of a grid.

    Parameters
    ----------
    order : Any
        The value of the ``"order"`` key of a grid spec, if any.

    Returns
    -------
    bool
        True for a scan like ``"i+j+"`` (both axes named), False for a HEALPix
        ordering (``"nested"``, ``"ring"``) and for no order at all.
    """
    return isinstance(order, str) and "i" in order and "j" in order


def _point_keys(grid: Any) -> Any:
    """A hashable key for every point of an eckit grid, in the order of its points.

    Parameters
    ----------
    grid : eckit.geo.Grid
        The grid to take the points of.

    Returns
    -------
    numpy.ndarray
        A 1D int64 array, one key per point of ``grid``, in its point order. Two
        points on the same meridian and parallel share a key: longitudes are
        folded onto ``[0, 360)``, so 0 and 360 are the same meridian.
    """
    import numpy as np

    latitudes, longitudes = grid.to_latlons()
    latitudes = np.asarray(latitudes, dtype=np.float64).flatten()
    longitudes = np.asarray(longitudes, dtype=np.float64).flatten()
    scale = 10**_DECIMALS
    # rounding, not truncating: the two grids compute their points separately,
    # and a latitude either side of a whole multiple of the step would otherwise
    # quantise to two neighbouring values; int64 turns a -0.0 into 0
    quantised_lat = np.rint((latitudes + 90.0) * scale).astype(np.int64)
    # the same rounding first for the longitudes, and the period folded after it
    # on the quantised integer: a meridian which one grid reads as -1e-15 degrees
    # and the other as 0 is one meridian, but a float modulo first would turn the
    # negative into nearly 360, a whole rounding step from 0
    quantised_lon = np.rint(longitudes * scale).astype(np.int64) % (360 * 10**_DECIMALS)
    return quantised_lat * _LONGITUDE_STEPS + quantised_lon


def _point_index(whole: Any, part: Any) -> Any:
    """The position, in a grid's points, of every point of one of its sub-areas.

    Parameters
    ----------
    whole : eckit.geo.Grid
        The grid holding every point of ``part``, in its own point order.
    part : eckit.geo.Grid
        The sub-area grid whose points are looked up.

    Returns
    -------
    numpy.ndarray
        A 1D int64 array with one index per point of ``part``, such that
        ``values_of_whole[_point_index(whole, part)]`` are the values of
        ``part``.

    Raises
    ------
    ValueError
        If a point of ``part`` is not a point of ``whole``, or ``whole`` holds a
        point twice: the position of a point is then not one thing.
    """
    import numpy as np

    keys = _point_keys(whole)
    if np.unique(keys).size != keys.size:
        raise ValueError("the grid to look the points up on holds the same point twice")
    wanted = _point_keys(part)
    order = np.argsort(keys)
    positions = np.searchsorted(keys[order], wanted)
    if positions.size and (positions.max() >= keys.size or not np.all(keys[order][positions] == wanted)):
        raise ValueError("a point of the sub-area is not a point of the grid it is taken from")
    return order[positions]


def _mir_areas(grid: Any) -> Any:
    """The flat float64 grid box areas of a grid, in m2, as MIR chooses to order them.

    Parameters
    ----------
    grid : eckit.geo.Grid
        The grid to ask MIR about.

    Returns
    -------
    numpy.ndarray
        The areas, flat. Their order need not be the order of the points of the
        grid, and their count need not be the number of points of the grid.
    """
    import mir
    import numpy as np

    return np.asarray(mir.grid_box_areas(grid), dtype=np.float64).reshape(-1)


def _area_candidates(grid: Any) -> Iterator[Any]:
    """The grids to look the grid box areas of ``grid`` up on, best match first.

    Parameters
    ----------
    grid : eckit.geo.Grid
        The grid whose areas MIR would not, or did not, give point by point.

    Yields
    ------
    eckit.geo.Grid
        Grids holding every point of ``grid``: first the same spec without its
        scanning order, whose boxes MIR computes north to south and west to east
        (the order of its points is the canonical one), then the spec of the grid
        without its scanning order and without its area, the whole grid it is a
        part of. Candidates which cannot be built, or which are the grid itself,
        are left out.
    """
    spec = dict(grid.spec)
    candidates: List[dict] = []
    if _is_scan(spec.get("order")):
        candidates.append({k: v for k, v in spec.items() if k != "order"})
    candidates.append({k: v for k, v in spec.items() if k != "order" and k not in _AREA_KEYS})

    seen: List[dict] = []
    for candidate_spec in candidates:
        if candidate_spec in seen:
            continue
        seen.append(candidate_spec)
        try:
            candidate = Grid(candidate_spec)
        except Exception:
            continue
        if candidate.spec == grid.spec and candidate.shape == grid.shape:
            # that is the grid itself: MIR was already asked about it
            continue
        yield candidate


def _areas_of_grid(grid: Any) -> Any:
    """The grid box areas of a grid, flat, in the order of the points of the grid.

    Parameters
    ----------
    grid : eckit.geo.Grid
        The grid whose boxes are measured.

    Returns
    -------
    numpy.ndarray
        The float64 areas in m2, one per point of ``grid``, in its point order:
        ``areas[i]`` is the box of the point ``i`` of ``grid.to_latlons()``.

    Raises
    ------
    Exception
        Whatever MIR said about the grid, when neither its direct answer nor the
        areas of the whole grid it is part of describe its points.
    """
    import numpy as np

    size = int(np.prod(grid.shape))
    try:
        areas = _mir_areas(grid)
    except Exception as error:
        first = error
    else:
        if areas.size == size and not _is_scan(grid.spec.get("order")):
            # MIR answered point by point, and there is no scanning order for it
            # to have ignored: the answer is in the order of the points
            return areas
        if areas.size != size:
            first = RuntimeError(
                f"mir.grid_box_areas returned {areas.size} areas for a {grid.type} grid with {size} points"
            )
        else:
            first = RuntimeError(
                f"mir.grid_box_areas returned the areas of a {grid.type} grid scanned as {grid.spec['order']} "
                "in its canonical north-to-south order"
            )

    for candidate in _area_candidates(grid):
        try:
            candidate_areas = _mir_areas(candidate)
            if candidate_areas.size != int(np.prod(candidate.shape)):
                continue
            index = _point_index(candidate, grid)
        except Exception:
            continue
        return candidate_areas[index]

    raise first


def _grid_box_areas_of(grid: Any) -> Any:
    """The body of :func:`grid_box_areas`, without its experimental decorator.

    The dispatch in :mod:`earthkit.geo.grids._grid_box_areas.grid_box_areas` and the fieldlist and Xarray
    branches call this so that one user call warns once, not again on every
    internal step. The results and the error messages are the public
    function's.

    Parameters
    ----------
    grid : eckit.geo.Grid, dict or str
        The grid whose grid boxes are measured: an ``eckit.geo.Grid`` object,
        or a grid spec (a dict, a named grid or the JSON string of a spec); a
        spec is turned into a ``Grid`` object before MIR is asked.

    Returns
    -------
    numpy.ndarray
        The float64 areas in m2, with the shape of the grid, in the order of
        the points of the grid.

    Raises
    ------
    TypeError
        If ``grid`` is not a ``Grid`` object, a dict or a string.
    """
    if not isinstance(grid, (Grid, dict, str)):
        raise TypeError(
            "grid_box_areas expects an eckit.geo.Grid object or a grid spec (a dict, a named grid or "
            f"a JSON string), got {type(grid).__name__}. For earthkit-data fields and Xarray objects use "
            "earthkit.geo.grids.grid_box_areas, or call "
            "earthkit.geo.grids.array.grid_box_areas(earthkit.geo.grids.grid_object(data))"
        )

    if not isinstance(grid, Grid):
        grid = create_grid_object(grid)

    return _areas_of_grid(grid).reshape(grid.shape)


@experimental
def grid_box_areas(grid: Any) -> Any:
    """Return the area of every grid box of a grid, in square metres, as an array.

    The areas are computed by the MIR library (:func:`mir.grid_box_areas`), on
    the MIR Earth radius. Their sum over a global grid is the surface area of
    that sphere, 4 * pi * R^2 with R = 6371229 m.

    This is the arrays-only function: it takes a grid object or a grid spec and
    always returns the array of areas. For earthkit-data fields and Xarray
    objects use :func:`earthkit.geo.grids.grid_box_areas`.

    Parameters
    ----------
    grid : eckit.geo.Grid, dict or str
        The grid whose grid boxes are measured: an ``eckit.geo.Grid`` object, or
        a grid spec, i.e. a dict such as ``{"grid": [10, 10]}``, a named grid
        such as ``"O20"``, or the JSON string of a spec such as
        ``'{"grid": [10, 10]}'``. A spec is turned into a ``Grid`` object before
        MIR is asked.

    Returns
    -------
    numpy.ndarray
        The float64 areas in m2, one per grid box, with the shape of the grid
        (``grid.shape``: e.g. ``(19, 36)`` for a 10x10 lat/lon grid, flat for an
        ``"O20"`` or an ``"H4"`` grid), in the order of the points of the grid.

    Raises
    ------
    TypeError
        If ``grid`` is not a ``Grid`` object, a dict or a string. Fields and
        Xarray objects are not accepted here.
    RuntimeError
        If MIR cannot measure the grid, e.g. a global regular lat/lon grid with
        an odd number of longitude columns (see Notes).

    Notes
    -----
    **What a grid box is.** A box is a latitude/longitude rectangle around its
    point. Its longitude edges are halfway to the neighbouring points of the
    row. Its latitude edges are halfway between the rows (regular lat/lon,
    HEALPix) or come from the Gaussian quadrature weights (Gaussian grids).
    Boxes stop at the poles, so a pole point sits on its box edge. A Gaussian
    point is not exactly at the centre of its box in latitude, and a HEALPix
    point generally is not either (only where the rings above and below are
    equally far). HEALPix boxes are not HEALPix pixels: use 4 * pi * R^2 / Npix
    for a pixel. See :ref:`What is a grid box <grid-box-definition>`.

    **Areas belong to the points of the grid.** ``areas[i]`` is the grid box of
    the point ``i`` of the grid (``grid.to_latlons()``). MIR always returns the
    boxes of a regular latitudes/longitudes or Gaussian grid north to south and
    west to east, whatever the scanning order of the grid; the areas are then
    reordered to the points. For a grid MIR does not number point by point -- a
    sub-area of a reduced Gaussian grid, or a regional latitude range of a grid
    whose longitudes go round the earth, which eckit normalises to the whole
    grid -- the boxes are measured on the whole grid and every point gets the
    box of the point which sits in its place. The edge boxes of a regular
    lat/lon sub-area stay cut at the edges of the area, as MIR computes them,
    while the boxes of a Gaussian sub-area are those of the whole grid.

    **A MIR limit for periodic regular lat/lon grids.** A global regular
    lat/lon grid with an odd number of longitude columns (e.g.
    ``{"grid": [40, 40]}``, which has 9 of them) makes MIR raise a
    ``RuntimeError`` (an assertion in its ``RegularLL`` grid boxes).

    Examples
    --------
    >>> import numpy as np
    >>> from earthkit.geo.grids.array import grid_box_areas
    >>> area = grid_box_areas({"grid": [10, 10]})
    >>> area.shape
    (19, 36)
    >>> bool(np.isclose(area.sum(), 4 * np.pi * 6371229.0**2))
    True
    """
    return _grid_box_areas_of(grid)
