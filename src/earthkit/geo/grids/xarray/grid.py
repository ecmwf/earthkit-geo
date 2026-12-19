# (C) Copyright 2024 Anemoi contributors.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.


"""Grid classes deriving lat/lon and x/y point arrays from xarray coordinates.

Given the :class:`~.coordinates.Coordinate` objects identified by
:mod:`~.guesser`, these classes compute the flat ``(lat, lon)`` and/or
``(x, y)`` point arrays describing a variable's geographical grid, covering
meshed (structured) and unstructured layouts, plain x/y grids, and
projected (e.g. CRS-based) x/y grids. :class:`XarrayGrid` is the top-level
wrapper combining an optional lat/lon grid with an optional x/y grid, and
:class:`ReducedGaussianGrid` and :class:`SelectiveReducedGaussianGrid` the
grids of a CF reduced Gaussian variable whose points are described by a grid
mapping rather than by coordinates: a global grid or a rectangular sub-area
for the former, any other sub-area, held as unstructured points, for the
latter. :class:`HealpixGrid` and :class:`SelectiveHealpixGrid` do the same
for a CF HEALPix variable: the whole eckit HEALPix grid of the sphere for the
one, the unstructured cell centres of a subset of it for the other.
"""

import logging
import re
from abc import ABC, abstractmethod
from typing import Any, Dict, Optional, Tuple

import numpy as np
from earthkit.utils.decorators import thread_safe_cached_property

from ..utils.spec_form import eckit_grid_from_spec
from .grib_keys import grib_gridspec_candidates
from .grid_spec import (
    cf_mapping_attributes,
    healpix_grid_spec_from_points,
    lon_axis_wraps,
    lon_axis_wraps_westward,
    proj_projection,
    projection_plane_scale,
    reduced_gg_grid_spec_from_points,
    regular_gg_grid_spec,
    regular_ll_grid_spec,
    regular_ll_grid_spec_from_points,
    regular_xy_grid_spec,
    rotation_projection,
    swiss_projection,
)
from .orca import orca_grid_spec

LOG = logging.getLogger(__name__)

# how far the points of the eckit grid built from a candidate gridspec may sit
# from the dataset's own coordinates before the spec is rejected, in degrees
_GRID_MATCH_ATOL = 1e-3

# the same distance for a geostationary grid, in degrees, where the points the
# projection computes sit only on the disc the perspective point height sees:
# at the limb the degrees per metre diverge, and the few centimetres a fitted
# axis may sit off the file's own by already move a point by 1e-3 degrees. A
# wrong mapping disagrees by far more: a perspective point height off by 1%
# moves the on-disc points by a tenth of a degree
_GEOS_MATCH_ATOL = 5e-3

# the name of a NEMO ORCA grid in a gridspec, e.g. "ORCA025_T" or "eORCA1_U"
_ORCA_NAME = re.compile(r"e?ORCA\d+(_[A-Z])?")

# the eckit regular_ll orders which iterate the grid with its longitude axis
# outermost, keyed by the order which iterates it with the latitude axis
# outermost in the same directions ("i+j+" for an ascending latitude axis,
# the absent default for a descending one)
_ROTATED_ORDER_SWAP = {"i+j+": "j+i+", None: "j-i+"}

# the fill value the netCDF library writes for a float coordinate it never
# filled in. A file which computes its latitudes and longitudes elsewhere, or
# not at all, holds it wherever a point would sit, and unless the file also
# names it under ``_FillValue`` or ``missing_value`` xarray hands it out as a
# coordinate value: 9.97e36 degrees is no latitude, and nothing downstream can
# do with the point it stands in for
_NETCDF_DEFAULT_FILL = 9.969209968386869e36

# how far from that fill, relatively, a value still is it: the fill of a
# coordinate stored in single precision is the same number rounded to float32,
# which is well inside a ten-thousandth of it
_FILL_RTOL = 1e-5


def _is_netcdf_fill(values: Any) -> Any:
    """Boolean mask: whether each value is the netCDF default fill value.

    Parameters
    ----------
    values : Any
        The values, of any numeric type.

    Returns
    -------
    Any
        A boolean array, True wherever a value is the netCDF default fill rather
        than a number the file wrote.
    """
    return np.isclose(np.abs(values), _NETCDF_DEFAULT_FILL, rtol=_FILL_RTOL, atol=0.0)


def _usable_latlons(lat: Any, lon: Any) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The ``(lat, lon)`` points as float64 arrays, and the mask of the unusable ones.

    A point is unusable when either of its values is not a finite number, or is
    the netCDF default fill standing where a point the file never computed would
    sit. The mask covers both values of such a point: a latitude without a
    longitude, or the other way round, places nothing.

    Parameters
    ----------
    lat : Any
        The latitudes, in degrees.
    lon : Any
        The longitudes, in degrees.

    Returns
    -------
    Tuple[np.ndarray, np.ndarray, np.ndarray]
        The latitudes and longitudes as float64 arrays, and the boolean mask of
        the points which are not a pair of coordinates.
    """
    lat = np.asarray(lat, dtype=np.float64)
    lon = np.asarray(lon, dtype=np.float64)

    bad = ~np.isfinite(lat) | ~np.isfinite(lon) | _is_netcdf_fill(lat) | _is_netcdf_fill(lon)

    return lat, lon, bad


def _clean_latlons(lat: Any, lon: Any) -> Tuple[Any, Any]:
    """The ``(lat, lon)`` points, with every point which is no coordinate turned into NaN.

    A projected grid computes no latitude and longitude outside the disc its
    perspective point sees, and a file which stores its points elsewhere holds
    the netCDF default fill in the coordinates it never wrote (see
    :data:`_NETCDF_DEFAULT_FILL`). Both are turned into NaN, the missing value
    every reader of the points, including the caller, already understands:
    an infinity is a number no grid and no interpolation means anything by, and
    a fill value is a number which is not the point it stands for.

    Parameters
    ----------
    lat : Any
        The latitudes, in degrees.
    lon : Any
        The longitudes, in degrees.

    Returns
    -------
    Tuple[Any, Any]
        The two arrays: the very ones handed in when every point of them is
        usable, and copies turned to float64 with the unusable points set to NaN
        otherwise.

    Notes
    -----
    A latitude beyond the poles is no latitude either, but it is one the file
    wrote, and not this function's to silence: only values which are no number,
    or are the fill, become NaN here. The check a grid's fallback makes on the
    points (see :meth:`XarrayGrid._source_grid`) reads those as well.
    """
    lat64, lon64, bad = _usable_latlons(lat, lon)
    if not bool(bad.any()):
        return lat, lon

    return np.where(bad, np.nan, lat64), np.where(bad, np.nan, lon64)


def _is_projected_grid(grid: Any) -> bool:
    """Whether an x/y grid holds the mapping which turns its coordinates into lat/lon.

    Parameters
    ----------
    grid : Any
        The grid to inspect, the ``xy_grid`` of a variable.

    Returns
    -------
    bool
        True for a :class:`ProjectionGrid` with a projection to transform its
        points with: one whose :attr:`~ProjectionGrid.latlons` are the latitudes
        and longitudes of the plane coordinates. False for no grid at all, and
        for a plain x/y grid, whose :attr:`~RawXYGrid.latlons` raise.
    """
    return isinstance(grid, ProjectionGrid) and grid.projection is not None


def _latlons_hold_a_point(lat: Any, lon: Any) -> bool:
    """Whether a pair of point arrays holds at least one usable latitude and longitude.

    Parameters
    ----------
    lat : Any
        The latitudes, in degrees.
    lon : Any
        The longitudes, in degrees.

    Returns
    -------
    bool
        False when every point is missing — no number, the netCDF default fill,
        or a latitude beyond the poles — True when at least one of them is a pair
        of coordinates, and True for no points at all, which says nothing about
        the grid that holds them.

    Notes
    -----
    This is the stricter judge than :func:`_clean_latlons`: a latitude of 120
    degrees is a number the file wrote, which that one leaves alone, and yet it
    is no point a grid should be kept for.
    """
    lat, lon, bad = _usable_latlons(lat, lon)
    if lat.size == 0:
        # nothing to judge: a grid without points says nothing about its data
        return True

    return bool(np.any(~(bad | (np.abs(lat) > 90.0))))


def _first_value(coord: Any) -> Optional[float]:
    """The first value an xarray coordinate holds, read without loading the rest.

    Indexing the one element (see :meth:`xarray.DataArray.isel`) and asking
    only for it lets the coordinate's own backend fetch that value alone: a
    dask-backed one computes nothing but the block the element sits in, and a
    lazily opened file reads nothing but its bytes, where taking the values of
    the whole coordinate would load every point of it.

    Parameters
    ----------
    coord : Any
        The coordinate, as an xarray DataArray.

    Returns
    -------
    float or None
        The value of the coordinate's first point, or None when it holds no
        point at all, or none that reads as a number.
    """
    try:
        if int(coord.size) == 0:
            return None

        return float(coord.isel({str(dim): 0 for dim in coord.dims}).values)
    except Exception:
        return None


def _sample_holds_a_point(lat: Any, lon: Any) -> bool:
    """Whether the first values of a pair of lat/lon coordinates place a point.

    The pair of heads is one point of either layout the coordinates can have:
    the head of each axis is the mesh's first point of a pair of 1D axes, and
    the element zero of both arrays is the first point of a field of them. So
    a usable pair here is a point the grid holds, and the grid's own treatment
    stands without the coordinates having to be read any further.

    Parameters
    ----------
    lat : Any
        The latitude coordinate, as an xarray DataArray.
    lon : Any
        The longitude coordinate, as an xarray DataArray.

    Returns
    -------
    bool
        True when both sampled values are a usable point — a finite number,
        neither the netCDF default fill nor a latitude beyond the poles — and
        False when the sample is no point or cannot be taken at all.

    Notes
    -----
    False here says nothing about the rest of the coordinates: a missing head
    is one point, not a judgement of the grid. Only the full scan (see
    :func:`_latlons_hold_a_point`) answers for a grid whose first value is
    missing while a later one is not.
    """
    lat_value = _first_value(lat)
    lon_value = _first_value(lon)
    if lat_value is None or lon_value is None:
        return False

    if not np.isfinite(lat_value) or not np.isfinite(lon_value):
        return False

    if abs(lat_value) > 90.0:
        return False

    return not bool(_is_netcdf_fill(np.float64([lat_value, lon_value])).any())


def _dimension_names(dims: Any) -> Optional[Tuple[Any, ...]]:
    """The names of a grid's dimension list as a tuple, or None when the grid names no dimension.

    Parameters
    ----------
    dims : Any
        The ``variable_dims`` of a grid: a sequence of dimension names, or None.

    Returns
    -------
    Tuple[Any, ...] or None
        The names as a tuple, so that two grids' dimension lists compare by the
        names they hold in the order they hold them, whatever sequence each of
        them was built with. None for a grid which names no dimensions at all.
    """
    if dims is None:
        return None

    try:
        return tuple(dims)
    except TypeError:
        return None


def _rotated_role(coord: Any) -> Optional[str]:
    """The rotated frame role of a coordinate, ``"lat"`` / ``"lon"``, or None if it has none.

    The axes of a CF rotated grid carry the ``grid_latitude`` /
    ``grid_longitude`` standard names; failing that, an X/Y axis in angular
    units is one.
    """
    standard_name = str(coord.attrs.get("standard_name", "")).lower()
    axis = str(coord.attrs.get("axis", "")).upper()
    units = str(coord.attrs.get("units", "")).lower()

    if standard_name == "grid_latitude" or (axis == "Y" and "degree" in units):
        return "lat"

    if standard_name == "grid_longitude" or (axis == "X" and "degree" in units):
        return "lon"

    return None


def _projected_role(coord: Any) -> Optional[str]:
    """The projection plane role of a coordinate, ``"x"`` / ``"y"``, or None if it has none.

    The axes of a CF projected grid carry the ``projection_x_coordinate`` /
    ``projection_y_coordinate`` standard names, or — for the scanning angles of a
    geostationary view — their ``projection_x/y_angular_coordinate`` forms; failing
    that, an X/Y axis in units that are not angular degrees is one. What those
    units mean for the plane is not this function's business: it is read off them
    by :func:`~.grid_spec.projection_plane_scale` wherever the values are used. A
    coordinate with no units at all is not: the roles are guessed from CF hints only.
    """
    standard_name = str(coord.attrs.get("standard_name", "")).lower()
    axis = str(coord.attrs.get("axis", "")).upper()
    units = str(coord.attrs.get("units", "")).lower()

    if standard_name in ("projection_y_coordinate", "projection_y_angular_coordinate") or (
        axis == "Y" and units and "degree" not in units
    ):
        return "y"

    if standard_name in ("projection_x_coordinate", "projection_x_angular_coordinate") or (
        axis == "X" and units and "degree" not in units
    ):
        return "x"

    return None


def _axis_in_metres(coord: Any, mapping: Any) -> Optional[np.ndarray]:
    """The values of a projection plane axis, in the metres of that plane.

    A CF plane is measured in metres, but files spell their axes in kilometres or
    in the scanning angles of a geostationary instrument:
    :func:`~.grid_spec.projection_plane_scale` names the factor which turns the
    values into the plane's metres. ``None``, which no grid can be built on, when
    the values are angles and the mapping holds no perspective point height to
    turn them into lengths with.
    """
    scale = projection_plane_scale(coord.attrs, mapping)
    if scale is None:
        return None

    values = coord.values
    return values if scale == 1.0 else values * scale


def _frame_axes(lat: Any, role_of: Any) -> Optional[Dict[str, Any]]:
    """Get the two 1D frame axes a 2D lat/lon coordinate is defined on, by role.

    A CF grid whose coordinates are given as a 2D field of true latitudes and
    longitudes is defined on a frame of its own, be it a rotated one or the
    plane of a projection: the frame is carried by the two 1D dimension
    coordinates of that field.

    Parameters
    ----------
    lat : Any
        The 2D latitude of the grid, as its xarray DataArray.
    role_of : Any
        Callable mapping a dimension coordinate to its role in the frame, or
        to ``None`` when it does not describe one.

    Returns
    -------
    Dict[str, Any] or None
        The frame axes as ``{role: coord}``, or ``None`` if the field is not
        2D over exactly two recognised, 1D dimension coordinates.
    """
    if lat.ndim != 2:
        return None

    axes: Dict[str, Any] = {}
    for dim in lat.dims:
        coord = lat[dim] if dim in lat.coords else None
        if coord is None or coord.ndim != 1:
            return None

        name = role_of(coord)
        if name is None or name in axes:
            return None
        axes[name] = coord

    if len(axes) != 2:
        return None

    return axes


def _grid_spec_matches(
    spec: Any,
    shape: Any,
    lats: Any,
    lons: Any,
    *,
    allow_missing: bool = False,
    atol: float = _GRID_MATCH_ATOL,
    require_finite_points: bool = False,
) -> bool:
    """Whether the eckit-geo grid of ``spec`` reproduces the points of a grid.

    Parameters
    ----------
    spec : Any
        The candidate gridspec.
    shape : Any
        The expected ``(y, x)``, i.e. ``(latitude, longitude)``, shape of the
        grid built from it.
    lats : Any
        The flat latitudes to match, in the grid's own point order.
    lons : Any
        The flat longitudes to match, in the grid's own point order.
    allow_missing : bool, optional
        Whether the data's coordinates may hold missing (non-finite) points,
        which then stand aside instead of vetoing the spec. Defaults to False.
    atol : float, optional
        How far a point taking part in the comparison may sit from the data's,
        in degrees. Defaults to :data:`_GRID_MATCH_ATOL`.
    require_finite_points : bool, optional
        Whether every point of the eckit grid, not only those the data holds,
        must carry a finite coordinate. Defaults to False; see the notes for
        why a claimed spec may have to answer to it.

    Returns
    -------
    bool
        True if the spec builds a grid of ``shape`` whose points sit within
        ``atol`` degrees of ``lats``/``lons`` (longitudes compared modulo 360),
        False if it does not or cannot be built. With ``allow_missing`` False a
        non-finite coordinate on either side makes the check fail; with it True
        the comparison runs over the points whose data coordinates are finite,
        which must be at least half of all the points, and the eckit grid must
        hold a finite coordinate at each of them.

    Notes
    -----
    With ``allow_missing`` False every coordinate takes part in the
    comparison: a spec is only returned when each point of the eckit grid is
    within the tolerance of the data's, which a NaN cannot satisfy. A dataset
    whose coordinates carry a NaN, even at a single point, therefore keeps
    falling back to the unstructured treatment, as it did before any gridspec
    was inferred from it; the check cannot tell a coordinate that is missing
    from one that disagrees with the spec, and a masked-out point must not
    vouch for the whole grid.

    With ``allow_missing`` True the missing points of the data are taken at
    their word: the check compares the points the data does hold, and demands
    a majority of all the points vouch for the grid. That is what a
    geostationary instrument needs — its full-disc scan is a square, and the
    corners of the square reach past the limb, where the projection computes
    no point at all and both the file and the eckit grid say so with a NaN.
    Those points cannot be asked to agree with anything; the points on the
    disc can, and there the degrees per metre diverge towards the limb, which
    is what ``atol`` (see :data:`_GEOS_MATCH_ATOL`) lets the fitted axes keep
    within.

    ``require_finite_points`` is the abort guard for those same off-disc
    points: a spec whose eckit grid computes no coordinate somewhere is not
    the spec of a grid eckit can talk about. Reading its ``spec`` — or its
    ``uid``, its ``spec_str`` or its ``bounding_box``, all of which eckit 2.5.1
    answers from the grid's area — takes the interpreter down with an
    uncatchable assertion in ``BoundingBox::extend`` (the minimum longitude of
    NaN points is no earlier than its maximum), and the regrid handler reads
    the ``spec`` of every projected grid it scatters. A caller which hands a
    claimed spec to code that may echo it therefore only wants specs whose
    every point is finite; eckit says no coordinate at all for an off-disc
    point of a geostationary grid, and such a spec is refused here so that the
    grid keeps its unstructured treatment, whose echo eckit does answer.
    """
    try:
        grid = eckit_grid_from_spec(spec)
        ek_lats, ek_lons = grid.to_latlons()
    except Exception:
        return False

    if tuple(grid.shape) != tuple(shape):
        return False

    ek_lats = np.asarray(ek_lats, dtype=np.float64).reshape(-1)
    ek_lons = np.asarray(ek_lons, dtype=np.float64).reshape(-1)
    lats = np.asarray(lats, dtype=np.float64).reshape(-1)
    lons = np.asarray(lons, dtype=np.float64).reshape(-1)

    if ek_lats.size != lats.size or ek_lons.size != lons.size:
        return False

    if not allow_missing:
        if not (np.isfinite(ek_lats).all() and np.isfinite(ek_lons).all()):
            return False

        if not (np.isfinite(lats).all() and np.isfinite(lons).all()):
            return False

        if not bool(np.all(np.abs(ek_lats - lats) <= atol)):
            return False

        dlon = np.abs((ek_lons - lons + 180.0) % 360.0 - 180.0)
        return bool(np.all(dlon <= atol))

    mask = np.isfinite(lats) & np.isfinite(lons)

    # a minority of points where the data has coordinates must not vouch for
    # the whole grid
    if int(mask.sum()) * 2 < mask.size or not bool(mask.any()):
        return False

    if not (np.isfinite(ek_lats[mask]).all() and np.isfinite(ek_lons[mask]).all()):
        return False

    if require_finite_points and not (np.isfinite(ek_lats).all() and np.isfinite(ek_lons).all()):
        # a spec whose own grid cannot place every point cannot be echoed back
        # by eckit without an abort (see the notes above): refuse it here
        return False

    if not bool(np.all(np.abs(ek_lats[mask] - lats[mask]) <= atol)):
        return False

    dlon = np.abs((ek_lons[mask] - lons[mask] + 180.0) % 360.0 - 180.0)
    return bool(np.all(dlon <= atol))


def _grid_spec_shape(spec: Any) -> Optional[Tuple[int, ...]]:
    """The shape of the eckit grid built from ``spec``, or ``None``.

    ``None`` when ``spec`` builds no grid at all. Only the shape of the grid is
    taken, not its points: counting the points of a detected spec is how a spec
    whose grid does not hold as many points as the data is caught (see
    :attr:`MeshedGrid.grid_spec`), and building the points of a global grid for
    that would be the expensive half of the check for nothing.
    """
    try:
        return tuple(int(n) for n in eckit_grid_from_spec(spec).shape)
    except Exception:
        return None


def _grid_spec_point_count(spec: Any) -> Optional[int]:
    """How many points the eckit grid built from ``spec`` holds, or ``None`` if it builds none."""
    shape = _grid_spec_shape(spec)
    if shape is None:
        return None
    return int(np.prod(shape))


def _grid_spec_type(spec: Any) -> Optional[str]:
    """The eckit-geo grid type of ``spec``, as ``Grid(spec).type`` names it, or ``None``.

    Parameters
    ----------
    spec : Any
        A gridspec, or ``None``.

    Returns
    -------
    Optional[str]
        The ``"type"`` of the spec when it has one, ``"ORCA"`` for the spec of a
        NEMO ORCA grid (``{"grid": "ORCA025_T"}``) and else the type of the
        eckit-geo grid built from it. ``None`` when ``spec`` is ``None`` or no
        name can be had for it; the failure is logged at debug level, and
        nothing is ever raised.

    Notes
    -----
    The type of an ORCA spec is read off its name: eckit-geo downloads the points
    of an ORCA grid the first time it is asked for them, and building the grid
    for the name of its type is not worth that.
    """
    if spec is None:
        return None

    try:
        name = spec.get("type")
        if isinstance(name, str) and name:
            return name

        name = spec.get("grid")
        if isinstance(name, str) and _ORCA_NAME.fullmatch(name):
            return "ORCA"

        name = eckit_grid_from_spec(spec).type
        return str(name) if name else None
    except Exception as e:
        LOG.debug("no grid type for gridspec %s: %s", spec, e)
        return None


def _westward_repeated_column(lat_values: Any, lon_values: Any) -> bool:
    """Whether a failed westward-scan mesh is usable as points without its last column.

    A longitude axis scanned east to west which closes its circle on its own first
    meridian (see :func:`~.grid_spec.lon_axis_wraps_westward`) repeats that column
    once, and dropping it leaves every longitude distinct: an unstructured grid of
    the mesh one column short numbers its points in the order the regrid handler
    flattens the values (see :meth:`MeshedGrid.latlons`), and cuts the same column
    out of those values. The mesh has to be a regular grid without that column for
    this to be worth doing: a stray repeated column on an irregular axis keeps its
    unstructured treatment with every point of the data, as it always had.

    The regularity of the remaining columns is asked of the axis scanned east:
    eckit counts a westward-scan spec by wrapping the circle the long way, its
    normalisation of an ``i-`` longitude range extending the area past the
    meridian it closes on (the 180..-170 scan of a trimmed global axis echoes as
    180..540) and the count comes out a column or two over the mesh one. The
    lattice itself does not care which way the data walks it — the axis is
    regular, and eckit counts it, the same scanned east as scanned west — and
    the unstructured points are the mesh as held, in the order of the data, not
    a grid built from this spec; the check only sizes it.
    """
    if not lon_axis_wraps_westward(lon_values):
        return False

    # drop the repeated column and scan the rest east: strictly descending
    # within the cut (see lon_axis_wraps_westward), its reverse is strictly
    # ascending, so no meridian jumps 360 degrees inside it
    spec = regular_ll_grid_spec(lat_values, lon_values[-2::-1])
    if spec is None:
        return False

    return _grid_spec_shape(spec) == (len(lat_values), len(lon_values) - 1)


class XarrayGrid:
    """Top-level grid combining an optional lat/lon grid and/or x/y grid.

    Wraps the :class:`LatLonGrid` and/or :class:`XYGrid` derived for a
    variable, preferring the lat/lon grid where both are available. The one
    exception is a lat/lon grid whose coordinates hold no point at all, which
    says nothing about where the data sits: a projected x/y grid of the same
    variable is believed and its points are computed from the plane coordinates
    instead (see :attr:`_source_grid`).
    """

    def __init__(self, latlon_grid=None, xy_grid=None) -> None:
        """Initialise the wrapper.

        Parameters
        ----------
        latlon_grid : LatLonGrid, optional
            The variable's lat/lon grid, if available.
        xy_grid : XYGrid, optional
            The variable's x/y grid, if available.
        """
        self.latlon_grid = latlon_grid
        self.xy_grid = xy_grid

    @thread_safe_cached_property
    def _source_grid(self):
        """LatLonGrid or XYGrid: The grid the points of this one come from.

        The lat/lon grid whenever there is one, and with it the grid type, the
        gridspec and the repeated column of the data, and its dimension names
        wherever the two grids do not agree on them (see :attr:`variable_dims`):
        they are one grid's answers about one set of points, and an answer taken
        from another grid would not be about the same points.

        A lat/lon grid whose coordinates hold no usable point — every one of them
        missing, no number or the netCDF default fill the file leaves where it
        never computed a coordinate (see :data:`_NETCDF_DEFAULT_FILL`), or a
        latitude beyond the poles — says nothing about where the data sits. The
        points of such a file are then the ones computed from its x/y
        coordinates and the grid mapping describing the plane they lie in, when
        the variable has such a grid, and every property above follows those
        points. A lat/lon grid which cannot be asked for its points at all keeps
        its usual treatment: a fallback which cannot check the data it replaces
        is not a fallback.

        Whether the coordinates hold a point is first judged from their two
        heads, one element read of each (see :func:`_sample_holds_a_point`): a
        usable pair there is a point the grid holds, and the whole coordinate
        fields need not be loaded to settle what the points of this grid are —
        which matters for the questions a grid answers without a single point of
        its data, such as :attr:`grid_type`, and which :attr:`variable_dims` now
        avoids altogether whenever the two grids name the same dimensions. Only a
        sample which is no point leaves the question open, and the full scan
        judges it: one missing value at the head of a field says nothing about
        the rest of it.
        """
        if self.latlon_grid is None:
            return self.xy_grid

        if not _is_projected_grid(self.xy_grid):
            return self.latlon_grid

        try:
            if _sample_holds_a_point(self.latlon_grid.lat.variable, self.latlon_grid.lon.variable):
                return self.latlon_grid

            lat, lon = self.latlon_grid.latlons
            holds_a_point = _latlons_hold_a_point(lat, lon)
        except Exception:  # a grid which cannot tell keeps its own treatment
            return self.latlon_grid

        if holds_a_point:
            return self.latlon_grid

        LOG.debug(
            "XarrayGrid: the lat/lon coordinates of %s and %s hold no point: taking the points "
            "computed from the x/y coordinates and their grid mapping",
            getattr(self.latlon_grid.lat, "name", None),
            getattr(self.latlon_grid.lon, "name", None),
        )
        return self.xy_grid

    @property
    def latlons(self):
        """Tuple[Any, Any]: The flat ``(lat, lon)`` point arrays.

        From :attr:`_source_grid`: :attr:`latlon_grid` if its coordinates hold
        a point, otherwise the lat/lon computed by :attr:`xy_grid`.
        """
        return self._source_grid.latlons

    @property
    def xys(self):
        """Tuple[Any, Any]: The flat ``(x, y)`` point arrays, from :attr:`xy_grid`.

        Raises
        ------
        NotImplementedError
            If no ``xy_grid`` is available.
        """
        if self.xy_grid is not None:
            return self.xy_grid.xys
        else:
            raise NotImplementedError("XarrayGrid: xy grid not available")

    # Properly implement it for all grid types
    @thread_safe_cached_property
    def bbox(self):
        """Tuple[float, float, float, float]: The ``(north, south, east, west)`` bounding box.

        Only the points the grid actually has take part in it: a missing
        latitude or longitude (a NaN, left where a projected grid computed no
        point or a file held its fill value, see :func:`_clean_latlons`) bounds
        nothing. A grid whose points are all missing bounds nothing either, and
        answers with a box of NaNs.
        """
        lat, lon = self.latlons
        lat = np.asarray(lat).flatten()
        lon = np.asarray(lon).flatten()

        keep = np.isfinite(lat) & np.isfinite(lon)
        if not bool(keep.any()):
            return (float("nan"), float("nan"), float("nan"), float("nan"))

        lat = lat[keep]
        lon = lon[keep]

        north = np.amax(lat)
        west = np.amin(lon)
        south = np.amin(lat)
        east = np.amax(lon)

        return (north, south, east, west)

    @property
    def grid_type(self) -> str:
        """Str or None: The eckit-geo grid type, from :attr:`_source_grid`."""
        grid = self._source_grid
        if grid is not None:
            return grid.grid_type
        else:
            return None

    @property
    def distinct_latlons(self) -> Optional[Tuple[Any, Any]]:
        """Tuple[Any, Any] or None: The 1D ``(lat, lon)`` axes of :attr:`_source_grid`.

        The two coordinate arrays the points of this grid are the mesh of, when
        they are one such mesh (see :attr:`MeshedGrid.distinct_latlons`); None
        when there is no source grid, or when its points come from anything else.
        """
        grid = self._source_grid
        if grid is not None:
            return grid.distinct_latlons
        else:
            return None

    @property
    def variable_dims(self):
        """Tuple[str, ...] or None: The variable's grid dimension names.

        The names, in the order of the data, whenever the lat/lon grid and the
        x/y grid of the variable name the same ones. Both are derived from one
        variable's dimensions (see :meth:`~.guesser.CoordinateGuesser._check_dims`),
        so they agree on them for every grid whose two sets of coordinates index
        the data alike, and then the dimensions the points sit on are the same
        whichever of the grids the points come from: the source is not asked, and
        the coordinates are not read to settle which source it is. A reader names
        the dimensions of its fields long before it asks for a single point of
        them, and for a dataset whose coordinates are computed on demand that
        judgement is the difference between a header and a full read of them.

        Otherwise from :attr:`_source_grid`: the dimensions the points the grid
        uses are indexed by — the only answer left when the two grids index the
        data differently, or when the variable has one grid or none at all.
        """
        if self.latlon_grid is not None and self.xy_grid is not None:
            dims = _dimension_names(self.latlon_grid.variable_dims)
            if dims is not None and dims == _dimension_names(self.xy_grid.variable_dims):
                return self.latlon_grid.variable_dims

        grid = self._source_grid
        if grid is not None:
            return grid.variable_dims
        else:
            return None

    @property
    def grid_spec(self):
        """Get the grid specification from :attr:`_source_grid`."""
        grid = self._source_grid
        if grid is not None:
            return grid.grid_spec
        else:
            return None

    @property
    def repeated_lon_dim(self) -> Optional[str]:
        """Optional[str]: The longitude dimension whose last index repeats its first, or None.

        From :attr:`_source_grid`: a regular lat/lon grid which holds both edges
        of the globe leaves the repeated column out of its points, whether the
        eckit grid detected from it counts the edge as the first meridian again
        or the mesh is kept as unstructured points after a westward scan
        (see :attr:`MeshedGrid.repeated_lon_dim`), and the values have to leave
        it out the same way to number the grid's points. ``None``, as for every
        other grid, when the grid counts every column of the data.
        """
        grid = self._source_grid
        if grid is not None:
            return grid.repeated_lon_dim
        return None

    @property
    def point_order(self):
        """None: a grid read off a variable's own coordinates holds its points in the data's order.

        Every grid class carries the property so that a caller can ask any
        grid how its points stand against the order of the data; only the
        grid of a CF reduced Gaussian sub-area, whose points an eckit grid
        builds in an order of its own, has a permutation to answer with (see
        :attr:`ReducedGaussianGrid.point_order`).
        """
        return None


class Grid(ABC):
    """Abstract base class for grid structures."""

    def __init__(self) -> None:
        pass

    @property
    @abstractmethod
    def latlons(self) -> Tuple[Any, Any]:
        """Get the grid points."""
        pass

    @property
    @abstractmethod
    def xys(self) -> Tuple[Any, Any]:
        """Get the grid points."""
        pass

    @property
    @abstractmethod
    def grid_type(self) -> str:
        """str: Get the eckit-geo grid type."""
        pass

    @property
    def distinct_latlons(self) -> Optional[Tuple[Any, Any]]:
        """None: the points of this grid are not the mesh of two 1D axes.

        Only a grid whose coordinates *are* a latitude and a longitude axis, each
        indexing one direction of the data, has a pair of axes to hand back (see
        :attr:`MeshedGrid.distinct_latlons`). Every other grid — a scatter of
        points, a projection plane, a reduced Gaussian — would have to invent
        axes out of its points, and an invented axis is not a coordinate of the
        data.
        """
        return None

    @property
    def grid_spec(self):
        """Get the grid specification."""
        return None

    @property
    def repeated_lon_dim(self) -> Optional[str]:
        """None: the grid counts every column of its coordinates, and so every value of the data."""
        return None


class LatLonGrid(Grid):
    """Grid class for latitude and longitude coordinates."""

    def __init__(self, lat: Any, lon: Any, variable_dims: Any) -> None:
        """Initialize the LatLonGrid class.

        Parameters
        ----------
        lat : Any
            The latitudes.
        lon : Any
            The longitudes.
        variable_dims : Any
            The variable dimensions.
        """
        super().__init__()
        self.lat = lat
        self.lon = lon
        self.variable_dims = variable_dims

    @property
    def xys(self) -> Tuple[Any, Any]:
        """Get the x and y points for the lat-lon grid."""
        raise NotImplementedError("LatLonGrid: xy grid not available")


class XYGrid(Grid):
    """Grid class for x and y coordinates."""

    def __init__(self, x: Any, y: Any) -> None:
        """Initialize the XYGrid class.

        Parameters
        ----------
        x : Any
            The x-coordinates.
        y : Any
            The y-coordinates.
        """
        self.x = x
        self.y = y

    @property
    def grid_type(self):
        """None: X/Y grids have no known eckit-geo grid type."""
        return None


class MeshedGrid(LatLonGrid):
    """Grid class for meshed latitude and longitude coordinates."""

    @thread_safe_cached_property
    def latlons(self) -> Tuple[Any, Any]:
        """Get the grid points for the meshed grid.

        The mesh of the two axes, numbered with the latitude outermost and the
        longitude fastest: the order the regrid handler flattens the values in,
        whichever way round the variable holds its dimensions. That order is
        what the loader's :func:`~.loader.adjust_variable_dim_order` decides —
        it names ``(lat, lon)`` as the grid dimensions of any meshed lat/lon
        data, and a wrapped grid's :attr:`_detection` checks its spec's points
        against the same flattening — so numbering the mesh the other way about
        would put every value on another point than its own.

        One case trims the mesh: a grid which keeps its unstructured treatment
        while its longitude axis is a westward scan ending on the meridian it
        started from holds its points without that repeated last column, the way
        :attr:`repeated_lon_dim` has the values leave it out (see
        :attr:`_detection`).

        A point whose axis value the file never wrote — no number, or the netCDF
        default fill it leaves in its place — is answered with NaN (see
        :func:`_clean_latlons`).

        Raises
        ------
        NotImplementedError
            If ``variable_dims`` is not ``(lon_name, lat_name)`` or
            ``(lat_name, lon_name)``.
        """
        lat_values = self.lat.variable.values
        lon_values = self.lon.variable.values

        if self.grid_spec is None and _westward_repeated_column(lat_values, lon_values):
            lon_values = lon_values[:-1]

        lat_name = str(self.lat.variable.name)
        lon_name = str(self.lon.variable.name)
        if tuple(self.variable_dims) not in [(lon_name, lat_name), (lat_name, lon_name)]:
            raise NotImplementedError(f"MeshedGrid.grid_points: unrecognised variable_dims {self.variable_dims}")

        lon, lat = np.meshgrid(lon_values, lat_values)

        return _clean_latlons(lat.flatten(), lon.flatten())

    @thread_safe_cached_property
    def grid_type(self) -> Optional[str]:
        """Optional[str]: The eckit-geo type of the detected gridspec, else ``None``.

        The name eckit-geo gives the grid built from :attr:`grid_spec` (see
        :func:`_grid_spec_type`; ``"regular_ll"`` for a regular lat/lon grid and
        ``"regular_gg"`` for a whole regular Gaussian grid ``F<N>``), the way every
        other grid of this module names itself after the eckit-geo grid it is. A mesh
        whose two axes fit neither is no eckit-geo grid at all, and answers with
        ``None``, as :attr:`grid_spec` and the grid built from it do. It is not
        called ``"unstructured"`` either: that one is a one-dimensional list of
        points, and would hide the two-dimensional shape of the mesh the axes still
        hold.
        """
        return _grid_spec_type(self.grid_spec)

    @thread_safe_cached_property
    def distinct_latlons(self) -> Tuple[Any, Any]:
        """The 1D ``(lat, lon)`` axes the mesh of :attr:`latlons` is the product of.

        The points are the mesh of the two axes, with the latitude outermost and
        the longitude fastest, so the axes are a row head and a column head of
        them: one latitude for every row of the mesh, one longitude for every
        column of it, in the order :attr:`latlons` numbers them. Whatever that
        function leaves out of the points — a last column repeating the first
        meridian of a westward scan (see :attr:`repeated_lon_dim`) — is out of the
        axes here as well, so that the two arrays always multiply out to exactly
        the points of the grid, in its order.

        The values are the points, not the raw coordinates: a point the file never
        wrote stays NaN, the way :attr:`latlons` answers it (see
        :func:`_clean_latlons`).
        """
        lat, lon = self.latlons
        lat = np.asarray(lat)
        lon = np.asarray(lon)

        # whichever way the variable indexes them, the points are one row of the
        # same length for every latitude; an axis with no point in it leaves an
        # empty mesh, with nothing to tell its rows from its columns
        nlon = lat.size // len(self.lat.variable.values) if lat.size else 0
        if not nlon:
            return lat[:0], lon[:0]

        return lat[::nlon], lon[:nlon]

    @thread_safe_cached_property
    def _detection(self) -> Tuple[Optional[dict], Optional[str]]:
        """The gridspec of the axes, and the dimension whose last column repeats the first.

        One pass of :meth:`grid_spec` and :attr:`repeated_lon_dim`: the spec
        fitted to the two axes (see :func:`~.grid_spec.regular_ll_grid_spec`)
        with its point count checked against the coordinates, or ``(None, None)``
        when no regular grid fits them or the eckit grid built from the spec
        holds a different number of points than the mesh of the axes does. A mesh
        which is a whole regular Gaussian grid (see :meth:`_regular_gg_spec`) is
        given that grid's spec instead, also where a regular lat/lon grid fits it
        too: it is tried before the regular lat/lon grid, and wins when it matches. The
        only difference the check allows is the one detection itself makes: a
        longitude axis which closes the circle by repeating its first meridian
        is read with that column as the eastern edge, and eckit counts the edge
        as the first meridian again, leaving the grid one longitude short of the
        axis (see :func:`~.grid_spec.lon_axis_wraps`). The second item then names
        the dimension holding that repeated column, so that the values are cut
        the same way the grid is, and is ``None`` whenever the spec counts every
        point of the data.

        A count is not an order: a wrapped grid has its points checked against
        the mesh as well, the repeated column left out of the data the way the
        eckit grid leaves the edge out of its own. A spec which numbers the
        points in another order than the data holds them — one fitted to a
        descending wrapped axis, say, which repeats its easternmost meridian as
        its head rather than closing eastward on its tail — would put every
        value on a meridian which is not its own; such a spec is rejected here
        (and a descending axis is no wrap candidate in the first place, see
        :func:`~.grid_spec._wrapped_lon_edge`). The grid then keeps its
        unstructured treatment; and when the rejected mesh was a westward scan
        closing its circle on its own first meridian, the second item names its
        longitude dimension all the same, with no spec: the repeated column is
        one the data can do without at the points as well as the values (see
        :func:`_westward_repeated_column`), so the unstructured grid is the mesh
        without it rather than a grid with a meridian it holds twice.
        """
        lat_values = self.lat.variable.values
        lon_values = self.lon.variable.values

        # a mesh whose detection fails as a grid is still usable as points one
        # column short when its westward scan repeats its first meridian last;
        # latlons() cuts that column and the regrid handler cuts it from the
        # values, the same way both do for a detected wrapped grid
        lon_dim = str(self.lon.variable.dims[0])
        westward = _westward_repeated_column(lat_values, lon_values)

        # a whole regular Gaussian grid, ``F<N>``, is a regular lat/lon grid as well when
        # it is small (any two latitudes are a regular axis, and a float32 axis is regular
        # to a tolerance), but it is the Gaussian grid the data is on: it is tried first
        # when it fits. Its own checks reject every other mesh on the lengths of the axes
        # and on their symmetry before eckit is asked for anything
        gaussian = self._regular_gg_spec(lat_values, lon_values)
        if gaussian is not None:
            return gaussian, None

        # the unstructured treatment is the last resort
        def fallback():
            return None, (lon_dim if westward else None)

        spec = regular_ll_grid_spec(lat_values, lon_values)
        if spec is None:
            return fallback()

        wraps = lon_axis_wraps(lon_values)
        shape = _grid_spec_shape(spec)
        expected = (len(lat_values), len(lon_values) - 1 if wraps else len(lon_values))
        if shape != expected:
            LOG.debug(
                "MeshedGrid: gridspec %s builds a %s grid, the coordinates mesh out to %s points: "
                "not a gridspec for this data",
                spec,
                shape,
                (len(lat_values), len(lon_values)),
            )
            return fallback()

        if wraps and not _grid_spec_matches(
            spec,
            expected,
            np.repeat(lat_values, len(lon_values) - 1),
            np.tile(lon_values[:-1], len(lat_values)),
        ):
            # the points of the eckit grid, in the order it iterates them, must be the
            # mesh of the axes with its repeated column dropped, in the row-major order
            # of the data: the shape above says the two hold the same number of points,
            # this says they are the same points in the same places
            LOG.debug(
                "MeshedGrid: gridspec %s builds a %s grid whose points are not the coordinates "
                "without their repeated column, in the order of the data: not a gridspec for this data",
                spec,
                shape,
            )
            return fallback()

        return spec, (lon_dim if wraps else None)

    @staticmethod
    def _regular_gg_spec(lat_values: Any, lon_values: Any) -> Optional[dict]:
        """The ``F<N>`` gridspec of axes which are a whole regular Gaussian grid, or ``None``.

        The spec fitted by :func:`~.grid_spec.regular_gg_grid_spec` is only returned
        when the points of the eckit grid built from it are the mesh of the axes, in
        the row-major order of the data (the same check a wrapped regular grid
        gets), so that the values are numbered the way the grid numbers its points.
        """
        spec = regular_gg_grid_spec(lat_values, lon_values)
        if spec is None:
            return None

        shape = (len(lat_values), len(lon_values))
        if not _grid_spec_matches(
            spec,
            shape,
            np.repeat(lat_values, len(lon_values)),
            np.tile(lon_values, len(lat_values)),
        ):
            LOG.debug(
                "MeshedGrid: gridspec %s builds a grid whose points are not the coordinates, "
                "in the order of the data: not a gridspec for this data",
                spec,
            )
            return None

        return spec

    @property
    def grid_spec(self):
        """Dict or None: The gridspec for a regular lat/lon or regular Gaussian grid, or ``None``.

        A mesh which is the whole regular Gaussian grid ``F<N>`` (its latitudes north
        to south or south to north, its longitudes from 0 or from -180 degrees) gets
        ``{"grid": "F<N>"}`` with the ``"order"`` and ``"area"`` its scan needs (see
        :func:`~.grid_spec.regular_gg_grid_spec`), once the points of the eckit grid
        are those of the mesh, in the order of the data. It does so even where a
        regular lat/lon grid fits the same points as well (the coarsest Gaussian
        grids, or a single-precision axis).

        ``None`` also when the eckit grid built from the fitted spec does not
        hold as many points as the data does, the coordinates taken one column
        short when the longitude axis repeats its first meridian as its last one,
        or — in that wrapped case — when the points of the eckit grid are not the
        points of the trimmed mesh in the order of the data (see
        :attr:`_detection`); the grid then keeps its unstructured treatment, held
        one column short as well when a westward scan closed on the meridian it
        started from (see :attr:`repeated_lon_dim`).
        """
        return self._detection[0]

    @property
    def repeated_lon_dim(self) -> Optional[str]:
        """Optional[str]: The longitude dimension whose last column repeats the first, or None.

        Named when the longitude axis holds both edges of the globe and the
        grid leaves the repeated column out of its points: a detected spec
        reads that column as the eastern edge and eckit counts it as the first
        meridian again, and a westward scan closing on its own first meridian,
        which no spec fits, is held as unstructured points without it (see
        :attr:`_detection`). The values must drop the column either way to
        number the points of the grid.
        """
        return self._detection[1]


class UnstructuredGrid(LatLonGrid):
    """Grid class for unstructured latitude and longitude coordinates."""

    def __init__(self, lat: Any, lon: Any, variable_dims: Any, grid_mapping: Any = None, attrs: Any = None) -> None:
        """Initialize the UnstructuredGrid class.

        Parameters
        ----------
        lat : Any
            The latitudes.
        lon : Any
            The longitudes.
        variable_dims : Any
            The variable dimensions.
        grid_mapping : Any, optional
            The CF grid mapping attributes of the variable, if it carries a
            ``grid_mapping`` reference (see :class:`~.guesser.CoordinateGuesser`).
        attrs : Any, optional
            The attributes of the variable itself, which a variable decoded from
            GRIB fills with the ``GRIB_*`` keys of its message (see
            :mod:`~.grib_keys`). Only the keys of a variable without a
            :attr:`grid_mapping` are read: a grid mapping describes the grid, the
            keys of the message it came from only repeat it.
        """
        super().__init__(lat, lon, variable_dims)
        assert len(lat) == len(lon), (len(lat), len(lon))
        self.variable_dims = variable_dims
        self.grid_dims = lat.variable.dims
        assert lon.variable.dims == self.grid_dims, (lon.variable.dims, self.grid_dims)
        assert set(self.variable_dims) == set(self.grid_dims), (self.variable_dims, self.grid_dims)
        self.grid_mapping = grid_mapping
        self.attrs = attrs if attrs is not None else {}
        """Any: The attributes of the variable the grid was derived for."""

    @thread_safe_cached_property
    def latlons(self) -> Tuple[Any, Any]:
        """Get the grid points for the unstructured grid.

        A point whose latitude or longitude the file never wrote — no number, or
        the netCDF default fill it leaves in its place — is answered with NaN
        (see :func:`_clean_latlons`).
        """
        assert 1 <= len(self.variable_dims) <= 2

        lat = self.lat.variable.values
        lon = self.lon.variable.values

        if len(self.variable_dims) > 1 and self.variable_dims != self.grid_dims:
            LOG.warning(
                "UnstructuredGrid: variable indexing %s does not match grid indexing %s",
                self.variable_dims,
                self.grid_dims,
            )
            lat = lat.transpose()
            lon = lon.transpose()

        return _clean_latlons(lat.flatten(), lon.flatten())

    @thread_safe_cached_property
    def grid_type(self) -> Optional[str]:
        """Optional[str]: The eckit-geo type of the detected gridspec, else by the grid's shape.

        With a :attr:`grid_spec` the name eckit-geo gives the grid built from it
        (see :func:`_grid_spec_type`), e.g. ``"regular_xy"``, ``"regular_ll"``,
        ``"HEALPix"`` or ``"ORCA"``, whether the points are two-dimensional or a
        list. Without one, ``None`` for points held in two dimensions, which no
        eckit-geo grid describes (its ``"unstructured"`` grid is a
        one-dimensional list of points and would hide the two-dimensional shape),
        and ``"unstructured"`` for a one-dimensional list of points.
        """
        name = _grid_spec_type(self.grid_spec)
        if name is not None:
            return name
        return "unstructured" if len(self.grid_dims) == 1 else None

    @thread_safe_cached_property
    def grid_spec(self):
        """Dict or None: The gridspec if the points form a known grid, else ``None``.

        Tries, in order, a regular lat/lon grid, a HEALPix grid, a reduced
        Gaussian grid, a CF rotated latitude/longitude grid, a CF projected
        (regular x/y) grid, the projected grid the GRIB keys of the variable
        describe and a known NEMO ORCA grid. The regular lat/lon spec is only
        kept when the eckit grid built from it holds as many points as the
        data: a longitude axis which holds both edges of the globe repeats its
        first meridian under a second name (-180 and 180 are distinct values,
        if not distinct points), the points are no longer a grid's and the grid
        keeps its unstructured treatment; the meshed grid of such an axis is
        read by column, where the repeat is one the eckit grid can leave out
        (see :attr:`MeshedGrid.grid_spec`).
        """
        lat, lon = self.latlons

        spec = regular_ll_grid_spec_from_points(lat, lon)
        if spec is not None:
            n_points = _grid_spec_point_count(spec)
            if n_points != lat.size:
                LOG.debug(
                    "UnstructuredGrid: gridspec %s builds a grid of %s points, the data holds %s: "
                    "not a gridspec for this data",
                    spec,
                    n_points,
                    lat.size,
                )
                spec = None

        return (
            spec
            or healpix_grid_spec_from_points(lat, lon)
            or reduced_gg_grid_spec_from_points(lat, lon)
            or self._rotated_ll_grid_spec()
            or self._projected_xy_grid_spec()
            or self._grib_keys_grid_spec()
            or self._orca_grid_spec()
        )

    def _rotated_frame_axes(self) -> Optional[Dict[str, Any]]:
        """Get the 1D rotated frame axes of the grid, by role.

        The 2D ``lat``/``lon`` coordinates of a CF rotated grid are defined
        on two 1D dimension coordinates carrying the rotated frame (see
        :func:`_rotated_role`).

        Returns
        -------
        Dict[str, Any] or None
            The frame axes as ``{"lat": rlat, "lon": rlon}`` xarray
            DataArrays, or ``None`` if the two axes are not found.
        """
        return _frame_axes(self.lat.variable, _rotated_role)

    def _projected_frame_axes(self) -> Optional[Dict[str, Any]]:
        """Get the 1D axes of the projection plane the grid sits in, by role.

        The 2D ``lat``/``lon`` coordinates of a CF projected grid are defined
        on two 1D dimension coordinates carrying the plane's x and y axes, in
        the units of that plane, typically metres (see :func:`_projected_role`).

        Returns
        -------
        Dict[str, Any] or None
            The frame axes as ``{"x": x, "y": y}`` xarray DataArrays, or
            ``None`` if the two axes are not found.
        """
        return _frame_axes(self.lat.variable, _projected_role)

    def _rotated_ll_grid_spec(self) -> Optional[dict]:
        """Build the gridspec of a CF rotated latitude/longitude grid, or ``None``.

        The variable's grid mapping must describe a rotated latitude/longitude
        grid (see :func:`~.grid_spec.rotation_projection`), its two 1D frame
        axes must be regular (see :func:`~.grid_spec.regular_ll_grid_spec`)
        and the eckit-geo grid built from the resulting spec must reproduce
        the grid's own :attr:`latlons` within :data:`_GRID_MATCH_ATOL`
        degrees. A spec is only returned once that check passes, so a grid
        whose metadata disagrees with its coordinates keeps falling back to
        the unstructured treatment.
        """
        projection = rotation_projection(self.grid_mapping)
        if projection is None:
            return None

        axes = self._rotated_frame_axes()
        if axes is None:
            return None

        rlat, rlon = axes["lat"], axes["lon"]
        # eckit's rotation projects the spec's latitude slot as the rotated
        # latitude, so the frame axes always sit in their own slots
        spec = regular_ll_grid_spec(rlat.values, rlon.values)
        if spec is None:
            return None

        # eckit iterates the points with the latitude axis outermost unless
        # the order says otherwise; swap the order so that the spec iterates
        # in the order the data indexes its grid (see _ROTATED_ORDER_SWAP)
        if self.variable_dims[0] == rlon.dims[0]:
            order = _ROTATED_ORDER_SWAP.get(spec.get("order"))
            if order is None:
                return None
            spec = dict(spec, order=order)
        elif self.variable_dims[0] != rlat.dims[0]:
            return None

        spec = dict(spec, projection=projection)

        lat, lon = self.latlons
        # the eckit grid is shaped (rotated latitudes, rotated longitudes),
        # whichever of them the data varies fastest
        if not _grid_spec_matches(spec, (len(rlat), len(rlon)), lat, lon):
            LOG.debug("UnstructuredGrid: rotated gridspec %s does not match the grid points", spec)
            return None

        return spec

    def _projected_xy_grid_spec(self) -> Optional[dict]:
        """Build the gridspec of a CF projected (regular x/y) grid, or ``None``.

        The variable's grid mapping must carry a PROJ description of the
        projection (see :func:`~.grid_spec.proj_projection`), its two 1D frame
        axes must be regular in the metres of the plane they live in, after the
        scaling their CF units name (see :func:`_axis_in_metres` and
        :func:`~.grid_spec.regular_xy_grid_spec`), and the eckit-geo grid built
        from the resulting spec must reproduce the grid's own :attr:`latlons`
        within :data:`_GRID_MATCH_ATOL` degrees. A spec is only returned once
        that check passes, so a grid whose projection metadata disagrees with its
        coordinates, whose axes are angles under a mapping without a perspective
        point height, or whose data the grid varies fastest along in the other
        order (eckit scans a ``regular_xy`` grid with its x axis fastest), keeps
        falling back to the unstructured treatment.
        """
        projection = proj_projection(self.grid_mapping)
        if projection is None:
            return None

        axes = self._projected_frame_axes()
        if axes is None:
            return None

        x = _axis_in_metres(axes["x"], self.grid_mapping)
        y = _axis_in_metres(axes["y"], self.grid_mapping)
        if x is None or y is None:
            LOG.debug("UnstructuredGrid: angular frame axes without a perspective point height: no gridspec")
            return None

        spec = regular_xy_grid_spec(x, y, projection)
        if spec is None:
            return None

        lat, lon = self.latlons
        # the eckit grid is shaped (y values, x values), with x fastest
        if not _grid_spec_matches(spec, (len(y), len(x)), lat, lon):
            LOG.debug("UnstructuredGrid: projected gridspec %s does not match the grid points", spec)
            return None

        return spec

    def _grib_keys_grid_spec(self) -> Optional[dict]:
        """Build the gridspec of the projected grid the GRIB keys of the variable make, or ``None``.

        A variable decoded from GRIB by cfgrib carries the keys of its message, and
        a NetCDF file written out from such a dataset carries them still after
        losing the CF grid mapping :meth:`_projected_xy_grid_spec` reads. The keys
        of a projected template name the projection, the Earth, the first grid
        point, the spacing of the axes and how the points are scanned, which is
        enough to describe the grid (see :mod:`~.grib_keys`); the file's own
        coordinates then tell which of the gridspecs they make is the one of the
        data, the same way they do for a grid mapping: a candidate is kept only
        when the eckit grid built from it reproduces the :attr:`latlons` of the
        variable within :data:`_GRID_MATCH_ATOL` degrees. A variable which carries
        a grid mapping keeps that description of its grid whatever its keys say, a
        grid whose keys disagree with its points keeps its unstructured treatment,
        and nothing here raises: the keys of a message are the word of the file
        that wrote them, and the points of the data are the word of the data.
        """
        if self.grid_mapping is not None or not self.attrs:
            return None

        if self.lat.variable.ndim != 2:
            # the keys describe a two dimensional grid; a variable holding its
            # points as a list of pairs is not one, scanned however it was written
            return None

        candidates = grib_gridspec_candidates(self.attrs)
        if not candidates:
            return None

        lat, lon = self.latlons
        # the eckit grid is shaped (y values, x values), with x fastest, and the
        # keys number the points of those axes as the message scanned them
        shape = self.lat.variable.shape
        for spec in candidates:
            if _grid_spec_matches(spec, shape, lat, lon):
                return spec

        LOG.debug("UnstructuredGrid: no gridspec made from the GRIB keys matches the grid points")
        return None

    def _orca_grid_spec(self) -> Optional[dict]:
        """Build the gridspec of the NEMO ORCA grid the coordinates sit on, or ``None``.

        A 2D pair of latitudes and longitudes without a CF grid mapping is what
        a NEMO file writes its ``nav_lat``/``nav_lon`` as, and the grid they
        describe may well be one eckit-geo knows by name; :func:`~.orca.orca_grid_spec`
        recognizes the known ORCA grids, checking the shape and seven fingerprint
        points of the fields before it asks eckit for the points of the single
        variant they name. Only the points as the grid iterates them can number
        a variable's values, so a variable indexed in the other order than the
        coordinates are defined on (the one :attr:`latlons` transposes) is left
        unstructured, as is a variable whose own grid mapping describes its
        grid whatever its coordinates look like. A recognition which fails — no
        ORCA shape, no fingerprint, points which disagree, eckit giving nothing,
        no network to fetch them over — leaves the grid unstructured, as it was
        before, and raises nothing.
        """
        if self.grid_mapping is not None:
            return None

        if self.lat.variable.ndim != 2:
            return None

        # the eckit ORCA grid iterates its points along the stored rows of the
        # fields; only a variable indexing them in that same order holds its
        # values in the order of the grid
        if tuple(self.variable_dims) != tuple(self.grid_dims):
            return None

        return orca_grid_spec(self.lat.variable.values, self.lon.variable.values)


class RawXYGrid(XYGrid):
    """Grid class for raw x and y coordinates."""

    def __init__(self, x: Any, y: Any, variable_dims: Any) -> None:
        """Initialize the RawXYGrid class.

        Parameters
        ----------
        x : Any
            The x-coordinates.
        y : Any
            The y-coordinates.
        variable_dims : Any
            The variable dimensions.
        """
        super().__init__(x, y)
        self.variable_dims = variable_dims

    @property
    def latlons(self) -> Tuple[Any, Any]:
        """Get the lat and lon points for the raw xy grid."""
        raise NotImplementedError("RawXYGrid: latlon not available")


class MeshedXYGrid(RawXYGrid):
    """Grid class for meshed x and y coordinates."""

    @thread_safe_cached_property
    def xys(self) -> Tuple[Any, Any]:
        """Get the grid points for the meshed grid."""
        if self.variable_dims == (self.x.variable.name, self.y.variable.name):
            y, x = np.meshgrid(
                self.y.variable.values,
                self.x.variable.values,
            )
        elif self.variable_dims == (self.y.variable.name, self.x.variable.name):
            x, y = np.meshgrid(
                self.x.variable.values,
                self.y.variable.values,
            )

        else:
            raise NotImplementedError(f"MeshedGrid.grid_points: unrecognised variable_dims {self.variable_dims}")

        return x.flatten(), y.flatten()


class UnstructuredXYGrid(RawXYGrid):
    """Grid class for unstructured x and y coordinates."""

    def __init__(self, x: Any, y: Any, variable_dims: Any) -> None:
        """Initialize the UnstructuredGrid class.

        Parameters
        ----------
        x : Any
            The x-coordinates.
        y : Any
            The y-coordinates.
        variable_dims : Any
            The variable dimensions.
        """
        super().__init__(x, y, variable_dims)
        assert len(x) == len(y), (len(x), len(y))
        self.variable_dims = variable_dims
        self.grid_dims = x.variable.dims
        assert y.variable.dims == self.grid_dims, (y.variable.dims, self.grid_dims)
        assert set(self.variable_dims) == set(self.grid_dims), (self.variable_dims, self.grid_dims)

    @thread_safe_cached_property
    def xys(self) -> Tuple[Any, Any]:
        """Get the grid points for the unstructured grid."""
        assert 1 <= len(self.variable_dims) <= 2

        if len(self.variable_dims) == 1:
            return self.x.variable.values.flatten(), self.y.variable.values.flatten()

        if len(self.variable_dims) == 2 and self.variable_dims == self.grid_dims:
            return self.x.variable.values.flatten(), self.y.variable.values.flatten()

        LOG.warning(
            "UnstructuredGrid: variable indexing %s does not match grid indexing %s",
            self.variable_dims,
            self.grid_dims,
        )

        x = self.x.variable.values.transpose().flatten()
        y = self.y.variable.values.transpose().flatten()

        return x, y


class ProjectionGrid(XYGrid):
    """Grid class for projected x and y coordinates."""

    def __init__(self, x: Any, y: Any, projection: Any, variable_dims: Any = None) -> None:
        """Initialize the ProjectionGrid class.

        Parameters
        ----------
        x : Any
            The x-coordinates.
        y : Any
            The y-coordinates.
        projection : Any
            The projection information.
        variable_dims : Any, optional
            The variable dimensions, in the order the variable indexes them;
            needed to lay the grid points out in the order the data holds them.
        """
        super().__init__(x, y)
        self.projection = projection
        self.variable_dims = variable_dims

    def transformer(self) -> Any:
        """Get the transformer for the projection.

        A Swiss grid mapping — fieldextra's name, or a ``crs_wkt`` resolving to
        one of the Swiss EPSG codes (see :func:`~.grid_spec.swiss_projection`) —
        is read through the EPSG code of its CRS: pyproj makes nothing of the
        fieldextra CF attributes, and the named projection its gridspec carries
        is no CRS description either, so the code is the only way onto the globe.

        Returns
        -------
        Any
            The transformer.
        """
        from pyproj import CRS, Transformer

        swiss = swiss_projection(self.projection)
        if swiss is not None:
            data_crs = CRS.from_epsg(swiss[1])
        elif isinstance(self.projection, dict):
            data_crs = CRS.from_cf(cf_mapping_attributes(self.projection))
        else:
            data_crs = self.projection

        wgs84_crs = CRS.from_epsg(4326)  # WGS84

        return Transformer.from_crs(data_crs, wgs84_crs, always_xy=True)

    def _plane_metres(self, x_values: Any, y_values: Any) -> Tuple[Any, Any]:
        """``x_values``/``y_values``, in the metres of the projection plane.

        The coordinates of a CF projected grid are written in the plane's metres,
        in kilometres, or as the scanning angles of a geostationary instrument;
        :func:`~.grid_spec.projection_plane_scale` names the factor which turns
        them into the metres the projection is defined in. A coordinate whose
        units cannot be read (angles under a mapping without a perspective point
        height) is handed over unchanged, the way it has always been taken: as
        far as the gridspec goes such a grid is unclaimable (see the
        :attr:`grid_spec` of the classes which use this), so only the fallback
        points follow these values.
        """
        x_scale = projection_plane_scale(self.x.variable.attrs, self.projection)
        y_scale = projection_plane_scale(self.y.variable.attrs, self.projection)

        if x_scale is not None and x_scale != 1.0:
            x_values = x_values * x_scale
        if y_scale is not None and y_scale != 1.0:
            y_values = y_values * y_scale

        return x_values, y_values


class MeshProjectionGrid(ProjectionGrid):
    """Grid class for meshed projected coordinates."""

    @thread_safe_cached_property
    def _scans_x_fastest(self) -> Optional[bool]:
        """Bool or None: whether the data holds the mesh with its x axis fastest.

        The mesh is the product of the two 1D axes: with the variable indexed
        ``(y, x)`` its x axis varies fastest, and with it indexed ``(x, y)`` its
        y axis does. The order is read off the dimensions the two axes are
        defined on, not their names, so a variable indexed by dimensions named
        differently from the coordinates carrying them (as after
        :meth:`xarray.Dataset.rename_dims`) keeps its own layout, as in
        :class:`UnstructuredGrid`. ``None``: neither order matches the
        variable's indexing, which cannot be told at all.
        """
        x_dims = tuple(self.x.variable.dims)
        y_dims = tuple(self.y.variable.dims)

        if self.variable_dims == y_dims + x_dims:
            return True
        if self.variable_dims == x_dims + y_dims:
            return False
        return None

    @thread_safe_cached_property
    def _points(self) -> Tuple[Any, Any]:
        """The flat ``(x, y)`` values of the mesh, in the order the data holds them.

        The order is the one :attr:`_scans_x_fastest` reads off the axes'
        dimensions. An indexing that cannot be told keeps the ``(y, x)`` order,
        the one a projected grid is usually stored in, and no
        :attr:`grid_spec` is claimed for it.
        """
        xv = self.x.variable.values
        yv = self.y.variable.values

        if self._scans_x_fastest is False:
            y, x = np.meshgrid(yv, xv)
        else:
            if self._scans_x_fastest is None:
                LOG.warning(
                    "MeshProjectionGrid: variable indexing %s matches neither the axes' dimensions %s and %s,"
                    " taking the points with the x axis fastest",
                    self.variable_dims,
                    self.y.variable.dims,
                    self.x.variable.dims,
                )
            x, y = np.meshgrid(xv, yv)

        return x.flatten(), y.flatten()

    @thread_safe_cached_property
    def latlons(self) -> Tuple[Any, Any]:
        """Get the grid points for the mesh projection grid.

        The axes are taken in the metres of the plane, as :meth:`_plane_metres`
        reads them from the coordinates' CF units, so the points agree with the
        :attr:`grid_spec` a regular pair of axes gets. A point the projection
        computes nothing for — outside the disc of a geostationary view, say —
        is answered with NaN, never with the infinity pyproj returns (see
        :func:`_clean_latlons`).
        """
        transformer = self.transformer()
        xv, yv = self._plane_metres(*self._points)
        lon, lat = transformer.transform(xv, yv)
        return _clean_latlons(lat.flatten(), lon.flatten())

    @thread_safe_cached_property
    def xys(self) -> Tuple[Any, Any]:
        """Get the x and y points for the mesh projection grid."""
        return self._points

    @thread_safe_cached_property
    def grid_type(self) -> Optional[str]:
        """Optional[str]: The eckit-geo type of the detected gridspec, else ``None``.

        The name eckit-geo gives the grid built from :attr:`grid_spec` (see
        :func:`_grid_spec_type`; ``"regular_xy"`` for the specs detected today).
        The points are always a two-dimensional mesh of the two axes, so a mesh
        whose axes fit no regular projected grid answers with ``None``: no
        eckit-geo grid describes it, and its ``"unstructured"`` grid is a
        one-dimensional list of points which would hide the shape of the mesh.
        """
        return _grid_spec_type(self.grid_spec)

    @thread_safe_cached_property
    def grid_spec(self) -> Optional[dict]:
        """Dict or None: The gridspec if the axes form a regular projected grid, else ``None``.

        The grid mapping must carry a PROJ description of the projection (see
        :func:`~.grid_spec.proj_projection`) and the axes, taken in the metres of
        the plane after the scaling their CF units name (see :func:`_axis_in_metres`
        and :func:`~.grid_spec.regular_xy_grid_spec`), must be regular, the spec
        stating the increments, the bounding box of the plane and the scan order
        which follows the data. The eckit-geo grid built from the resulting
        spec must also reproduce the grid's own :attr:`latlons`, in their point
        order, within :data:`_GRID_MATCH_ATOL` degrees — or, on a geostationary
        mapping, the points on its disc within :data:`_GEOS_MATCH_ATOL`, the
        corners past the limb which the projection computes nothing for standing
        aside. That grid must also hold a finite coordinate at every one of its
        points, whatever the data says: an eckit grid with a point it cannot
        place cannot have its own spec read back without aborting the
        interpreter (see the abort guard of :func:`_grid_spec_matches`). A spec
        is only returned once those checks pass, so a grid whose PROJ description
        disagrees with the CF attributes it is made of, whose axes are angles under a mapping
        without a perspective point height, or whose data indexing does not hold the
        mesh with its x axis fastest, known or not (eckit scans a ``regular_xy`` grid
        with its x axis fastest and cannot be told otherwise), falls back to the
        unstructured points of :attr:`latlons`, as a grid with no projection at all
        did before.
        """
        projection = proj_projection(self.projection)
        if projection is None:
            return None

        if self._scans_x_fastest is not True:
            LOG.debug("MeshProjectionGrid: indexing %s does not scan the mesh x fastest", self.variable_dims)
            return None

        xv = _axis_in_metres(self.x.variable, self.projection)
        yv = _axis_in_metres(self.y.variable, self.projection)
        if xv is None or yv is None:
            LOG.debug("MeshProjectionGrid: axes hold angles with no perspective point height to scale them by")
            return None

        spec = regular_xy_grid_spec(xv, yv, projection)
        if spec is None:
            return None

        # a geostationary instrument sees a disc, never the corners of the
        # square a full-disc scan is written as: lat/lon computed there are
        # NaN, and the eckit grid of the spec answers with a NaN of its own.
        # Only on that projection the check therefore runs over the points on
        # the disc, within the wider tolerance of the limb; everything else
        # keeps the strict one. The off-disc points are the reason the spec
        # must still hold a finite coordinate everywhere the grid can echo it
        # back (see the abort guard of _grid_spec_matches): a regular_xy grid
        # with a NaN point has no readable ``spec``, and the regrid handler
        # reads the ``spec`` of every projected grid it scatters
        geos = isinstance(self.projection, dict) and self.projection.get("grid_mapping_name") == "geostationary"

        lat, lon = self.latlons
        # the eckit grid is shaped (y values, x values), with x fastest
        if not _grid_spec_matches(
            spec,
            (len(yv), len(xv)),
            lat,
            lon,
            allow_missing=geos,
            atol=_GEOS_MATCH_ATOL if geos else _GRID_MATCH_ATOL,
            require_finite_points=True,
        ):
            LOG.debug("MeshProjectionGrid: projected gridspec %s does not match the grid points", spec)
            return None

        return spec


class UnstructuredProjectionGrid(ProjectionGrid):
    """Grid class for unstructured projected coordinates."""

    def __init__(self, x: Any, y: Any, projection: Any, variable_dims: Any = None) -> None:
        """Initialize the UnstructuredProjectionGrid class.

        Parameters
        ----------
        x : Any
            The x-coordinates.
        y : Any
            The y-coordinates.
        projection : Any
            The projection information.
        variable_dims : Any, optional
            The variable dimensions, in the order the variable indexes them;
            needed to lay the grid points out in the order the data holds them.
            Defaults to the dimensions the two coordinates are defined on.
        """
        super().__init__(x, y, projection, variable_dims=variable_dims)
        assert len(x) == len(y), (len(x), len(y))
        self.grid_dims = tuple(x.variable.dims)
        assert y.variable.dims == self.grid_dims, (y.variable.dims, self.grid_dims)
        if self.variable_dims is None:
            self.variable_dims = self.grid_dims
        # the point order is read off the dimensions, which are compared as the
        # tuple xarray spells them whatever way the grid is built
        self.variable_dims = tuple(self.variable_dims)
        assert set(self.variable_dims) == set(self.grid_dims), (self.variable_dims, self.grid_dims)

    @thread_safe_cached_property
    def _points(self) -> Tuple[Any, Any]:
        """Tuple[Any, Any]: The flat ``(x, y)`` values, one point per index of the grid dimension.

        The two coordinates are paired, index by index, and not crossed into a
        mesh of their values: a grid held as the two 1D axes of a plane is a
        :class:`MeshProjectionGrid`. The pairs come out in the order the data
        indexes them, which for a variable indexed in the other order than the
        coordinates are defined on means transposing them, as in
        :class:`UnstructuredXYGrid`.
        """
        assert 1 <= len(self.variable_dims) <= 2, self.variable_dims

        if len(self.variable_dims) == 1 or self.variable_dims == self.grid_dims:
            return self.x.variable.values.flatten(), self.y.variable.values.flatten()

        LOG.warning(
            "UnstructuredProjectionGrid: variable indexing %s does not match grid indexing %s",
            self.variable_dims,
            self.grid_dims,
        )

        x = self.x.variable.values.transpose().flatten()
        y = self.y.variable.values.transpose().flatten()

        return x, y

    @thread_safe_cached_property
    def latlons(self) -> Tuple[Any, Any]:
        """Tuple[Any, Any]: The flat ``(lat, lon)`` points, the :attr:`_points` in degrees.

        The plane coordinates are transformed with the CRS the projection
        describes (see :meth:`ProjectionGrid.transformer`), after the scaling
        their CF units name (see :meth:`_plane_metres`). A point the projection
        computes nothing for — outside the disc of a geostationary view, say —
        is answered with NaN, never with the infinity pyproj returns (see
        :func:`_clean_latlons`).
        """
        transformer = self.transformer()
        xv, yv = self._plane_metres(*self._points)
        lon, lat = transformer.transform(xv, yv)
        return _clean_latlons(lat.flatten(), lon.flatten())

    @thread_safe_cached_property
    def xys(self) -> Tuple[Any, Any]:
        """Tuple[Any, Any]: The flat ``(x, y)`` points, one pair per index of the grid dimension."""
        if self.projection == "epsg:4326":
            # WGS84, no transformation needed; the pair has always been returned
            # the other way round for that projection, and latlons does not
            # follow it, taking its points from _points
            x, y = self._points
            return y, x

        return self._points

    @thread_safe_cached_property
    def grid_type(self) -> Optional[str]:
        """Optional[str]: The eckit-geo type of the gridspec, else by the grid's shape.

        A scatter of projected points has no :attr:`grid_spec`, so the grid
        answers by its shape: ``"unstructured"`` for a one-dimensional list of
        points, and ``None`` for points held in two dimensions, which no
        eckit-geo grid describes (its ``"unstructured"`` grid is a
        one-dimensional list of points and would hide the two-dimensional shape).
        A grid with a spec would be named by it (see :func:`_grid_spec_type`).
        """
        name = _grid_spec_type(self.grid_spec)
        if name is not None:
            return name
        return "unstructured" if len(self.grid_dims) == 1 else None

    @property
    def grid_spec(self) -> None:
        """None: A scatter of projected points has no regular gridspec.

        The loader therefore builds the eckit-geo grid out of the
        :attr:`latlons`, as it does for every grid without a spec.
        """
        return None


class ReducedGaussianGrid(XarrayGrid):
    """Grid class for a CF reduced Gaussian grid, global or a sub-area of it.

    A reduced Gaussian grid written with the CF conventions (Appendix F,
    "Reduced Gaussian") holds no per-point latitudes and longitudes: its points
    are numbered by a ``reduced_gaussian_index`` dimension, and the grid they sit
    on is described by the mapping's table of points per latitude. The gridspec
    of the grid so described is all eckit-geo needs to place the points, so
    :attr:`latlons` come from the grid built out of it rather than from the
    dataset: ``{"grid": "O<n>"}`` or ``{"grid": "N<n>"}`` for a global grid, the
    same with an ``area`` for a sub-area whose points are those of an area of it.

    An eckit grid with an ``area`` runs each of its latitude lines from the west
    edge of the area, which for an area crossing the Greenwich meridian is not
    the increasing index order the CF file holds its points, and its data, in.
    The grid then carries the permutation between the two as
    :attr:`point_order`; a subset no area describes is not this class' to hold,
    it has no gridspec to build the points from (see
    :class:`SelectiveReducedGaussianGrid`).
    """

    def __init__(self, spec: Dict[str, Any], grid_dims: Any, point_order: Any = None) -> None:
        """Initialize the ReducedGaussianGrid class.

        Parameters
        ----------
        spec : Dict[str, Any]
            The gridspec of the grid, e.g. ``{"grid": "O1280"}``,
            ``{"grid": "N80"}`` or ``{"grid": "O32", "area": [60, -10, 30, 40]}``
            (see :func:`~.reduced_gaussian.cf_reduced_gaussian_subset`).
        grid_dims : Any
            The names of the dimension the points are indexed by, in the order
            the variable indexes it.
        point_order : Any, optional
            The permutation which takes the points from the order the file
            holds them in to the order of the eckit grid built from ``spec``,
            as :func:`~.reduced_gaussian.cf_reduced_gaussian_subset` returns it
            (see :attr:`point_order`). ``None``, the default, when the two
            orders are the same.
        """
        super().__init__(latlon_grid=None, xy_grid=None)
        self.grid_dims = tuple(grid_dims)
        self._spec = dict(spec)
        self._point_order = None if point_order is None else np.asarray(point_order, dtype=np.int64).reshape(-1)

    @property
    def variable_dims(self) -> Tuple[str, ...]:
        """Tuple[str, ...]: The dimension the variable's points are indexed by."""
        return self.grid_dims

    @property
    def grid_spec(self) -> Dict[str, Any]:
        """Dict[str, Any]: The gridspec the grid mapping describes."""
        return self._spec

    @property
    def grid_type(self) -> str:
        """str: Always ``"reduced_gg"``: the eckit-geo grid type of a reduced Gaussian grid."""
        return "reduced_gg"

    @property
    def point_order(self) -> Optional[np.ndarray]:
        """Optional[np.ndarray]: The permutation from the file's point order to the eckit one.

        ``values_in_file_order[point_order]`` are the values in the order of
        the eckit grid built from :attr:`grid_spec`. ``None``, as for every
        other grid, when that order is the file's own: always for a global
        grid, and for any area not crossing the Greenwich meridian.
        """
        return self._point_order

    @thread_safe_cached_property
    def latlons(self) -> Tuple[Any, Any]:
        """Tuple[Any, Any]: The flat ``(lat, lon)`` points, in the order of the file's index.

        The dataset does not hold the points of a reduced Gaussian grid it only
        numbers, so they are read off the eckit grid built from the gridspec.
        That grid iterates its points in its own order, which an area crossing
        the Greenwich meridian does not run in: :attr:`point_order` says where
        in the file each of the grid's points sits, and the file's points are
        the grid's ones gathered the other way round.
        """
        from eckit.geo import Grid as EckitGrid

        lat, lon = EckitGrid(self._spec).to_latlons()
        lat = np.asarray(lat, dtype=np.float64).flatten()
        lon = np.asarray(lon, dtype=np.float64).flatten()

        if self._point_order is not None:
            # the eckit values are the file's ones gathered by point_order, so
            # the file's are the eckit ones gathered by its inverse
            inverse = np.argsort(self._point_order)
            lat, lon = lat[inverse], lon[inverse]

        return lat, lon


class SelectiveReducedGaussianGrid(XarrayGrid):
    """Grid class for the points of a selective sub-area of a CF reduced Gaussian grid.

    The ``reduced_gaussian_index`` of a CF file numbers any subset of the
    global grid, and a subset which is neither the whole grid nor the points of
    one of its areas — a latitude line missing between two held ones, a line
    holding two disjoint longitude runs — has no gridspec to carry: an eckit
    reduced Gaussian grid with an area holds every point between the area's
    bounds, and would place points the file does not have. The latitudes and
    longitudes of the subset's points, computed from the global grid and the
    index (see :func:`~.reduced_gaussian.cf_reduced_gaussian_subset`), are kept
    as the unstructured scatter of them they are, in the order of the file's
    index; :attr:`grid_spec` is ``None``, so the loader builds the eckit grid
    out of the points themselves.
    """

    def __init__(self, lats: Any, lons: Any, grid_dims: Any) -> None:
        """Initialize the SelectiveReducedGaussianGrid class.

        Parameters
        ----------
        lats : Any
            The latitude of every point, in the order of the file's index.
        lons : Any
            The longitude of every point, in the same order.
        grid_dims : Any
            The names of the dimension the points are indexed by, in the order
            the variable indexes it.
        """
        super().__init__(latlon_grid=None, xy_grid=None)
        self.grid_dims = tuple(grid_dims)
        self._lats = np.asarray(lats, dtype=np.float64).reshape(-1)
        self._lons = np.asarray(lons, dtype=np.float64).reshape(-1)

    @property
    def variable_dims(self) -> Tuple[str, ...]:
        """Tuple[str, ...]: The dimension the variable's points are indexed by."""
        return self.grid_dims

    @thread_safe_cached_property
    def latlons(self) -> Tuple[Any, Any]:
        """Tuple[Any, Any]: The flat ``(lat, lon)`` points, as the file numbers them."""
        return self._lats, self._lons

    @property
    def grid_type(self) -> str:
        """str: Always ``"unstructured"``: the points are a scatter over the globe."""
        return "unstructured"

    @property
    def grid_spec(self) -> None:
        """None: a selective subset is the point set of no eckit grid's spec."""
        return None


class HealpixGrid(XarrayGrid):
    """Grid class for a CF HEALPix grid holding the whole sphere.

    A HEALPix grid written with the CF conventions (1.14 draft, Appendix F,
    "HEALPix") numbers its cells with a ``healpix_index`` dimension over a
    sphere described by the grid mapping, and needs no per-point coordinates
    of its own: the eckit HEALPix grid of the mapping's refinement level and
    indexing scheme iterates the very cells the file holds, in the file's
    increasing index order. :attr:`latlons` therefore come from the grid built
    out of the :attr:`grid_spec` rather than from the dataset — ``{"grid":
    "H<n>"}`` for the ring scheme, the same with ``"order": "nested"`` for the
    nested one (see :func:`~.healpix.cf_healpix_grid`). A subset of the
    sphere's cells is not this class' to hold: an eckit HEALPix grid knows no
    area, so those points are kept as an unstructured scatter (see
    :class:`SelectiveHealpixGrid`).
    """

    def __init__(self, spec: Dict[str, Any], grid_dims: Any) -> None:
        """Initialize the HealpixGrid class.

        Parameters
        ----------
        spec : Dict[str, Any]
            The gridspec of the eckit HEALPix grid, e.g. ``{"grid": "H4"}`` or
            ``{"grid": "H4", "order": "nested"}`` (see
            :func:`~.healpix.cf_healpix_subset`).
        grid_dims : Any
            The names of the dimension the cells are indexed by, in the order
            the variable indexes it.
        """
        super().__init__(latlon_grid=None, xy_grid=None)
        self.grid_dims = tuple(grid_dims)
        self._spec = dict(spec)

    @property
    def variable_dims(self) -> Tuple[str, ...]:
        """Tuple[str, ...]: The dimension the variable's points are indexed by."""
        return self.grid_dims

    @property
    def grid_spec(self) -> Dict[str, Any]:
        """Dict[str, Any]: The gridspec the grid mapping describes."""
        return self._spec

    @property
    def grid_type(self) -> str:
        """str: Always ``"HEALPix"``: the eckit-geo grid type of a HEALPix grid."""
        return "HEALPix"

    @thread_safe_cached_property
    def latlons(self) -> Tuple[Any, Any]:
        """Tuple[Any, Any]: The flat ``(lat, lon)`` cell centres, in the order of the file's index.

        The dataset does not hold the centres of a HEALPix grid it only
        numbers, so they are read off the eckit grid built from the gridspec;
        that grid iterates its cells in the scheme's index order, which is the
        order the file holds them in.
        """
        from eckit.geo import Grid as EckitGrid

        lat, lon = EckitGrid(self._spec).to_latlons()
        lat = np.asarray(lat, dtype=np.float64).flatten()
        lon = np.asarray(lon, dtype=np.float64).flatten()

        return lat, lon


class SelectiveHealpixGrid(XarrayGrid):
    """Grid class for the cells of a subset of a CF HEALPix grid.

    The ``healpix_index`` of a CF file numbers any subset of the sphere's
    cells, and an eckit HEALPix grid holds all of them whatever its spec says
    — an ``area`` in it is silently ignored — so a subset has no gridspec to
    carry. The centre latitude and longitude of every named cell, computed
    from the grid and the index (see :func:`~.healpix.cf_healpix_subset`), are
    kept as the unstructured scatter of them they are, in the order of the
    file's index; :attr:`grid_spec` is ``None``, so the loader builds the
    eckit grid out of the points themselves.
    """

    def __init__(self, lats: Any, lons: Any, grid_dims: Any) -> None:
        """Initialize the SelectiveHealpixGrid class.

        Parameters
        ----------
        lats : Any
            The centre latitude of every cell, in the order of the file's index.
        lons : Any
            The centre longitude of every cell, in the same order.
        grid_dims : Any
            The names of the dimension the cells are indexed by, in the order
            the variable indexes it.
        """
        super().__init__(latlon_grid=None, xy_grid=None)
        self.grid_dims = tuple(grid_dims)
        self._lats = np.asarray(lats, dtype=np.float64).reshape(-1)
        self._lons = np.asarray(lons, dtype=np.float64).reshape(-1)

    @property
    def variable_dims(self) -> Tuple[str, ...]:
        """Tuple[str, ...]: The dimension the variable's points are indexed by."""
        return self.grid_dims

    @thread_safe_cached_property
    def latlons(self) -> Tuple[Any, Any]:
        """Tuple[Any, Any]: The flat ``(lat, lon)`` cell centres, as the file numbers them."""
        return self._lats, self._lons

    @property
    def grid_type(self) -> str:
        """str: Always ``"unstructured"``: the cells are a scatter over the globe."""
        return "unstructured"

    @property
    def grid_spec(self) -> None:
        """None: a subset of cells is the point set of no eckit HEALPix grid's spec."""
        return None
