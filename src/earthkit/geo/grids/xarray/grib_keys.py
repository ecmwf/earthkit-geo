# (c) Copyright 2026 European Centre for Medium-Range Weather Forecasts (ECMWF).
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Projected gridspecs from the GRIB keys of a cfgrib variable.

A GRIB file read by cfgrib keeps the keys of its definition section in the
``GRIB_*`` attributes of the variables it makes, and a NetCDF file written out
from such a dataset keeps those attributes while losing the CF grid mapping
:meth:`~.grid.UnstructuredGrid._projected_xy_grid_spec` reads. The keys of a
projected template describe its grid completely — the projection and its
parameters, the Earth, the position of the first grid point, the spacing of the
axes, their extent and the way the points are scanned — so this module makes the
gridspecs of the four projected templates whose grid a point, a spacing and a
projection fix: the Lambert conformal (3.30), the polar stereographic (3.20),
the Mercator (3.10) and the Lambert azimuthal equal area (3.130) grids.

The PROJ definition of each projection is the one ecCodes itself makes of the
same keys (``src/eccodes/accessor/ProjString.cc``), so that the grid this module
describes is the grid ecCodes and eckit describe, and it is normalised with
pyproj like any other projection read from a file (see
:func:`~.grid_spec.proj_projection`). The Earth is read from the keys which name
it; a file which keeps none of them, the common case of a NetCDF file written by
cfgrib, leaves it to the caller to choose between the candidates
:func:`grib_earth_strings` gives, which it does by checking each gridspec
against the points of the variable.
"""

from __future__ import annotations

import logging
from typing import Any, Dict, List, Optional

import numpy as np

from .grid_spec import _XY_EDGE_SLACK, _plane_quantised, _plane_quantum, _proj_string_from_crs, _proj_target

LOG = logging.getLogger(__name__)

__all__ = [
    "GRIB_PROJECTIONS",
    "grib_grid_type",
    "grib_value",
    "grib_earth_strings",
    "grib_proj_string",
    "grib_gridspec_candidates",
]

#: The GRIB grid types of the templates :func:`grib_gridspec_candidates` knows,
#: and the PROJ projection name each one becomes.
GRIB_PROJECTIONS = {
    "lambert": "lcc",
    "polar_stereographic": "stere",
    "mercator": "merc",
    "lambert_azimuthal_equal_area": "laea",
}

#: The Earth each shape of the Earth of the GRIB codes defines, as ecCodes reads
#: it (``definitions/grib2/templates/template.3.shape_of_the_earth.def``): a
#: sphere of a radius, an ellipsoid of two axes, or an Earth whose radius or axes
#: are values of the message itself. The shapes of the templates of the WMO
#: local table, and shape 0 of the GRIB1 codes which scales its radius, are not
#: here: a message which names one of them says nothing this module can build.
EARTH_SHAPES = {
    0: ("sphere", 6367470.0),
    1: ("message",),  # The radius of the message, in metres
    2: ("ellipsoid", 6378160.0, 6356775.0),  # IAU 1965
    3: ("message",),  # The axes of the message, in kilometres
    4: ("ellipsoid", 6378137.0, 6356752.314),  # IAG-GRS80
    5: ("ellipsoid", 6378137.0, 6356752.314),  # WGS84
    6: ("sphere", 6371229.0),
    7: ("message",),  # The axes of the message, in metres
    8: ("sphere", 6371200.0),
    9: ("ellipsoid", 6377563.396, 6356256.909),  # Airy 1830
}

#: The Earth of a message which does not name one — which says nothing about its
#: grid, so every one of them is a candidate and only the point positions of the
#: variable tells them apart: the sphere the ECMWF operational files and the
#: parameterised templates are on, the sphere of the GRIB1 default shape, and the
#: WGS84 ellipsoid the modern files of the other centres are on.
DEFAULT_EARTHS = ("+R=6371229.0", "+R=6367470.0", "+a=6378137.0 +b=6356752.314")

#: The most gridspecs :func:`grib_gridspec_candidates` ever offers, so that a
#: variable with a large grid and keys which fit nothing costs a bounded number
#: of grids for the caller to test.
MAX_CANDIDATES = 6


def grib_grid_type(attrs: Any) -> Optional[str]:
    """The GRIB grid type named by the keys of ``attrs``, or ``None``.

    Parameters
    ----------
    attrs : Any
        The attributes of an xarray variable, holding the ``GRIB_*`` keys.

    Returns
    -------
    str or None
        The value of ``GRIB_gridType``, stripped and lower case, or ``None`` if
        the keys name no grid type or hold one which is not a string.
    """
    value = attrs.get("GRIB_gridType") if hasattr(attrs, "get") else None
    if isinstance(value, bytes):
        value = value.decode("utf-8", "replace")
    if not isinstance(value, str):
        return None
    return value.strip().lower() or None


def grib_value(attrs: Any, *names: str) -> Optional[float]:
    """The value of the first of the GRIB keys ``names`` which ``attrs`` holds.

    Parameters
    ----------
    attrs : Any
        The attributes of an xarray variable, holding the ``GRIB_*`` keys.
    *names : str
        The names of the keys to read, without the ``GRIB_`` prefix, in the
        order they should be tried.

    Returns
    -------
    float or None
        The value of the key as a finite number, or ``None`` if ``attrs`` holds
        none of ``names`` with a value which reads as one. A key holding NaN, an
        infinity or something which is not a number at all says nothing, and the
        next name is tried, as for a key the file never held. The attributes of a
        variable read from a NetCDF file hold zero dimensional arrays, hence the
        conversion, and the same quantity is spelled under more than one key
        depending on the edition and the template of the message.
    """
    for name in names:
        value = attrs.get(f"GRIB_{name}") if hasattr(attrs, "get") else None
        if value is None:
            continue
        try:
            number = float(np.asarray(value).item())
        except (TypeError, ValueError):
            continue
        if np.isfinite(number):
            return number
    return None


def _number_in(value: Optional[float], low: float, high: float) -> bool:
    """Whether ``value`` is a key :func:`grib_value` read, standing within ``low`` and ``high``."""
    return value is not None and low <= value <= high


def _point_count(value: Optional[float]) -> Optional[int]:
    """``value``, a key :func:`grib_value` read, as a whole number of grid points above zero, or ``None``.

    A count which is not a positive whole number cannot size an axis of a grid:
    a fractional one is not a count at all, and a zero or negative one holds no
    points, so both leave the key as unread as one which is missing.
    """
    if value is None or value <= 0 or not float(value).is_integer():
        return None
    return int(value)


def grib_earth_strings(attrs: Any) -> List[str]:
    """The PROJ definitions of the Earth the GRIB keys may mean, best first.

    Parameters
    ----------
    attrs : Any
        The attributes of an xarray variable, holding the ``GRIB_*`` keys.

    Returns
    -------
    list of str
        The ``+R=``/``+a=``/``+b=`` definitions to try, without duplicates. The
        Earth the keys name comes first: the axes of the message when it gives
        them, its radius when it gives one, the sphere or ellipsoid of its shape
        when it names a documented one. The definitions of
        :data:`DEFAULT_EARTHS` follow, for a file which kept no Earth key at all
        — which says nothing about its grid, so every one of them is a candidate
        and only the point positions of the variable tell them apart.
    """
    found: List[str] = []

    major = grib_value(attrs, "earthMajorAxisInMetres", "majorSemiAxisOfEarthInMetres")
    minor = grib_value(attrs, "earthMinorAxisInMetres", "minorSemiAxisOfEarthInMetres")
    if major is not None and minor is not None and major > 0 and minor > 0:
        found.append(f"+a={major!r} +b={minor!r}")

    radius = grib_value(attrs, "radius", "radiusOfTheEarth")
    if radius is not None and radius > 0:
        found.append(f"+R={radius!r}")

    shape = grib_value(attrs, "shapeOfTheEarth")
    if shape is not None:
        # only a whole code of the table names an Earth; a fractional or negative
        # one is not a code of the shape of the Earth any more than an unknown one
        # is, and says as little about the Earth as a key the file never held
        stated = shape >= 0 and float(shape).is_integer()
        earth = EARTH_SHAPES.get(int(shape)) if stated else None
        if earth is not None and earth[0] == "sphere":
            found.append(f"+R={earth[1]!r}")
        elif earth is not None and earth[0] == "ellipsoid":
            found.append(f"+a={earth[1]!r} +b={earth[2]!r}")
        # A "message" shape is an Earth the keys of the message give, and they
        # have been read above: a file which lost them lost its Earth with them.
        elif earth is None:
            LOG.debug(f"GRIB shape of the Earth {shape} is not one this module knows")

    found.extend(DEFAULT_EARTHS)

    earths = list(dict.fromkeys(found))
    if len(earths) > MAX_CANDIDATES:
        LOG.debug(f"More Earths than {MAX_CANDIDATES} could be: trying the first {MAX_CANDIDATES} of {earths}")
        earths = earths[:MAX_CANDIDATES]
    return earths


def grib_proj_string(grid: str, attrs: Any, earth: str) -> Optional[str]:
    """The PROJ definition of the GRIB projection in ``attrs``, on ``earth``.

    Parameters
    ----------
    grid : str
        The GRIB grid type, one of the keys of :data:`GRIB_PROJECTIONS`.
    attrs : Any
        The attributes of an xarray variable, holding the ``GRIB_*`` keys.
    earth : str
        The PROJ definition of the Earth to build the projection on, from
        :func:`grib_earth_strings`.

    Returns
    -------
    str or None
        The normalised PROJ definition of the projection, the one pyproj and
        eckit read, or ``None`` if the keys do not hold every parameter the
        projection needs, hold one which is not a finite angle of the Earth, or
        describe a definition pyproj refuses. The definition
        is the one ecCodes makes of the same keys; a polar stereographic grid
        which does not say which pole it is on is taken to be on the north one,
        as the codes say, and a Lambert conformal grid is the secant one when its
        standard parallels differ and the tangential one when they do not, which
        is what the two forms of the projection mean.

    Notes
    -----
    Only the parameters of :data:`GRIB_PROJECTIONS` are read; a grid type the
    keys name which is not a projected one, or one whose template needs more
    than a point, a spacing and a projection (a Gaussian or a space view grid,
    say), is left alone here.
    """
    projection = GRIB_PROJECTIONS.get(grid)
    if projection is None:
        return None

    if projection == "lcc":
        lat_1 = grib_value(attrs, "Latin1InDegrees", "Latin1InPentads")
        lat_2 = grib_value(attrs, "Latin2InDegrees", "Latin2InPentads")
        lat_0 = grib_value(attrs, "LaDInDegrees", "LaDInPentads")
        lon_0 = grib_value(attrs, "LoVInDegrees", "LoVInPentads")
        if not all(_number_in(angle, -90.0, 90.0) for angle in (lat_1, lat_2, lat_0)):
            return None
        if not _number_in(lon_0, -360.0, 360.0):
            return None
        proj = f"+proj=lcc +lon_0={lon_0!r} +lat_0={lat_0!r} +lat_1={lat_1!r} +lat_2={lat_2!r}"

    elif projection == "stere":
        lat_ts = grib_value(attrs, "LaDInDegrees", "LaDInPentads")
        lon_0 = grib_value(attrs, "orientationOfTheGridInDegrees", "LoVInDegrees")
        if not _number_in(lat_ts, -90.0, 90.0) or not _number_in(lon_0, -360.0, 360.0):
            return None
        # The centre of a polar stereographic grid is a pole, whichever of them
        # the flag of the template names: bit 8 of the flag is the south pole. A
        # flag which is not a whole number names no pole, as a missing one does.
        centre = grib_value(attrs, "projectionCentreFlag")
        south = centre is not None and centre >= 0 and float(centre).is_integer() and int(centre) & 128
        lat_0 = -90.0 if south else 90.0
        proj = f"+proj=stere +lat_ts={lat_ts!r} +lat_0={lat_0!r} +lon_0={lon_0!r} +k_0=1 +x_0=0 +y_0=0"

    elif projection == "merc":
        lat_ts = grib_value(attrs, "LaDInDegrees", "LaDInPentads")
        if not _number_in(lat_ts, -90.0, 90.0):
            return None
        # A GRIB Mercator grid is oriented on the first meridian: the longitude
        # of the projection origin of the template is the first point's own
        proj = f"+proj=merc +lat_ts={lat_ts!r} +lat_0=0 +lon_0=0 +x_0=0 +y_0=0"

    else:  # "laea"
        lat_0 = grib_value(attrs, "standardParallelInDegrees", "LaDInDegrees")
        lon_0 = grib_value(attrs, "centralLongitudeInDegrees", "LoVInDegrees")
        if not _number_in(lat_0, -90.0, 90.0) or not _number_in(lon_0, -360.0, 360.0):
            return None
        proj = f"+proj=laea +lon_0={lon_0!r} +lat_0={lat_0!r}"

    source = _proj_string_from_crs(f"{proj} {earth} +units=m +no_defs")
    if source is None:
        LOG.debug(f"pyproj could not read the PROJ definition of a '{grid}' grid: {proj} {earth}")
    return source


def _grib_axis_range(first: float, points: int, step: float, grows: bool, quantum: float) -> tuple:
    """The two ends and the signed increment of one axis of a GRIB grid.

    Parameters
    ----------
    first : float
        The coordinate of the first grid point of the message on this axis.
    points : int
        The number of points of the axis.
    step : float
        The spacing of the axis, in metres, as the message gives it.
    grows : bool
        Whether the axis grows along the scan of the message. The range starts at
        the first grid point, which is where the values of the variable start, so
        the axis steps by the spacing when it grows and by its opposite when it
        does not: the points of the grid then follow the values of the variable
        in the order the message scanned them.
    quantum : float
        The quantum of the plane the spec is stated on (see
        :func:`~.grid_spec._plane_quantum`): the first point and the spacing are
        rounded to it, and the far end is taken from those and rounded as well.

    Returns
    -------
    tuple
        ``(low, high, signed step)``: the two ends of the axis and the increment
        it is scanned with. The corner the scan starts from is the first grid
        point, stated on the quantum: eckit anchors its lattice there. The
        corner the scan ends at is stated halfway past the axis's own end (see
        :data:`~.grid_spec._XY_EDGE_SLACK`), so that the whole increments eckit
        counts up the ``bounding_box_xy`` lattice come to exactly ``points``
        whatever rounding its reading of the ends took.
    """
    step = _plane_quantised(abs(step), quantum)
    first = _plane_quantised(first, quantum)
    if grows:
        return first, _plane_quantised(first + (points - 1 + _XY_EDGE_SLACK) * step, quantum), step
    return _plane_quantised(first - (points - 1 + _XY_EDGE_SLACK) * step, quantum), first, -step


def grib_gridspec_candidates(attrs: Any) -> List[Dict[str, Any]]:
    """The gridspecs the GRIB keys of ``attrs`` may describe, best first.

    Parameters
    ----------
    attrs : Any
        The attributes of an xarray variable, holding the ``GRIB_*`` keys.

    Returns
    -------
    list of dict
        The candidate ``"regular_xy"`` gridspecs with a ``"proj"`` projection,
        an entry for every Earth the keys may mean and, for an axis whose
        scanning mode the keys do not give, for both of its directions. The list
        is empty when the keys name no projection of :data:`GRIB_PROJECTIONS`,
        when they do not give the extent and the spacing of both axes as finite
        numbers a grid can be made on — counts of points which are not whole and
        above zero, spacings which are not above zero, angles which are off the
        Earth or not numbers at all, all leave it empty — or when they scan the
        grid along its y axis first, which no ``regular_xy`` gridspec of a
        variable's own ``(y, x)`` coordinates can follow.

    Notes
    -----
    Which of the candidates is the grid of the variable is not for this module to
    say: only :func:`~earthkit.geo.grids.xarray.grid._grid_spec_matches`, which
    lays the points of a gridspec out with eckit and compares them to the
    latitudes and longitudes the variable carries, tells a projection which fits
    from one which does not. The caller is :meth:`~.grid.UnstructuredGrid._grib_keys_grid_spec`.
    Nothing here raises: keys which are missing, or hold no finite number, or
    describe a grid which cannot be — a negative count of points, a spacing of
    zero, a first point off the Earth — make no candidate, and the grid keeps
    its unstructured treatment.
    """
    grid = grib_grid_type(attrs)
    if grid not in GRIB_PROJECTIONS:
        return []

    nx = _point_count(grib_value(attrs, "Nx"))
    ny = _point_count(grib_value(attrs, "Ny"))
    dx = grib_value(attrs, "DxInMetres", "DxInPentads")
    dy = grib_value(attrs, "DyInMetres", "DyInPentads")
    first_lat = grib_value(attrs, "latitudeOfFirstGridPointInDegrees", "latitudeOfFirstGridPointInPentads")
    first_lon = grib_value(attrs, "longitudeOfFirstGridPointInDegrees", "longitudeOfFirstGridPointInPentads")
    if nx is None or ny is None or dx is None or dy is None or dx <= 0.0 or dy <= 0.0:
        LOG.debug(f"The GRIB keys of a '{grid}' grid do not say how large it is")
        return []

    if not _number_in(first_lat, -90.0, 90.0) or not _number_in(first_lon, -360.0, 360.0):
        LOG.debug(f"The GRIB keys of a '{grid}' grid do not start on a point of the Earth")
        return []

    if grib_value(attrs, "jPointsAreConsecutive"):
        # The values run along the y axis, which a regular_xy grid read row by
        # row from its (y, x) coordinates cannot follow
        LOG.debug(f"The GRIB keys of a '{grid}' grid scan its points along the y axis first")
        return []

    try:
        return _grib_gridspec_candidates(grid, attrs, nx, ny, dx, dy, first_lat, first_lon)
    except Exception as exc:
        # however well the keys read, a candidate which cannot be built is no
        # candidate: the grid stands as the unstructured points it was
        LOG.debug(f"Could not make gridspecs from the GRIB keys of a '{grid}' grid: {exc}")
        return []


def _grib_gridspec_candidates(
    grid: str, attrs: Any, nx: int, ny: int, dx: float, dy: float, first_lat: float, first_lon: float
) -> List[Dict[str, Any]]:
    """The candidate gridspecs of a projected template whose keys have been read and validated.

    Parameters
    ----------
    grid : str
        The GRIB grid type, a key of :data:`GRIB_PROJECTIONS`.
    attrs : Any
        The attributes of the variable, holding the ``GRIB_*`` keys.
    nx : int
        The validated number of points of the x axis, and ``ny``, of the y axis.
    dx : float
        The validated spacing of the x axis, in metres, and ``dy``, of the y axis.
    first_lat : float
        The validated latitude of the first grid point, in degrees, and ``first_lon``, its longitude.

    Returns
    -------
    list of dict
        The candidates, as :func:`grib_gridspec_candidates` describes them.
    """
    from pyproj import CRS, Transformer

    # The scanning mode of the message says whether an axis grows along the scan
    # of its points. An axis which does not say it can grow either way, and both
    # of its ranges are offered: only the points of the variable tell them apart.
    scans_x = grib_value(attrs, "iScansNegatively")
    scans_y = grib_value(attrs, "jScansPositively")
    x_ways = [not bool(scans_x)] if scans_x is not None else [True, False]
    y_ways = [bool(scans_y)] if scans_y is not None else [True, False]

    specs: List[Dict[str, Any]] = []
    # the quantum both axes' numbers are stated on, so that the continued
    # fraction eckit makes of them reads them whole (see _grib_axis_range)
    quantum = _plane_quantum(abs(dx), abs(dy))
    for earth in grib_earth_strings(attrs):
        source = grib_proj_string(grid, attrs, earth)
        if source is None:
            continue

        try:
            transformer = Transformer.from_crs("EPSG:4326", CRS.from_proj4(source), always_xy=True)
            x, y = transformer.transform(first_lon, first_lat)
        except Exception as exc:
            LOG.debug(f"Could not project the first grid point of a '{grid}' grid: {exc}")
            continue

        for grows_x in x_ways:
            for grows_y in y_ways:
                x_low, x_high, x_step = _grib_axis_range(float(x), nx, abs(dx), grows_x, quantum)
                y_low, y_high, y_step = _grib_axis_range(float(y), ny, abs(dy), grows_y, quantum)
                spec = {
                    "type": "regular_xy",
                    "grid": [abs(x_step), abs(y_step)],
                    "bounding_box_xy": [x_low, y_low, x_high, y_high],
                    "projection": {"type": "proj", "target": _proj_target(source)},
                }
                order = f"i{'-' if x_step < 0 else '+'}j{'+' if y_step > 0 else '-'}"
                if order != "i+j-":
                    # eckit scans its default grid east along rows which run
                    # south; state the order which matches the scan of the
                    # message when that is not it
                    spec["order"] = order
                specs.append(spec)
                if len(specs) >= MAX_CANDIDATES:
                    LOG.debug(
                        f"The GRIB keys of a '{grid}' grid make more gridspecs than "
                        f"{MAX_CANDIDATES}: leaving the rest out"
                    )
                    return specs

    return specs
