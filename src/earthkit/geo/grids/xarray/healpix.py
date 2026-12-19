# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges or immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Pure helpers for CF encoded HEALPix grids, the full sphere or a subset of it.

The CF conventions (1.14 draft, Appendix F, "HEALPix") describe a HEALPix grid
with a ``healpix`` grid mapping whose ``indexing_scheme`` names how the cells
are numbered ("nested" or "ring" at a fixed resolution; "nuniq" and "zuniq" mix
refinement levels) and whose ``refinement_level`` gives the resolution: the
grid has ``nside = 2 ** refinement_level`` divisions per base cell side and
``12 * nside * nside`` cells on the whole sphere. The cells a file holds are
named by its ``healpix_index`` coordinate: the non-negative serial numbers of
the cells in the scheme of the mapping, which CF recommends to be stored in
strictly monotonic order. A file holding every index of the grid in that order
is the full sphere; any other increasing subset is a selection of cells.

These functions translate between that CF description and the eckit grid specs
``{"grid": "H<n>"}`` (ring, eckit's default order) and ``{"grid": "H<n>",
"order": "nested"}``. They hold no state and touch no dataset: they take the
mapping attributes and the index values a caller has read from a file and
return plain values. Detecting the coordinates in an xarray object is the job
of :mod:`~earthkit.geo.grids.xarray.guesser`.

Unlike a reduced Gaussian grid, an eckit HEALPix grid has no sub-area: the
``area`` key is silently ignored and the grid always holds the whole sphere
(measured with eckit 2.5.0.49), so a subset of cells has no gridspec to carry.
A subset is therefore located by the centre latitude and longitude of every
cell its index names, which the caller can treat as unstructured points. For a
grid small enough to build, the centres come from the eckit full grid itself —
the same points the detected full-sphere spec holds — and for a larger one from
the equal-area cell-centre formulae of Górski, Hivon, Banday et al. (2005),
which agree with eckit (and healpy) on every index of a grid both can build.

Two readings of the draft are worth spelling out. CF lets the mapping sit on an
ellipsoid, whose latitudes are then authalic rather than the geodetic ones a
file holds: eckit's HEALPix is the spherical scheme, so a mapping naming an
ellipsoid yields no grid here and the file keeps its own coordinates. And CF
only recommends strictly monotonic indices: this module detects increasing
index sequences, as the reduced Gaussian helpers do, and hands any other
ordering back to the caller to treat through the coordinates of the file.
"""

from __future__ import annotations

import functools
from dataclasses import dataclass, field
from typing import Any, Optional, Tuple

import numpy as np

from .grid_spec import _integer_row, _scalar_number, _whole_number

# the two things a CF healpix_index subset of the sphere can be
FULL = "full"
SUBSET = "subset"

# the indexing schemes with a fixed refinement level, which are the two eckit
# can build ("ring" is its default order); "nuniq" and "zuniq" mix levels, have
# no refinement_level and number no grid of a fixed cell count
_SCHEMES = ("ring", "nested")

# how many cells of a grid are still worth building through eckit when a subset
# of them needs its points: level 9 (H512, 3.1M cells) builds in a fraction of a
# second, level 10 (H1024, 12.6M cells) would hold some 200 MB of coordinates
# in cache; a larger grid is located by the analytic cell centres instead
_MAX_BUILT_CELLS = 4_000_000

# how far the inverse flattening may stray from zero, and the two axes of a
# named figure from being equal, for the figure still to be a sphere
_FLATTENING_TOL = 1e-12
_AXIS_TOL_METRES = 1e-6


@dataclass
class HealpixMapping:
    """The HEALPix grid a CF ``healpix`` grid mapping describes.

    Attributes
    ----------
    grid : str
        The eckit name of the grid, ``"H<n>"`` with ``n`` the nside.
    scheme : str
        ``"ring"`` or ``"nested"``, the normalised ``indexing_scheme``.
    level : int
        The ``refinement_level`` of the mapping.
    nside : int
        The HEALPix resolution parameter, ``2 ** level``.
    spec : dict
        The gridspec of the full sphere: ``{"grid": "H<n>"}`` for the ring
        scheme, the same with ``"order": "nested"`` for the nested one.
    total : int
        The number of cells on the whole sphere, ``12 * nside ** 2``.
    """

    grid: str
    scheme: str
    level: int
    nside: int
    spec: dict = field(repr=False)
    total: int


@dataclass
class HealpixSubset:
    """What a CF ``healpix_index`` subset of a HEALPix grid is."""

    grid: str
    """The eckit name of the grid the index numbers, e.g. ``"H4"``."""

    kind: str
    """``"full"`` when the subset is the whole sphere, ``"subset"`` when it
    holds fewer cells of it."""

    spec: Optional[dict] = None
    """For the full sphere, the gridspec of the eckit HEALPix grid, whose
    points are the cells of the file in its index order. ``None`` for a
    subset."""

    lats: Optional[np.ndarray] = field(default=None, repr=False)
    """For a subset, the centre latitude of every named cell, in the order of
    the file's index, float64. ``None`` for the full sphere, whose points the
    eckit grid provides."""

    lons: Optional[np.ndarray] = field(default=None, repr=False)
    """For a subset, the centre longitude of every named cell, in [0, 360), in
    the order of the file's index, float64. ``None`` for the full sphere."""


def _normalise_word(value: Any) -> Optional[str]:
    """The lower-case, stripped text of a CF attribute value, or ``None``.

    netCDF hands an attribute over as a string or its bytes; the conventions
    spell their enumeration values in lower case, which is what CF asks
    ``indexing_scheme`` to hold, whichever case a file used.
    """
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    if not isinstance(value, str):
        return None
    return value.strip().lower()


def _on_sphere(attrs: dict) -> bool:
    """Whether the Earth figure of a mapping leaves its cells on a sphere.

    eckit's HEALPix divides the sphere, and CF (1.14 draft) holds that a
    mapping on an ellipsoid must have its latitudes read as authalic ones —
    geodetic latitudes up to a tenth of a degree away from them, which no
    eckit HEALPix grid holds. A mapping naming an ellipsoid, an unreadable
    figure or an unparseable datum therefore yields no grid here; a file that
    carries its own latitudes and longitudes is still placed by them.
    """
    figure = {}
    for key in ("earth_radius", "semi_major_axis", "semi_minor_axis", "inverse_flattening"):
        if attrs.get(key) is not None:
            value = _scalar_number(attrs[key])
            if value is None:
                return False
            figure[key] = value

    if "earth_radius" in figure and figure["earth_radius"] <= 0.0:
        return False
    if "semi_major_axis" in figure and figure["semi_major_axis"] <= 0.0:
        return False
    if "semi_minor_axis" in figure and figure["semi_minor_axis"] <= 0.0:
        return False

    flattening = figure.get("inverse_flattening")
    if flattening is not None and abs(flattening) > _FLATTENING_TOL:
        return False

    major, minor = figure.get("semi_major_axis"), figure.get("semi_minor_axis")
    if major is not None and minor is not None and abs(major - minor) > _AXIS_TOL_METRES:
        return False

    return True


def cf_healpix_grid(attrs: Any) -> Optional[HealpixMapping]:
    """The HEALPix grid a CF ``healpix`` grid mapping describes.

    Parameters
    ----------
    attrs : Any
        The CF grid mapping attributes, e.g. the attributes of the
        ``grid_mapping`` variable. Only a ``healpix`` mapping with a "ring" or
        "nested" ``indexing_scheme``, a non-negative integer
        ``refinement_level`` and an Earth figure which is a sphere (or none)
        names a grid eckit can build.

    Returns
    -------
    HealpixMapping or None
        The grid the mapping names, or ``None`` when it names no grid eckit
        can build: not a usable mapping, one of the level-mixing "nuniq" or
        "zuniq" schemes, a missing or fractional refinement level, or a
        mapping on an ellipsoid.

    Notes
    -----
    The number of cells does not come in here, as it does not for a reduced
    Gaussian grid: the mapping describes the whole sphere, and it is the
    ``healpix_index`` a file holds which says which of its cells the data
    covers (see :func:`cf_healpix_subset`).
    """
    if not isinstance(attrs, dict):
        return None

    if attrs.get("grid_mapping_name") != "healpix":
        return None

    scheme = _normalise_word(attrs.get("indexing_scheme"))
    if scheme not in _SCHEMES:
        return None

    level = _whole_number(attrs.get("refinement_level"))
    if level is None or level < 0:
        return None

    if not _on_sphere(attrs):
        return None

    nside = 2**level
    grid = f"H{nside}"
    spec = {"grid": grid} if scheme == "ring" else {"grid": grid, "order": scheme}

    return HealpixMapping(grid=grid, scheme=scheme, level=level, nside=nside, spec=spec, total=12 * nside * nside)


@functools.lru_cache(maxsize=1)
def _cached_grid_points(grid: str, order: Optional[str]) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """The centres of every cell of the eckit HEALPix grid ``grid``, cached.

    The arrays are the cached property of the whole sphere: read-only, so no
    caller can corrupt what the next one gathers out of them. ``None`` when
    eckit builds no grid from the name and order.
    """
    from eckit.geo import Grid as EckitGrid

    spec = {"grid": grid} if order is None else {"grid": grid, "order": order}

    try:
        grid_points = EckitGrid(spec).to_latlons()
    except Exception:
        return None

    lats, lons = (np.asarray(a, dtype=np.float64).reshape(-1) for a in grid_points)
    if lats.shape != lons.shape or lats.size == 0:
        return None

    lats.flags.writeable = False
    lons.flags.writeable = False

    return lats, lons


def _ring_rows(nside: int) -> np.ndarray:
    """The number of cells in every iso-latitude ring of a HEALPix grid.

    Parameters
    ----------
    nside : int
        The HEALPix resolution parameter.

    Returns
    -------
    np.ndarray
        The cell count of each of the ``4 * nside - 1`` rings, counted from
        the north, int64.
    """
    j = np.arange(1, 4 * nside, dtype=np.int64)
    return np.where(j <= nside, 4 * j, np.where(j <= 3 * nside, 4 * nside, 4 * (4 * nside - j)))


def _ring_z(nside: int, rings: np.ndarray) -> np.ndarray:
    """The z = cos(theta) of a ring of a HEALPix grid (Górski et al. 2005, eq. 10-12).

    Parameters
    ----------
    nside : int
        The HEALPix resolution parameter.
    rings : np.ndarray
        The ring numbers, counted from the north, 1-based.

    Returns
    -------
    np.ndarray
        The sine of the centre latitude of every ring, float64.
    """
    j = np.asarray(rings, dtype=np.float64)
    n = float(nside)
    q = 3.0 * n * n
    south = 4.0 * n - j
    cap = 1.0 - j * j / q
    belt = 4.0 / 3.0 - 2.0 * j / (3.0 * n)
    polar = -(1.0 - south * south / q)
    return np.where(j <= n, cap, np.where(j <= 3.0 * n, belt, polar))


def _morton_axes(values: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """The two Morton axes of indices within a base cell of a HEALPix grid.

    Parameters
    ----------
    values : np.ndarray
        The nested indices within their base cell, below ``nside ** 2``, int64.

    Returns
    -------
    Tuple[np.ndarray, np.ndarray]
        ``(ix, iy)``, the bits of ``values`` dealt into the two axes, int64.
    """
    ix = np.zeros(values.shape, dtype=np.int64)
    iy = np.zeros(values.shape, dtype=np.int64)
    rest = values.astype(np.int64, copy=True)
    bit = 0
    while bool(np.any(rest)):
        ix |= (rest & 1) << bit
        rest >>= 1
        iy |= (rest & 1) << bit
        rest >>= 1
        bit += 1
    return ix, iy


def _analytic_centres(nside: int, scheme: str, index: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """The centres of the cells of a HEALPix grid, from the scheme's own formulae.

    The equal-area ring structure of Górski, Hivon, Banday et al. (2005), the
    nested indices dealt into it through their Morton position within the base
    cell; the same construction the eckit grid of a grid both can build
    iterates point for point.

    Parameters
    ----------
    nside : int
        The HEALPix resolution parameter.
    scheme : str
        ``"ring"`` or ``"nested"``.
    index : np.ndarray
        The cell indices, in the scheme, int64.

    Returns
    -------
    Tuple[np.ndarray, np.ndarray]
        The centre latitude, and the centre longitude in [0, 360), float64.
    """
    rows = _ring_rows(nside)
    starts = np.concatenate(([0], np.cumsum(rows)))

    if scheme == "nested":
        base, sub = np.divmod(index, nside * nside)
        ix, iy = _morton_axes(sub)
        ring = np.where(base < 4, 2 * nside - 1, np.where(base < 8, 3 * nside - 1, 4 * nside - 1)) - (ix + iy)
        meridian = np.where(
            base < 4,
            45.0 + 90.0 * base,
            np.where(base < 8, 90.0 * (base - 4), 45.0 + 90.0 * (base - 8)),
        )
        offset = (ix - iy) * (180.0 / rows[ring - 1])
    else:
        ring = np.searchsorted(starts, index, side="right")
        offset = (index - starts[ring - 1]) * (360.0 / rows[ring - 1])
        # the rings of the caps start half a cell east of their base meridian;
        # those of the equatorial belt alternate, to tile the diamonds
        belt = (ring > nside) & (ring <= 3 * nside) & ((ring + nside + 1) % 2 == 0)
        meridian = np.where(belt, 0.0, 180.0 / rows[ring - 1])

    lats = np.degrees(np.arcsin(np.clip(_ring_z(nside, ring), -1.0, 1.0)))
    lons = (meridian + offset) % 360.0

    return np.asarray(lats, dtype=np.float64), np.asarray(lons, dtype=np.float64)


def _subset_centres(mapping: HealpixMapping, index: np.ndarray) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """The centres of the cells a subset names, from eckit or from the scheme.

    Parameters
    ----------
    mapping : HealpixMapping
        The grid the index numbers.
    index : np.ndarray
        The cell indices, int64, of a grid too large to hold all of it here.

    Returns
    -------
    Optional[Tuple[np.ndarray, np.ndarray]]
        The centre latitudes and longitudes, fresh writable arrays; ``None``
        when the grid eckit builds does not hold the named cells.
    """
    if mapping.total <= _MAX_BUILT_CELLS:
        order = None if mapping.scheme == "ring" else mapping.scheme
        points = _cached_grid_points(mapping.grid, order)
        if points is None or int(index[-1]) >= points[0].size:
            return None
        # fancy indexing out of the cached arrays: already a fresh copy
        return points[0][index], points[1][index]

    return _analytic_centres(mapping.nside, mapping.scheme, index)


def cf_healpix_subset(mapping: Any, index_values: Any) -> Optional[HealpixSubset]:
    """Find what a CF ``healpix_index`` subset of a HEALPix grid is.

    The index holds the numbers the cells have on the sphere in the scheme of
    the mapping, and says by itself which part of it a file covers.

    Parameters
    ----------
    mapping : Any
        The grid the index numbers: what :func:`cf_healpix_grid` returns for
        the file's mapping.
    index_values : Any
        The ``healpix_index`` of every cell of the file, as a 1D array. CF
        recommends it to be strictly monotonic; this function detects an
        increasing sequence of integers, as the reduced Gaussian subset does,
        and rejects anything else.

    Returns
    -------
    HealpixSubset or None
        The full sphere with its gridspec, when the index names every cell of
        the grid; or a subset with the centre latitude and longitude of every
        named cell, in the order of the index. ``None`` when the mapping names
        no grid, or the index is not an increasing sequence of cell numbers of
        it (out of range, duplicated, decreasing, not integers).

    Notes
    -----
    An eckit HEALPix grid has no sub-area — an ``area`` in its spec is ignored
    and the grid keeps the whole sphere — so a subset of cells has no gridspec
    to carry and its points are all there is to hold them. The centres come
    from the eckit grid of the sphere for a grid small enough to build, and
    from the formulae of the scheme for a larger one (see
    :func:`_analytic_centres`); the two agree on every index eckit can build.
    """
    if not isinstance(mapping, HealpixMapping):
        return None

    index = _integer_row(index_values)
    if index is None:
        return None

    if not bool(np.all(np.diff(index) > 0)):
        return None
    if int(index[0]) < 0 or int(index[-1]) >= mapping.total:
        return None

    if index.size == mapping.total:
        # strictly increasing, all of them below the cell count: every cell of the grid
        return HealpixSubset(grid=mapping.grid, kind=FULL, spec=dict(mapping.spec))

    centres = _subset_centres(mapping, index)
    if centres is None:
        return None

    return HealpixSubset(grid=mapping.grid, kind=SUBSET, lats=centres[0], lons=centres[1])
