# (c) Copyright 2026 European Centre for Medium-Range Weather Forecasts (ECMWF).
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Recognition of NEMO ORCA grids among xarray lat/lon point fields.

A NEMO ocean model grid written to a NetCDF file carries its points as a pair
of 2D ``nav_lat``/``nav_lon`` fields and no CF grid mapping at all: nothing in
the file describes the grid, and the loader of this package treats such a
variable as an unstructured scatter of points. eckit-geo knows fifteen of the
NEMO grids natively, under the names ``ORCA2``, ``ORCA1``, ``ORCA025``,
``eORCA1`` and ``eORCA025``, each in the ``_T``, ``_U``, ``_V`` and ``_F``
arrangements of its Arakawa grid (a ``_W`` point field sits on the ``_T``
points, so it is recognised as the ``_T`` grid). Reading such a grid is worth
having: the eckit grid is a named one, and the regridding backends know the
ORCA grids natively.

The price of the knowledge is that the points of an eckit ORCA grid are not in
the catalogue: they are downloaded, 6 to 15 MB per grid, the first time their
``to_latlons()`` is called. This module therefore recognizes a grid in three
steps, each cheaper than the last, and only ever asks eckit for the points of
the single variant a grid can be:

1. the ``(y, x)`` shape of the two fields must be the shape of a known ORCA
   grid, which :func:`earthkit.geo.grids.xarray.orca_grid_spec` looks up in a
   table of :data:`ORCA_NAMES` — no eckit grid is built, and shapes are cheap;
2. the fields' latitudes and longitudes at seven interior points of that shape
   must match the fingerprint recorded in :data:`ORCA_FINGERPRINTS` for one of
   the variants of that shape: the fingerprint values are rounded to 1e-4
   degrees and the T/U/V/F variants of a grid sit some hundredth of a degree
   apart at every one of those points, so which variant the data is on is
   decided without asking eckit anything;
3. only that one variant's eckit points are fetched (downloading its atlas
   file if it is not cached yet) and checked against every point of the data:
   the :attr:`grid_spec` is returned only when the two agree, within
   :data:`_ORCA_MATCH_ATOL` degrees everywhere and within the looser
   :data:`_ORCA_FOLD_ATOL` latitudes on the northernmost row — the fold of a
   tripolar ORCA grid, where the atlas and the files of the same configuration
   have been measured to differ at their apex point by 0.03 degrees.

Anything that can go wrong ends the same way, and quietly: a shape no ORCA
grid has, coordinates disagreeing with every variant of the shape (or with no
variant, or with several of them), a coordinate which is not finite where the
fingerprint reads it, and no network to fetch the points over all leave
:func:`orca_grid_spec` returning ``None``, so the grid keeps the unstructured
treatment it has always had. In particular no exception ever escapes this
module, and no download is ever attempted for a grid which is not, on the
point check's word, that ORCA grid.
"""

from __future__ import annotations

import logging
from typing import Any, Dict, Optional, Tuple

import numpy as np

LOG = logging.getLogger(__name__)

# the coordinates, and the fingerprint, are matched this closely, in degrees:
# a file's own coordinates sit within 1e-5 of the atlas of its grid (measured
# on the ORCA025_T sample of sosaline_2d.nc), and the fingerprint values are
# stored rounded to 1e-4
_FINGERPRINT_ATOL = 1e-3

# the same, for every point of the full check ...
_ORCA_MATCH_ATOL = 1e-3

# ... except the latitudes of the northernmost row: the fold row of a tripolar
# ORCA grid has its apex point at a latitude the atlas and the NEMO files of the
# same configuration spell differently, 0.03 degrees apart on ORCA025_T
_ORCA_FOLD_ATOL = 0.1

# the ORCA grids eckit-geo 2.5 knows, by the (y, x) shape of their points, each
# with the four arrangements whose points this module can recognize: ``_W`` is
# left out because its points are the ``_T`` ones, and ORCA12/eORCA12 because a
# 74 MB atlas is not a grid to fetch on a guess
ORCA_NAMES: Dict[Tuple[int, int], Tuple[str, ...]] = {
    (149, 182): ("ORCA2_T", "ORCA2_U", "ORCA2_V", "ORCA2_F"),
    (292, 362): ("ORCA1_T", "ORCA1_U", "ORCA1_V", "ORCA1_F"),
    (332, 362): ("eORCA1_T", "eORCA1_U", "eORCA1_V", "eORCA1_F"),
    (1021, 1442): ("ORCA025_T", "ORCA025_U", "ORCA025_V", "ORCA025_F"),
    (1207, 1442): ("eORCA025_T", "eORCA025_U", "eORCA025_V", "eORCA025_F"),
}


# the (row, column) indices the fingerprint of a grid is read at, for its
# ``(ny, nx)`` shape: the quarter and three-quarter latitudes, on the quarter,
# middle and three-quarter longitudes. No boundary row or column takes part:
# the T/U/V/F arrangements coincide on the fold row and on the western and
# eastern edges of the domain, where nothing separates them
def _fingerprint_indices(ny: int, nx: int) -> Tuple[Tuple[int, int], ...]:
    """The seven interior ``(row, column)`` indices a fingerprint is read at.

    Parameters
    ----------
    ny : int
        The number of rows (the size of the latitude dimension) of the grid.
    nx : int
        The number of columns (the size of the longitude dimension) of the grid.

    Returns
    -------
    Tuple[Tuple[int, int], ...]
        The indices, in the order their values are stored in
        :data:`ORCA_FINGERPRINTS`.
    """
    return (
        (ny // 4, nx // 4),
        (ny // 4, 3 * nx // 4),
        (ny // 2, nx // 4),
        (ny // 2, nx // 2),
        (ny // 2, 3 * nx // 4),
        (3 * ny // 4, nx // 4),
        (3 * ny // 4, 3 * nx // 4),
    )


# the latitudes and longitudes, in that order, of every known variant at the
# seven indices of its shape: recorded from eckit-geo 2.5.0's own
# ``to_latlons()``, rounded to 1e-4 degrees. The worst separation of two
# variants of a shape, over the seven points, is 0.1176 degrees (eORCA025),
# some hundred times the tolerance they are matched at
ORCA_FINGERPRINTS: Dict[str, Tuple[Tuple[float, ...], Tuple[float, ...]]] = {
    "ORCA2_T": (
        (-48.758, -48.758, 0.5007, 0.5007, 0.5007, 51.715, 51.793),
        (167.9997, -9.9998, 167.9997, -100.0, -9.9998, 167.2425, -9.3319),
    ),
    "ORCA2_U": (
        (-48.758, -48.758, 0.5007, 0.5007, 0.5007, 51.7553, 51.7553),
        (168.9998, -8.9998, 168.9998, -99.0, -8.9998, 168.2869, -8.2869),
    ),
    "ORCA2_V": (
        (-48.0944, -48.0944, 0.7527, 0.7527, 0.7527, 52.375, 52.4566),
        (167.9995, -9.9995, 167.9995, -100.0, -9.9995, 167.1713, -9.2695),
    ),
    "ORCA2_F": (
        (-48.0944, -48.0944, 0.7527, 0.7527, 0.7527, 52.4172, 52.4172),
        (168.9995, -8.9995, 168.9995, -99.0, -8.9995, 168.2201, -8.2201),
    ),
    "ORCA1_T": (
        (-50.0592, -50.0592, 0.0, 0.0, 0.0, 50.4899, 50.4899),
        (162.5, -16.5, 162.5, -106.5, -16.5, 161.9738, -15.9738),
    ),
    "ORCA1_U": (
        (-50.0592, -50.0592, 0.0, 0.0, 0.0, 50.5046, 50.4745),
        (163.0, -16.0, 163.0, -106.0, -16.0, 162.4969, -15.4509),
    ),
    "ORCA1_V": (
        (-49.7371, -49.7371, 0.1667, 0.1667, 0.1667, 50.8302, 50.8302),
        (162.5, -16.5, 162.5, -106.5, -16.5, 161.9492, -15.9492),
    ),
    "ORCA1_F": (
        (-49.7371, -49.7371, 0.1667, 0.1667, 0.1667, 50.8453, 50.8145),
        (163.0, -16.0, 163.0, -106.0, -16.0, 162.4734, -15.4251),
    ),
    "eORCA1_T": (
        (-65.7033, -65.7033, -7.3714, -7.3714, -7.3714, 43.3502, 43.3502),
        (162.5, -16.5, 162.5, -106.5, -16.5, 162.3243, -16.3243),
    ),
    "eORCA1_U": (
        (-65.7033, -65.7033, -7.3714, -7.3714, -7.3714, 43.3582, 43.3417),
        (163.0, -16.0, 163.0, -106.0, -16.0, 162.8318, -15.8169),
    ),
    "eORCA1_V": (
        (-65.4968, -65.4968, -7.1145, -7.1145, -7.1145, 43.723, 43.723),
        (162.5, -16.5, 162.5, -106.5, -16.5, 162.3125, -16.3125),
    ),
    "eORCA1_F": (
        (-65.4968, -65.4968, -7.1145, -7.1145, -7.1145, 43.7314, 43.7142),
        (163.0, -16.0, 163.0, -106.0, -16.0, 162.8205, -15.8046),
    ),
    "ORCA025_T": (
        (-51.7923, -51.7923, 2.9986, 2.9986, 2.9986, 56.2081, 56.2181),
        (162.75, -17.0, 162.75, -107.0, -17.0, 161.7247, -15.9987),
    ),
    "ORCA025_U": (
        (-51.7923, -51.7923, 2.9986, 2.9986, 2.9986, 56.2131, 56.2131),
        (162.875, -16.875, 162.875, -106.875, -16.875, 161.8617, -15.8617),
    ),
    "ORCA025_V": (
        (-51.7149, -51.7149, 3.1235, 3.1235, 3.1235, 56.2871, 56.2971),
        (162.75, -17.0, 162.75, -107.0, -17.0, 161.7152, -15.9895),
    ),
    "ORCA025_F": (
        (-51.7149, -51.7149, 3.1235, 3.1235, 3.1235, 56.2921, 56.2921),
        (162.875, -16.875, 162.875, -106.875, -16.875, 161.8524, -15.8523),
    ),
    "eORCA025_T": (
        (-68.6914, -68.6936, -19.8411, -19.8411, -19.8411, 48.5766, 48.5828),
        (162.7496, -16.9998, 162.75, -107.0, -17.0, 162.3691, -16.6276),
    ),
    "eORCA025_U": (
        (-68.6915, -68.6936, -19.8411, -19.8411, -19.8411, 48.5797, 48.5797),
        (162.8746, -16.8748, 162.875, -106.875, -16.875, 162.4983, -16.4983),
    ),
    "eORCA025_V": (
        (-68.6458, -68.6481, -19.7235, -19.7235, -19.7235, 48.6638, 48.6701),
        (162.7496, -16.9998, 162.75, -107.0, -17.0, 162.3642, -16.6228),
    ),
    "eORCA025_F": (
        (-68.6458, -68.6481, -19.7235, -19.7235, -19.7235, 48.6669, 48.6669),
        (162.8746, -16.8748, 162.875, -106.875, -16.875, 162.4935, -16.4935),
    ),
}


def _dlon(lon: Any, other: Any) -> Any:
    """The distance between two longitudes, in degrees, taken modulo 360."""
    return np.abs((lon - other + 180.0) % 360.0 - 180.0)


def _fingerprint_match(name: str, lat: np.ndarray, lon: np.ndarray) -> bool:
    """Whether the coordinates sit on the grid ``name``, at the fingerprint points.

    Parameters
    ----------
    name : str
        The name of the ORCA variant to test.
    lat : np.ndarray
        The 2D latitudes of the data, in degrees, its row fastest.
    lon : np.ndarray
        The 2D longitudes of the data, in degrees, same shape as ``lat``.

    Returns
    -------
    bool
        True when every fingerprint point holds a finite coordinate of the data
        within :data:`_FINGERPRINT_ATOL` degrees of the variant's recorded one
        (longitudes modulo 360), False when any of them does not. A coordinate
        which is not finite, as in a file which masks the points it holds no
        value for, cannot vouch for the grid and fails the match.
    """
    lats, lons = ORCA_FINGERPRINTS[name]
    for (row, col), want_lat, want_lon in zip(_fingerprint_indices(*lat.shape), lats, lons):
        got_lat = float(lat[row, col])
        got_lon = float(lon[row, col])
        if not (np.isfinite(got_lat) and np.isfinite(got_lon)):
            return False
        if abs(got_lat - want_lat) > _FINGERPRINT_ATOL or float(_dlon(got_lon, want_lon)) > _FINGERPRINT_ATOL:
            return False
    return True


def _eckit_orca_latlons(name: str) -> Tuple[Tuple[int, int], Any, Any]:
    """The ``(shape, latitudes, longitudes)`` of the eckit-geo grid ``name``.

    The one place of this module where an eckit ORCA grid is built and its
    points fetched: only ever for a variant whose fingerprint the data matched,
    and only ever to check that variant. The points of an ORCA grid are not in
    the eckit catalogue: this call downloads them, once, on its first run; a
    failure to do so — no network, no catalogue entry — raises to
    :func:`orca_grid_spec`, which answers with no gridspec at all.

    Notes
    -----
    Only :attr:`~eckit.geo.Grid.shape` and :meth:`~eckit.geo.Grid.to_latlons`
    are read: the other members of an ORCA grid, ``order`` or ``x()`` among
    them, abort the interpreter on the eckit build this module was written
    against.
    """
    from eckit.geo import Grid

    grid = Grid({"grid": name})
    shape = (int(grid.shape[0]), int(grid.shape[1]))
    lat, lon = grid.to_latlons()
    return shape, lat, lon


def _points_match(name: str, lat: np.ndarray, lon: np.ndarray) -> bool:
    """Whether every point of the eckit grid ``name`` sits on the data's.

    Parameters
    ----------
    name : str
        The name of the ORCA variant to fetch and check.
    lat : np.ndarray
        The 2D latitudes of the data, in degrees, its row fastest.
    lon : np.ndarray
        The 2D longitudes of the data, same shape as ``lat``.

    Returns
    -------
    bool
        True when the eckit points can be fetched and every one of them sits
        within :data:`_ORCA_MATCH_ATOL` degrees of the data's own — the
        latitudes of the northernmost row, the fold of the tripolar grid,
        within the looser :data:`_ORCA_FOLD_ATOL` — False when they do not,
        when a coordinate of either side is not finite, and when eckit gives
        no points at all.
    """
    try:
        shape, ek_lat, ek_lon = _eckit_orca_latlons(name)
    except Exception:
        LOG.debug("ORCA: cannot fetch the points of %s", name, exc_info=True)
        return False

    if shape != lat.shape:
        LOG.debug("ORCA: %s is a %s grid, the data is a %s field", name, shape, lat.shape)
        return False

    ek_lat = np.asarray(ek_lat, dtype=np.float64).reshape(shape)
    ek_lon = np.asarray(ek_lon, dtype=np.float64).reshape(shape)

    if not (np.isfinite(ek_lat).all() and np.isfinite(ek_lon).all()):
        LOG.debug("ORCA: the eckit points of %s are not all finite", name)
        return False

    if not (np.isfinite(lat).all() and np.isfinite(lon).all()):
        LOG.debug("ORCA: the data holds a coordinate which is not finite: %s cannot vouch for it", name)
        return False

    dlon = _dlon(ek_lon, lon)
    if not bool((dlon <= _ORCA_MATCH_ATOL).all()):
        return False

    dlat = np.abs(ek_lat - lat)
    if not bool((dlat[:-1] <= _ORCA_MATCH_ATOL).all()):
        return False

    # the fold row keeps its own, looser tolerance: see _ORCA_FOLD_ATOL
    return bool((dlat[-1] <= _ORCA_FOLD_ATOL).all())


def orca_grid_spec(lat: Any, lon: Any) -> Optional[Dict[str, str]]:
    """Recognize a pair of 2D lat/lon fields as a known NEMO ORCA grid.

    Parameters
    ----------
    lat : Any
        The 2D latitudes of the grid, in degrees, laid out the way the data
        holds them: its row (the y dimension) fastest, as an array read from
        a NEMO file is.
    lon : Any
        The 2D longitudes of the grid, in degrees, same shape as ``lat``.

    Returns
    -------
    Dict[str, str] or None
        ``{"grid": name}`` for the variant the coordinates were recognized
        as, or ``None``: for a field of a shape no known ORCA grid has, for
        coordinates which agree with none of its variants, or with more than
        one of them, and when eckit cannot produce the points to check the one
        candidate against. Nothing here ever raises, and no eckit grid is
        built nor fetched unless the data's shape and fingerprint name it.

    See Also
    --------
    earthkit.geo.grids.xarray.orca
        How the recognition works, and what it costs.
    """
    try:
        lat = np.asarray(lat, dtype=np.float64)
        lon = np.asarray(lon, dtype=np.float64)

        if lat.ndim != 2 or lon.shape != lat.shape:
            return None

        names = ORCA_NAMES.get(tuple(lat.shape))
        if names is None:
            return None

        candidates = [name for name in names if _fingerprint_match(name, lat, lon)]
        if len(candidates) != 1:
            if len(candidates) > 1:
                LOG.debug("ORCA: the fingerprint of %s matches %s of a shape: cannot tell", lat.shape, candidates)
            return None

        (name,) = candidates
        if not _points_match(name, lat, lon):
            LOG.debug("ORCA: the data sits on the shape and fingerprint of %s but not on its points", name)
            return None

        return {"grid": name}
    except Exception:
        LOG.debug("ORCA: recognition failed", exc_info=True)
        return None
