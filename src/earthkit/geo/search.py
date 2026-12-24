# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Search for the grid points nearest to a set of target locations.

:func:`nearest` determines the grid ``data`` is defined on, whatever the data
type, and searches that grid for the points nearest to the targets, returning
their indices. :func:`nearest_values` performs the same search, but also reads
the data: it returns the values of ``data`` at the points it found, for every
(grid, values) part of it. Unlike
:func:`~earthkit.geo.grids._regrid.regrid.regrid`, no backend is involved.

.. warning::

    ``nearest`` and ``nearest_values`` are an **experimental feature**: their
    interface and their results may change without notice. Every call gives an
    ``ExperimentalWarning``.

    To silence the warning in your code, filter the warning class:

    .. code-block:: python

        import warnings

        from earthkit.utils.decorators import ExperimentalWarning

        warnings.filterwarnings("ignore", category=ExperimentalWarning)

    You can also set the environment variable
    ``PYTHONWARNINGS="ignore:earthkit experimental:"``.

``radius`` and ``k`` are validated but ignored for now: the search is emulated
by :func:`_search_nearest`, which finds the single nearest grid point of each
target with :func:`~earthkit.geo.distance.nearest_point_haversine`, so the
result is always the ``k=1`` form described in the Returns section of
:func:`nearest`.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, TypeAlias

import numpy as np
from earthkit.utils.decorators import experimental

if TYPE_CHECKING:
    from eckit.geo import Grid

ArrayLike: TypeAlias = Any


def _validate_nearest_args(caller: str, target_latlons: ArrayLike, radius, k):
    """Check the shared arguments of :func:`nearest` and :func:`nearest_values`.

    ``caller`` only names the public function in the error messages.
    ``target_latlons`` must be an ordered (latitudes, longitudes) pair: a
    tuple, list or NumPy array (not a string or bytes) with two items, which
    are flattened to 1-D float arrays of equal length. ``radius`` is converted
    to a float number of metres (or None), and ``k`` must be an integer greater
    than or equal to 1, or None when a ``radius`` is given (meaning all the
    points within that radius).

    Returns
    -------
    Tuple[np.ndarray, np.ndarray, float or None, int or None]
        The flattened latitudes and longitudes, and the validated radius and k.
    """
    # Only ordered containers can be a (latitudes, longitudes) pair: a dict or
    # a set would silently give its keys, in arbitrary order, as the targets.
    if isinstance(target_latlons, (str, bytes)) or not isinstance(target_latlons, (Sequence, np.ndarray)):
        raise ValueError(f"{caller}(): target_latlons must be a (latitudes, longitudes) pair, got {target_latlons!r}")

    try:
        target_latitudes, target_longitudes = target_latlons
    except (TypeError, ValueError) as e:
        raise ValueError(
            f"{caller}(): target_latlons must be a (latitudes, longitudes) pair, got {target_latlons!r}"
        ) from e

    latitudes = np.asarray(target_latitudes, dtype=float).ravel()
    longitudes = np.asarray(target_longitudes, dtype=float).ravel()

    if latitudes.size != longitudes.size:
        raise ValueError(
            f"{caller}(): the latitudes and longitudes in target_latlons must have the same number of "
            f"elements, got {latitudes.size} and {longitudes.size}"
        )

    if radius is not None:
        try:
            radius = float(radius)
        except (TypeError, ValueError) as e:
            raise ValueError(f"{caller}(): radius must be None or a number of metres, got {radius!r}") from e
        if not radius >= 0:
            raise ValueError(f"{caller}(): radius must be greater than or equal to 0 (m), got {radius!r}")

    if k is None:
        if radius is None:
            raise ValueError(f"{caller}(): k cannot be None unless a radius is given (it means all points in radius)")
    elif isinstance(k, bool) or not isinstance(k, (int, np.integer)):
        raise ValueError(f"{caller}(): k must be an integer greater than or equal to 1, or None, got {k!r}")
    elif k < 1:
        raise ValueError(f"{caller}(): k must be greater than or equal to 1, got {k}")

    return latitudes, longitudes, radius, k


def _search_nearest(grid: Grid, target_latitudes: np.ndarray, target_longitudes: np.ndarray, radius, k: int | None):
    """Search ``grid`` for the points nearest to each target location.

    This is the one step :func:`nearest` and :func:`nearest_values` delegate
    the search to, and it is an **emulation** for now: the underlying
    ``eckit.geo.Grid.search`` does not work yet, so it is not called. Instead,
    :func:`~earthkit.geo.distance.nearest_point_haversine` finds the single
    nearest point of each target among all the grid points, on the haversine
    (spherical) Earth. ``radius`` and ``k`` are accepted but ignored, and the
    result is always the ``k=1`` form described in the Returns section of
    :func:`nearest`. This is the single place to refine once ``Grid.search``
    works: it then has to turn the real search result into the index arrays
    described there.

    Parameters
    ----------
    grid: eckit.geo.Grid
        The grid to search.
    target_latitudes: ndarray
        Latitudes of the targets (degrees), 1-D float array.
    target_longitudes: ndarray
        Longitudes of the targets (degrees), 1-D float array, same length as
        ``target_latitudes``.
    radius: float or None
        Search radius (m), or None for no limit. Accepted but ignored for now.
    k: int or None
        Number of nearest points to find for each target. Accepted but ignored
        for now.

    Returns
    -------
    ndarray
        1-D array of integer dtype (``np.intp``) with the indices of the
        nearest grid points, one per target, indexing the points of the grid in
        its own point order. Empty (but still of integer dtype) when there is
        no target.

    """
    from earthkit.geo.distance import nearest_point_haversine

    grid_latlons = tuple(np.asarray(a, dtype=float) for a in grid.to_latlons())
    indices, _ = nearest_point_haversine((target_latitudes, target_longitudes), grid_latlons)

    # nearest_point_haversine returns a float64 array for empty targets, so cast: indices must be integers
    return np.asarray(indices, dtype=np.intp)


@experimental
def nearest(
    data: Any,
    target_latlons: ArrayLike,
    radius: float | None = None,
    k: int | None = 1,
    in_grid: dict | str | Grid | None = None,
) -> np.ndarray | list[np.ndarray]:
    r"""Find the grid points of ``data`` nearest to the target locations.

    The grid ``data`` is defined on is determined with
    :func:`~earthkit.geo.grids._data.get_grid_from_data`, and that grid
    is then searched for the ``k`` points nearest to each target. Only the grid
    is used: the values in ``data`` are not read or changed, and no regridding
    backend is involved. To get the values at the points found, use
    :func:`nearest_values`.

    Parameters
    ----------
    data: Any
        The data defining the grid to search. The supported data types are:

        - a NumPy :class:`numpy.ndarray` of the right size (a plain array
          carries no grid information, so ``in_grid`` must be given)
        - an earthkit-data :py:class:`~earthkit.data.core.fieldlist.FieldList`
          or :py:class:`~earthkit.data.core.field.Field`
        - an :class:`xarray.DataArray` or :class:`xarray.Dataset`
        - a GRIB message as :py:class:`bytes` or an :class:`io.BytesIO` object
        - a grid spec :class:`dict` or :class:`str` (e.g. ``{"grid": [10, 10]}``)
        - a ``Grid`` object (``eckit.geo.Grid``)

    target_latlons: pair of array-like
        The target locations, as an ordered (latitudes, longitudes) pair: a
        tuple, list or 2 x N NumPy array whose first item gives the latitudes
        (degrees) and whose second item the longitudes (degrees), each flattened
        to a 1-D float array. The two items must have the same number of
        elements.
    radius: float or None, optional
        Maximum distance from a target to its nearest points (m). None (the
        default) means no limit. Must be greater than or equal to 0 when given.
        Validated but ignored for now (see Notes).
    k: int or None, optional
        Number of nearest grid points to find for each target (default: 1).
        Must be an integer greater than or equal to 1, or None to mean all the
        points within ``radius``, which then must be given. Validated but
        ignored for now (see Notes).
    in_grid: dict|str|Grid|None, optional
        The grid to search. It takes precedence over, and therefore overrides,
        any grid found in ``data``. It is required when ``data`` is a plain
        NumPy array and must not be given when ``data`` is already a grid or a
        grid spec.

    Returns
    -------
    ndarray or list of ndarray
        The indices of the nearest grid points, indexing the points of the grid
        in its own point order:

        - a 1-D :class:`numpy.ndarray` of integer indices of length the number
          of targets, one index per target, when ``k`` is 1;
        - otherwise a :class:`list` with one array per target, holding the
          indices of its ``k`` nearest points (or of all the points found
          within ``radius``, which may be none at all).

    Notes
    -----
    ``radius`` and ``k`` are validated but ignored for now: the search is
    emulated by :func:`_search_nearest`, which finds the single nearest grid
    point of each target with
    :func:`~earthkit.geo.distance.nearest_point_haversine`, so the result is
    always the ``k=1`` form. The emulation is the single place to refine once
    the ``eckit.geo.Grid.search`` it is meant to use works.

    Examples
    --------
    Find the nearest point of a 10 degree regular lat/lon grid (684 points) to
    two targets. The array stands for the data, and its grid is given with
    ``in_grid``:

    .. code-block:: python

        >>> import numpy as np
        >>> from earthkit.geo.search import nearest
        >>> nearest(np.zeros(684), ([50.0, -35.0], [10.0, 140.0]), in_grid={"grid": [10, 10]})
        array([145, 446])

    A grid spec or a ``Grid`` object can be given as the ``data`` directly.
    ``radius`` and ``k`` are accepted but ignored for now, so this gives the
    same single nearest point per target:

    .. code-block:: python

        >>> from earthkit.geo.search import nearest
        >>> nearest({"grid": [10, 10]}, ([50.0], [10.0]), radius=1e6, k=3)
        array([145])

    """
    latitudes, longitudes, radius, k = _validate_nearest_args("nearest", target_latlons, radius, k)

    from earthkit.geo.grids._data import get_grid_from_data

    grid = get_grid_from_data(data, in_grid=in_grid)

    return _search_nearest(grid, latitudes, longitudes, radius, k)


@experimental
def nearest_values(
    data: Any,
    target_latlons: ArrayLike,
    radius: float | None = None,
    k: int | None = 1,
    in_grid: dict | str | Grid | None = None,
    in_dims: str | list[str] | tuple[str, ...] | None = None,
) -> Any:
    r"""Return the values of ``data`` at the grid points nearest to the targets.

    Each (grid, values) part of ``data`` is searched for the ``k`` points
    nearest to each target (the same search :func:`nearest` performs, see its
    Notes for the current haversine emulation), and the values of that part at
    the points found are returned. Parts sharing a grid share the search: it is
    done once per grid. No regridding backend is involved, and ``data`` itself
    is not changed.

    Parameters
    ----------
    data: Any
        The data to take the values from. The supported data types are the ones
        of :func:`~earthkit.geo.grids._data.map_values_from_data`:

        - a NumPy :class:`numpy.ndarray` whose LAST axis holds the points of
          its grid (a plain array carries no grid information, so ``in_grid``
          must be given; leading dimensions such as time or level are kept)
        - an earthkit-data :py:class:`~earthkit.data.core.fieldlist.FieldList`
          or :py:class:`~earthkit.data.core.field.Field`, whose values are read
          per field, flattened to the field's grid points (fields on different
          grids are supported)
        - an :class:`xarray.DataArray` or :class:`xarray.Dataset`, whose values
          are read per geographical variable, with the geographical dimensions
          flattened to the last axis
        - a GRIB message as :py:class:`bytes` or an :class:`io.BytesIO` object

        A grid spec :class:`dict` or :class:`str`, and a ``Grid`` object,
        describe points but carry no values: they raise a :class:`ValueError`.
        Use :func:`nearest` to search a grid directly.

    target_latlons: pair of array-like
        The target locations, as an ordered (latitudes, longitudes) pair: a
        tuple, list or 2 x N NumPy array whose first item gives the latitudes
        (degrees) and whose second item the longitudes (degrees), each flattened
        to a 1-D float array. The two items must have the same number of
        elements.
    radius: float or None, optional
        Maximum distance from a target to its nearest points (m). None (the
        default) means no limit. Must be greater than or equal to 0 when given.
        Validated but ignored for now (see Notes).
    k: int or None, optional
        Number of nearest grid points to find for each target (default: 1).
        Must be an integer greater than or equal to 1, or None to mean all the
        points within ``radius``, which then must be given. Validated but
        ignored for now (see Notes).
    in_grid: dict|str|Grid|None, optional
        The grid to look the data up on. It takes precedence over, and
        therefore overrides, the grids found in ``data``, and is then used for
        every part of it. It is required when ``data`` is a plain NumPy array.
    in_dims: str|list[str]|tuple[str, ...]|None, optional
        The names of the geographical dimensions of an :class:`xarray.Dataset`
        or :class:`xarray.DataArray` (as a string for a single dimension). It
        takes precedence over the dimensions detected from the data, and every
        variable that has them is used. The order matters: it is the order in
        which the dimensions are flattened into the grid's point order, so it
        must match the order of the points of the grid (of ``in_grid`` when it
        is given). Only supported for xarray data: with any other data type a
        :class:`ValueError` is raised.

    Returns
    -------
    Any
        The values of ``data`` at the nearest grid points, in a container
        mirroring the structure of ``data``:

        - an ndarray, a Field, a GRIB message and a DataArray each give the
          single result for their one (grid, values) part: with ``k`` 1 a
          :class:`numpy.ndarray` shaped like the part, with its grid axis
          replaced by one entry per target;
        - a FieldList gives a :class:`list` with one such result per field, in
          field order, even when all the fields share a grid (fields on
          different grids can give results of different shapes);
        - an xarray Dataset gives a :class:`dict` keyed by variable name,
          covering the geographical variables selected by the loader
          (auxiliary, non-geographical variables are skipped).

        With ``k`` greater than 1, or a ``radius`` and ``k=None``, each result
        is instead a :class:`list` with one array per target, holding the
        values at its ``k`` nearest points (or at all the points found within
        ``radius``, which may be none at all); the per-target arrays may have
        different lengths (they are not stacked).

    Raises
    ------
    ValueError
        If the targets, ``radius`` or ``k`` are invalid (see the parameters),
        if ``data`` is a grid spec or a ``Grid`` and so has no values, if
        ``data`` is a NumPy array and ``in_grid`` is missing or does not match
        the size of its last axis, if ``data`` is of an unsupported type, or if
        ``in_dims`` is given and ``data`` is not xarray data.

    Notes
    -----
    ``radius`` and ``k`` are validated but ignored for now: the search is
    emulated by :func:`_search_nearest`, which finds the single nearest grid
    point of each target with
    :func:`~earthkit.geo.distance.nearest_point_haversine`, so every result is
    always the ``k=1`` form. The indices are memoised per grid (``grid.uid``)
    within one call, so parts sharing a grid are searched only once. Empty
    targets are valid and give empty results.

    Examples
    --------
    Values at the nearest point of a 10 degree regular lat/lon grid (684
    points) to two targets, on a plain array whose grid is given with
    ``in_grid``:

    .. code-block:: python

        >>> import numpy as np
        >>> from earthkit.geo.search import nearest_values
        >>> nearest_values(np.arange(684.0), ([50.0, -35.0], [10.0, 140.0]), in_grid={"grid": [10, 10]})
        array([145., 446.])

    The grid points are on the last axis; a leading dimension (e.g. time) is
    kept:

    .. code-block:: python

        >>> data = np.arange(2 * 684.0).reshape(2, 684)
        >>> nearest_values(data, ([50.0], [10.0]), in_grid={"grid": [10, 10]})
        array([[145.],
               [829.]])

    For an xarray dataset whose geographical dimensions are not (or should not
    be) detected from the data, ``in_dims`` names them explicitly, in the order
    in which they are flattened into the point order of the grid (the result is
    a dict keyed by variable name; xarray data only):

    .. code-block:: python

        >>> import xarray as xr  # doctest: +SKIP
        >>> ds = xr.Dataset({"t": (("row", "col"), np.arange(684.0).reshape(19, 36))})  # doctest: +SKIP
        >>> nearest_values(  # doctest: +SKIP
        ...     ds, ([50.0], [10.0]), in_grid={"grid": [10, 10]}, in_dims=["row", "col"]
        ... )
        {'t': array([145.])}  # doctest: +SKIP

    """
    latitudes, longitudes, radius, k = _validate_nearest_args("nearest_values", target_latlons, radius, k)

    from earthkit.geo.grids._data import map_values_from_data

    indices_per_grid = {}

    def func(grid, values):
        try:
            indices = indices_per_grid[grid.uid]
        except KeyError:
            indices = _search_nearest(grid, latitudes, longitudes, radius, k)
            indices_per_grid[grid.uid] = indices

        if isinstance(indices, (list, tuple)):
            # The list form of the contract: one index array per target, which
            # may have different lengths (ragged), so the gathered values stay
            # in a list and are not stacked.
            return [values[..., i] for i in indices]

        return values[..., indices]

    return map_values_from_data(data, func, in_grid=in_grid, in_dims=in_dims)
