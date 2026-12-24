# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Areas of the grid boxes of an Xarray DataArray or Dataset.

Private implementation of the Xarray branch of
:func:`earthkit.geo.grids.grid_box_areas` (issue #181). The grid of every data
variable of the object is detected with
:func:`earthkit.geo.grids.xarray.variables`, its areas are computed once per
distinct grid, and they are handed back on the dimensions and coordinates of
the variable they belong to.

``xarray`` is imported lazily, inside the functions which need it: it is an
optional dependency, and an object of its classes can only exist when the
package is already loaded. Like the rest of ``earthkit.geo.grids``, this module
never imports ``earthkit.data``.
"""

from __future__ import annotations

from typing import Any, Dict, List, Tuple

import numpy as np

# The name of the only area variable of a result, and the prefix of the names of
# the several ones a multi-grid result holds (see :func:`grid_box_areas_xarray`).
AREA_NAME = "grid_box_area"

# The units of the area variables added to their attributes.
AREA_UNITS = "m2"

# The CF standard name of the area variables added to their attributes.
AREA_STANDARD_NAME = "cell_area"


def _no_grid_message(data: Any) -> str:
    """The error message for an xarray object which holds no geographical variable.

    Parameters
    ----------
    data : xr.DataArray or xr.Dataset
        The object :func:`grid_box_areas_xarray` was given.

    Returns
    -------
    str
        A message naming what a variable needs to be placed on a grid.
    """
    name = getattr(data, "name", None)
    what = f"{type(data).__name__} named {name!r}" if name is not None else f"{type(data).__name__}"
    return (
        f"grid_box_areas found no geographical variable in the {what}. A variable is placed on a "
        "grid by two of its dimensions, indexed by latitudes and longitudes or x and y "
        "coordinates, or by a CF grid mapping of a reduced Gaussian or HEALPix grid, or by "
        "per-point latitudes and longitudes. Variables another variable declares as "
        "coordinates, bounds, climatology or grid mapping are auxiliary: they describe data, "
        "they are not measured as data of their own."
    )


def _grid_box_areas(grid: Any, what: str) -> np.ndarray:
    """The area of every grid box of an eckit grid, in m2, in the order of its points.

    The areas come from ``_grid_box_areas_of``, the undecorated body of
    :func:`earthkit.geo.grids.array.grid_box_areas`, which asks MIR and puts
    the boxes on the points of the grid whatever scanning order the grid
    has and whatever part of a bigger grid it is: a grid MIR computes no boxes
    for, a projected (``regular_xy``), a rotated or a scattered (``unstructured``)
    one, is reported here as a ``ValueError``.

    Parameters
    ----------
    grid : eckit.geo.Grid
        The grid whose grid boxes are measured.
    what : str
        How to name ``grid``'s owner in an error message.

    Returns
    -------
    numpy.ndarray
        The float64 areas in m2, flat, in the order of the points of ``grid``.

    Raises
    ------
    ValueError
        If the areas of ``grid`` cannot be computed.
    """
    from .array import _grid_box_areas_of

    try:
        # the undecorated body of the array function, so that this internal
        # step does not add an experimental warning to the user's call
        return np.asarray(_grid_box_areas_of(grid), dtype=np.float64).reshape(-1)
    except Exception as first:
        raise ValueError(
            f"grid_box_areas cannot compute the grid box areas of {what}, which sits on a "
            f"{grid.type} grid: {first}. MIR computes the grid box of every point of a regular "
            "or reduced latitudes/longitudes, regular or reduced Gaussian or HEALPix grid, "
            "whole or taken as an area of one; it computes none of a projected (regular_xy), "
            "rotated or scattered (unstructured) grid."
        ) from first


def _areas_of_variable(variable: Any) -> Any:
    """The grid box areas of one loaded variable, on the dimensions of that variable.

    Parameters
    ----------
    variable : :class:`earthkit.geo.grids.xarray.loader.Variable`
        The variable, with its detected ``ek_grid``, ``geo_dims``, ``point_order``
        and ``repeated_lon_dim``.

    Returns
    -------
    xr.DataArray
        The areas in m2, named after the variable, held along the variable's grid
        dimensions, in the order the variable holds them, with the coordinates of
        the variable which index none but those dimensions, the ``units``
        attribute ``"m2"`` and the ``standard_name`` attribute ``"cell_area"``.
        The array numbers the points of the variable as the
        variable does: a repeated longitude column is padded back, and the points
        of a CF reduced Gaussian sub-area are put back into the order the file
        holds them in.

    Raises
    ------
    ValueError
        If the grid or its dimensions cannot be determined, or do not match the
        dimensions of the variable.
    """
    import xarray as xr

    var = variable.variable
    grid = variable.ek_grid
    geo_dims = list(variable.geo_dims or [])
    what = f"variable {var.name!r}" if var.name is not None else "an unnamed variable"

    if grid is None:
        raise ValueError(f"grid_box_areas could not determine the grid of {what}")
    if not geo_dims:
        raise ValueError(
            f"grid_box_areas could not determine the grid dimensions of {what}: its grid is a "
            f"{grid.type} one and none of the dimensions of the variable indexes it"
        )
    if len(geo_dims) != len(grid.shape):
        raise ValueError(
            f"grid_box_areas found {len(geo_dims)} grid dimensions {geo_dims} of {what} where its "
            f"{grid.type} grid is indexed by {len(grid.shape)}"
        )

    areas = _grid_box_areas(grid, what)

    if variable.point_order is not None:
        if len(geo_dims) != 1:
            raise ValueError(
                f"grid_box_areas found {what} reordered onto its grid along a single dimension, "
                f"while its grid dimensions are {geo_dims}"
            )
        # the areas number the points of the grid; the values of the variable are
        # taken to that order by point_order, so they come back by its inverse
        # (see earthkit.geo.grids.xarray.grid.ReducedGaussianGrid.point_order)
        areas = areas[np.argsort(np.asarray(variable.point_order, dtype=np.int64).reshape(-1))]

    # the sizes of the grid dimensions of the variable: a grid which leaves a
    # repeated column of longitudes out of its points is one narrower there
    sizes = tuple(int(var.sizes[dim]) if dim in var.sizes else -1 for dim in geo_dims)
    if -1 in sizes:
        missing = [dim for dim, size in zip(geo_dims, sizes) if size < 0]
        raise ValueError(
            f"grid_box_areas found the grid dimensions {missing} of {what} indexing none of its "
            f"dimensions {list(var.dims)}"
        )

    repeated = variable.repeated_lon_dim
    trimmed = list(sizes)
    if repeated is not None:
        if repeated not in geo_dims:
            raise ValueError(
                f"grid_box_areas found {what} repeating a column of longitudes along {repeated!r}, "
                f"which is none of its grid dimensions {geo_dims}"
            )
        trimmed[geo_dims.index(repeated)] -= 1

    if tuple(trimmed) != tuple(int(size) for size in grid.shape):
        raise ValueError(
            f"grid_box_areas found {what} indexed by {dict(zip(geo_dims, sizes))} along its grid "
            f"dimensions while its {grid.type} grid has {tuple(grid.shape)} points"
        )

    shape = tuple(trimmed)
    areas = areas.reshape(shape)
    if repeated is not None:
        # the last column of the input sits on the first meridian again, the grid
        # counts it as that meridian: its boxes are the ones of the first column
        axis = geo_dims.index(repeated)
        areas = np.concatenate([areas, np.take(areas, [0], axis=axis)], axis=axis)

    # the order of the grid dimensions of the variable itself, which the loader
    # has normalised to (lat, lon) or (y, x) when reading the grid
    dimensions = [dim for dim in var.dims if dim in set(geo_dims)]
    order = tuple(geo_dims.index(dim) for dim in dimensions)
    data = xr.DataArray(
        np.asarray(areas.transpose(order)),
        dims=dimensions,
        name=var.name,
        attrs={"units": AREA_UNITS, "standard_name": AREA_STANDARD_NAME},
    )
    return data.assign_coords(_grid_coords(var, dimensions))


def _grid_coords(var: Any, dimensions: List[Any]) -> Dict[Any, Any]:
    """The coordinates of a variable which describe its grid and nothing else.

    Parameters
    ----------
    var : xr.DataArray
        The variable the areas are computed for.
    dimensions : List[Hashable]
        The grid dimensions of ``var``, in the order of the result.

    Returns
    -------
    Dict[Hashable, xr.DataArray]
        The coordinates of ``var`` indexed by grid dimensions only, and the scalar
        coordinate of the CF grid mapping which names its grid. A coordinate of
        another dimension, a time or a level for instance, describes a dimension
        the areas do not have, and a scalar coordinate of anything else says
        nothing about the grid.
    """
    mapping = str(var.attrs.get("grid_mapping", "")).split()
    coords = {}
    for name in var.coords:
        coord = var.coords[name]
        if coord.dims:
            if not set(coord.dims) <= set(dimensions):
                continue
        elif name not in mapping:
            continue
        coords[name] = coord
    return coords


def grid_box_areas_xarray(data: Any) -> Any:
    """Return the area of every grid box of an Xarray object, in square metres.

    The grid of every data variable of ``data`` is detected from its coordinates
    and CF metadata (see :func:`earthkit.geo.grids.xarray.variables`), the areas
    of that grid come from :func:`earthkit.geo.grids.grid_box_areas` once, and
    they are laid out along the dimensions and coordinates of the variable which
    showed them.

    Parameters
    ----------
    data : xarray.DataArray or xarray.Dataset
        The object whose grid boxes are measured. A Dataset is first prepared
        with :func:`earthkit.geo.grids.xarray.promote_grid_mappings`, so that a
        variable of a projected or CF-indexed grid keeps its grid mapping; a
        DataArray cannot be: a grid mapping is a variable of the dataset, so
        promote the mappings, or open the file with ``decode_coords="all"``,
        before selecting the array. Auxiliary variables -- those another
        variable names under ``coordinates``, ``bounds``, ``climatology`` or
        ``grid_mapping`` -- describe data and are not measured as data of their
        own, and a variable which cannot be placed on a grid is left out.

    Returns
    -------
    xarray.DataArray or xarray.Dataset
        A DataArray named ``grid_box_area`` for a DataArray, and for a Dataset
        one area variable per distinct grid: ``grid_box_area`` when the variables
        of the dataset all sit on the same grid, and ``grid_box_area_<name>``
        for each grid otherwise, ``<name>`` being the first variable of the
        dataset which sits on it.

        An area variable holds the float64 areas in m2, with the ``units``
        attribute ``"m2"`` and the CF ``standard_name`` attribute
        ``"cell_area"``, along the grid dimensions of the variable it was
        computed from, in the order that variable holds them, and carries its
        grid coordinates only: no time or level dimension travels into the
        result. A global grid whose longitude axis repeats its first meridian is
        measured on the grid, then padded back to the width of the input, the
        repeated column holding the areas of the first one.

    Raises
    ------
    TypeError
        If ``data`` is neither an ``xarray.Dataset`` nor an
        ``xarray.DataArray``.
    ValueError
        If ``data`` holds no variable which can be placed on a grid, or if a grid
        MIR computes no grid boxes for is found in it -- a projected
        (``regular_xy``), a rotated or a scattered (``unstructured``) grid -- or
        if the points of a grid do not number the dimensions of its variable.

    Notes
    -----
    The areas are the grid boxes of the grid the variable sits on, computed by
    MIR on its Earth radius of 6371229 m: their sum over a global grid is the
    surface of that sphere, ``4 * pi * R**2``.

    Variables which share a grid share one computation, and only the first of
    them gives the result its layout: when several variables on one grid index
    it with different dimension names, or in a different order, the area
    variable follows the first of them, because one grid has one set of points.

    MIR answers point by point for most grids, but not for all of them: it
    always lists the boxes of a regular latitudes/longitudes or Gaussian grid
    north to south and west to east, whatever the scanning order of the grid, and
    it does not number the boxes of a sub-area point by point. In both cases the
    boxes are taken from a grid MIR does measure -- the same grid in its
    canonical order, or the whole grid a sub-area is cut from -- and each point
    of the input's grid gets the box of the point which sits in its place: the
    sum over such a grid is the area of the sphere covered by its grid boxes, not
    the area of the domain itself. See :func:`earthkit.geo.grids.grid_box_areas`.

    Examples
    --------
    >>> import xarray as xr  # doctest: +SKIP
    >>> from earthkit.geo.grids._grid_box_areas.xarray import grid_box_areas_xarray  # doctest: +SKIP
    >>> ds = xr.open_dataset("t2m.nc")  # doctest: +SKIP
    >>> areas = grid_box_areas_xarray(ds["t2m"])  # doctest: +SKIP
    >>> areas.dims  # doctest: +SKIP
    ('latitude', 'longitude')
    >>> float(areas.sum())  # doctest: +SKIP
    510101140207791.6
    """
    import xarray as xr

    from ..xarray.loader import promote_grid_mappings, variables

    if isinstance(data, xr.Dataset):
        # a grid mapping is a variable of the dataset: making it a coordinate of
        # it lets every variable of the dataset keep the grid which places it
        ds = promote_grid_mappings(data)
        single = False
    elif isinstance(data, xr.DataArray):
        # the name of the array only serves to report the variable in an error:
        # the result of a DataArray is always named "grid_box_area"
        ds = data.to_dataset(name=str(data.name) if data.name is not None else AREA_NAME)
        single = True
    else:
        raise TypeError(
            f"grid_box_areas needs an xarray DataArray or Dataset, got {type(data).__name__}: this "
            "branch of grid_box_areas is the Xarray one"
        )

    found = variables(ds)
    if not found:
        raise ValueError(_no_grid_message(data))

    # one area variable per distinct grid, in the order the grids first appear:
    # the uid of an eckit Grid identifies its points, so variables sharing a grid
    # share one computation and one layout (the first variable's)
    entries: List[Tuple[Any, Any]] = []
    seen: Dict[Any, int] = {}
    for variable in found:
        key = _grid_key(variable.ek_grid)
        if key in seen:
            continue
        seen[key] = len(entries)
        entries.append((variable.name, _areas_of_variable(variable)))

    if single:
        return entries[0][1].rename(AREA_NAME)

    if len(entries) == 1:
        names = [AREA_NAME]
    else:
        names = [f"{AREA_NAME}_{name}" for name, _ in entries]

    try:
        return xr.Dataset({name: areas.rename(name) for name, (_, areas) in zip(names, entries)})
    except ValueError as error:
        raise ValueError(
            f"grid_box_areas cannot hold the areas of the grids of the dataset in one dataset: "
            f"two of them index their dimensions differently ({error}). Ask for the areas of one "
            "variable at a time instead, e.g. grid_box_areas_xarray(ds['t2m'])."
        ) from error


def _grid_key(grid: Any) -> Any:
    """The key which tells two grids of an eckit Grid object apart.

    Parameters
    ----------
    grid : eckit.geo.Grid or None
        The grid to key.

    Returns
    -------
    Any
        The ``uid`` of the grid, which is the same for two grids holding the same
        points, or the spec of the grid as a JSON string for a grid which names no
        ``uid``, or None for no grid at all.
    """
    if grid is None:
        return None
    uid = getattr(grid, "uid", None)
    if uid is not None:
        return uid
    import json

    return json.dumps(grid.spec, sort_keys=True, default=str)
