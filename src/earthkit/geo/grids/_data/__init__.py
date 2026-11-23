# (C) Copyright 2023 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#


"""Data-handler discovery and dispatch for the high-level ``regrid()`` entry point.

This package is shared by the ``regrid`` and ``search`` features.

Imports the ``fieldlist``, ``grib`` and ``xarray`` submodules (each exposing
a ``handler`` attribute: a :class:`~.handler.DataHandler` subclass or a list
of them) into :data:`DATA_HANDLERS`, and provides :func:`get_data_handler`
to pick the handler whose :meth:`~.handler.DataHandler.match` accepts a
given data object.

Also provides :func:`get_grid_from_data`, the shared data-to-Grid resolver
used by methods that only need the grid of the data (e.g. search), and
:func:`map_values_from_data`, the shared resolver for methods that also need
the values of the data (e.g. a search returning values), both on top of the
same handlers.
"""

from importlib import import_module

_modules = [
    "fieldlist",
    "grib",
    "xarray",
]


DATA_HANDLERS = []
for name in _modules:
    module = import_module(f".{name}", package=__name__)
    lst = getattr(module, "handler", [])
    if not isinstance(lst, list):
        lst = [lst]
    assert isinstance(lst, list), f"Expected a list of handlers in {module.__name__}"
    DATA_HANDLERS.extend(lst)


def get_data_handler(values):
    """Return the registered data handler that can regrid ``values``.

    Parameters
    ----------
    values : Any
        The data object to find a handler for (e.g. an
        ``earthkit.data.FieldList``, an ``xarray.Dataset``, a GRIB message).

    Returns
    -------
    DataHandler or None
        A new instance of the first matching handler in
        :data:`DATA_HANDLERS`, or None if no handler matches.
    """
    for h in DATA_HANDLERS:
        if h.match(values):
            # TODO: rethink if we need to create a new handler instance each time
            return h()


def get_grid_from_data(data, in_grid=None):
    """Return the grid ``data`` is defined on, whatever the data type.

    Shared resolver for methods that need the grid of the data but do not
    regrid it (e.g. search). A NumPy array requires ``in_grid``; grid-like
    data (a ``Grid`` object, a grid spec dict or a JSON grid spec string) is
    returned as a ``Grid`` itself; every other type is delegated to the
    :meth:`~.handler.DataHandler.get_grid` of the matching registered
    handler. Unlike ``regrid``, no backend is involved and a projected grid
    is kept as it is (it is not scattered to its lat/lon points, see
    :func:`~earthkit.geo.grids._data.utils.scatter_projected_grid`).

    Parameters
    ----------
    data : Any
        The data to find the grid for.
    in_grid : Any, optional
        The input grid or grid spec. Required for a plain NumPy array (an
        array carries no grid information); ignored by, and an error when
        combined with, grid-like ``data``.

    Returns
    -------
    eckit.geo.Grid
        The grid ``data`` is defined on.

    Raises
    ------
    ValueError
        If ``data`` is a NumPy array and ``in_grid`` is not given or does not
        match the array size (see :class:`~.numpy.NumpyDataHandler`), if both
        grid-like ``data`` and ``in_grid`` are given, or if ``data`` is of an
        unsupported type.
    NotImplementedError
        If the matching handler does not implement
        :meth:`~.handler.DataHandler.get_grid`.
    """
    import numpy as np

    # NOTE: numpy is deliberately not in DATA_HANDLERS, so ndarray is dispatched with a direct isinstance.
    if isinstance(data, np.ndarray):
        from .numpy import NumpyDataHandler

        return NumpyDataHandler().get_grid(data, in_grid=in_grid)

    from eckit.geo import Grid

    from earthkit.geo.grids import Grid as EarthKitGrid

    if isinstance(data, (Grid, EarthKitGrid, dict, str)):
        if in_grid is not None:
            raise ValueError(
                f"in_grid cannot be given when data is already a grid or grid spec (got {type(data).__name__})"
            )
        from .utils import create_grid_object

        return create_grid_object(data)

    handler = get_data_handler(data)
    if handler is None:
        raise ValueError(f"Cannot determine a grid from data of type {type(data).__name__}: no data handler matches")

    return handler.get_grid(data, in_grid=in_grid)


def map_values_from_data(data, func, in_grid=None, in_dims=None):
    """Call ``func`` with the grid and the values of each part of ``data``.

    Shared resolver for methods that need the values of the data as well as its
    grid (e.g. a search returning the values at the points it found), the
    counterpart of :func:`get_grid_from_data` which only needs the grid. A plain
    NumPy array needs ``in_grid`` and is the values of a single part; grid-like
    data (a ``Grid`` object, a grid spec dict or a JSON grid spec string) has no
    values and is an error; every other type is delegated to the
    :meth:`~.handler.DataHandler.map_values` of the matching registered handler.
    Unlike ``regrid``, no backend is involved.

    Parameters
    ----------
    data : Any
        The data to take the grid and the values from.
    func : callable
        Called once per (grid, values) part of the data as
        ``func(grid, values)``. ``grid`` is the ``Grid`` that part is defined
        on, and ``values`` is a NumPy array with the points of that grid on the
        LAST axis (leading dimensions such as time or level are kept).
    in_grid : Any, optional
        The input grid or grid spec. Required for a plain NumPy array (an array
        carries no grid information); for data with its own grid it takes
        precedence over that grid and is used for every part of the data.
    in_dims : str, list of str, tuple of str or None, optional
        The geographical dimensions of xarray ``data``, forwarded to the
        :meth:`~.handler.DataHandler.map_values` of the xarray handler as its
        ``in_dims`` keyword argument (it takes precedence over the dimensions
        detected from the data; the handler validates and uses it). Only
        supported for xarray data: it must be None (the default, which also
        means the keyword is not forwarded) for any other data type, and
        anything else is a ``ValueError``.

    Returns
    -------
    Any
        The results of ``func``, in a container mirroring the structure of
        ``data``: the single result for data with one part (an array, a Field or
        a GRIB message), a list with one result per field for a FieldList, or a
        dict keyed by variable name for an xarray Dataset.

    Raises
    ------
    ValueError
        If ``data`` is a NumPy array and ``in_grid`` is not given or does not
        match the size of its last axis (see
        :class:`~.numpy.NumpyDataHandler`), if ``data`` is grid-like and so has
        no values, if ``data`` is of an unsupported type, or if ``in_dims`` is
        given and ``data`` is not xarray data.
    NotImplementedError
        If the matching handler does not implement
        :meth:`~.handler.DataHandler.map_values`.
    """
    import numpy as np

    # NOTE: numpy is deliberately not in DATA_HANDLERS, so, as in get_grid_from_data(),
    # ndarray is dispatched with a direct isinstance instead of through a handler match.
    if isinstance(data, np.ndarray):
        if in_dims is not None:
            raise ValueError(f"in_dims is only supported for xarray data, not for {type(data).__name__} data")

        from .numpy import NumpyDataHandler

        return NumpyDataHandler().map_values(data, func, in_grid=in_grid)

    from eckit.geo import Grid

    from earthkit.geo.grids import Grid as EarthKitGrid

    if isinstance(data, (Grid, EarthKitGrid, dict, str)):
        raise ValueError(
            f"Cannot map values over a {type(data).__name__}: a grid or grid spec describes points "
            "but has no values; give the data defined on it"
        )

    handler = get_data_handler(data)
    if handler is None:
        raise ValueError(f"Cannot map values over data of type {type(data).__name__}: no data handler matches")

    if in_dims is not None:
        # Only the xarray handler knows what to do with in_dims; the import is lazy
        # because xarray is an optional dependency (the module itself is safe to
        # import, its handler just never matches without the package installed).
        from .xarray.handler import XarrayDataHandler

        if not isinstance(handler, XarrayDataHandler):
            raise ValueError(f"in_dims is only supported for xarray data, not for {type(data).__name__} data")

        return handler.map_values(data, func, in_grid=in_grid, in_dims=in_dims)

    return handler.map_values(data, func, in_grid=in_grid)
