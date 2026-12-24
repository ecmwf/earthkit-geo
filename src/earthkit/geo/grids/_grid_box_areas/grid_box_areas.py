# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Area of the grid boxes of a grid, computed with MIR.

:func:`grid_box_areas` returns the surface area, in square metres, of every
grid box of a grid. The grid can be given as a ``eckit.geo.Grid`` object, as a
grid spec (a dict, a named grid such as ``"O20"`` or the JSON string of a
spec), as an ``earthkit.data`` Field or FieldList or as an ``xarray``
DataArray or Dataset, and the type of the input decides the type of the
result: an array (for a grid object or a spec), fields with the areas as
values, or an Xarray object of the same shape. A grid object or a spec is
handled by the arrays-only function in :mod:`earthkit.geo.grids._grid_box_areas.array`, which
delegates the computation to :func:`mir.grid_box_areas`. MIR is imported lazily,
only when this function is called, and so is the recognition of the optional
dependencies: ``earthkit.data`` and ``xarray`` are never imported here, an
object of theirs is only looked for when the package is already loaded (see
:func:`earthkit.geo.utils.is_module_loaded`).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, overload

from earthkit.utils.decorators import experimental
from eckit.geo import Grid

from .array import _grid_box_areas_of

if TYPE_CHECKING:
    import numpy as np  # type: ignore[import]
    import xarray as xr  # type: ignore[import]
    from earthkit.data import Field, FieldList  # type: ignore[import]


def _earthkit_data() -> Any:
    """The loaded ``earthkit.data`` module, or None when it is not loaded.

    A loaded package which cannot be imported (an entry blocking the import)
    counts as not loaded.
    """
    from earthkit.geo.utils import is_module_loaded

    if not is_module_loaded("earthkit.data"):
        return None

    try:
        import earthkit.data
    except ImportError:
        return None

    return earthkit.data


def _xarray() -> Any:
    """The loaded ``xarray`` module, or None when it is not loaded.

    A loaded package which cannot be imported (an entry blocking the import)
    counts as not loaded.
    """
    from earthkit.geo.utils import is_module_loaded

    if not is_module_loaded("xarray"):
        return None

    try:
        import xarray
    except ImportError:
        return None

    return xarray


@overload
def grid_box_areas(data: Grid | dict | str) -> np.ndarray: ...


@overload
def grid_box_areas(data: xr.DataArray) -> xr.DataArray: ...


@overload
def grid_box_areas(data: xr.Dataset) -> xr.Dataset: ...


@overload
def grid_box_areas(data: Field) -> Field: ...


@overload
def grid_box_areas(data: FieldList) -> FieldList: ...


@experimental
def grid_box_areas(data: Grid | dict | str | xr.DataArray | xr.Dataset | Field | FieldList):
    """Return the area of every grid box of a grid, in square metres.

    For ``Field``, ``FieldList``, ``DataArray`` and ``Dataset`` input, returns
    an object of the same type; for a ``Grid`` or a grid spec, returns an
    ndarray.

    The areas are computed by the MIR library
    (:func:`mir.grid_box_areas`), on the MIR Earth radius. Their sum over a
    global grid is the surface area of that sphere, 4 * pi * R^2 with
    R = 6371229 m. Note that regridding with the ``"grid-box-average"``
    interpolation does not give these areas: regridding an array of ones
    gives ones.

    Parameters
    ----------
    data : eckit.geo.Grid, dict, str, earthkit.data.Field, earthkit.data.FieldList, xarray.DataArray or xarray.Dataset
        The grid whose grid boxes are measured, in one of these forms:

        * an ``eckit.geo.Grid`` object;
        * a grid spec: a dict such as ``{"grid": [10, 10]}``, a named grid
          such as ``"O20"``, or the JSON string of a spec such as
          ``'{"grid": [10, 10]}'``; it is turned into a ``Grid`` object before
          MIR is asked;
        * an ``earthkit.data`` ``Field`` or ``FieldList``; every field is
          measured on its own grid, read with
          :func:`earthkit.geo.grids.grid_object`;
        * an ``xarray`` ``DataArray`` or ``Dataset``; every data variable is
          measured on the grid detected from its coordinates and CF metadata
          (see :func:`earthkit.geo.grids.xarray.variables`).

        ``earthkit.data`` and ``xarray`` are optional dependencies which this
        function never imports: an input is only recognised as a field or an
        Xarray object when its package is already loaded, which must be the
        case for such an object to be in hand.

    Returns
    -------
    numpy.ndarray, earthkit.data.Field, earthkit.data.FieldList, xarray.DataArray or xarray.Dataset
        The type of the result follows the type of ``data``. Every area is in
        m2, and the values are float64:

        * ``Grid`` object or grid spec: a ``numpy.ndarray`` with the shape of
          the grid (e.g. ``(19, 36)`` for a 10x10 lat/lon grid, flat for an
          ``"O20"`` or an ``"H4"`` grid), in the order of the points of the
          grid. It has no name and no attributes, and no spec is returned;
        * ``Field``: a ``Field`` on the grid of the input, with the areas as
          values in the order of ``field.to_numpy()`` (flat, or the shape
          ``to_numpy()`` gives). Its parameter is named ``grid_box_area`` and
          its units are ``m2`` (see Notes); it has no ``standard_name``;
        * ``FieldList``: a ``FieldList`` with one such area field per input
          field, in the input order;
        * ``DataArray``: a ``DataArray`` named ``grid_box_area``, with the
          grid dimensions and coordinates of the input only (no time or level
          dimension), and the attributes ``units="m2"`` and
          ``standard_name="cell_area"``;
        * ``Dataset``: a ``Dataset`` with one area variable per distinct grid,
          each as the ``DataArray`` above (the same name rule: ``grid_box_area``
          when all the variables of the dataset sit on the same grid, and
          ``grid_box_area_<name>`` for each grid otherwise, ``<name>`` being
          the first variable of the dataset which sits on it; the same
          attributes ``units="m2"`` and ``standard_name="cell_area"``).

        To get a plain array from any of these, take the values of the result:
        ``.to_numpy()`` for fields, ``.values`` for Xarray. For a ``Grid`` or a
        grid spec, the result is the array already. To get an array from data
        without building the result object, ask the arrays-only function for
        the grid of the data:
        ``earthkit.geo.grids.array.grid_box_areas(earthkit.geo.grids.grid_object(data))``
        (shaped as the grid of the data, in its point order).

    Raises
    ------
    TypeError
        If ``data`` is none of the supported types listed above.
    ValueError
        If a field sits on a ``reduced_ll`` grid, or an Xarray object holds a
        grid MIR cannot measure, a projected (x/y) one for instance (see
        Notes).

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

    **Field results are renamed.** GRIB has no grid-box-area parameter, so a
    result field gets ``parameter.variable = "grid_box_area"`` and
    ``parameter.units = "m2"`` instead of the name and units of its input; the
    values are the areas and the grid is kept. Read them with
    ``field.get("parameter.variable")`` and ``field.get("parameter.units")``.
    Because the parameter is renamed, the GRIB-only keys of the input, such as
    ``shortName``, are gone from the result: ``field.metadata("shortName")``
    raises a ``KeyError`` (the input field still answers ``"q"`` for the
    ``o32`` example below). Tested with earthkit-data 1.4.1.dev50 and GRIB fields.

    **Relation to eckit and MIR.** ``eckit.geo.Grid.grid_box_areas()`` calls
    ``mir.grid_box_areas(grid)``, and this function calls it too, so the values
    are the same (MIR measures the grid in both cases). Those two
    return a flat array in the order MIR lists the boxes (north to south, west
    to east for a regular lat/lon or a Gaussian grid), while this function
    returns the shape of the grid and its point order (see below). Neither
    takes an Earth radius.

    **Fixed Earth radius.** The areas are those of the MIR sphere, with
    R = 6371229 m. There is no option for another radius: scale the result by
    ``(R / 6371229.0) ** 2`` if you need one.

    **Reduced lat/lon GRIB fields are refused.** The grid spec of a
    ``reduced_ll`` GRIB field cannot be turned into a grid (issue #183), so
    such a field raises a ``ValueError`` rather than get areas computed on the
    wrong grid.

    **Projected Xarray grids are not supported.** A variable on a projected
    (x/y, ``regular_xy``) grid sits on a grid MIR computes no grid boxes of,
    and gives a ``ValueError``.

    **Xarray layout.** Variables which share a grid share one computation, and
    only the first of them gives the result its layout: when several variables
    on one grid index it with different dimension names, or in a different
    order, the area variable follows the first of them, because one grid has
    one set of points.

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
    ``RuntimeError`` (an assertion in its ``RegularLL`` grid boxes). The Grid,
    spec and field inputs raise that ``RuntimeError``; the Xarray inputs raise
    a ``ValueError``.

    Examples
    --------
    A grid spec gives the array of areas, shaped as the grid:

    >>> import numpy as np
    >>> from earthkit.geo.grids import grid_box_areas
    >>> area = grid_box_areas({"grid": [10, 10]})
    >>> type(area).__name__, area.shape
    ('ndarray', (19, 36))
    >>> bool(np.isclose(area.sum(), 4 * np.pi * 6371229.0**2))
    True

    A field gives a field named ``grid_box_area``, in m2, with the areas as
    values (``earthkit.data`` must be imported for such an input):

    >>> from earthkit.data import from_source  # doctest: +SKIP
    >>> field = from_source("file", "tests/data/o32.grib2").to_fieldlist()[0]  # doctest: +SKIP
    >>> areas = grid_box_areas(field)  # doctest: +SKIP
    >>> areas.get("parameter.variable")  # doctest: +SKIP
    'grid_box_area'
    >>> areas.get("parameter.units") == "m2"  # doctest: +SKIP
    True
    >>> field.metadata("shortName")  # doctest: +SKIP
    'q'
    >>> bool(np.isclose(areas.to_numpy().sum(), 4 * np.pi * 6371229.0**2))  # doctest: +SKIP
    True

    An Xarray DataArray gives a DataArray named ``grid_box_area``, on the
    dimensions and coordinates of the input (``xarray`` must be imported):

    >>> import xarray as xr  # doctest: +SKIP
    >>> da = xr.DataArray(  # doctest: +SKIP
    ...     np.zeros((7, 8)),
    ...     dims=["latitude", "longitude"],
    ...     coords={"latitude": np.arange(90, -91, -30.0), "longitude": np.arange(0, 360, 45.0)},
    ...     name="t2m",
    ... )
    >>> areas = grid_box_areas(da)  # doctest: +SKIP
    >>> areas.name  # doctest: +SKIP
    'grid_box_area'
    >>> areas.dims  # doctest: +SKIP
    ('latitude', 'longitude')
    >>> areas.attrs["standard_name"], areas.attrs["units"]  # doctest: +SKIP
    ('cell_area', 'm2')
    >>> bool(np.isclose(areas.sum(), 4 * np.pi * 6371229.0**2))  # doctest: +SKIP
    True

    A plain array of the areas of the data, without the result object:

    >>> values = areas.values  # doctest: +SKIP
    >>> from earthkit.geo.grids import array, grid_object  # doctest: +SKIP
    >>> values = array.grid_box_areas(grid_object(da))  # doctest: +SKIP
    >>> values.shape  # doctest: +SKIP
    (7, 8)
    """
    if isinstance(data, (Grid, dict, str)):
        # the undecorated body of the array function: calling the decorated
        # public one here would warn a second time for one user call
        return _grid_box_areas_of(data)

    # earthkit-data and xarray are never imported here: an object of theirs can
    # only be in hand when its package is already loaded, which is_module_loaded
    # tells; the loaded module is then imported to test the type
    earthkit_data = _earthkit_data()
    if earthkit_data is not None and isinstance(data, (earthkit_data.Field, earthkit_data.FieldList)):
        from .fieldlist import grid_box_areas_fieldlist

        return grid_box_areas_fieldlist(data)

    xarray = _xarray()
    if xarray is not None and isinstance(data, (xarray.Dataset, xarray.DataArray)):
        from .xarray import grid_box_areas_xarray

        return grid_box_areas_xarray(data)

    raise TypeError(
        "grid_box_areas expects an eckit.geo.Grid object, a grid spec dict or string, an "
        "earthkit.data Field or FieldList or an xarray DataArray or Dataset, got "
        f"{type(data).__name__}"
    )
