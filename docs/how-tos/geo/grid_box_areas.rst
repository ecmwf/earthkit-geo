.. _grid-box-areas:

Grid box areas
==============

:func:`earthkit.geo.grids.grid_box_areas` returns the area of every grid box of a grid,
in square metres (m2). The areas are computed by MIR, on the MIR Earth radius of
6371229 m, so the sum over a global grid is the surface area of that sphere,
``4 * pi * R**2``, which is about 5.101e14 m2.

The grid can be given as a :ref:`grid spec <mir-gridspec>`, as a ``Grid`` object
(``earthkit.geo.grids.Grid``, which is the same as ``eckit.geo.Grid``), as earthkit-data
fields (a ``Field`` or a ``FieldList``) or as Xarray objects (a ``DataArray`` or a
``Dataset``). For ``Field``, ``FieldList``, ``DataArray`` and ``Dataset`` input, the
function returns an object of the same type; for a ``Grid`` or a grid spec, it returns
an ndarray.

Using a grid spec
-----------------

A grid spec can be a dict such as ``{"grid": [10, 10]}``, a named grid such as ``"O20"``
or the JSON string of a spec. The function returns the array of grid box areas, with the
shape of the grid and in the order of its points, and nothing else:

.. code-block:: python

    from earthkit.geo.grids import grid_box_areas

    area = grid_box_areas({"grid": [10, 10]})

    print(type(area).__name__)  # ndarray
    print(area.shape)           # (19, 36), the shape of the grid
    print(area.sum())           # 510101140207791.5, in m2

Using a grid object
-------------------

Pass a ``Grid`` object directly to get the same array:

.. code-block:: python

    from eckit.geo import Grid

    from earthkit.geo.grids import grid_box_areas

    grid = Grid({"grid": [10, 10]})

    area = grid_box_areas(grid)

    print(area.shape)  # (19, 36)

For a reduced grid, such as ``"O20"``, the array is flat: it has one value per grid
point (e.g. ``(2320,)`` for ``grid_box_areas("O20")``).

Using earthkit-data fields
--------------------------

Pass a ``Field`` or a ``FieldList`` to get one result field per input field, in the
input order: a ``Field`` gives a ``Field``, a ``FieldList`` a ``FieldList``. Each result
is on the grid of its input and its values are the areas of that grid, in m2, in the
order of ``field.to_numpy()``. GRIB has no grid-box-area parameter, so the result is
renamed: its ``parameter.variable`` is ``"grid_box_area"`` and its ``parameter.units``
is ``"m2"``. Read them with ``get``:

.. code-block:: python

    from earthkit.data import from_source

    from earthkit.geo.grids import grid_box_areas

    field = from_source("file", "tests/data/o32.grib2").to_fieldlist()[0]

    areas = grid_box_areas(field)

    print(field.get("parameter.variable"))  # q: the input field
    print(areas.get("parameter.variable"))  # grid_box_area
    print(areas.get("parameter.units"))     # meter ** 2, which is equal to "m2"
    print(areas.to_numpy().sum())           # 510101140207791.56, in m2

The renaming drops the GRIB-only keys of the input: ``areas.metadata("shortName")``
raises a ``KeyError``, while ``field.metadata("shortName")`` still gives ``"q"``. Use
``get`` with the ``parameter.*`` keys to read the name and units of the result.

.. note::

    A field on a GRIB ``reduced_ll`` grid is refused with a ``ValueError``: its grid
    spec cannot be turned into a grid (issue #183), and an error is safer than areas
    computed on the wrong grid.

Using Xarray
------------

Pass a ``DataArray`` or a ``Dataset``: the grid of every data variable is detected from
its coordinates and CF metadata, and the areas come back on the spatial dimensions and
coordinates of the input (a time or level dimension does not travel into the result).
A ``DataArray`` gives a ``DataArray`` named ``grid_box_area``, with the attributes
``units="m2"`` and ``standard_name="cell_area"`` (the CF standard name of a grid cell
area):

.. code-block:: python

    import numpy as np
    import xarray as xr

    from earthkit.geo.grids import grid_box_areas

    latitudes = np.arange(90, -91, -30)
    longitudes = np.arange(0, 360, 45)
    da = xr.DataArray(
        np.zeros((latitudes.size, longitudes.size)),
        dims=["latitude", "longitude"],
        coords={"latitude": latitudes, "longitude": longitudes},
        name="t2m",
    )

    areas = grid_box_areas(da)

    print(areas.name)           # grid_box_area
    print(areas.dims)           # ('latitude', 'longitude')
    print(areas.attrs)          # {'units': 'm2', 'standard_name': 'cell_area'}
    print(float(areas.sum()))   # 510101140207791.56, in m2

For a ``Dataset``, the result holds one area variable per distinct grid: it is named
``grid_box_area`` when all the variables of the dataset sit on the same grid, and
``grid_box_area_<name>`` for each grid otherwise, with ``<name>`` the first variable of
the dataset which sits on that grid. Variables which share a grid share one
computation, and only the first of them gives the result its layout: when several
variables on one grid index it with different dimension names, or in a different order,
the area variable follows the first of them, because one grid has one set of points.
Every area variable carries the attributes ``units="m2"`` and
``standard_name="cell_area"``.

.. note::

    Variables on a projected (x/y) grid are not supported: MIR computes no grid boxes
    of such a grid, and a ``Dataset`` or ``DataArray`` holding one raises a
    ``ValueError``.

.. _grid-box-areas-array:

Arrays only
-----------

``earthkit.geo.grids.array.grid_box_areas`` is the arrays-only function. It takes a
``Grid`` object or a grid spec and returns the same ndarray as
:func:`earthkit.geo.grids.grid_box_areas` does for them; any other input raises a
``TypeError``. To get an array for the grid of some data, ask for the grid of the data
with :func:`earthkit.geo.grids.grid_object` first:

.. code-block:: python

    from earthkit.geo.grids import array, grid_object

    area = array.grid_box_areas({"grid": [10, 10]})
    print(area.shape)  # (19, 36)

    # a Grid or a spec, as above; for data, take the grid of the data:
    values = array.grid_box_areas(grid_object(da))  # da: the DataArray above
    print(values.shape)  # (7, 8)

    # the areas of a field are in the order of field.to_numpy():
    values = array.grid_box_areas(grid_object(field))  # field: the Field above
    print(values.shape)  # (5248,)

The values of a result object are also at hand without this function:
``areas.to_numpy()`` for fields and ``areas.values`` for Xarray.

.. _grid-box-definition:

What is a grid box
------------------

Each grid box is a latitude/longitude rectangle around its grid point: it is bounded by
two meridians and two parallels. Its area is
``R**2 * dlon * (sin(north) - sin(south))``, with ``dlon`` the width of the box in radians
and ``north`` and ``south`` its edge latitudes.

- **Longitude edges.** An edge is halfway to the neighbouring point of the same row, so
  the point is at the centre of its box in longitude. Only a regular lat/lon sub-area
  which is not a full circle of longitudes is cut, at its west and east edges.
- **Latitude edges of a regular lat/lon grid and of a HEALPix grid.** An edge is halfway
  between the latitudes of two neighbouring rows.
- **Latitude edges of a Gaussian grid (regular or reduced).** The edges come from the
  Gaussian quadrature weights ``w`` of the rows, normalised to sum to 1. The edge south
  of a row is ``asin(1 - 2 * s)``, with ``s`` the sum of the weights of that row and of
  all the rows north of it. The band of a row therefore has the area ``4 * pi * R**2 *
  w``, and a row of ``n`` points has ``n`` boxes of equal area.
- **Poles.** The boxes stop at the poles. On a global grid, the first and the last row
  have a box which reaches the pole.

Is the point at the centre of its box? It depends on the grid:

.. list-table::
    :header-rows: 1
    :widths: 30 35 35

    * - Grid
      - Longitude
      - Latitude
    * - Regular lat/lon, inner points
      - centre
      - centre
    * - Regular lat/lon, pole points
      - centre
      - on the box edge, at the pole
    * - Regular lat/lon sub-area, points on its edge
      - on the box edge at the west and east edges of the area, else centre
      - on the box edge at the north and south edges of the area, else centre
    * - Gaussian, regular or reduced
      - centre
      - near the centre, but not at it
    * - HEALPix
      - centre
      - at the centre only when the rows above and below are equally far, which is
        generally not the case

For example, the box of a pole point of the ``{"grid": [10, 10]}`` grid spans the
latitudes from 90 to 85 degrees north, and its area is that of this band divided by the
36 boxes of the row. For a Gaussian grid the point is up to about 0.8 degrees away from
the centre of its box on ``"F16"`` (and up to about 0.4 degrees on ``"O32"``). Boxes with
the latitude edges halfway between the rows would have areas which differ by several per
cent from the ones MIR gives.

The boxes of a sub-area depend on the grid:

- On a regular lat/lon grid, the boxes at the edge of the area are cut at that edge.
  With ``{"grid": [1, 1], "area": [60, 0, 30, 40]}``, the boxes on the edges are cut to
  half a grid step in the cut direction (a half box), and the four corner boxes in both
  directions (a quarter box); a box inside the area is not cut. Half and quarter are by angle, not exact area
  fractions: the areas of the corner boxes are about 0.249 to 0.252 of the whole-grid
  box.
  With the full circle ``{"grid": [1, 1], "area": [60, 0, 30, 360]}``, only the top and
  the bottom row are cut: a full circle has no west and east edge.
- On a Gaussian grid, the boxes are those of the global grid: nothing is cut. With
  ``{"grid": "F16", "area": [60, 0, 30, 40]}`` and ``"O32"``, every box has the area it
  has on the whole grid.

.. note::

    **HEALPix boxes are not HEALPix pixels.** MIR measures a HEALPix grid with
    rectangles between the midpoints of the latitudes of neighbouring rings, each ring
    divided into boxes of equal width. These are not the HEALPix pixels, and their areas
    are not all equal: for ``"H8"``, the smallest box is 0.8625 times the largest. The
    sum over the grid is still the surface of the sphere. The true pixel area is the same
    for all pixels: ``4 * pi * R**2 / Npix``, with ``Npix = 12 * Nside**2``. For ``"H8"``
    (``Npix = 768``) it is between 0.888 and 1.030 times the area of a MIR box. Use this
    formula when you need the exact area of a HEALPix pixel.

Notes
-----

.. note::

    ``eckit.geo.Grid.grid_box_areas()`` and ``mir.grid_box_areas(grid)`` give the same
    values (``earthkit.geo.grids.grid_box_areas`` uses MIR too), but as a flat array in the
    order MIR lists the grid boxes. ``earthkit.geo.grids.grid_box_areas`` gives the shape
    of the grid and the order of its points. None of them takes an Earth radius: the
    areas are those of the MIR sphere, R = 6371229 m.

.. note::

    The area of a grid box always belongs to the point it is the box of, in the
    order the grid, field or Xarray object holds its points. MIR however lists
    the boxes of a regular latitudes/longitudes or Gaussian grid north to south
    and west to east, whatever the scanning order of the grid, and it does not
    number the boxes of every sub-area point by point (a sub-area of a reduced
    Gaussian grid, or a regional latitude range on a full circle of longitudes).
    Those cases are reordered or measured on the whole grid and gathered by
    position; the edge boxes of a regular lat/lon sub-area stay cut at the edges
    of the area, as MIR computes them (see :ref:`grid-box-definition`).

.. note::

    A global regular lat/lon grid with an odd number of longitude columns (e.g.
    the spec ``{"grid": [40, 40]}``, which has 9 of them) fails inside MIR with
    a ``RuntimeError`` (an assertion in its ``RegularLL`` grid boxes). The
    ``Grid``, spec and field inputs raise that ``RuntimeError``; the Xarray
    inputs raise a ``ValueError``.

.. note::

    Regridding does not give these areas: regridding an array of ones with the
    ``"grid-box-average"`` interpolation returns ones, not the grid box areas. Use
    ``grid_box_areas()`` to compute the areas.

See also
--------

- :doc:`/tutorials/grid_box_areas/grid_box_areas_grid_spec`: tutorial on grid specs and
  ``Grid`` objects, comparing grids, a sub-area, and arrays only.
- :doc:`/tutorials/grid_box_areas/grid_box_areas_fieldlist`: tutorial on earthkit-data
  fields and area-weighted means.
- :doc:`/tutorials/grid_box_areas/grid_box_areas_xarray`: tutorial on Xarray data and an
  area-weighted regional mean.
