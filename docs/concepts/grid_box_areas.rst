.. _grid-box-areas:

Grid box areas
==============

:func:`earthkit.geo.grids.grid_box_areas` returns the area of every grid box of a grid,
in square metres (m2). The areas are computed by MIR, on the MIR Earth radius of
6371229 m, so the sum over a global grid is the surface area of that sphere,
``4 * pi * R**2``, which is about 5.101e14 m2. There is no option to change the Earth
radius: the areas are always those of the MIR sphere.

.. warning::

    ``grid_box_areas``, and also ``array.grid_box_areas``, is an **experimental feature**. Its
    interface and its results may change without notice. Every call gives an
    ``ExperimentalWarning``.

    To silence the warning in your code, filter the warning class:

    .. code-block:: python

        import warnings

        from earthkit.utils.decorators import ExperimentalWarning

        warnings.filterwarnings("ignore", category=ExperimentalWarning)

    You can also set the environment variable
    ``PYTHONWARNINGS="ignore:earthkit experimental:"``.

The grid can be given in four ways:

- a :ref:`grid spec <mir-gridspec>`: a dict, a named grid such as ``"O20"`` or a JSON
  string; the result is an ndarray.
- a :ref:`Grid <grid-object>` object; the result is an ndarray.
- earthkit-data fields: a :py:class:`~earthkit.data.core.field.Field` gives a ``Field``
  and a :py:class:`~earthkit.data.core.fieldlist.FieldList` gives a ``FieldList``.
- Xarray objects: a :class:`xarray.DataArray` gives a ``DataArray`` and a
  :class:`xarray.Dataset` gives a ``Dataset``.

.. _grid-box-areas-supported:

Supported grids
---------------

The areas come from MIR, and MIR has no grid boxes for some grid types. The table lists
the grid types and whether ``grid_box_areas`` works on them, for every input form.

.. list-table::
    :header-rows: 1
    :widths: 24 38 10 28

    * - Grid
      - Spec example
      - Supported
      - Remark
    * - :ref:`Regular lat/lon <grid-regular-ll>`
      - ``{"grid": [10, 10]}``
      - yes
      - whole grid or sub-area; a global grid with an odd number of longitude columns fails, see :ref:`odd longitude columns <grid-box-areas-odd-longitudes>`
    * - :ref:`Staggered lat/lon <grid-staggering>` (``arakawa_c``)
      - ``{"type": "arakawa_c", "n": 18}``
      - yes
      - cell-centred and U arrangements
    * - :ref:`Regular Gaussian <grid-gaussian>`
      - ``"F16"``
      - yes
      - whole grid or sub-area
    * - :ref:`Reduced Gaussian <grid-gaussian>`
      - ``"O20"`` or ``"N16"``
      - yes
      - whole grid or sub-area; from a CF netCDF file pass the whole ``Dataset``, because a ``DataArray`` cut out of such a file is not recognised
    * - :ref:`HEALPix <grid-healpix>`
      - ``"H8"``
      - yes
      - ring and nested ordering
    * - :ref:`Reduced lat/lon <grid-reduced-ll>`
      - ``{"type": "reduced_ll", "pl": [2, 4, 6, 8, 6, 4, 2]}``
      - no
      - a GRIB field of this grid fails with a ``ValueError`` (issue #183)
    * - :ref:`Rotated grids <grid-projection>`
      - ``{"grid": [10, 10], "projection": {"type": "rotation", "south_pole": [-40, -20]}}``
      - no
      - rotated lat/lon, Gaussian or reduced Gaussian
    * - :ref:`Projected grids <grid-projected>`
      - ``{"type": "regular_xy", "grid": [1, 1], "bounding_box_xy": [0, 0, 10, 10]}``
      - no
      - also mercator and lambert conformal fields
    * - :ref:`Spectral <grid-sh>`
      - ``"T21"``
      - no
      - —
    * - :ref:`ORCA <grid-orca>`
      - ``"eORCA1_T"``
      - no
      - —
    * - :ref:`Unstructured <grid-unstructured>`, including ICON
      - ``{"latitudes": [...], "longitudes": [...]}``
      - no
      - —

An unsupported grid never gives a wrong result: it raises an error.

- A grid spec, a ``Grid`` object and most fields raise a ``RuntimeError`` from MIR.
- Xarray input raises a ``ValueError`` which names the variable and the grid it sits on.
- A field whose grid spec cannot be turned into a grid, such as a GRIB ``reduced_ll``,
  mercator or lambert conformal field, raises a ``ValueError`` ("Cannot determine a grid
  from field").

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
is on the grid of its input and its values are the areas of that grid, in m2.

The result has the new variable name ``grid_box_area`` and the units ``m2``; the rest of
the metadata of the input field is kept. Read the name and the units with
``get("parameter.variable")`` and ``get("parameter.units")``:

.. code-block:: python

    from earthkit.data import from_source

    from earthkit.geo.grids import grid_box_areas

    field = from_source("file", "tests/data/o32.grib2").to_fieldlist()[0]

    areas = grid_box_areas(field)

    print(areas.get("parameter.variable"))  # grid_box_area
    print(areas.get("parameter.units"))     # meter ** 2, which is equal to "m2"
    print(areas.to_numpy().sum())           # 510101140207791.56, in m2

.. note::

    GRIB has no parameter for a grid box area, so the result is not a GRIB message. The
    GRIB keys of the input are not available on the result: ``areas.metadata("shortName")``
    raises a ``KeyError``, while ``field.metadata("shortName")`` still gives ``"q"``. Read
    the result with ``get`` and the ``parameter.*`` keys. The result also cannot be written
    to a GRIB file: ``areas.to_target("file", "areas.grib")`` raises a
    ``ConceptNoMatchError``. Write it as netCDF with
    ``areas.to_target("file", "areas.nc")``, or use ``areas.to_xarray()``.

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
``R**2 * dlon * (sin(north) - sin(south))``, where ``dlon`` is the width of the box in
radians, ``north`` and ``south`` are its edge latitudes, and ``R`` is the MIR Earth
radius.

.. figure:: /_static/grid-box.svg
    :alt: A sphere with one highlighted grid box, a curved rectangle bounded by two meridians and two parallels, labelled west, east, south, north, dlon and R
    :width: 60%
    :align: center

    A grid box on the sphere: its west and east edges, its south and north edges, and
    its width dlon.

Two rules hold for every grid:

- **Longitude edges.** An edge is halfway to the neighbouring point of the same row, so
  the point is at the centre of its box in longitude. Only a regular lat/lon sub-area
  which is not a full circle of longitudes is cut, at its west and east edges.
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

Regular lat/lon
~~~~~~~~~~~~~~~

- **Latitude edges.** An edge is halfway between the latitudes of two neighbouring
  rows.
- **The point in its box.** An inner point is at the centre of its box. A pole point
  sits on the edge of its box, at the pole. The box of a pole point of the
  ``{"grid": [10, 10]}`` grid spans the latitudes from 90 to 85 degrees north, and its
  area is that of this band divided by the 36 boxes of the row.
- **Sub-areas.** The boxes at the edge of the area are cut at that edge. With
  ``{"grid": [1, 1], "area": [60, 0, 30, 40]}``, the boxes on the edges are cut to half
  a grid step in the cut direction (a half box), and the four corner boxes in both
  directions (a quarter box); a box inside the area is not cut. Half and quarter are by
  angle, not exact area fractions: the areas of the corner boxes are about 0.249 to
  0.252 of the whole-grid box. With the full circle
  ``{"grid": [1, 1], "area": [60, 0, 30, 360]}``, only the top and the bottom row are
  cut: a full circle has no west and east edge.

.. figure:: /_static/grid-box-regular-ll.svg
    :alt: Left: the boxes of a regular lat/lon sub-area on a latitude/longitude grid, with the boxes on the edge of the area cut at that edge and the parts outside the area drawn faint and dashed. Right: the north pole of the same kind of grid, with the points of the pole row on the pole and their boxes spanning 90 to 85 degrees north.
    :width: 90%
    :align: center

    Left: the boxes of ``{"grid": [10, 10], "area": [60, 0, 30, 40]}``, cut at the edges
    of the area; the parts outside it are drawn dashed. Right: the pole of
    ``{"grid": [10, 10]}``: its pole-row points are at 90 degrees, on the pole edge, and
    their boxes span 90 to 85 degrees.

See :ref:`grid-regular-ll` for this grid type.

Gaussian (regular and reduced)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Latitude edges.** The edges come from the Gaussian quadrature weights ``w`` of the
  rows, normalised to sum to 1. The edge south of a row is ``asin(1 - 2 * s)``, with
  ``s`` the sum of the weights of that row and of all the rows north of it. The band of
  a row therefore has the area ``4 * pi * R**2 * w``, and a row of ``n`` points has
  ``n`` boxes of equal area. Boxes with the latitude edges halfway between the rows
  would have areas which differ by several per cent from the ones MIR gives.
- **The point in its box.** The point sits near the centre of its box, but not at it:
  up to about 0.8 degrees away from the centre on ``"F16"``, and up to about 0.4
  degrees on ``"O32"``.
- **Sub-areas.** The boxes are those of the global grid: nothing is cut. With
  ``{"grid": "F16", "area": [60, 0, 30, 40]}`` and ``"O32"``, every box has the area it
  has on the whole grid.

.. figure:: /_static/grid-box-gaussian.svg
    :alt: Left: the boxes of a Gaussian sub-area on a latitude/longitude grid, none of them cut, reaching past the dashed outline of the requested area. Right: the top rows of a Gaussian grid near the north pole, where the box of the first row reaches the pole and an open circle marks the centre of that box, slightly above its point.
    :width: 90%
    :align: center

    Left: the 6 x 8 boxes of ``{"grid": "F16", "area": [60, 0, 30, 40]}``: nothing is
    cut, and the edge boxes reach past the dashed outline of the area. Right: the top
    rows of ``"F16"``: the box of the first row reaches 90 degrees, its south edge is at
    83.21 degrees, and its point lies 0.84 degrees below the centre of its box (open
    circle).

See :ref:`grid-gaussian` for this grid type.

HEALPix
~~~~~~~

- **Latitude edges.** An edge is halfway between the latitudes of two neighbouring
  rings. MIR measures the grid with rectangles between those edges, each ring divided
  into boxes of equal width.
- **The boxes are not HEALPix pixels, and their areas are not all equal.** For
  ``"H8"``, the smallest box is 0.8625 times the largest. The sum over the grid is
  still the surface of the sphere.
- **The exact pixel area.** It is the same for all pixels:
  ``4 * pi * R**2 / Npix``, with ``Npix = 12 * Nside**2``. For ``"H8"``
  (``Npix = 768``) it is between 0.888 and 1.030 times the area of a MIR box. Use
  this formula when you need the exact area of a HEALPix pixel.

.. figure:: /_static/grid-box-healpix.svg
    :alt: Left: the whole HEALPix grid "H4" drawn on a latitude/longitude map: 192 boxes, one row of boxes per ring, of equal width inside a ring. Right: the first four rings of the north polar cap of the same grid between longitudes 0 and 180 degrees, with boxes of equal width in each ring and edges halfway between the ring latitudes.
    :width: 90%
    :align: center

    Left: the whole grid ``{"grid": "H4"}``: all 192 boxes, one row of boxes per ring,
    of equal width inside a ring. ``"H4"`` is drawn to keep the picture readable, while
    the bullets above use ``"H8"``. Right: the first four rings of the north cap of
    ``"H4"``, with box edges halfway between the ring latitudes, at 72.36, 60.39,
    48.08 and 35.91 degrees.

See :ref:`grid-healpix` for this grid type.

Notes
-----

.. note::

    The area of a grid box always belongs to the point it is the box of, in the order
    the grid, field or Xarray object holds its points. The edge boxes of a regular
    lat/lon sub-area stay cut at the edges of the area (see :ref:`grid-box-definition`).

.. _grid-box-areas-odd-longitudes:

.. note::

    A global regular lat/lon grid with an odd number of longitude columns (e.g.
    the spec ``{"grid": [40, 40]}``, which has 9 of them) fails inside MIR with
    a ``RuntimeError`` (an assertion in its ``RegularLL`` grid boxes). The
    ``Grid``, spec and field inputs raise that ``RuntimeError``; the Xarray
    inputs raise a ``ValueError``.

See also
--------

- :doc:`/how-tos/grid_box_areas/compute_grid_box_areas`: how-to: compute the areas from a grid spec,
  fields or Xarray data.
- :doc:`/how-tos/grid_box_areas/area_weighted_mean`: how-to: weight a mean by the grid box areas.
- :doc:`/tutorials/grid_box_areas/grid_box_areas_grid_spec`: tutorial on grid specs and
  ``Grid`` objects, comparing grids, a sub-area, and arrays only.
- :doc:`/tutorials/grid_box_areas/grid_box_areas_fieldlist`: tutorial on earthkit-data
  fields, a map, and HEALPix fields.
- :doc:`/tutorials/grid_box_areas/grid_box_areas_xarray`: tutorial on Xarray data, a map,
  and other grids.
