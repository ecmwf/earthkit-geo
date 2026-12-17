.. _grid-projected:

Projected grids: the plane of a projection
==========================================

A projected grid in the plane of a projection, described by coordinate ranges.

Coordinates in the projection plane
-----------------------------------

A projected grid (``regular_xy``) is a regular grid in the plane of a projection.
Its extent is given by ``grid: [dx, dy]`` with ``bounding_box_xy: [min_x, min_y,
max_x, max_y]``, in the units of the projection plane (usually metres), and
``order``. Grids registered under a projection name (``swisslv03``, ``swisslv95``)
take the plane instead as ranges, ``x: [start, stop, step]`` and
``y: [start, stop, step]``, where a negative step runs backwards; the directions of
``x`` and ``y`` determine the order, which can also make ``j`` the fastest-varying
index.

The projection
--------------

The projection maps ``(x, y)`` to ``(longitude, latitude)``; for a ``proj``
projection, the plane is given by its ``target`` (a projected coordinate reference
system such as ``EPSG:2056``). Without a projection, the default ``eqc`` reads
``x`` as the longitude and ``y`` as the latitude in degrees.

.. code-block:: python

    Grid(
        type="swisslv03",
        grid=[1000, 1000],
        x=[255500, 964500, 1000],
        y=[-159500, 479500, 1000],
    )  # the Swiss LV03 national grid, also available as Grid("swisslv03")

.. seealso::

    :ref:`grid-ref-grids` for the spec keys of ``regular_xy``, and
    :ref:`grid-projection` for projections.
