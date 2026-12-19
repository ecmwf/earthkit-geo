.. _grid-area:

Area
====

An *area* is a region of the surface. Areas give the extent of regional grids.

**The extent of a grid.** A grid's own area is always a bounding box, ``area: [north, west, south, east]`` in degrees, also accepted as a string ``area: north/west/south/east`` or as separate ``north``, ``west``, ``south`` and ``east`` keys. The default area is global, ``[90, 0, -90, 360]``, and is omitted from specs. For regular latitude–longitude and Gaussian grids, the area selects the points of the global grid inside it, as in the examples of :ref:`grid-spec-canonical`. Longitudes are normalised (west in ``[-180, 180)``, east in ``[west, west + 360]``), and a bounding box spanning 360° of longitude is periodic.

**Area types.** Besides bounding boxes there are rectangles in a projection plane (:ref:`grid-ref-areas`):

.. code-block:: python

    from eckit.geo import Area

    Area(type="bounding_box_xy", bounding_box_xy=[0, 0, 1000000, 1000000])

.. seealso::

    :ref:`grid-ref-areas` gives the full area specification reference.
