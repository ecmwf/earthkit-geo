.. _grid-projection:

Projection
==========

A *projection* maps points from a source to a target coordinate type, forwards (``fwd``) and backwards (``inv``). The coordinate types are geographic ``(longitude, latitude)``, planar ``(x, y)`` and geocentric ``(x, y, z)``. Map projections such as ``lcc`` or ``laea`` map ``(longitude, latitude)`` to ``(x, y)``, the ``rotation`` maps ``(longitude, latitude)`` to ``(longitude, latitude)`` on a rotated sphere, ``ll-to-xyz`` maps them to geocentric coordinates, and PROJ-based projections map between whatever coordinate reference systems they are given.

**The default projection** is the equidistant cylindrical (plate carrée) projection with ``x`` the longitude and ``y`` the latitude in degrees, which is the identity for all practical purposes. It is omitted from specs, and a projection that does not change anything (such as a rotation with the south pole at the South Pole and no rotation angle) becomes the default projection.

**How grids use projections.** A grid defines its points in its own frame, and its projection maps them to geographic coordinates. There are two cases:

- *Latitude–longitude grids* (regular, Gaussian, HEALPix, ...) can be rotated: their points are defined on a rotated sphere, and the rotation maps them to geographic coordinates.

  .. code-block:: python

      Grid(grid="F48", rotation=[30, 30]).spec
      # {'grid': 'F48', 'projection': {'south_pole': [30, 30], 'type': 'rotation'}}

- *Projected grids* (``regular_xy``) define their points in a plane, in metres, and their projection
  maps ``(x, y)`` to ``(longitude, latitude)``. A map projection is the other way round, so a grid
  applies it reversed:

  .. code-block:: python

      Grid(
          type="regular_xy",
          grid=[1000, 1000],
          bounding_box_xy=[2658000, 1156000, 2668000, 1166000],
          projection={"type": "proj", "target": "EPSG:21781"},
      )  # a piece of the Swiss LV03 national grid, which covers the whole country

**False easting and northing** are properties of the grid, not of the projection: a projection is pure
mathematics, while the offset of a grid's origin describes the grid. Projection specs ignore PROJ's
``x_0`` and ``y_0``, and a projected grid simply gives its plane as ``bounding_box_xy`` in the
coordinates of its plane (:ref:`grid-projected`).

**Named projections** such as ``swisslv95`` (CH1903+ / LV95) and ``swisslv03`` (CH1903 / LV03) are
registered with eckit, together with a standard grid for them: ``Grid(grid="swisslv95")`` is the Swiss
national grid. These names are grid names; they are not accepted as projection specs.

**PROJ strings.** Every projection has a ``proj_str``, which eckit computes from the spec itself
(:ref:`grid-ref-projections` lists the correspondence with PROJ):

.. code-block:: python

    Projection(type="lcc", lat_1=63.3, lat_0=63.3, lon_0=15).proj_str
    # '+proj=lcc +lat_0=63.3 +lat_1=63.3 +lon_0=15 +R=6371229'

    Projection(type="rotation", south_pole=[10, -40], rotation_angle=25).proj_str
    # '+proj=rotation +rotation_angle=25 +south_pole=[10, -40] +R=6371229'

For the types with a direct PROJ equivalent, the string is in PROJ syntax; eckit's own types
(``rotation``, and so on) describe themselves in their own terms.

**Using a projection directly.** ``fwd`` and ``inv`` take coordinates in order or by name, as scalars (one point) or as 1-d arrays (many points). Points outside the domain of the projection result in NaN:

.. code-block:: python

    lcc = Projection(type="lcc", lat_1=63.3, lat_0=63.3, lon_0=15)

    lcc.source_point_coordinates        # ('longitude', 'latitude')
    lcc.target_point_coordinates        # ('x', 'y')

    x, y = lcc.fwd(longitude=[10, 20], latitude=[60, 65])
    lon, lat = lcc.inv(x, y)

.. _grid-projection-proj:

PROJ-based projections
----------------------

The projection type ``proj`` interfaces with the `PROJ <https://proj.org>`_ library. Rather than reimplementing PROJ's projection descriptions, it adopts them: a ``proj`` projection is given by two coordinate reference systems, and PROJ computes the transformation between them.

.. code-block:: yaml

    projection:
      type: proj
      source: "EPSG:2056"       # Swiss CH1903+ / LV95, (x, y) in metres
      target: "EPSG:4326"       # WGS 84, (lon, lat) in degrees; the default

- **Source and target.** ``source`` and ``target`` accept any coordinate reference system definition that PROJ accepts, such as ``AUTHORITY:CODE``, a PROJ string, WKT or PROJJSON (see `proj_create_crs_to_crs <https://proj.org/en/stable/development/reference/functions.html#c.proj_create_crs_to_crs>`_ and `PROJ strings <https://proj.org/en/stable/usage/projections.html>`_). Both default to ``EPSG:4326``, and defaults are omitted from canonical specs. The shorthand ``{proj: "<definition>"}`` gives the target.
- **Axis order** is normalised to longitude first and easting first (`proj_normalize_for_visualization <https://proj.org/en/stable/development/reference/functions.html#c.proj_normalize_for_visualization>`_).
- **Coordinate types** follow from the coordinate systems: ellipsoidal and spherical systems give ``(longitude, latitude)``, two-dimensional Cartesian systems ``(x, y)``, and three-dimensional Cartesian systems ``(x, y, z)``. For example, ``EPSG:4326`` to ``EPSG:3857`` maps ``(longitude, latitude)`` to ``(x, y)``, and ``EPSG:4326`` to ``EPSG:4978`` to geocentric ``(x, y, z)``.
- **Longitudes** are returned in ``[lon_minimum, lon_minimum + 360)``, by default ``[0, 360)``; set ``lon_minimum: -180`` for ``[-180, 180)``.
- **Points** that PROJ fails to transform result in NaN.

**The figure comes from PROJ.** A ``proj`` projection takes its figure from the ellipsoid of the target coordinate reference system, as PROJ defines it. It is a working ``Figure`` with a spec, semi-axes and a PROJ string, which can be used anywhere else a figure is expected:

.. code-block:: python

    etrs89 = Projection(type="proj", target="EPSG:4258")    # ETRS89, on the GRS 1980 ellipsoid
    etrs89.figure.spherical                                 # False
    etrs89.figure.a                                         # 6378137.0
    etrs89.figure.spec                                      # the figure spec, reusable elsewhere

**Projected grids on any CRS.** A ``regular_xy`` grid can be defined in the plane of any projected
coordinate reference system that PROJ knows. The Swiss national grids are registered with eckit this
way: ``Grid(grid="swisslv95")`` covers the whole country, and its projection is

.. code-block:: yaml

    type: proj
    target: "EPSG:2056"       # Swiss CH1903+ / LV95, (x, y) in metres

with a ``regular_xy`` grid of 1 km increments, ``bounding_box_xy: [2439000, 1040500, 2867000,
1333500]``.

**Built-in or PROJ?** The built-in projections (:ref:`grid-ref-projections`) need no external library
and are available everywhere. The ``proj`` type opens up every coordinate reference system PROJ knows.

**Availability.** The ``proj`` type requires PROJ and its database, ``proj.db`` (`resource files <https://proj.org/en/stable/resource_files.html>`_); ``eckit.geo.projdb_is_available()`` tells whether it is usable.

.. seealso::

    :ref:`grid-projected` describes projected grids, and :ref:`grid-ref-projections` lists the built-in projection types and their PROJ equivalents.
