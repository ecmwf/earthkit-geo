.. _grid-reduced-ll:

Reduced latitude–longitude grids
================================

A **reduced latitude–longitude grid** (type ``reduced_ll``) has ``pl[j]`` points on
latitude ``j``, as a reduced Gaussian grid does (:ref:`grid-gaussian`), but its
latitudes are equally spaced: ``n`` rows from +90° to −90°, ``180/(n-1)`` apart. Each
row is a full circle, its longitudes ``360/pl[j]`` apart, starting at 0° unless an
``area`` begins further east.

.. code-block:: python

    grid = Grid(type="reduced_ll", pl=[2, 4, 6, 8, 6, 4, 2])

    grid.size()                  # 32, the sum of pl
    grid.shape                   # (32,), flat, like a reduced Gaussian grid
    lat, lon = grid.to_latlons()
    lat[:6]                      # [90.0, 90.0, 60.0, 60.0, 60.0, 60.0]
    grid.bounding_box()          # (90.0, 0.0, -90.0, 360.0)

The rows are numbered from north to south, and the order is always ``i+j-``, as for
reduced Gaussian grids (:ref:`grid-order`). ``pl`` need not be symmetric or decrease
towards the poles: ``pl=[4, 8, 12]`` gives rows at +90, 0 and −90°, and
``pl=[8, 8, 8, 8]`` gives four rows, whose edge rows hold 8 coincident points at each
pole. A row may be empty (``pl[j] = 0``).

Names, area and rotation
------------------------

The row lengths can come from a grid name, octahedral ``O<N>`` or classical ``N<N>``
(:ref:`grid-gaussian`), which gives the same ``pl`` as the reduced Gaussian grid of
that name:

.. code-block:: python

    Grid(type="reduced_ll", N=4)          # pl=[20, 24, 28, 32, 32, 28, 24, 20]
    Grid(type="reduced_ll", grid="O4")    # the same

The ``type`` is needed: on its own, ``pl`` or ``N`` means a reduced Gaussian grid
(:ref:`grid-spec-names`).

An ``area`` re-spaces the rows evenly between its latitudes, and its longitudes have to
cover the whole globe, since every row is a full circle. ``rotation`` and
``projection`` are honoured, and move the points: the geographic latitudes of a
rotated grid are no longer equally spaced.

Getting the points out
----------------------

In eckit 2.5.1.38 a grid of this type cannot be rebuilt from its own canonical spec:
the spec keys it honours, and what it does not do, are listed with the type in
:ref:`grid-ref-grids`. Regridding is limited the same way: MIR 1.30.2.38 refuses a grid
of this type as its input, and as an output it quietly becomes a reduced Gaussian grid
when the row counts are valid for one (otherwise it raises an error),
although a field already written on such a grid is regridded correctly. Its points can
always be taken out as an unstructured grid, in the same order:

.. code-block:: python

    points = grid.to_unstructured_ll()

    points.type                            # 'unstructured_ll'
    assert points.to_latlons() == grid.to_latlons()
    points.spec                            # {'type': 'unstructured_ll', 'uid': '...'}

.. seealso::

    :ref:`grid-ref-grids` for the spec keys of ``reduced_ll``, :ref:`grid-order` for
    the orders of grids in general, and :ref:`grid-as-unstructured` for turning any
    grid into an unstructured one.
