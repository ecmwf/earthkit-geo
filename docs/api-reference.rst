API Reference Guide
===================

Regidding with MIR
-------------------------

.. list-table::
   :header-rows: 1

   * - Function
     - Description
   * - :ref:`regrid() <mir-regrid-high>`
     - Regrid high-level data (FieldList, Xarray etc.) with the MIR backend.
   * - :ref:`regrid() <mir-regrid-array>`
     - Regrid array data with the MIR backend.


Regidding with precomputed weights
--------------------------------------

.. list-table::
   :header-rows: 1

   * - Function
     - Description
   * - :ref:`regrid() <precomputed-regrid-high>`
     - Regrid high-level data (FieldList, Xarray etc.) with precomputed weights.
   * - :ref:`regrid() <precomputed-regrid-array>`
     - Regrid array data with precomputed weights.


Grid box areas
-------------------------

.. warning::

   Both functions below are an **experimental feature**: their interface and results may
   change without notice, and every call gives an ``ExperimentalWarning``. See
   :ref:`grid-box-areas` for how to silence the warning.

.. list-table::
   :header-rows: 1

   * - Function
     - Description
   * - :ref:`grid_box_areas() <grid-box-areas>`
     - Return the area of every grid box of a grid, in m2: for Field, FieldList,
       DataArray and Dataset input it gives an object of the same type, and for a
       ``Grid`` or a grid spec it gives an ndarray.
   * - :ref:`array.grid_box_areas() <grid-box-areas-array>`
     - Return the array of the grid box areas, in m2, of a ``Grid`` or a grid spec.


The full API reference guide
-------------------------------

Traverse through the API reference guide to find out more about the available functions
and classes in `earthkit-geo`.

- :doc:`autoapi/earthkit/geo/cartography/index`
- :doc:`autoapi/earthkit/geo/constants/index`
- :doc:`autoapi/earthkit/geo/coord/index`
- :doc:`autoapi/earthkit/geo/distance/index`
- :doc:`autoapi/earthkit/geo/figure/index`
- :doc:`autoapi/earthkit/geo/gisco/index`
- :doc:`autoapi/earthkit/geo/grids/index`
- :doc:`autoapi/earthkit/geo/grids/xarray/index`
- :doc:`autoapi/earthkit/geo/polyline/index`
- :doc:`autoapi/earthkit/geo/rotate/index`
- :doc:`autoapi/earthkit/geo/search/index`

.. The toctree below puts the generated API pages into the navigation. It starts at
   the ``earthkit.geo`` package index, which lists the modules linked above. The
   ``_regrid`` and ``_grid_box_areas`` subpackages are implicit namespace packages, so
   autoapi generates no index page for them and their packages are listed here instead.
   Unlike them, ``_data`` is a regular package (it has an ``__init__.py``), so its own
   index page is listed.

.. toctree::
   :hidden:
   :maxdepth: 1

   autoapi/earthkit/geo/index
   autoapi/earthkit/geo/grids/_data/index
   autoapi/earthkit/geo/grids/_grid_box_areas/array/index
   autoapi/earthkit/geo/grids/_grid_box_areas/fieldlist/index
   autoapi/earthkit/geo/grids/_grid_box_areas/grid_box_areas/index
   autoapi/earthkit/geo/grids/_grid_box_areas/xarray/index
   autoapi/earthkit/geo/grids/_regrid/array/index
   autoapi/earthkit/geo/grids/_regrid/backends/index
   autoapi/earthkit/geo/grids/_regrid/regrid/index
