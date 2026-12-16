.. _regrid-xarray:

Regridding xarray Dataset and DataArray
=========================================

:func:`regrid` also accepts an :class:`xarray.DataArray` or :class:`xarray.Dataset` as its ``data``
argument. A ``DataArray`` input yields a ``DataArray`` output; a ``Dataset`` is regridded variable by
variable and a ``Dataset`` is returned.

Determining the input grid
----------------------------

Unless ``in_grid`` is given explicitly, the input grid of each variable is determined as follows:

- if the dataset carries an earthkit-data ``"earthkit.grid_spec"`` attribute, that grid spec is used
  as-is ; otherwise
- the grid spec is inferred from the coordinates and CF metadata of the variable, when they describe a
  grid earthkit-geo can build and whose points they reproduce: a regular or rotated latitude-longitude
  grid, a regular ``x``/``y`` grid in the plane of a projection (:ref:`grid-projected`), a HEALPix or a
  reduced Gaussian grid ; otherwise
- as a fallback, the latitude/longitude values of every point are extracted and used to build a generic :ref:`unstructured <gridspec-unstructured>` grid regardless of the original coordinate layout. See :ref:`regridding-unstructured` for more details.

The inference needs the metadata that states the grid to be part of the object handed to :func:`regrid`.
A CF file describes the rotation or the projection of its grid in a variable of its own, the grid
mapping, which every variable of the file refers to by name in its ``grid_mapping`` attribute. Read the
default way, that mapping is a data variable of the dataset, and selecting one variable of the file
with ``ds["var"]`` keeps only the name: the projected or rotated grid the mapping describes is lost to
the selection. A ``UserWarning`` is raised for every variable whose ``grid_mapping`` names no
variable of the object, and its grid is then detected from its coordinates alone. The fallback needs
its points to be available too: either latitude/longitude coordinates, or a usable projection to
derive them from. A ``DataArray`` of a file which holds nothing but the projected ``x``/``y`` axes has
neither once its grid mapping is lost, and cannot be regridded at all.

Three ways keep the mapping with a selected variable, each of which makes a ``DataArray`` as
detectable as the ``Dataset`` it came from: pass the whole ``Dataset`` to :func:`regrid`; call
:func:`~earthkit.geo.grids.xarray.promote_grid_mappings` on the dataset before selecting from it,
which turns every grid mapping it holds into a coordinate, and a coordinate travels with all the
variables which refer to it; or open the file with ``decode_coords="all"``, which holds the mapping as
a coordinate of its variables in the same way, moving the ``grid_mapping`` reference into their
encoding, where the reader follows it as it follows the attributes.

.. code-block:: python

    import earthkit.geo.grids.xarray
    from earthkit.geo import regrid
    import xarray as xr

    ds = xr.open_dataset("swiss_grid_lv95.nc")

    regrid(ds["PS"], out_grid=...)  # the mapping is left behind: a warning, a fallback

    regrid(ds, out_grid=...)  # the whole Dataset
    ds = earthkit.geo.grids.xarray.promote_grid_mappings(ds)
    regrid(ds["PS"], out_grid=...)  # the selection of a promoted Dataset
    ds = xr.open_dataset("swiss_grid_lv95.nc", decode_coords="all")
    regrid(ds["PS"], out_grid=...)  # the selection of a decoded Dataset

A reduced Gaussian grid is the exception the two selecting ways of the three cannot fully serve: its
mapping names the table of points per latitude of the global grid, and that table runs along a
``lat`` dimension of its own which a variable never shares, so promoting it or decoding it into a
coordinate still leaves the table behind. The mapping may however carry the draft CF attribute
``gaussian_number``, the number N of latitude lines of the global grid between pole and equator,
which with the mapping's ``grid_subtype`` names that grid as well as the table does — and being an
attribute of the mapping, it travels with the variable. A ``DataArray`` cut out of a reduced Gaussian
file therefore keeps its grid when its mapping holds the number; the whole ``Dataset``, or the grid
brought yourself in ``in_grid``, is only needed when it holds neither the number nor the table, and
the ``DataArray`` then warns and detects nothing.

A projected grid held by nothing but the 1D ``x``/``y`` axes of its plane, with no latitude/longitude
coordinates, is detected when its grid mapping variable carries ``crs_wkt``, or ``proj4_params``
together with the individual CF parameters: pyproj does not read ``proj4_params``, so a mapping
carrying only that one takes the fallback.

The fieldextra Swiss grid mappings are recognised by their name alone: ``"Oblique Mercator (LV95)"``
gives a regular ``x``/``y`` grid in the plane of the named projection ``swisslv95``, and ``"Oblique
Mercator (LV03)"`` and ``"Oblique Mercator (CH1903)"`` the same in the plane of ``swisslv03``
(:ref:`grid-ref-projections`), each over the ranges of the file's own axes. These names are not CF
ones, and such a mapping carries no ``crs_wkt``, no ``proj4_params`` and no EPSG code, so pyproj makes
nothing of it: surrounding whitespace and case aside, ``grid_mapping_name`` is all that is read. The
two projections are known in their standard CF form too: a mapping whose ``crs_wkt`` resolves to EPSG
2056 is read as ``swisslv95``, and one which resolves to EPSG 21781 as ``swisslv03``, whichever name
the mapping itself carries. That is the form in which regridded output holds the Swiss grids (see
:ref:`regrid-xarray-output-mapping`). The name sits in the grid mapping variable of the file, so as
for any projected grid, the ``Dataset``, or a ``DataArray`` holding the mapping as a coordinate, has
to reach :func:`regrid` for the grid to be detected.

A reduced Gaussian grid held by nothing but a ``reduced_gaussian_index`` coordinate, with no
latitude/longitude coordinates of its own, is detected from its CF ``reduced_gaussian`` grid mapping
variable (``grid_mapping_name = "reduced_gaussian"``) and the table of points per latitude it names
(``points_per_latitude`` or ``accumulated_points_per_latitude``). An octahedral grid (``grid_subtype =
"octahedral"``) gives ``{"grid": "O<N>"}``. A classical one (``grid_subtype = "normal"``) gives ``{"grid":
"N<N>"}``, but only when its points per latitude are those of the classical grid of that resolution.
Where the data no longer holds that table — a variable cut from a dataset keeps its mapping but never
a table running along a dimension of its own — the draft CF attribute ``gaussian_number`` of the
mapping names the global grid on its own: it is N, the count of latitude lines of each hemisphere,
and with the ``grid_subtype`` it gives the ``{"grid": "O<N>"}`` of an octahedral or the classical
``{"grid": "N<N>"}`` of a normal grid. The table decides wherever the two reach :func:`regrid`
together and the number only has to agree with it: a number which is not a positive whole number,
one at odds with the table, or a table which cannot be read names no grid. Mapping, table and number
always describe the *global* grid, whichever part of it the data is on: it is the
``reduced_gaussian_index``, the number each point has on the global grid, west to east within a latitude
line and north to south from line to line, which says which points the data holds. The direction of the
latitude table does not matter, but the index has to be a strictly increasing sequence of numbers of the
global grid, and ``longitude_of_first_meridian`` has to be 0. What the index gives depends on the points
it numbers:

- every point of the global grid, numbered ``0, 1, 2, ...`` with no gaps: that grid, in the point order of
  the CF convention;
- the points of a rectangle of longitudes on uninterrupted latitude lines: a sub-area of it, as
  ``{"grid": "O<N>", "area": [north, west, south, east]}`` (:ref:`grid-area`). The area is an equivalent
  covering the same points, not necessarily the one the file was written with, and the values are
  reordered when it crosses the Greenwich meridian: eckit runs every latitude line of an area from its
  west edge, where the CF file runs it from the meridian. The MIR backend clips the result to the
  bounding box of the area of its input, so a sub-area input gives a regional output;
- any other subset of points, the land points only for instance: the :ref:`unstructured
  <gridspec-unstructured>` grid of their latitudes and longitudes, computed from the table of the global
  grid (see :ref:`regridding-unstructured`).

The mapping takes precedence over the per-point latitude/longitude coordinates CF also allows: a variable
holding both is detected from the mapping, and its values number the points the index names, in the order
of the file. The mapping, and whichever of the table or the ``gaussian_number`` names its grid, have
to reach :func:`regrid` for that: a ``DataArray`` cut out of a CF dataset travels with its index and
its mapping, so it is detected when the mapping carries the number or the data still holds the
table; with neither, regridding it raises an error unless it also holds the latitude and longitude
of its points. Pass the ``Dataset``, or the grid yourself in ``in_grid`` with the point dimension in
``in_dims``: the values are then regridded as they stand, with no reordering.

An explicitly provided ``in_grid`` always takes precedence over what can be inferred from the dataset.

Determining the input dimensions
----------------------------------

Similarly, unless ``in_dims`` is given explicitly, the geographical dimensions of each variable are
determined alongside its input grid, from whichever coordinates (grid spec attribute, latitude/longitude,
or x/y) were used to establish that grid.

An explicitly provided ``in_dims`` always takes precedence over what can be inferred from the dataset.

Regridding each variable
--------------------------

Each variable is regridded independently with ``xarray.apply_ufunc`` (dask-aware where
applicable), which delegates the actual point-to-point interpolation to the selected backend. The
output geography (dimensions and coordinate arrays) is rebuilt from the resulting output grid and
attached to the result; the earthkit-data grid spec attribute is updated too, where present.

Output grids
-------------------------------------

The output grid is always given by the user via ``out_grid`` (unlike the input grid, it cannot be
inferred from the dataset). By default, the dimension names attached to the regridded result depend
on the shape of that output grid, as described below. This default can be overridden by giving
``out_dims`` explicitly, in which case those dimension names are used instead, regardless of the
output grid's shape: the coordinates of the grid, and the axes of its CF grid mapping, are then
written onto the dimensions the caller named, in the order of the shape of the grid. Such names are
never renamed by the handler.

**Meshed grid.** When the output grid is two-dimensional (a regular mesh), the result gets
separate ``latitude`` and ``longitude`` dimensions, each with its own 1D coordinate array.

If distinct 1D latitude/longitude coordinate arrays cannot be recovered for the output grid, this
falls back to generic ``y``/``x`` dimensions instead, carrying the full 2D latitude/longitude
coordinate arrays. Where the caller did not name the dimensions, the grid mapping of the result may
rename that frame to the CF names of its axes, ``rlat``/``rlon`` for a rotated grid (see
:ref:`regrid-xarray-output-mapping`); where it did, the coordinates of the grid are written onto the
names it chose.

**1D grid.** When the output grid is one-dimensional (e.g. an unstructured grid), the result is
instead given a single ``values`` dimension, carrying 1D latitude/longitude coordinates indexed by
that same dimension.

**Reduced Gaussian grid.** A one-dimensional output grid which is a plain octahedral ``O<N>`` or
classical ``N<N>`` reduced Gaussian grid, global or with an ``area``, is written with the CF
``reduced_gaussian`` grid mapping rather than as ``values``: its points are numbered by a
``reduced_gaussian_index`` dimension coordinate holding their index on the global grid, and the values are
gathered into that increasing order. A ``Dataset`` carries the whole encoding, located by the global grid
alone, with no per-point latitude/longitude. The result of regridding a field onto ``{"grid": "O16",
"area": [60, 350, 30, 20]}``, as xarray prints it with the byte counts and the attributes left out:

.. code-block:: text

    Dimensions:                 (reduced_gaussian_index: 26, lat: 32)
    Coordinates:
      * reduced_gaussian_index  (reduced_gaussian_index) int32 140 141 142 ... 438 439
      * lat                     (lat) float64 85.76 80.27 74.74 ... -80.27 -85.76
    Data variables:
        t                       (reduced_gaussian_index) float64 200.5 200.5 ... 201.0
        pl                      (lat) int32 20 24 28 32 36 ... 32 28 24 20
        reduced_gaussian        int64 0

``pl`` counts the points of every latitude line of the global grid, ``lat`` gives their latitudes, and
the scalar ``reduced_gaussian`` variable is the grid mapping (``grid_mapping_name = "reduced_gaussian"``,
``grid_subtype`` ``"octahedral"`` or ``"normal"``, ``latitude_dimension = "lat"``,
``points_per_latitude = "pl"`` and ``gaussian_number`` the N of the target grid) which every regridded
variable refers to with its ``grid_mapping`` attribute. The mapping is a data variable of the result,
so selecting a variable out of it with ``result["t"]`` leaves it behind: call
:func:`~earthkit.geo.grids.xarray.promote_grid_mappings` on the ``Dataset`` before selecting from it,
and the mapping then travels with the selection, naming the grid through its number alone without
the table no variable can share. Such a result written with :meth:`~xarray.Dataset.to_netcdf` and
read back is therefore detected again as the grid it was regridded onto.

A ``DataArray`` output — what :func:`regrid` returns for a ``DataArray`` input — holds no mapping, and
no ``DataArray`` can ever hold the table, so its encoding is only partial: the index coordinate, the
latitude and longitude of every point, and no ``grid_mapping`` attribute — enough to regrid it again,
as is a ``DataArray`` cut out of a CF file whose mapping carries the ``gaussian_number``. Any other
one-dimensional target keeps the ``values`` form above, including a reduced Gaussian grid with a
rotation, a projection or a table of its own. In every case the ``grid_mapping`` attribute the input
carried is not passed on to the result. Since the encoding writes ``lat``, ``pl`` and
``reduced_gaussian`` into the result, regridding onto such a target raises a ``ValueError`` when the
data already takes one of those names.

.. _regrid-xarray-output-mapping:

Grid mapping of the output
---------------------------

Whatever the target, nothing of the grid mapping the input carried is left in the result: the
``grid_mapping`` reference, held in the attributes or in the encoding of a variable, and the
coordinate it named, are all removed. Only a variable refers to a grid mapping in CF, so a reference
of the dataset as a whole names no mapping of its grid, and no data variable of the result is ever
dropped on the strength of a name: the values it holds are the ones the caller asked for. Which
mapping takes the place of the reference depends on the target grid:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Target grid
     - Written into the regridded output
   * - Regular latitude/longitude, regular Gaussian
     - No mapping: CF describes these grids without one, and the result keeps the coordinates it has always had.
   * - Rotated latitude/longitude
     - A scalar ``rotated_latitude_longitude`` coordinate holding the north pole of the rotation, and 1D ``rlat`` and ``rlon`` coordinates on the two dimensions of the frame: the geography of the result sits on ``rlat``/``rlon``, not ``y``/``x``.
   * - Regular ``x``/``y`` in the plane of a projection
     - A scalar coordinate named after the CF ``grid_mapping_name`` of the projection (``oblique_mercator``, ``lambert_azimuthal_equal_area``, ...), holding its CF parameters and its ``crs_wkt``, and 1D ``x`` and ``y`` coordinates in metres on the two dimensions of the plane. A Swiss target is written from EPSG 2056 or 21781 and read back as the named projection ``swisslv95`` or ``swisslv03``.
   * - HEALPix, ring or nested, of a power-of-two nside
     - A scalar ``healpix`` coordinate holding the ``indexing_scheme`` and ``refinement_level`` of the grid, and a ``healpix_index`` coordinate numbering the points along the dimension which holds them.
   * - Reduced Gaussian
     - Dataset results keep the ``reduced_gaussian`` encoding described above, which says more of the grid than a mapping of its points can; a ``DataArray`` carries no mapping, holding the latitude and longitude of every point instead.
   * - Unstructured grids, ORCA grids, and grids the encoding above does not cover
     - No mapping: CF has nothing to say of these grids, nor of a HEALPix grid of a nside which is not a power of two.

A target which has a mapping gets it as a scalar coordinate of the result, and every regridded
variable refers to it by its ``grid_mapping`` attribute, a ``DataArray`` as much as each variable of a
``Dataset``: the grid the values sit on is then detected again, by
:func:`~earthkit.geo.grids.xarray.variables`, from the result alone, with no trace of the grid it came
from. The axes are read off the target grid in the order it scans its points, so a grid running north
to south is written with descending latitudes. They are written onto the dimensions of the result
which they number, under the names those dimensions carry: an ``out_dims`` chosen by the caller is
never renamed, and names a rotated frame ``a``/``b`` as readily as ``rlat``/``rlon``, with the same
result read back from either. What does leave a target without a mapping is a name the mapping, or one
of its axes, needs which the regridded data already takes: that raises a ``ValueError``, as with the
reduced Gaussian encoding above.


Examples
--------

- :ref:`/tutorials/regrid/mir_regrid_xarray.ipynb`
- :ref:`/tutorials/regrid/mir_regrid_xarray_unstructured.ipynb`

See also
--------

- :ref:`mir-regrid-high`
- :ref:`precomputed-regrid-high`
- :ref:`grid-spec`
