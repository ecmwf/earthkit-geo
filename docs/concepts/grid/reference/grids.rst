.. _grid-ref-grids:

Grid specs
==========

The keys of every grid type: the keys common to all grids first, then one section per type with its aliases, names, shortcuts, type-specific keys and canonical form. :ref:`grid-types` explains how these grids work.

Keys common to grids
--------------------

Every grid understands these keys, whatever its type:

.. list-table::
   :widths: 12 28 22 38
   :header-rows: 1

   * - Key
     - Value
     - Default
     - Meaning
   * - ``type``
     - Grid type
     - Implied by names and shortcuts
     - The builder (:ref:`grid-spec-type`)
   * - ``grid``
     - A name, a uid, or a type-specific value
     - —
     - The grid (:ref:`grid-spec-names`)
   * - ``uid``
     - 32 hexadecimal digits
     - —
     - A registered grid (:ref:`grid-object`)
   * - ``area``
     - ``[north, west, south, east]``, or ``"n/w/s/e"``
     - Global
     - The extent of the grid (:ref:`grid-area`)
   * - ``order``
     - Order name
     - Type-specific
     - The numbering of the points (:ref:`grid-order`)
   * - ``projection``
     - Projection spec (with its own ``type``)
     - Default projection
     - :ref:`grid-projection`
   * - ``rotation``
     - ``[lat, lon]`` of the south pole
     - No rotation
     - Shortcut for a rotation (:ref:`grid-spec-names`)
   * - ``figure``
     - Figure spec
     - ``earth``
     - Shorthand for the default projection's figure (:ref:`grid-figure`)

Which keys a type uses is listed with each type below.

``regular_ll`` — regular latitude–longitude grid
------------------------------------------------

See :ref:`grid-regular-ll`.

Alias ``rotated_ll``. Names ``<dlon>/<dlat>``; shortcut ``grid: [dlon, dlat]``.

.. list-table::
   :widths: 25 40 35
   :header-rows: 1

   * - Key
     - Value
     - Default
   * - ``grid``
     - ``[dlon, dlat]``, positive
     - Required
   * - ``reference``
     - ``[lon, lat]``, a point of the grid
     - ``[0, 0]``, or the area's south-west corner
   * - ``area``, ``order``, ``projection``, ``rotation``, ``figure``
     -
     -

.. code-block:: python

    Grid(grid=[0.25, 0.25])
    Grid(grid="0.1/0.1", area=[72, -25, 25, 45])
    Grid(grid=[0.02, 0.02], area=[3.36, -6.82, -4.42, 4.8], order="i+j+", projection={"type": "rotation", "south_pole": [10, -43]})

Canonical form: ``{grid: [dlon, dlat]}``, with ``area``, ``reference``, ``order`` and ``projection`` when not the defaults. The area of a rotated grid is in the grid's own (rotated) frame.

``arakawa_c`` — Arakawa C-grid on a regular latitude–longitude grid
-------------------------------------------------------------------

See :ref:`grid-regular-ll`, and :ref:`grid-staggering` for the arrangements.

.. list-table::
   :widths: 25 40 35
   :header-rows: 1

   * - Key
     - Value
     - Default
   * - ``n``
     - Cells per 90°
     - Required
   * - ``arrangement``
     - ``T``, ``U`` or ``V``
     - ``T``
   * - ``grid_factor``
     - ``[fx, fy]``, positive scaling of the increments
     - ``[1, 1]``
   * - ``area``, ``order``, ``projection``, ``rotation``, ``figure``
     - As ``regular_ll``
     -

Canonical form: as the ``regular_ll`` grid it builds (:ref:`grid-regular-ll`). Catalogue example: ``GLOFAS-4``.

``arakawa_c_um`` — Met Office Unified Model grid
------------------------------------------------

See :ref:`grid-regular-ll`.

As ``arakawa_c``, with ``grid_factor: [2, 4/3]`` and ``order: i+j+``. Example: ``{type: arakawa_c_um, N: 96, arrangement: U}``.

``regular_gg`` — regular Gaussian grid
--------------------------------------

See :ref:`grid-gaussian`.

Alias ``rotated_gg``. Names ``F<N>``.

.. list-table::
   :widths: 25 40 35
   :header-rows: 1

   * - Key
     - Value
     - Default
   * - ``N``
     - Latitudes between pole and equator
     - Required (or the name)
   * - ``area``, ``order``, ``projection``, ``rotation``, ``figure``
     -
     -

Canonical form: ``{grid: F<N>}``.

``reduced_gg`` — reduced Gaussian grid
--------------------------------------

See :ref:`grid-gaussian`.

Alias ``reduced_rotated_gg``. Names ``O<N>`` (octahedral) and ``N<N>`` (classical); shortcuts ``pl: [...]`` and ``N: <N>``.

.. list-table::
   :widths: 25 40 35
   :header-rows: 1

   * - Key
     - Value
     - Default
   * - ``pl``
     - Points per latitude, 2N values from north to south
     - From the name
   * - ``area``, ``projection``, ``rotation``, ``figure``
     -
     -
   * - ``order``
     - ``i+j-`` (fixed; other orders are ignored)
     - ``i+j-``

Canonical form: ``{grid: O<N>}`` or ``{grid: N<N>}``, with ``pl`` when neither octahedral nor classical.

``reduced_ll`` — reduced latitude–longitude grid
-------------------------------------------------

See :ref:`grid-reduced-ll`.

Names ``O<N>`` (octahedral) and ``N<N>`` (classical), and the shortcut ``N: <N>``, give
the row lengths, as for ``reduced_gg``; written with them, the ``type`` is required,
because on its own each of them means a reduced Gaussian grid.

.. list-table::
   :widths: 25 40 35
   :header-rows: 1

   * - Key
     - Value
     - Default
   * - ``pl``
     - Points per latitude, one value per row, from north to south
     - From the name
   * - ``N``, ``grid``
     - ``O<N>``, ``N<N>``: the name gives ``pl``
     - —
   * - ``area``
     - Latitude range; the longitudes must cover the whole globe
     - Global
   * - ``projection``, ``rotation``, ``figure``
     -
     -
   * - ``order``
     - ``i+j-`` (fixed; other orders are ignored)
     - ``i+j-``

Canonical form: ``{pl: [...]}``, with ``area``, ``projection`` and ``figure`` when not
the defaults.

The limitations below are properties of eckit 2.5.1.38, and of MIR 1.30.2.38 where
regridding is mentioned:

- the canonical form leaves out the ``type``, and a bare ``pl`` is the spelling of a
  reduced Gaussian grid. So a ``reduced_ll`` grid cannot be rebuilt from its own spec:
  ``Grid(grid.spec)`` and ``Grid(uid=grid.uid)`` build, or try to build, a
  ``reduced_gg`` grid instead. ``to_unstructured_ll()`` is the way to move such a grid
  (:ref:`grid-reduced-ll`);
- ``order`` is not read: every value, even an unknown one, gives ``i+j-``
  (:ref:`grid-order`);
- regridding does not accept a grid of this type as its input: the spec is refused as
  an unsupported grid type, and a ``Grid`` object is read through its canonical spec, so
  it fails as above. A field already written on such a grid is regridded correctly,
  because that path reads the message rather than a spec;
- as a regridding output grid it fails silently instead: a ``pl`` which is also valid
  for a reduced Gaussian grid gives a ``reduced_gg`` grid, with Gaussian latitudes and
  no error, while any other row count gives an assertion error;
- rows shorter than two points are best avoided: ``pl=[1]`` is rejected at
  construction, while ``pl=[1, 1]`` builds and then stops the process as soon as its
  points are wanted. A negative value in ``pl`` does the same. These two are aborts,
  not errors Python can catch;
- a GRIB field on this grid: ecCodes names the type in ``gridType``, but the spec it
  reports is the typeless ``{pl: [...]}``, so earthkit-geo raises an error for such a
  field.

Data whose points arrive as flat ``latitude`` and ``longitude`` coordinates, as from
xarray, are read as an ``unstructured_ll`` grid of those points
(:ref:`grid-unstructured`).

``HEALPix`` — HEALPix grid
--------------------------

See :ref:`grid-healpix`.

Alias ``healpix``. Names ``H<Nside>``, ``HR<Nside>``, ``HN<Nside>`` (and ``H<Nside>R``, ``H<Nside>N``).

.. list-table::
   :widths: 25 40 35
   :header-rows: 1

   * - Key
     - Value
     - Default
   * - ``Nside``
     - Pixels per side of a base pixel
     - Required (or the name)
   * - ``order``
     - ``ring`` or ``nested`` (Nside a power of 2)
     - ``ring``
   * - ``projection``, ``rotation``, ``figure``
     -
     -

Canonical form: ``{grid: H<Nside>}``, with ``order: nested`` when nested.

``regular_xy`` — regular grid in a projection plane
---------------------------------------------------

See :ref:`grid-projected`.

Registered under names such as ``swisslv95`` and ``swisslv03``, which supply the projection;
otherwise written explicitly with ``type: regular_xy``.

.. list-table::
   :widths: 25 40 35
   :header-rows: 1

   * - Key
     - Value
     - Default
   * - ``grid``
     - ``[dx, dy]``, positive
     - Required
   * - ``bounding_box_xy``
     - ``[min_x, min_y, max_x, max_y]``
     - Required (with registered names, instead, ``x`` and ``y``: ``[start, stop, step]``, stop
       included)
   * - ``projection``
     - Maps ``(lon, lat)`` to ``(x, y)``; the grid applies it the other way round
     - ``eqc`` (``x`` and ``y`` in degrees)
   * - ``order``
     - Any regular scanning mode; with ``x`` and ``y``, consistent with their directions
     - ``i+j-``

Canonical form: ``{type: regular_xy, grid: [dx, dy], bounding_box_xy: [...], shape: [nx, ny]}``, with
``projection``, ``figure``, ``area`` and ``order`` when not the defaults. The registered names give a
full national grid, e.g. ``Grid("swisslv95")``.

``unstructured_ll`` — unstructured grid
---------------------------------------

See :ref:`grid-unstructured`.

Alias ``unstructured``. Shortcut ``latitudes`` and ``longitudes``. Also the result of
``to_unstructured_ll()`` (:ref:`grid-as-unstructured`).

.. list-table::
   :widths: 25 40 35
   :header-rows: 1

   * - Key
     - Value
     - Default
   * - ``latitudes``, ``longitudes``
     - Arrays of the same size
     - Required (or ``uid``)
   * - ``uid``
     - A registered unstructured grid
     - —
   * - ``name``
     - Registers the grid under this name
     - —

Canonical form: ``{type: unstructured_ll, uid: ...}``, or ``{grid: <name>}`` when named.

``ORCA`` — NEMO ocean grids
---------------------------

See :ref:`grid-orca`.

Names ``<name>_<arrangement>``, from ``ORCA2`` to ``eORCA12``, in arrangements ``F``, ``T``, ``U``, ``V`` and ``W``, e.g. ``eORCA025_T``.

.. list-table::
   :widths: 30 70
   :header-rows: 1

   * - Key
     - Value
   * - ``name``, ``arrangement``, ``uid``
     - From the catalogue
   * - ``shape``, ``url``, ``intgrid``
     - Catalogue information

Canonical form: ``{grid: <name>_<arrangement>}``, e.g. ``{grid: eORCA1_T}``.

``sh`` — spherical harmonics
----------------------------

See :ref:`grid-sh`.

Names ``T<T>``.

.. list-table::
   :widths: 25 40 35
   :header-rows: 1

   * - Key
     - Value
     - Default
   * - ``truncation``
     - Triangular truncation, positive
     - Required (or the name)

Canonical form: ``{grid: T<T>}``.
