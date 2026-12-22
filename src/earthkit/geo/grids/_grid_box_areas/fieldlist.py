# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Areas of the grid boxes of earthkit-data fields, returned as fields.

Private implementation of the Field/FieldList branch of
:func:`earthkit.geo.grids.grid_box_areas` (issue #181). It gives every input
field its own result field: the values become the areas, in m2, flattened in the
same order as the input field's values, and the parameter is renamed to
``parameter.variable = "grid_box_area"`` with ``parameter.units = "m2"`` (the
way earthkit-utils names the results of its field functions). The grid and the
other metadata are kept. Because the parameter is renamed, the result no longer
has the input's GRIB parameter keys: GRIB-only keys such as ``shortName`` are
then not readable with ``field.metadata()`` (it raises ``KeyError``); read the
name and units with ``field.get("parameter.variable")`` and
``field.get("parameter.units")``.

``earthkit.data`` is imported lazily, inside the function: it is an optional
dependency, and an object of its classes can only exist when the package is
already loaded. The module itself therefore imports without it.
"""

from __future__ import annotations

from typing import Any, Dict, List

# the parameter of every result field: one value per grid box, in m2
_AREA_PARAMETER = {"parameter.variable": "grid_box_area", "parameter.units": "m2"}


def grid_box_areas_fieldlist(data: Any) -> Any:
    """Return one field per input field, with the grid box areas as values.

    The grid of every field is read with :func:`earthkit.geo.grids.grid_object`,
    and the areas of a grid come from ``_grid_box_areas_of``, the undecorated
    body of :func:`earthkit.geo.grids.array.grid_box_areas`, once per distinct
    grid: fields sharing a grid (recognised by the ``uid`` of their
    ``eckit.geo.Grid``) share one computation. The result field is
    made with ``field.set({"values": ..., "parameter.variable": "grid_box_area",
    "parameter.units": "m2"})``, which keeps the grid and, on the earthkit-data
    versions this is written against, the values exactly: no GRIB re-packing
    rounds the areas (about 1e10 m2) off.

    Parameters
    ----------
    data : earthkit.data.Field or earthkit.data.FieldList
        The field(s) whose grid boxes are measured. Every field must sit on a
        grid whose spec :func:`earthkit.geo.grids.grid_object` can turn into
        an ``eckit.geo.Grid``; a ``reduced_ll`` GRIB field cannot (see
        :func:`grid_box_areas` and issue #183) and is refused here too.

    Returns
    -------
    earthkit.data.Field or earthkit.data.FieldList
        A single field for a single input field, a field list of one result
        per input field, in the input order, for a field list. Each result
        is on its input's grid, has the areas of that grid as values, and is
        named ``grid_box_area`` with units ``m2``.

    Raises
    ------
    TypeError
        If ``data`` is neither an ``earthkit.data.Field`` nor an
        ``earthkit.data.FieldList``.
    ValueError
        For the reasons :func:`earthkit.geo.grids.grid_object` gives one for
        a field, in particular a field whose grid spec cannot be turned into
        a grid (a ``reduced_ll`` GRIB field).

    Examples
    --------
    >>> from earthkit.data import from_source  # doctest: +SKIP
    >>> from earthkit.geo.grids._grid_box_areas.fieldlist import grid_box_areas_fieldlist  # doctest: +SKIP
    >>> field = from_source("file", "tests/data/o32.grib2").to_fieldlist()[0]  # doctest: +SKIP
    >>> areas = grid_box_areas_fieldlist(field)  # doctest: +SKIP
    >>> float(areas.to_numpy().sum())  # doctest: +SKIP
    510101140207791.6
    """
    import earthkit.data

    from .._from_data import grid_object
    from .array import _grid_box_areas_of

    if isinstance(data, earthkit.data.Field):
        fields: List[Any] = [data]
        single = True
    elif isinstance(data, earthkit.data.FieldList):
        fields = list(data)
        single = False
    else:
        raise TypeError(
            f"grid_box_areas_fieldlist expects an earthkit.data Field or FieldList, got {type(data).__name__}"
        )

    # one area computation per distinct grid: the uid of an eckit Grid
    # identifies its points, so two fields on the same grid share the work
    areas_by_grid: Dict[str, Any] = {}
    out_fields: List[Any] = []
    for field in fields:
        grid = grid_object(field)
        areas = areas_by_grid.get(grid.uid)
        if areas is None:
            # flat float64, in the order of the field values of the grid; the
            # undecorated body of the array function, so that this internal
            # step does not add an experimental warning to the user's call
            areas = _grid_box_areas_of(grid).reshape(-1)
            areas_by_grid[grid.uid] = areas
        out_fields.append(field.set({"values": areas, **_AREA_PARAMETER}))

    if single:
        return out_fields[0]
    return earthkit.data.FieldList.from_fields(out_fields)
