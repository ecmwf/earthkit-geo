# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Grid specs and grids of earthkit-data fields and xarray data.

:func:`grid_spec` returns the gridspec of an ``earthkit.data``
:class:`~earthkit.data.Field` or :class:`~earthkit.data.FieldList`, or of an
``xarray.Dataset`` or ``xarray.DataArray``; :func:`grid_object` builds the
``eckit.geo.Grid`` of that spec. Spec extraction and Grid construction are
separate steps: the spec of every item (field or data variable) is taken
first, without eckit, and only a spec all items agree on is ever handed to
``eckit.geo.Grid``. That keeps a native spec eckit cannot build -- a spectral
truncation or an unsupported projection -- readable as a dict, and reports it
as the clear error of :func:`grid_object` alone.

The machinery here reuses the detection of
:mod:`earthkit.geo.grids.xarray.loader` per data variable, and the metadata
paths of :mod:`earthkit.geo.grids._regrid.data.fieldlist`; neither module is
changed by it. ``earthkit.data`` is never imported at module level: it is an
optional dependency, and an object of its classes can only have been built
when the package is already loaded.
"""

from __future__ import annotations

import json
import logging
from typing import Any, Dict, List, Optional, Tuple

from eckit.geo import Grid

LOG = logging.getLogger(__name__)

# the attributes of a CF grid mapping variable which name another variable of
# the dataset: the table of points per latitude of a reduced Gaussian grid,
# and the dimension its latitudes run along (see
# :meth:`earthkit.geo.grids.xarray.guesser.CoordinateGuesser._points_per_latitude`)
_MAPPING_TABLE_ATTRIBUTES = ("points_per_latitude", "accumulated_points_per_latitude", "latitude_dimension")

# the character budget of one gridspec in an error message: the JSON of a spec
# of unstructured points holds every one of them, which no message should dump
_SPEC_REPR_CHARS = 120


def grid_spec(data: Any, use_first: bool = False) -> Dict[str, Any]:
    """Return the gridspec of the grid the data sits on.

    Parameters
    ----------
    data : earthkit.data.Field or earthkit.data.FieldList or xarray.Dataset or xarray.DataArray
        The data to inspect. Every field of a ``FieldList``, and every
        geographic data variable of a ``Dataset``, must be on the same grid.
        A field answers its native ecCodes gridspec (its projection or spectral
        truncation included), never one rebuilt from its latitudes/longitudes;
        an xarray variable is located by the earthkit-data accessor when it
        carries one and otherwise detected from its CF coordinates and grid
        mappings, which for truly scattered data gives an unstructured lat/lon
        spec.
    use_first : bool
        Whether to return the grid of the first field, respectively of the
        first geographic data variable, without reading or checking any of
        the others. By default, all of them are inspected and a
        :class:`ValueError` is raised when they are not all on the same grid.

    Returns
    -------
    dict
        The gridspec of the data, as a plain ``dict``. This is the native
        spec of a field, or the detected spec of an xarray variable: it is
        only guaranteed to be one ``eckit.geo.Grid`` can be built from for
        those grids eckit knows; :func:`grid_object` reports the others.

    Raises
    ------
    TypeError
        If ``data`` is neither an earthkit-data field or field list nor an
        xarray ``Dataset`` or ``DataArray``.
    ValueError
        If the fields or variables are not all on the same grid (and
        ``use_first`` is False), if a field answers no gridspec at all, or if
        the input holds no grid to return: an empty ``FieldList``, an empty
        ``Dataset`` or one without any geographic variable.

    See Also
    --------
    grid_object

    Examples
    --------
    >>> import numpy as np
    >>> import xarray as xr
    >>> ds = xr.Dataset(
    ...     {"temperature": (("latitude", "longitude"), np.zeros((19, 36)))},
    ...     coords={"latitude": np.arange(-90.0, 91.0, 10.0), "longitude": np.arange(0.0, 360.0, 10.0)},
    ... )
    >>> spec = grid_spec(ds)
    >>> spec["grid"]  # the longitude/latitude increments, in degrees
    [10.0, 10.0]
    >>> spec["area"]  # north, west, south, east
    [90.0, 0.0, -90.0, 350.0]
    """
    items = _grid_specs(data, use_first=use_first)

    if len(items) == 1:
        return items[0][1]

    # the plain case first: one dict is the same grid as itself, whatever
    # eckit would make of it and however expensive building it is
    first = items[0][1]
    try:
        if all(spec == first for _, spec in items[1:]):
            return first
    except Exception:
        pass

    # group the items by their comparison key: two specs are the same grid
    # when they build the same eckit grid, and, for a spec eckit cannot build,
    # when their canonical JSON is equal
    representatives: List[Tuple[Any, Tuple[str, Dict[str, Any]]]] = []
    for label, spec in items:
        key = _spec_key(spec)
        if not any(key == seen_key for seen_key, _ in representatives):
            representatives.append((key, (label, spec)))

    if len(representatives) == 1:
        return first

    listed = "; ".join(f"{label}: {_describe_spec(spec)}" for label, spec in (rep[1] for rep in representatives))
    raise ValueError(
        f"The data is not on a single grid ({listed}). Pass use_first=True to return the grid of the first one."
    )


def grid_object(data: Any, use_first: bool = False) -> Grid:
    """Return the ``eckit.geo.Grid`` of the grid the data sits on.

    Parameters
    ----------
    data : earthkit.data.Field or earthkit.data.FieldList or xarray.Dataset or xarray.DataArray
        The data to inspect, as for :func:`grid_spec`.
    use_first : bool
        Whether to return the grid of the first field, respectively of the
        first geographic data variable, without reading or checking any of
        the others. See :func:`grid_spec`.

    Returns
    -------
    eckit.geo.Grid
        The grid built from the gridspec of the data (see :func:`grid_spec`).

    Raises
    ------
    TypeError
        If ``data`` is of an unsupported type, as for :func:`grid_spec`.
    ValueError
        If the data holds no single grid, as for :func:`grid_spec`, or if
        ``eckit.geo.Grid`` cannot be built from its gridspec: the error names
        the spec and quotes what eckit answered.

    See Also
    --------
    grid_spec

    Examples
    --------
    >>> import numpy as np
    >>> import xarray as xr
    >>> ds = xr.Dataset(
    ...     {"temperature": (("latitude", "longitude"), np.zeros((19, 36)))},
    ...     coords={"latitude": np.arange(-90.0, 91.0, 10.0), "longitude": np.arange(0.0, 360.0, 10.0)},
    ... )
    >>> grid_object(ds).type
    'regular_ll'
    """
    spec = grid_spec(data, use_first=use_first)
    return _build_grid(spec)


def _build_grid(spec: Dict[str, Any]) -> Grid:
    """Build the ``eckit.geo.Grid`` of a gridspec, with a clear error if eckit refuses it.

    Parameters
    ----------
    spec : dict
        The gridspec to build a grid from.

    Returns
    -------
    eckit.geo.Grid
        The grid of the spec.

    Raises
    ------
    ValueError
        If ``eckit.geo.Grid`` cannot be built from the spec.
    """
    from ._regrid.data.utils import normalise_grid_spec

    try:
        return Grid(normalise_grid_spec(spec))
    except Exception as e:
        raise ValueError(f"eckit cannot build a Grid from the grid spec {_describe_spec(spec)}: {e}") from e


def _spec_key(spec: Dict[str, Any]) -> Tuple[str, str]:
    """The comparison key of a gridspec: what tells the same grid from another.

    Parameters
    ----------
    spec : dict
        The gridspec to key.

    Returns
    -------
    tuple
        The uid of the eckit grid built from the spec, which takes two specs
        of one grid with different spellings to the same key, or, when eckit
        cannot build the spec at all, the canonical JSON of the dict, so that
        unsupported native specs still compare equal to themselves.
    """
    try:
        return ("grid", _build_grid(spec).uid)
    except Exception:
        return ("json", _canonical_json(spec))


def _canonical_json(spec: Dict[str, Any]) -> str:
    """The canonical JSON of a gridspec, the comparison key of a spec eckit cannot build."""
    return json.dumps(spec, sort_keys=True, default=str)


def _describe_spec(spec: Dict[str, Any]) -> str:
    """The gridspec as a short JSON text, for an error message."""
    text = json.dumps(spec, sort_keys=True, default=str)
    if len(text) > _SPEC_REPR_CHARS:
        text = text[: _SPEC_REPR_CHARS - 3] + "..."
    return text


def _grid_specs(data: Any, use_first: bool) -> List[Tuple[str, Dict[str, Any]]]:
    """The gridspec of every item of the data, as ``(label, spec)`` pairs.

    Parameters
    ----------
    data : Any
        The data to inspect: an earthkit-data ``Field`` or ``FieldList``, or
        an xarray ``Dataset`` or ``DataArray``.
    use_first : bool
        Whether to stop at the first item, leaving the others unread.

    Returns
    -------
    List[Tuple[str, dict]]
        One ``(label, spec)`` pair per field, respectively per geographic
        data variable, in the order of the data.

    Raises
    ------
    TypeError
        If the type of ``data`` is not supported.
    ValueError
        If the data holds no item with a grid to report.
    """
    if _is_xarray(data):
        return _xarray_grid_specs(data, use_first)

    if _is_field(data):
        return [("field", _field_grid_spec(data, 0))]

    if _is_fieldlist(data):
        fields = data.to_fieldlist() if hasattr(data, "to_fieldlist") else data
        items = []
        for i, field in enumerate(fields):
            items.append((f"field[{i}]", _field_grid_spec(field, i)))
            if use_first:
                break
        if not items:
            raise ValueError("Cannot determine a grid: the field list is empty.")
        return items

    raise TypeError(
        f"Cannot determine a grid from an object of type {type(data).__name__}: "
        "pass an earthkit-data Field or FieldList, or an xarray Dataset or DataArray."
    )


def _is_xarray(data: Any) -> bool:
    """Whether ``data`` is an xarray ``Dataset`` or ``DataArray``.

    ``xarray`` is only asked of when it is already loaded: nothing that is not
    an xarray object can become one by importing it here.
    """
    from earthkit.geo.utils import is_module_loaded

    if not is_module_loaded("xarray"):
        return False

    try:
        import xarray as xr

        return isinstance(data, (xr.Dataset, xr.DataArray))
    except Exception:
        return False


def _earthkit_data():
    """The loaded ``earthkit.data`` module, or None when it is not loaded.

    ``earthkit.data`` is an optional dependency, never imported by this
    module: an earthkit-data object can only be in hand when its package is
    already loaded.
    """
    import sys

    return sys.modules.get("earthkit.data")


def _is_field(data: Any) -> bool:
    """Whether ``data`` is an ``earthkit.data.Field``."""
    ekd = _earthkit_data()
    return ekd is not None and isinstance(data, ekd.Field)


def _is_fieldlist(data: Any) -> bool:
    """Whether ``data`` is an ``earthkit.data.FieldList``, or a field-list-like data object.

    The data objects of the current ``earthkit.data`` API (what a GRIB file
    source returns before it is turned into a field list) answer
    ``to_fieldlist()``; accepting them keeps the natural input of the readers
    working too.
    """
    ekd = _earthkit_data()
    if ekd is None:
        return False

    if isinstance(data, ekd.FieldList):
        return True

    return hasattr(data, "to_fieldlist") and not isinstance(data, (str, bytes))


def _field_grid_spec(field: Any, index: int) -> Dict[str, Any]:
    """The native gridspec of a single field.

    Parameters
    ----------
    field : earthkit.data.Field
        The field to inspect. Only its metadata is read.
    index : int
        Position of ``field`` in its field list, used in messages.

    Returns
    -------
    dict
        The gridspec the field answers: its ``geography.grid_spec()`` when it
        has one, and the ecCodes ``gridSpec`` key of its message otherwise --
        which is what describes a projected grid that ``geography.grid_spec()``
        leaves without a spec, and a spectral truncation. Never the
        latitudes/longitudes of the field: a GRIB grid is reported as it is
        written, not as an unstructured cloud of points.

    Raises
    ------
    ValueError
        If the field answers no gridspec at all.
    """
    spec = None
    try:
        spec = _as_spec_dict(field.geography.grid_spec())
    except Exception as e:
        LOG.debug("geography.grid_spec() failed for field[%s]: %s", index, e)

    if spec is None:
        try:
            spec = _as_spec_dict(field.metadata("gridSpec"))
        except Exception as e:
            LOG.debug("the gridSpec metadata key failed for field[%s]: %s", index, e)

    if spec is None:
        try:
            grid_type = field.metadata("gridType")
        except Exception:
            grid_type = None
        raise ValueError(
            f"Cannot determine a grid from field[{index}] (gridType {grid_type!r}): the field answers "
            "no grid spec. For a GRIB field that is the ecCodes 'gridSpec' key of its message."
        )

    return spec


def _as_spec_dict(spec: Any) -> Optional[Dict[str, Any]]:
    """A gridspec as a plain dict, or None when it is no spec.

    Accepts a dict, a JSON string and a grid object with a ``spec``, the
    forms in which a field or an accessor may hand a gridspec out; an empty
    dict is no spec either.
    """
    if spec is None:
        return None

    if isinstance(spec, dict):
        return spec or None

    if isinstance(spec, str):
        if not spec.strip():
            return None
        try:
            return _as_spec_dict(json.loads(spec))
        except ValueError:
            return None

    inner = getattr(spec, "spec", None)
    if isinstance(inner, dict):
        return _as_spec_dict(inner)

    LOG.debug("no gridspec in %r of type %s", spec, type(spec).__name__)
    return None


def _xarray_grid_specs(data: Any, use_first: bool) -> List[Tuple[str, Dict[str, Any]]]:
    """The gridspec of every geographic data variable of an xarray object.

    Parameters
    ----------
    data : xarray.Dataset or xarray.DataArray
        The object to inspect. A ``DataArray`` is taken as its single
        variable.
    use_first : bool
        Whether to stop at the first geographic variable, leaving the others
        uninspected. Nothing of them is read then, their attributes included:
        no variable past the one answered for can change the result, nor raise
        from metadata no grid needs.

    Returns
    -------
    List[Tuple[str, dict]]
        One ``(label, spec)`` pair per variable the data describes a grid
        for, in the order of the ``data_vars``, with the non-geographic ones
        (cell bounds, grid mappings and the tables they count their points
        with, a conventional latitude and longitude, plain time-series) left
        out: each variable is judged by the grid its own coordinates describe,
        not by the name the data beside it calls it by.

    Raises
    ------
    ValueError
        If no variable of the data is on a grid.
    """
    import xarray as xr

    if isinstance(data, xr.Dataset):
        ds = data
    else:
        # a DataArray holds no mapping variable to promote: it refers to one
        # of the dataset it came from, which the guesser then reports missing
        name = data.name if data.name is not None else "values"
        ds = data.to_dataset(name=name)

    items = []
    for name in ds.data_vars:
        spec = _variable_grid_spec(ds, name)
        if spec is None:
            continue
        items.append((f"variable {name!r}", spec))
        if use_first:
            break

    if not items:
        variables = ", ".join(repr(str(name)) for name in ds.data_vars)
        raise ValueError(
            f"Cannot determine a grid: no data variable of the xarray input describes one "
            f"(data variables: {variables or 'none'}). Pass data which is described by geographic "
            "coordinates or by a CF grid mapping."
        )

    return items


def _variable_grid_spec(ds: Any, name: Any) -> Optional[Dict[str, Any]]:
    """The gridspec of one data variable of a dataset, or None when it is not geographic.

    The detection of :func:`earthkit.geo.grids.xarray.loader.variables` is run
    for this variable alone, on a selection of the dataset that keeps it and
    everything it refers to: its coordinates, the grid mapping it names, the
    bounds and auxiliary-coordinate variables, the tables a reduced Gaussian
    mapping counts its points with, and the conventional latitude and
    longitude of a dataset holding them as data variables. Nothing of another
    variable is read then, attributes included, so a dataset which describes no
    grid for this one answers None whether or not the others could be placed.
    The loader itself is not called
    on the whole dataset, because it applies the grid an earthkit-data
    accessor answers to every variable at once, which would hide a dataset
    whose variables sit on different grids; and no eckit grid is built here,
    so a spec is had whatever eckit would make of it.

    Parameters
    ----------
    ds : xarray.Dataset
        The dataset holding the variable.
    name : Hashable
        The name of the variable to inspect.

    Returns
    -------
    dict or None
        The accessor's spec when the variable carries one, and otherwise the
        spec detected from the dataset: the gridspec of the grid inferred
        from its coordinates, or, for points no grid describes, its flat
        latitudes and longitudes as an unstructured spec. None when the
        variable describes no grid at all: fewer than two geographic
        coordinates and no grid mapping which numbers its points, or another
        variable of its selection naming it the bounds or the mapping which
        describes that one.
    """
    from .xarray.guesser import DefaultCoordinateGuesser
    from .xarray.patch import patch_dataset

    sub = patch_dataset(_variable_dataset(ds, name), {"latlon": None})

    if _declared_auxiliary(sub, name):
        # a variable of this selection, typically the coordinate whose cells
        # these are, names this one its bounds, its mapping, its auxiliary: it
        # describes that data, it is not data of its own, and the grid its
        # points happen to sit on is no variable to regrid (see
        # :func:`earthkit.geo.grids.xarray.loader.auxiliary_names`)
        return None

    accessor_spec = _accessor_grid_spec(ds[name])

    guess = DefaultCoordinateGuesser(sub)

    variable = sub[name]
    coordinates = []
    for coord in variable.coords:
        c = guess.guess(sub[coord], coord)
        if not c:
            raise AssertionError(f"Could not guess coordinate for {coord}")
        if coord not in variable.dims:
            c.is_dim = False
        coordinates.append(c)

    grid_coords = sum(1 for c in coordinates if c.is_grid)

    # the same routing as the loader's: a variable which carries both a
    # reduced Gaussian or HEALPix grid mapping and geographic coordinates is
    # located by the mapping; with neither enough coordinates it describes no
    # grid and is not geographic at all
    xr_grid = guess.reduced_gaussian_grid(variable)
    if xr_grid is None:
        xr_grid = guess.healpix_grid(variable)
    if xr_grid is None:
        if grid_coords < 2:
            return None
        try:
            xr_grid = guess.grid(coordinates, variable)
        except NotImplementedError:
            # coordinates classified as geographic which resolve to no grid
            # the loader knows: the variable is not on one either
            LOG.debug("no grid from the coordinates of variable %r", name)
            return None

    if accessor_spec is not None:
        return accessor_spec

    return _xr_grid_spec(xr_grid)


def _accessor_grid_spec(variable: Any) -> Optional[Dict[str, Any]]:
    """The gridspec the earthkit-data accessor answers for a variable, or None.

    A dataset an earthkit-data reader produced carries the spec of its
    reference field in the ``_earthkit`` attributes of its variables; the
    accessor of the variable itself is asked, not the one of the dataset,
    which would answer the spec of its first variable for all of them.
    """
    try:
        if not hasattr(variable, "earthkit"):
            return None
        return _as_spec_dict(variable.earthkit.grid_spec)
    except Exception as e:
        LOG.debug("no earthkit grid spec for variable %r: %s", getattr(variable, "name", None), e)
        return None


def _xr_grid_spec(xr_grid: Any) -> Optional[Dict[str, Any]]:
    """The gridspec of an ``XarrayGrid``, without building an eckit grid from it.

    What :func:`earthkit.geo.grids.xarray.loader.grid_from_xr_grid` turns into
    a grid, as a plain dict: the spec the grid detected from the data
    describes, or, when no grid fits the points, the latitudes and longitudes
    themselves as an unstructured spec.

    Parameters
    ----------
    xr_grid : XarrayGrid
        The grid detected for a variable.

    Returns
    -------
    dict or None
        The spec, or None when the grid answers neither a spec nor points.
    """
    spec = _as_spec_dict(xr_grid.grid_spec)
    if spec is not None:
        return spec

    try:
        lat, lon = xr_grid.latlons
    except Exception as e:
        LOG.debug("no latlons for the detected grid %s: %s", xr_grid, e)
        return None

    if lat is None or lon is None:
        return None

    import numpy as np

    return {"latitudes": np.asarray(lat).tolist(), "longitudes": np.asarray(lon).tolist()}


def _variable_dataset(ds: Any, name: Any) -> Any:
    """The selection of a dataset which holds one variable and everything it refers to.

    Parameters
    ----------
    ds : xarray.Dataset
        The dataset to select from.
    name : Hashable
        The variable to keep as data.

    Returns
    -------
    xarray.Dataset
        A new dataset holding that variable as its data, with every
        coordinate of it and, transitively, the variables the data and
        its coordinates name as their ``coordinates``, ``bounds``,
        ``climatology`` or ``grid_mapping``, the tables a grid mapping
        counts its points with, and the conventional ``latitude`` and
        ``longitude`` a dataset which holds them as data variables describes
        its points with. The other variables are left out: they sit on grids
        of their own, which this selection has nothing to say about.
    """
    from .xarray.guesser import CF_REFERENCES, cf_reference, parse_grid_mapping
    from .xarray.loader import promote_grid_mappings

    names = {name}
    ordered = [name]

    # a conventional latitude and longitude kept as data variables are the
    # coordinates of every variable of the dataset, which the patching of the
    # selection below turns into them (see _conventional_latlon). They are
    # asked for by name alone: no other variable's attributes are read to find
    # them, so keeping them costs a use_first run nothing about the rest
    if _conventional_latlon(ds):
        for coord in ("latitude", "longitude"):
            if coord not in names:
                names.add(coord)
                ordered.append(coord)

    # the coordinates of the variable travel with it: a mapping which
    # promote_grid_mappings made one is asked for by name, and the axes the
    # grid is built on are read of the selection. Only its own coordinates:
    # those of another variable of the dataset are no dependency of this one,
    # and their attributes have nothing to say about its grid
    for coord in ds[name].coords:
        if coord not in names:
            names.add(coord)
            ordered.append(coord)

    # every selected variable is asked for its references in turn: a grid
    # mapping is typically a coordinate, and the table it counts its points
    # with is found only through it
    queue = [ds[keep] for keep in ordered]
    while queue:
        for referenced in _references(queue.pop(0), parse_grid_mapping, cf_reference, CF_REFERENCES):
            if referenced in ds.variables and referenced not in names:
                names.add(referenced)
                ordered.append(referenced)
                queue.append(ds[referenced])

    # the mapping this variable refers to is a data variable of the selection:
    # made a coordinate, it travels with the variable it locates, as the
    # loader leaves it in the dataset it reads whole (see promote_grid_mappings)
    return promote_grid_mappings(ds[ordered])


def _conventional_latlon(ds: Any) -> bool:
    """Whether a dataset describes its points with conventional latitude and longitude data variables.

    The very condition :func:`earthkit.geo.grids.xarray.patch.patch_latlon`
    promotes them on: both names are data variables of the dataset and neither
    is a coordinate of it. Checked by name alone, so that a dataset whose
    variables sit on different grids loses nothing of them to the per-variable
    selections, whatever their own attributes hold.
    """
    if "latitude" in ds.coords or "longitude" in ds.coords:
        return False
    return "latitude" in ds.data_vars and "longitude" in ds.data_vars


def _declared_auxiliary(sub: Any, name: Any) -> bool:
    """Whether a variable of a selection is declared auxiliary by a variable of the same selection.

    One of the CF ``coordinates``, ``bounds``, ``climatology`` or
    ``grid_mapping`` attributes of a variable of ``sub`` -- the candidate
    itself, one of its coordinates, the mapping it names or the table that
    mapping counts its points with (see :func:`_variable_dataset`) -- names it,
    in the plain or the expanded form of the mapping attribute. Such a variable
    describes the data of the one referring to it: the loader never regrids it
    as data of its own (see
    :func:`earthkit.geo.grids.xarray.loader.auxiliary_names`), and neither does
    this, whatever the coordinates it happens to be indexed by.

    Nothing outside the selection is read for it: which variable a *later* one
    calls auxiliary can say nothing about the one answered for, and is not
    asked.
    """
    from .xarray.guesser import CF_REFERENCES, cf_reference

    for variable in sub.variables.values():
        for attribute in CF_REFERENCES:
            value = cf_reference(variable, attribute)
            if value and str(name) in value.split():
                return True

    return False


def _references(variable: Any, parse_grid_mapping: Any, cf_reference: Any, cf_references: Tuple[str, ...]) -> List[Any]:
    """The variables one variable of a dataset refers to.

    The CF attributes of :data:`CF_REFERENCES` in the attributes or the
    encoding of the variable, read in the plain and the expanded form of the
    grid mapping (see
    :func:`earthkit.geo.grids.xarray.guesser.parse_grid_mapping`), and, for
    what is a grid mapping itself, the table of points per latitude it names
    and the dimension that table runs along (see
    :meth:`earthkit.geo.grids.xarray.guesser.CoordinateGuesser._points_per_latitude`).
    """
    found = []

    for attribute in cf_references:
        value = cf_reference(variable, attribute)
        if not value:
            continue
        if attribute == "grid_mapping":
            found.extend(mapping for mapping, _coords in parse_grid_mapping(value))
        else:
            found.extend(value.split())

    attrs = getattr(variable, "attrs", None)
    if hasattr(attrs, "get"):
        for attribute in _MAPPING_TABLE_ATTRIBUTES:
            value = attrs.get(attribute)
            if isinstance(value, str) and value:
                found.append(value)

    return found
