# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Grid specs and grids of earthkit-data fields, GRIB messages and xarray data.

:func:`grid_spec` returns the gridspec of an ``earthkit.data``
:class:`~earthkit.data.Field` or :class:`~earthkit.data.FieldList`, of a raw
GRIB message given as ``bytes`` or ``io.BytesIO``, or of an ``xarray.Dataset``
or ``xarray.DataArray``; :func:`grid_object` builds the ``eckit.geo.Grid`` of
that spec. Spec extraction and Grid construction are separate steps: the spec
of every item (field or data variable) is taken first, without eckit, and only
a spec all items agree on is ever handed to ``eckit.geo.Grid``. That keeps a
native spec eckit cannot build -- a spectral truncation or an unsupported
projection -- readable as a dict, and reports it as the clear error of
:func:`grid_object` alone.

The machinery here reuses the detection of
:mod:`earthkit.geo.grids.xarray.loader` per data variable, and the metadata
paths of :mod:`earthkit.geo.grids._regrid.data.fieldlist`; neither module is
changed by it. A GRIB message is wrapped into an earthkit-data field and read
as one, exactly as the field fallback of
:meth:`earthkit.geo.grids._regrid.data.grib.GribMessageDataHandler.regrid`
does, which is also what gives it the increment check of a field.
``earthkit.data`` is never imported at module level: it is an optional
dependency, and an object of its classes can only have been built when the
package is already loaded. A message is no such object, so it is the one input
which can need the package imported here, and that happens on demand, where
the message is read (:func:`_grib_message_field`), whose error says what is
missing when it cannot be.
"""

from __future__ import annotations

import json
import logging
import math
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

# the GRIB metadata keys of the increments of a lat/lon grid, the longitude and
# the latitude one, each with the flag which says whether the message stores it
# at all: the "grid" of a regular or rotated lat/lon spec is that pair, in
# degrees (see _check_grib_increments)
_GRIB_INCREMENT_KEYS = (
    ("iDirectionIncrementInDegrees", "iDirectionIncrementGiven"),
    ("jDirectionIncrementInDegrees", "jDirectionIncrementGiven"),
)

# what the two of that pair are called in a message about a grid
_GRIB_INCREMENT_AXES = ("longitude", "latitude")

# how far a gridspec increment and the one the same message stores may be apart
# for the two still to be one increment: the spec holds what the span of the grid
# and the number of points give, and the message its own value at the precision
# its angles are encoded at (see _angle_step), so neither of the two is exact and
# a relative tolerance alone takes the rounding of a coarse encoding for a
# contradiction -- a 1/12 degree grid of a GRIB1 message is stored as 0.083
_GRIB_INCREMENT_RTOL = 1e-3

# how many steps of that encoding a spec increment and the stored one may be apart
# and still be one increment: the stored value is the increment the grid means put
# on the lattice of the message, at most one step from it, and the spec's is the
# span over the intervals of the grid, whose two ends are on that same lattice and
# so contribute at most one step between them
_GRIB_INCREMENT_STEPS = 2

# the coarsest lattice the check takes for one: no message encodes a lat/lon
# increment in steps of a hundredth of a degree or coarser, and an absurd
# angleSubdivisions must not be able to silence the check altogether
_GRIB_INCREMENT_MAX_STEP = 1e-2

# the lattice of a message which answers no angleSubdivisions: the million parts a
# GRIB2 angle is divided into
_GRIB_ANGLE_SUBDIVISIONS = 1e6

# the one gridspec entry which names no grid type of its own: the number of points
# of every latitude row. A spec of nothing but that is the reduced Gaussian spelling
# of eckit whatever the message means by it, which is why the spec ecCodes answers
# for a GRIB "reduced_ll" message -- this list alone -- builds a reduced Gaussian
# grid, with latitudes the field does not have (see :func:`_check_grid_type`)
_POINTS_PER_LATITUDE_KEY = "pl"

# the gridspec entries which put a rotation on the grid: eckit builds such a spec as
# the grid of its points with a rotation projection, and the type of the result is
# the unrotated one, so the "reduced_rotated_gg" the message calls it by is a name
# no eckit grid of that spec ever answers
_ROTATION_SPEC_KEYS = ("projection", "rotation")

# the one GRIB gridType of which that typeless list is the only spec ecCodes answers:
# for a field which declares it, no reading of the spec is the grid of the message --
# neither the reduced Gaussian grid eckit builds out of it nor the grid it builds for
# rows no Gaussian table agrees with -- so the spec is refused whichever way the build
# goes, and the refusal says so (see :func:`_check_grid_type`)
_AMBIGUOUS_GRID_TYPE = "reduced_ll"


def grid_spec(data: Any, use_first: bool = False) -> Dict[str, Any]:
    """Return the gridspec of the grid the data sits on.

    Parameters
    ----------
    data : earthkit.data.Field or earthkit.data.FieldList or bytes or io.BytesIO or xarray.Dataset or xarray.DataArray
        The data to inspect. Every field of a ``FieldList``, and every
        geographic data variable of a ``Dataset``, must be on the same grid.
        Only these are read: a data object of a reader, which is no field list
        until it is turned into one, is refused with the error below and never
        converted. A field answers its native ecCodes gridspec (its projection
        or spectral truncation included), never one rebuilt from its
        latitudes/longitudes; ``bytes`` and a ``BytesIO`` are taken for a raw
        GRIB message, wrapped into a field and answered that field's spec -- a
        buffer of more than one message is read as the first of them, while any
        other buffer of the same bytes, a ``bytearray`` or a ``memoryview``, is
        no message to read and refused with the error below; an xarray variable
        is located by the earthkit-data accessor when it carries one and
        otherwise detected from its CF coordinates and grid mappings, which for
        truly scattered data gives an unstructured lat/lon spec.
    use_first : bool
        Whether to return the grid of the first field, respectively of the
        first geographic data variable, without reading or checking any of
        the others. By default, all of them are inspected and a
        :class:`ValueError` is raised when they are not all on the same grid.
        A GRIB message is one item: the option says nothing of it.

    Returns
    -------
    dict
        The gridspec of the data, as a plain ``dict``. This is the native spec
        of a field, or the one of the field a GRIB message is wrapped into, or
        the detected spec of an xarray variable: it is only guaranteed to be
        one ``eckit.geo.Grid`` can be built from for those grids eckit knows;
        :func:`grid_object` reports the others.

    Raises
    ------
    TypeError
        If ``data`` is neither an earthkit-data field or field list, nor a
        GRIB message as ``bytes`` or a ``BytesIO``, nor an xarray ``Dataset``
        or ``DataArray``. A data object which is none of them, such as the file
        source a field list could still be made of, is refused here: it is
        never converted.
    ImportError
        If ``data`` is a GRIB message and ``earthkit.data`` cannot be imported
        to read it. It is the only input which needs the package to be asked
        for: a field or a field list is in hand with it already loaded.
    ValueError
        In any of these cases:

        - the fields or variables are not all on the same grid, and
          ``use_first`` is False;
        - a field, or a message wrapped into one, answers no gridspec at all;
        - the ``grid`` of a regular or rotated lat/lon spec of a field
          contradicts the increments its GRIB message stores, by more than
          either of them can hold: ecCodes computes the spec from the span and
          ignores the stored ``i/jDirectionIncrementInDegrees``;
        - the spec of a field is the typeless list of points per latitude and
          builds a grid of another type than the ``gridType`` its message
          declares: ecCodes answers that spec for a GRIB ``reduced_ll`` grid,
          while eckit reads a reduced Gaussian grid in the rows -- or no grid at
          all, for rows no Gaussian table agrees with. Either way the spec is
          refused: it is not the grid of the field;
        - the points of an xarray variable which fall back to the
          unstructured lat/lon spec hold a NaN or an infinite latitude or
          longitude;
        - the input holds no grid to return: an empty ``FieldList``, an
          empty ``Dataset`` or one without any geographic variable.

    See Also
    --------
    grid_object

    Notes
    -----
    Three known special cases of the detection:

    - A CF HEALPix variable holding a subset of the cell indices, not the
      whole sphere, is located by the unstructured fallback: its spec is the
      latitudes and longitudes of its cell centres, an ``unstructured_ll``
      grid, because eckit has no HEALPix subset grid -- a HEALPix spec
      always describes the complete sphere. A full-sphere HEALPix variable
      answers the HEALPix spec, and the points of a subset are reported
      exactly.
    - The ``projection`` entry of a spec is not always a dict: it can be a
      named eckit projection, a string such as ``"swisslv95"``, the
      documented eckit form for a projection registered under a name (the
      dict form ``{"type": "swisslv95"}`` is rejected by eckit).
    - Unlike :func:`earthkit.geo.grids.xarray.loader.variables`, which reads
      the whole dataset at once, this function judges every variable by its
      own references only: a variable which a *later* variable declares
      auxiliary, for example in its ``coordinates`` attribute, is still
      treated as a data variable. Nothing past the variable answered for is
      read then, which is what lets ``use_first`` stop at the first one.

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
    data : earthkit.data.Field or earthkit.data.FieldList or bytes or io.BytesIO or xarray.Dataset or xarray.DataArray
        The data to inspect, as for :func:`grid_spec`: a field, a field list, a
        GRIB message as ``bytes`` or a ``BytesIO``, or an xarray object; never a
        data object a field list would still be made of, and never a buffer
        which is no message.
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
    ImportError
        If ``data`` is a GRIB message and ``earthkit.data`` cannot be imported
        to read it, as for :func:`grid_spec`.
    ValueError
        For every reason :func:`grid_spec` can raise it, and one more:

        - the fields or variables are not all on the same grid, and
          ``use_first`` is False;
        - a field, or a message wrapped into one, answers no gridspec at all;
        - the ``grid`` of a lat/lon spec of a field contradicts the
          increments its GRIB message stores;
        - the spec of a field is the typeless list of points per latitude and
          builds a grid of another type than the ``gridType`` its message
          declares, or builds none: neither the reduced Gaussian grid eckit
          reads in such rows nor the grid it fails to build for them is the grid
          the field sits on (see :func:`grid_spec`);
        - the points of an xarray variable which fall back to the
          unstructured lat/lon spec hold a NaN or an infinite latitude or
          longitude;
        - the input holds no grid to return: an empty ``FieldList``, an
          empty ``Dataset`` or one without any geographic variable;
        - ``eckit.geo.Grid`` cannot be built from the gridspec, which a
          native spec eckit does not know -- a spectral truncation, an
          unsupported projection -- allows: the error names the spec and
          quotes what eckit answered.

    See Also
    --------
    grid_spec

    Notes
    -----
    The gridspec is taken as described in the notes of :func:`grid_spec`,
    the special cases included: a HEALPix subset is built here from the
    unstructured points of its cell centres, and a named ``projection``
    string such as ``"swisslv95"`` is a valid spec entry, which eckit
    resolves to its registered projection. A spec eckit cannot build at all
    stays readable as a dict by :func:`grid_spec` and is reported here as
    the error above.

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
    from .utils.spec_form import eckit_grid_from_spec

    try:
        # a dict spec goes over as its own JSON: see eckit_grid_from_spec
        return eckit_grid_from_spec(normalise_grid_spec(spec))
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
        The data to inspect: an earthkit-data ``Field`` or ``FieldList``, a raw
        GRIB message as ``bytes`` or ``io.BytesIO``, or an xarray ``Dataset``
        or ``DataArray``. Nothing else is read: a data object which is none of
        these, such as the file source a field list could still be made of, is
        refused here, not converted.
    use_first : bool
        Whether to stop at the first item, leaving the others unread.

    Returns
    -------
    List[Tuple[str, dict]]
        One ``(label, spec)`` pair per field, respectively per geographic data
        variable: the single pair of a GRIB message is labelled ``message``,
        the one of a field which stands alone ``field``, and the ones of a
        field list ``field[i]``. The labels of more than one item are what an
        error about the grids disagreeing names them by.

    Raises
    ------
    TypeError
        If the type of ``data`` is not supported.
    ImportError
        If ``data`` is a GRIB message and ``earthkit.data`` cannot be imported
        to read it (see :func:`_grib_message_field`).
    ValueError
        If the data holds no item with a grid to report.
    """
    if _is_xarray(data):
        return _xarray_grid_specs(data, use_first)

    if _is_field(data):
        return [("field", _field_grid_spec(data, 0))]

    if _is_fieldlist(data):
        # the field list is iterated as it is: its fields are read one by one,
        # and nothing of them is copied or converted on the way
        items = []
        for i, field in enumerate(data):
            items.append((f"field[{i}]", _field_grid_spec(field, i)))
            if use_first:
                break
        if not items:
            raise ValueError("Cannot determine a grid: the field list is empty.")
        return items

    if _is_grib_message(data):
        # the message is one item, of no list to number it in: the field it is
        # wrapped into answers its spec through the very path of a field, the
        # check of the increments its own message stores included
        return [("message", _field_grid_spec(_grib_message_field(data), 0))]

    raise TypeError(
        f"Cannot determine a grid from an object of type {type(data).__name__}: "
        "pass an earthkit-data Field or FieldList, a GRIB message as bytes or "
        "io.BytesIO, or an xarray Dataset or DataArray."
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

    Whether it is loaded is asked with :func:`earthkit.geo.utils.is_module_loaded`;
    a loaded package which cannot be imported (an entry blocking the import)
    counts as not loaded.

    ``earthkit.data`` is an optional dependency, never imported at module
    level by this module: an earthkit-data object can only be in hand when its
    package is already loaded. A raw GRIB message is no such object, and the
    one input which can need the package imported, done where the message is
    read (see :func:`_grib_message_field`) and not here.
    """
    from earthkit.geo.utils import is_module_loaded

    if not is_module_loaded("earthkit.data"):
        return None

    try:
        import earthkit.data
    except ImportError:
        # Loaded, but not usable: an entry which blocks the import.
        return None

    return earthkit.data


def _is_field(data: Any) -> bool:
    """Whether ``data`` is an ``earthkit.data.Field``."""
    ekd = _earthkit_data()
    return ekd is not None and isinstance(data, ekd.Field)


def _is_fieldlist(data: Any) -> bool:
    """Whether ``data`` is an ``earthkit.data.FieldList``.

    Only a field list of the ``earthkit.data`` API is one: a data object, such
    as what a file source returns before it is turned into a field list, is
    not accepted here and never converted into one -- :func:`_grid_specs`
    refuses it as an unsupported type.
    """
    ekd = _earthkit_data()
    return ekd is not None and isinstance(data, ekd.FieldList)


def _is_grib_message(data: Any) -> bool:
    """Whether ``data`` is a raw GRIB message: ``bytes`` or an ``io.BytesIO``.

    The same two buffers
    :class:`earthkit.geo.grids._regrid.data.grib.GribMessageDataHandler`
    matches on, so that what regrid reads as a message is a message here too:
    any other holder of the same bytes -- a ``bytearray``, a ``memoryview``, a
    plain ``str`` of them -- is not one, and neither is anything else which is
    no field, no field list and no xarray object.
    """
    from io import BytesIO

    return isinstance(data, (bytes, BytesIO))


def _grib_message_field(message: Any) -> Any:
    """The earthkit-data field a raw GRIB message is read as.

    The wrapping which
    :meth:`earthkit.geo.grids._regrid.data.grib.GribMessageDataHandler.regrid`
    does for such an input when its backend has no ``regrid_grib``: nothing is
    made of the buffer here but the handle ecCodes reads a field out of, and a
    buffer of more than one message is the first of them.

    Parameters
    ----------
    message : bytes or io.BytesIO
        The message to wrap. A ``BytesIO`` is taken whole, wherever its read
        position is.

    Returns
    -------
    earthkit.data.Field
        A field of the message, which :func:`_field_grid_spec` reads as the
        field of a field list: its spec and its metadata come from ecCodes,
        over no values of the message.

    Raises
    ------
    ImportError
        If ``earthkit.data`` cannot be imported: it is not an import this
        module makes at module level, and a message, unlike a field, cannot
        say that the package which reads it is already there.
    """
    from io import BytesIO

    if isinstance(message, BytesIO):
        message = message.getvalue()

    try:
        from earthkit.data.field.grib.create import create_grib_field_from_message
    except ImportError as e:
        raise ImportError(
            "Cannot determine a grid from a GRIB message: grid_spec() and grid_object() need "
            "earthkit-data to read one. Install earthkit-data, or pass the field the message "
            "is made of."
        ) from e

    return create_grib_field_from_message(message)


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
        If the field answers no gridspec at all, one which contradicts the
        increments its message stores (see :func:`_check_grib_increments`), or one
        whose grid is not the type its ``gridType`` declares -- another type, or no
        grid eckit can build for a message which declares the one that typeless spec
        cannot name (see :func:`_check_grid_type`).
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

    _check_grib_increments(field, spec, index)
    _check_grid_type(field, spec, index)

    return spec


def _check_grib_increments(field: Any, spec: Dict[str, Any], index: int) -> None:
    """Refuse a lat/lon gridspec whose increments contradict the ones the message stores.

    ecCodes computes the ``grid`` pair of a regular or rotated lat/lon gridspec
    from the area of the message and its number of points, and never looks at the
    increments it stores: a message which contradicts itself answers a spec of
    the increments its span implies and silently loses the ones it carries. Its
    own check, ``Ni*Nj`` against the point count, is why a wrongly encoded
    Gaussian grid answers no spec at all; without this one the two kinds of wrong
    encoding are treated differently, one refused and the other taken for a grid
    no field of the same message sits on.

    Nothing is checked where the message gives its increments no chance to
    contradict a spec: a spec whose ``grid`` is no pair of numbers, an increment
    it does not store, declares not given or answers as a missing value -- a
    Gaussian grid has no longitude increment of its own, and a GRIB1 subarea need
    not give its latitude one -- and an axis of a single point, for which ecCodes
    writes the increment of the spec as 0 whatever the message holds. What the two
    may be apart and still be one increment is the greater of a relative
    tolerance and a couple of steps of the lattice the message encodes its angles
    on (see :func:`_angle_step`): a grid of 1/12 of a degree is a
    ``0.0833333333333333`` spec over a ``0.083`` GRIB1 increment, and no
    contradiction is ever that small.

    Parameters
    ----------
    field : earthkit.data.Field
        The field whose spec is checked. Only its metadata is read.
    spec : dict
        The gridspec the field answered.
    index : int
        Position of ``field`` in its field list, used in the message.

    Raises
    ------
    ValueError
        If the increment of the spec and the one the message stores are not one
        and the same increment, apart from what either of them can hold.
    """
    grid = _grid_increments(spec)
    if grid is None:
        return

    counts = (_metadata_number(field, "Ni"), _metadata_number(field, "Nj"))
    step = _angle_step(field)

    axes = zip(_GRIB_INCREMENT_AXES, _GRIB_INCREMENT_KEYS, grid, counts)
    for axis, (increment_key, given_key), spec_value, points in axes:
        if points is None or points < 2:
            # one point spans no increment: the spec of such an axis says 0, and
            # no value the message holds for it can be checked against that
            continue

        stored = _stored_increment(field, increment_key, given_key)
        if stored is None:
            continue

        if _increments_agree(spec_value, stored, step):
            continue

        raise ValueError(
            f"Cannot determine a grid from field[{index}] (gridType {_metadata(field, 'gridType')!r}): its "
            f"grid spec and its message contradict one another in the {axis} direction, the spec of "
            f"{spec_value} degrees against the {stored} degrees {increment_key} stores."
        )


def _check_grid_type(field: Any, spec: Dict[str, Any], index: int) -> None:
    """Refuse a gridspec which is not a grid of the type the message declares.

    A spec ecCodes hands out for a GRIB grid is a typeless one: it names the grid it
    describes by its entries alone, and for every grid of them that is enough -- a
    ``grid`` pair is a lat/lon grid, a named truncation a Gaussian or a spectral one,
    a ``projection`` a map projection. The list of points per latitude is the
    exception: it is the reduced Gaussian spelling of eckit, and the spec of a GRIB
    ``reduced_ll`` field, a grid of the same rows on *equally spaced* latitudes, is
    nothing but that list. Built as it is read, such a field comes back a reduced
    Gaussian grid -- its own row counts against a Gaussian table of latitudes, which
    answers 73.8 degrees for the row the message puts at 90 -- or, for rows no such
    table counts, no grid at all. Neither is the grid of the message, and nothing along
    the way says so. The one key of that ambiguity is compared here, against the only
    name of the grid the message itself answers: the type of the grid the spec builds is
    the ``gridType`` of the field, or the spec is not the grid the field is on.

    Every other spec is left to itself: it names its own type, or carries a rotation
    which eckit spells as the unrotated type of its points, and a field which answers no
    ``gridType`` has nothing to be compared with. A spec eckit builds no grid from keeps
    its own error -- :func:`grid_object` reports it and :func:`grid_spec` reads the dict
    -- for every gridType but the one this check is about: a field which declares
    ``reduced_ll`` and answers the typeless rows is refused here whether eckit reads
    another grid in them or none at all, since neither of the two is its grid.

    Parameters
    ----------
    field : earthkit.data.Field
        The field whose spec is checked. Only its metadata is read.
    spec : dict
        The gridspec the field answered.
    index : int
        Position of ``field`` in its field list, used in the message.

    Raises
    ------
    ValueError
        If the spec is the typeless list of points per latitude and the grid eckit
        builds from it is of another type than the ``gridType`` of the message, or it
        builds none for a message which declares the ambiguous gridType.
    """
    if _POINTS_PER_LATITUDE_KEY not in spec or "type" in spec:
        return
    if any(key in spec for key in _ROTATION_SPEC_KEYS):
        return

    grid_type = _metadata(field, "gridType")
    if not isinstance(grid_type, str) or not grid_type:
        return

    try:
        grid = _build_grid(spec)
    except Exception as e:
        if grid_type != _AMBIGUOUS_GRID_TYPE:
            # an unsupported spec of a grid which is not the ambiguous one is the error
            # it always was: grid_object says what eckit answered, grid_spec reads the dict
            LOG.debug("the spec of field[%s] builds no grid its gridType could be checked against: %s", index, e)
            return
        cause = e.__cause__ if e.__cause__ is not None else e
        reason = f"no grid at all ({cause})"
    else:
        if grid.type == grid_type:
            return
        reason = f"the {grid.type!r} grid, not the {grid_type!r} one the message is on"

    raise ValueError(
        f"Cannot determine a grid from field[{index}] (gridType {grid_type!r}): its grid spec "
        f"{_describe_spec(spec)} cannot be turned into a grid of that type. A spec of nothing but the "
        f"number of points per latitude names no grid type, and this is what eckit makes of such rows: "
        f"{reason}"
    )


def _angle_step(field: Any) -> float:
    """The step of the lattice a message encodes its angles on, in degrees.

    A GRIB angle is a whole number of the parts ``angleSubdivisions`` cuts a
    degree into, which is why the same grid means something different in each
    edition: the 1/12 of a degree the span of a GRIB1 grid implies is stored as
    ``0.083`` -- a thousandth of a degree is as fine as its angles get -- while a
    GRIB2 message holds ``0.083333``. Comparing a spec increment with such a
    stored one without asking the message how finely it can speak is what takes a
    valid grid for a wrongly encoded one, so the step comes from its own key.
    """
    subdivisions = _metadata_number(field, "angleSubdivisions")
    if subdivisions is None or subdivisions <= 0:
        return 1.0 / _GRIB_ANGLE_SUBDIVISIONS
    return min(1.0 / subdivisions, _GRIB_INCREMENT_MAX_STEP)


def _increments_agree(spec_value: float, stored: float, step: float) -> bool:
    """Whether the increment of a spec and the one its message stores are one increment.

    The two are allowed the greater of a relative tolerance -- the spec holds a
    float computed from the span of the grid, the message a value put on the
    lattice it encodes angles on -- and a couple of steps of that lattice, which
    is what the rounding of a coarse message costs (see
    :func:`_angle_step` and :data:`_GRIB_INCREMENT_STEPS`).
    """
    return math.isclose(spec_value, stored, rel_tol=_GRIB_INCREMENT_RTOL, abs_tol=_GRIB_INCREMENT_STEPS * step)


def _grid_increments(spec: Dict[str, Any]) -> Optional[Tuple[float, float]]:
    """The ``grid`` of a gridspec as a pair of increments, or None when it is no such pair.

    A regular or a rotated lat/lon grid spells its increments as the longitude
    and the latitude one, in degrees, in that order; a Gaussian or spectral grid
    names its truncation, a projection gives its steps in metres and an
    unstructured grid spells no grid at all, so none of those has a GRIB
    increment to agree with.
    """
    grid = spec.get("grid")
    if not isinstance(grid, (list, tuple)) or len(grid) != 2:
        return None
    try:
        return (float(grid[0]), float(grid[1]))
    except (TypeError, ValueError):
        return None


def _stored_increment(field: Any, increment_key: str, given_key: str) -> Optional[float]:
    """The increment a message stores along one axis, or None when it gives none to compare.

    None when the flag of the axis says its increment is not given -- which is
    what its ``Given`` key answers, and, for a template which holds no such key,
    what resolution and component flags of 0 say of both axes at once, as the
    ``i`` and the ``j`` bit of that mask are set with the increments -- and when
    the increment itself is answered as nothing. What is not written down
    contradicts no spec.
    """
    given = _metadata_number(field, given_key)
    if given == 0:
        return None
    if given is None and _metadata_number(field, "resolutionAndComponentFlags") == 0:
        return None
    return _metadata_number(field, increment_key)


def _metadata(field: Any, key: str) -> Any:
    """The value of a metadata key of a field, or None when it answers none.

    A key the message does not hold, a value ecCodes cannot compute and an object
    which is no field at all all answer the same None: what a field cannot say is
    never checked against, as for a key :func:`earthkit.geo.grids.xarray.grib_keys.grib_value`
    reads from the attributes of a variable.
    """
    try:
        return field.metadata(key)
    except Exception:
        return None


def _metadata_number(field: Any, key: str) -> Optional[float]:
    """The value of a metadata key of a field as a finite number, or None when it is no number.

    A missing value -- what ecCodes answers for a GRIB entry which is not set --,
    an infinity, a NaN and a string say nothing, and are as unread as a key the
    message never held.
    """
    value = _metadata(field, key)
    if value is None or isinstance(value, (str, bytes, bool)):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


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

    Raises
    ------
    ValueError
        If the variable is on no grid and its points are not all coordinates,
        a non-finite latitude or longitude of the unstructured fallback (see
        :func:`_check_finite_points`).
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

    return _xr_grid_spec(xr_grid, name)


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


def _xr_grid_spec(xr_grid: Any, name: Any) -> Optional[Dict[str, Any]]:
    """The gridspec of an ``XarrayGrid``, without building an eckit grid from it.

    What :func:`earthkit.geo.grids.xarray.loader.grid_from_xr_grid` turns into
    a grid, as a plain dict: the spec the grid detected from the data
    describes, or, when no grid fits the points, the latitudes and longitudes
    themselves as an unstructured spec. Only such a fallback is checked: a grid
    which answers a spec of its own describes points this module neither reads
    nor judges.

    Parameters
    ----------
    xr_grid : XarrayGrid
        The grid detected for a variable.
    name : Hashable
        The name of the variable those points are the data of, used in the
        message which refuses them.

    Returns
    -------
    dict or None
        The spec, or None when the grid answers neither a spec nor points.

    Raises
    ------
    ValueError
        If no grid fits the points and some of them are no coordinate (see
        :func:`_check_finite_points`).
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

    _check_finite_points(name, lat, lon)

    return {"latitudes": np.asarray(lat).tolist(), "longitudes": np.asarray(lon).tolist()}


def _check_finite_points(name: Any, lat: Any, lon: Any) -> None:
    """Refuse a list of points of which some are no coordinates.

    The unstructured spec of a variable is the list of its own points: one entry
    beside each value of the data, so nothing can be dropped from it and nothing
    is left to say where a point is not. A latitude or a longitude which is a NaN
    or an infinity is therefore no point of a grid at all -- and yet eckit builds
    one out of such a list without a word, handing the missing value back as the
    coordinate of the data point beside it. A spec kept through that says nothing
    about where those values sit, and no consumer of the grid can tell. The
    off-disk pixels of a projected grid are one such case -- they are how a
    projection no regular spec fits comes to answer nothing but these points --
    and scattered points whose coordinates are missing reach it the same way.

    Parameters
    ----------
    name : Hashable
        The name of the variable the points are the data of, used in the message.
    lat : Any
        The latitudes of the points, in degrees, as the grid answers them.
    lon : Any
        The longitudes of the points, in degrees.

    Raises
    ------
    ValueError
        If a point has a non-finite latitude or longitude, each such point
        counted once. Nothing is checked when the two lists are no arrays of
        numbers to count in, or do not hold one point each: a spec of them is
        refused by the grid built from it, as it always was.
    """
    import numpy as np

    try:
        latitudes = np.asarray(lat, dtype=np.float64).ravel()
        longitudes = np.asarray(lon, dtype=np.float64).ravel()
    except (TypeError, ValueError) as e:
        LOG.debug("the points of variable %r are no numbers to count in: %s", name, e)
        return

    if latitudes.size != longitudes.size:
        # two lists which do not number one point each are no points to judge:
        # nothing here can say which value of the data either of them stands beside
        LOG.debug(
            "the points of variable %r do not pair: %s latitudes against %s longitudes",
            name,
            latitudes.size,
            longitudes.size,
        )
        return

    bad = int(np.count_nonzero(~np.isfinite(latitudes) | ~np.isfinite(longitudes)))
    if not bad:
        return

    raise ValueError(
        f"Cannot determine a grid from variable {name!r}: a non-finite latitude or longitude at "
        f"{bad} of its {latitudes.size} points. No structured grid was detected, and an unstructured "
        "gridspec needs a finite latitude and longitude for every point. Possible causes are, for "
        "example, projected points outside the Earth's disk or missing coordinate values."
    )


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
