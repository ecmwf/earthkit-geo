# (C) Copyright 2023 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

import logging

from ..handler import DataHandler
from ..utils import create_grid_object
from .grid import get_grid as get_field_grid

LOG = logging.getLogger(__name__)


class FieldListDataHandler(DataHandler):
    """Regrid data handler for ``earthkit.data.FieldList`` objects."""

    @staticmethod
    def match(data):
        """Return True if ``data`` is an ``earthkit.data.FieldList``."""
        from earthkit.geo.utils import is_module_loaded

        if not is_module_loaded("earthkit.data"):
            return False

        try:
            import earthkit.data

            return isinstance(data, earthkit.data.FieldList) and hasattr(data, "get")
        except Exception:
            return False

    def regrid(self, data, in_grid=None, out_grid=None, **kwargs):
        """Regrid every field in a ``FieldList``.

        Parameters
        ----------
        data : earthkit.data.FieldList
            The fields to regrid.
        in_grid : Any, optional
            Input grid or grid spec. When not provided it is determined per-field
            from its metadata.
        out_grid : Any
            Output grid or grid spec. Must be provided.
        **kwargs : dict
            Must include ``backend`` (name or object of the regrid backend to use).
            Any other keyword arguments are forwarded to the backend.

        Returns
        -------
        earthkit.data.FieldList
            A new field list with the regridded fields.

        Raises
        ------
        ValueError
            If ``out_grid`` is not provided.
        """
        backend = self.backend_from_kwargs(kwargs)
        in_grid = create_grid_object(in_grid)
        out_grid = create_grid_object(out_grid)

        if out_grid is None:
            raise ValueError("out_grid must be specified")

        fields = []
        for i, field in enumerate(data):
            r = self._regrid_field(field, i, backend, in_grid, out_grid, **kwargs)
            fields.append(r)

        from earthkit.data import FieldList

        return FieldList.from_fields(fields)

    def _regrid_field(self, field, index, backend, in_grid, out_grid, **kwargs):
        """Regrid a single field, dispatching to the GRIB or generic implementation.

        Parameters
        ----------
        field : earthkit.data.Field
            The field to regrid.
        index : int
            Position of ``field`` in its parent :class:`~earthkit.data.FieldList`.
        backend : object
            Regrid backend to use.
        in_grid : Any, optional
            Input grid or grid spec.
        out_grid : Any
            Output grid or grid spec.
        **kwargs : dict
            Additional keyword arguments forwarded to the backend.

        Returns
        -------
        earthkit.data.Field
            The regridded field.
        """
        message = None
        if field._get_grib():
            message = field.message()

        if message is not None:
            from .grib import regrid_grib_field

            return regrid_grib_field(field, message, index, in_grid, out_grid, backend, **kwargs)
        else:
            from .generic import regrid_generic_field

            return regrid_generic_field(field, index, in_grid, out_grid, backend, **kwargs)

    def get_grid(self, data, in_grid=None, **kwargs):
        """Return the grid every field of a ``FieldList`` is defined on.

        When ``in_grid`` is given it is returned as a ``Grid`` directly,
        without inspecting the fields (as in ``regrid``). Otherwise the grid
        is determined per field (see :func:`~.grid.get_grid`): all fields must
        be on the same grid, and that grid is returned.

        Parameters
        ----------
        data : earthkit.data.FieldList
            The fields to find the grid for.
        in_grid : Any, optional
            Input grid or grid spec. When given it takes precedence over the
            grids of the fields.
        **kwargs : dict
            Unused, accepted for the uniform handler interface.

        Returns
        -------
        eckit.geo.Grid
            The grid shared by all the fields, or ``in_grid`` when given.

        Raises
        ------
        ValueError
            If ``data`` is empty, if the grid of a field cannot be determined,
            or if the fields are not all on the same grid (compared with
            ``Grid.uid``).
        """
        if in_grid is not None:
            return create_grid_object(in_grid)

        grid = None
        for i, field in enumerate(data):
            field_grid = get_field_grid(field, i)

            if field_grid is None:
                raise ValueError(
                    f"Grid of field[{i}] could not be determined from data. "
                    "Provide an explicit input grid via the 'in_grid' parameter."
                )

            if grid is None:
                grid = field_grid
            elif field_grid.uid != grid.uid:
                raise ValueError(
                    f"Fields are on different grids: field[0] ({grid.size()} points, uid={grid.uid}) "
                    f"and field[{i}] ({field_grid.size()} points, uid={field_grid.uid}). "
                    "Provide an explicit input grid via the 'in_grid' parameter."
                )

        if grid is None:
            raise ValueError(
                "Cannot determine the grid of an empty FieldList. "
                "Provide an explicit input grid via the 'in_grid' parameter."
            )

        return grid

    def map_values(self, data, func, in_grid=None, **kwargs):
        """Call ``func`` with the grid and the values of every field of a ``FieldList``.

        Each field is a part of the data, so ``func`` is called once per field and
        the results are returned as a list, in field order. Fields may be on
        different grids: each field uses its own grid (see
        :func:`~.grid.get_grid`) and so its values may have a different number of
        points. This is unlike :meth:`get_grid`, which requires all the fields to
        share one grid.

        Parameters
        ----------
        data : earthkit.data.FieldList
            The fields to take the grid and the values from.
        func : callable
            Called once per field as ``func(grid, values)``, with the grid of that
            field and its values as a 1-D NumPy array (see
            ``field.to_numpy(flatten=True)``).
        in_grid : Any, optional
            Input grid or grid spec. When given it takes precedence over the grids
            of the fields and is used for every field, without inspecting them.
        **kwargs : dict
            Unused, accepted for the uniform handler interface.

        Returns
        -------
        list
            The results of ``func``, one per field, in field order. An empty
            ``FieldList`` gives an empty list.

        Raises
        ------
        ValueError
            If the grid of a field cannot be determined and ``in_grid`` is not
            given, or if the number of values of a field does not match the
            number of points of its grid (whether that grid was determined from
            the field or given as ``in_grid``). The name of the field is in the
            message.
        """
        grid = None
        if in_grid is not None:
            grid = create_grid_object(in_grid)

        results = []
        for i, field in enumerate(data):
            field_grid = grid if grid is not None else get_field_grid(field, i)

            if field_grid is None:
                raise ValueError(
                    f"Grid of field[{i}] could not be determined from data. "
                    "Provide an explicit input grid via the 'in_grid' parameter."
                )

            values = field.to_numpy(flatten=True)
            if values.size != field_grid.size():
                raise ValueError(
                    f"field[{i}] has {values.size} values, which does not match "
                    f"the {field_grid.size()} points of its grid"
                )

            results.append(func(field_grid, values))

        return results


class FieldDataHandler(DataHandler):
    """Regrid data handler for a single ``earthkit.data.Field``."""

    @staticmethod
    def match(data):
        """Return True if ``data`` is an ``earthkit.data.Field``."""
        from earthkit.geo.utils import is_module_loaded

        if not is_module_loaded("earthkit.data"):
            return False

        try:
            import earthkit.data

            return isinstance(data, earthkit.data.Field) and hasattr(data, "get")
        except Exception:
            return False

    def regrid(self, data, **kwargs):
        """Regrid a single field by wrapping it in a one-element ``FieldList``.

        Parameters
        ----------
        data : earthkit.data.Field
            The field to regrid.
        **kwargs : dict
            Forwarded to :meth:`FieldListDataHandler.regrid`.

        Returns
        -------
        earthkit.data.Field
            The regridded field.
        """
        from earthkit.data import FieldList

        ds = FieldList.from_fields([data])
        return FieldListDataHandler().regrid(ds, **kwargs)[0]

    def get_grid(self, data, in_grid=None, **kwargs):
        """Return the grid a single field is defined on.

        Wraps the field in a one-element ``FieldList`` and delegates to
        :meth:`FieldListDataHandler.get_grid`.

        Parameters
        ----------
        data : earthkit.data.Field
            The field to find the grid for.
        in_grid : Any, optional
            Input grid or grid spec. When given it takes precedence over the
            grid of the field.
        **kwargs : dict
            Unused, accepted for the uniform handler interface.

        Returns
        -------
        eckit.geo.Grid
            The grid of the field, or ``in_grid`` when given.

        Raises
        ------
        ValueError
            As in :meth:`FieldListDataHandler.get_grid`.
        """
        from earthkit.data import FieldList

        ds = FieldList.from_fields([data])
        return FieldListDataHandler().get_grid(ds, in_grid=in_grid, **kwargs)

    def map_values(self, data, func, in_grid=None, **kwargs):
        """Call ``func`` with the grid and the values of a single field.

        Wraps the field in a one-element ``FieldList`` and delegates to
        :meth:`FieldListDataHandler.map_values`, returning that list's only
        element: a field has one part, so its result is not a list.

        Parameters
        ----------
        data : earthkit.data.Field
            The field to take the grid and the values from.
        func : callable
            Called once as ``func(grid, values)``, with the grid of the field and
            its values as a 1-D NumPy array.
        in_grid : Any, optional
            Input grid or grid spec. When given it takes precedence over the grid
            of the field.
        **kwargs : dict
            Unused, accepted for the uniform handler interface.

        Returns
        -------
        Any
            Whatever ``func(grid, values)`` returned, unchanged.

        Raises
        ------
        ValueError
            As in :meth:`FieldListDataHandler.map_values`.
        """
        from earthkit.data import FieldList

        ds = FieldList.from_fields([data])
        return FieldListDataHandler().map_values(ds, func, in_grid=in_grid, **kwargs)[0]


handler = [FieldListDataHandler, FieldDataHandler]
