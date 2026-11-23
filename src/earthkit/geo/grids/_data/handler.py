# (C) Copyright 2023 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Abstract base class for the regrid data-handler dispatch mechanism.

A :class:`DataHandler` subclass regrids one supported data type (e.g. a
``FieldList``, an xarray object, a raw GRIB message) and is registered via a
``handler`` attribute in its module (see
:mod:`earthkit.geo.grids._data`).
"""

import logging
from abc import ABCMeta, abstractmethod

LOG = logging.getLogger(__name__)


OPTIONAL_BACKENDS_KWARGS = ["inventory"]


class DataHandler(metaclass=ABCMeta):
    """Abstract base class for a data-type-specific regrid handler.

    Subclasses must implement :meth:`regrid` and are expected to expose a
    ``match(values)`` static method used by
    :func:`~earthkit.geo.grids._data.get_data_handler` to select the
    handler for a given data object. Subclasses that support grid discovery
    (used by :func:`~earthkit.geo.grids._data.get_grid_from_data`)
    also override :meth:`get_grid`, and those that give access to their values
    (used by :func:`~earthkit.geo.grids._data.map_values_from_data`)
    override :meth:`map_values`.
    """

    @abstractmethod
    def regrid(self, values, in_grid=None, out_grid=None, **kwargs):
        """Regrid ``values`` from ``in_grid`` onto ``out_grid``.

        Parameters
        ----------
        values : Any
            The data to regrid, of the type this handler supports.
        in_grid : Any, optional
            The input grid or grid spec.
        out_grid : Any, optional
            The output grid or grid spec.
        **kwargs : dict
            Must include ``backend`` (name or object of the regrid backend
            to use, see :meth:`backend_from_kwargs`). Any other keyword
            arguments are handler/backend-specific.

        Returns
        -------
        Any
            The regridded data, of the same type as ``values``.
        """
        pass

    def get_grid(self, data, in_grid=None, **kwargs):
        """Return the grid ``data`` is defined on.

        Subclasses that support grid discovery override this; the base
        implementation raises :class:`NotImplementedError`.

        Parameters
        ----------
        data : Any
            The data to find the grid for, of the type this handler supports.
        in_grid : Any, optional
            The input grid or grid spec. When given, it takes precedence over
            a grid discovered in ``data``.
        **kwargs : dict
            Handler-specific options. Backend-less methods must not require a
            ``backend`` here (see :meth:`backend_from_kwargs` with
            ``required=False``).

        Returns
        -------
        eckit.geo.Grid
            The grid ``data`` is defined on.

        Raises
        ------
        NotImplementedError
            If this handler does not support grid discovery.
        """
        raise NotImplementedError(f"{type(self).__name__} does not implement get_grid()")

    def map_values(self, data, func, in_grid=None, **kwargs):
        """Call ``func`` with the grid and the values of each part of ``data``.

        Subclasses that support access to their values override this; the base
        implementation raises :class:`NotImplementedError`. It is the reusable,
        backend-free layer for methods that need the values of the data and not
        only its grid (see :meth:`get_grid`), e.g. a search returning the values
        at the points it found.

        Parameters
        ----------
        data : Any
            The data to take the values from, of the type this handler supports.
            Data with several parts (e.g. the fields of a FieldList, or the
            geographical variables of a Dataset) is visited part by part.
        func : callable
            Called once per (grid, values) part of the data as
            ``func(grid, values)``. ``grid`` is the ``Grid`` that part is
            defined on, and ``values`` is a NumPy array with the points of that
            grid on its LAST axis (leading dimensions such as time or level are
            kept). Its return value is the result for that part.
        in_grid : Any, optional
            The input grid or grid spec. When given, it takes precedence over a
            grid discovered in ``data`` and is used for every part of it.
        **kwargs : dict
            Handler-specific options. Backend-less methods must not require a
            ``backend`` here (see :meth:`backend_from_kwargs` with
            ``required=False``).

        Returns
        -------
        Any
            The results of ``func``, in a container mirroring the structure of
            ``data``: the single result for data with one part, a list with one
            result per part for data such as a FieldList, or a dict keyed by
            name for data such as an xarray Dataset.

        Raises
        ------
        NotImplementedError
            If this handler does not support value access.
        """
        raise NotImplementedError(f"{type(self).__name__} does not implement map_values()")

    def backend_from_kwargs(self, kwargs, required=True):
        """Pop and resolve the ``backend`` (and its options) from ``kwargs``.

        Parameters
        ----------
        kwargs : dict
            The keyword arguments to pop from, modified in place. The
            ``"backend"`` key is required unless ``required`` is False; any
            keys listed in :data:`OPTIONAL_BACKENDS_KWARGS` (e.g.
            ``"inventory"``) are also popped and forwarded to the backend
            constructor.
        required : bool
            Whether a ``"backend"`` must be present in ``kwargs``. Pass
            ``False`` for backend-less methods: None is returned when no
            backend is given.

        Returns
        -------
        Backend or None
            The resolved backend instance, or None when ``required`` is
            False and ``kwargs`` has no ``"backend"`` key.

        Raises
        ------
        ValueError
            If ``required`` and ``kwargs`` has no ``"backend"`` key.
        """
        backend = kwargs.pop("backend", None)
        if backend is None:
            if not required:
                return None
            raise ValueError("Missing 'backend' keyword argument")

        from earthkit.geo.grids._regrid.backends import Backend

        if isinstance(backend, Backend):
            return backend

        b_kwargs = {}
        for k in OPTIONAL_BACKENDS_KWARGS:
            if k in kwargs:
                b_kwargs[k] = kwargs.pop(k)
        return self.get_backend(backend, **b_kwargs)

    def get_backend(self, backend, **backend_kwargs):
        """Resolve a backend name (or object) into a backend instance.

        Parameters
        ----------
        backend : str or Backend
            The registered backend name, or an already-constructed backend.
        **backend_kwargs : dict
            Keyword arguments passed to the backend constructor.

        Returns
        -------
        Backend
            The resolved backend instance.

        Raises
        ------
        ValueError
            If no backend can be resolved.
        """
        from earthkit.geo.grids._regrid.backends import get_backend

        backend = get_backend(backend, **backend_kwargs)

        if not backend:
            raise ValueError(f"No backend={backend} found")

        return backend
