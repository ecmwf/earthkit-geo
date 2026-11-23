# (C) Copyright 2023 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""NumPy array backend for the regrid data-handler dispatch mechanism.

Exposes :data:`handler`, the :class:`NumpyDataHandler` class used by
:func:`earthkit.geo.grids._regrid.array.regrid` to regrid a plain NumPy
array.
"""

import logging

from .handler import DataHandler
from .utils import create_grid_object, scatter_projected_grid

LOG = logging.getLogger(__name__)


class NumpyDataHandler(DataHandler):
    """Regrid data handler for a plain NumPy ``ndarray``."""

    @staticmethod
    def match(data):
        """Return True if ``data`` is a NumPy ``ndarray``.

        Parameters
        ----------
        data : Any
            The data to check.

        Returns
        -------
        bool
            True if ``data`` is a NumPy ``ndarray``.

        Notes
        -----
        This handler is not registered in
        :data:`earthkit.geo.grids._data.DATA_HANDLERS` (only
        ``fieldlist``, ``grib`` and ``xarray`` are), so ``match`` is not
        exercised by :func:`~earthkit.geo.grids._data.get_data_handler`;
        :func:`earthkit.geo.grids._regrid.array.regrid` uses
        :class:`NumpyDataHandler` directly instead.
        """
        import numpy as np

        return isinstance(data, np.ndarray)

    def regrid(self, data, in_grid=None, out_grid=None, **kwargs):
        """Regrid a NumPy array by delegating directly to the backend.

        Parameters
        ----------
        data : numpy.ndarray
            The values to regrid, defined on ``in_grid``.
        in_grid : Any, optional
            The input grid or grid spec. A PROJ-source projected grid is
            converted to its unstructured lat/lon points (see
            :func:`~earthkit.geo.grids._data.utils.scatter_projected_grid`).
        out_grid : Any, optional
            The output grid or grid spec.
        **kwargs : dict
            Must include ``backend`` (name or object of the regrid backend
            to use). Any other keyword arguments are forwarded to the
            backend's ``regrid`` method.

        Returns
        -------
        Tuple[numpy.ndarray, Any]
            The regridded values and the (possibly backend-adjusted) output
            grid spec.
        """
        backend = self.backend_from_kwargs(kwargs)
        # MIR cannot parse a "+proj=..." source string as an input grid, so a
        # PROJ-source projected grid is scattered to its unstructured lat/lon points
        # before reaching the backend; out_grid is passed on as it is.
        in_grid = scatter_projected_grid(in_grid)
        return backend.regrid(data, in_grid, out_grid, **kwargs)

    def get_grid(self, data, in_grid=None, **kwargs):
        """Return the grid a NumPy array is defined on.

        A plain array carries no grid information, so ``in_grid`` must be
        given; it is returned as a ``Grid`` object (see
        :func:`~earthkit.geo.grids._data.utils.create_grid_object`),
        with its number of points checked against the array.

        Parameters
        ----------
        data : numpy.ndarray
            The values, laid out on ``in_grid``.
        in_grid : Any
            The grid or grid spec the array is defined on. Must be provided.
        **kwargs : dict
            Unused, accepted for the uniform handler interface.

        Returns
        -------
        eckit.geo.Grid
            ``in_grid`` as a ``Grid`` object.

        Raises
        ------
        ValueError
            If ``in_grid`` is not provided, or its number of points does not
            match ``data.size``.
        """
        if in_grid is None:
            raise ValueError("in_grid must be specified for a NumPy array")

        grid = create_grid_object(in_grid)
        if grid.size() != data.size:
            raise ValueError(f"Array of size {data.size} does not match the {grid.size()} points of in_grid")
        return grid

    def map_values(self, data, func, in_grid=None, **kwargs):
        """Call ``func`` with the grid of a NumPy array and the array itself.

        A plain array carries no grid information, so ``in_grid`` must be given;
        it is turned into a ``Grid`` object (see
        :func:`~earthkit.geo.grids._data.utils.create_grid_object`) whose
        number of points is checked against the last axis of the array. The
        array is the values of one part of the data, so ``func`` is called once.

        Parameters
        ----------
        data : numpy.ndarray
            The values, laid out on ``in_grid`` with the points of the grid on
            the LAST axis; the leading dimensions (e.g. time or level) are kept
            as they are. A 1-D array of as many points as the grid is therefore
            valid, and so is e.g. a ``(n, point)`` array.
        func : callable
            Called once as ``func(grid, data)``.
        in_grid : Any
            The grid or grid spec the array is defined on. Must be provided.
        **kwargs : dict
            Unused, accepted for the uniform handler interface.

        Returns
        -------
        Any
            Whatever ``func(grid, data)`` returned, unchanged.

        Raises
        ------
        ValueError
            If ``in_grid`` is not provided, or the last axis of ``data`` does
            not have as many elements as the number of points of ``in_grid``
            (which is also the case for a 0-d array).
        """
        if in_grid is None:
            raise ValueError("in_grid must be specified for a NumPy array")

        grid = create_grid_object(in_grid)
        n_points = data.shape[-1] if data.ndim else None
        if n_points != grid.size():
            raise ValueError(
                f"Array of shape {data.shape} does not match the {grid.size()} points of in_grid: "
                f"its last axis must have {grid.size()} elements"
            )
        return func(grid, data)


handler = NumpyDataHandler
