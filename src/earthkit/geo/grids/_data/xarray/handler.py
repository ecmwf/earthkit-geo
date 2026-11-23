# (C) Copyright 2023 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""xarray data handler for the regrid dispatch mechanism.

Provides :class:`XarrayDataHandler`, the entry point used by the generic
regrid machinery (see ``..handler.DataHandler``) when the data to regrid is
an ``xarray.Dataset`` or ``xarray.DataArray``. It uses :mod:`~.loader` to
identify the geographical variables and their input grid, builds the output
geography via :class:`XarrayGeographyBuilder`, and regrids each variable
with ``xarray.apply_ufunc`` (dask-aware) delegating the actual point-to-point
interpolation to ``..numpy.NumpyDataHandler``.
"""

import functools
import logging

from earthkit.geo.utils import ensure_list

from ..handler import DataHandler
from ..utils import create_grid_object, scatter_projected_grid
from .output import XarrayOutputGeographyBuilder

LOG = logging.getLogger(__name__)

# The variable name given to an unnamed DataArray when converting it to a
# Dataset for grid discovery (xr.DataArray.to_dataset() needs a name). It is
# chosen so it is unlikely to clash with a name in the data itself.
TMP_DATAARRAY_NAME = "_earthkit_geo_data"


def _check_in_dims(in_dims):
    """Normalise and validate the geographical dimension names given as ``in_dims``.

    Parameters
    ----------
    in_dims : Any
        The dimension names as given by the user: a single name, a list or
        tuple of names, or None for the dimensions detected from the data.

    Returns
    -------
    Optional[List[str]]
        None when ``in_dims`` is None, otherwise its names as a list, in the
        order they are given in.

    Raises
    ------
    ValueError
        If ``in_dims`` names no dimension, or one of its entries is not a
        non-empty string, or a name is given more than once.
    """
    if in_dims is None:
        return None

    dims = list(ensure_list(in_dims))

    if not dims:
        raise ValueError("'in_dims' must name at least one dimension")

    for d in dims:
        if not isinstance(d, str):
            raise ValueError(f"'in_dims' must be one or several dimension names: {d!r} is of type {type(d).__name__}")
        if not d:
            raise ValueError("'in_dims' must be one or several dimension names: one of them is an empty string")

    duplicates = sorted({d for d in dims if dims.count(d) > 1})
    if duplicates:
        raise ValueError(f"'in_dims' names the same dimension more than once: {duplicates}")

    return dims


class XarrayDataHandler(DataHandler):
    """Data handler that regrids ``xarray.Dataset``/``xarray.DataArray`` values."""

    @staticmethod
    def match(values):
        """Check whether ``values`` is an xarray object this handler can process.

        Parameters
        ----------
        values : Any
            The data to check.

        Returns
        -------
        bool
            True if ``xarray`` is loaded and ``values`` is an
            ``xr.DataArray`` or ``xr.Dataset``.
        """
        from earthkit.geo.utils import is_module_loaded

        if not is_module_loaded("xarray"):
            return False

        try:
            import xarray as xr

            return isinstance(values, (xr.DataArray, xr.Dataset))
        except Exception:
            return False

    @staticmethod
    def add_geo_coords(ds, out_coords):
        """Add the geographical coordinates to the dataset."""
        dims, coords, coords_dim = out_coords

        import xarray as xr

        for k, v in coords.items():
            c_dims = {x: dims[x] for x in coords_dim[k]}
            ds.coords[k] = xr.Variable(c_dims, v)

        return ds

    @staticmethod
    def update_attributes(ds, out_grid):
        """Update the earthkit grid_spec attribute of a regridded dataset/array, if present."""
        # TODO: this is a temporary workaround to only set the grid_spec attribute
        # for datasets/arrays created from earthkit-data. The problem is that
        # the earthkit specific attributes cannot be written to NetCDF files. So
        # we avoid adding/updating it if it is not already present in the dataset.
        # This whole approach needs to be rethought once we have a better
        # way to handle the grid spec in xarray.

        # This low level check should be replaced by a more robust way to
        # determine if the dataset/array is created from earthkit-data.
        import xarray as xr

        has_earthkit = False
        if "_earthkit" in ds.attrs:
            has_earthkit = True
        else:
            if isinstance(ds, xr.Dataset):
                for var in ds.data_vars.values():
                    if "_earthkit" in var.attrs:
                        has_earthkit = True
                        break

        if has_earthkit:
            if hasattr(ds, "earthkit"):
                try:
                    ds = ds.earthkit.set({"geography.grid_spec": out_grid.spec})
                except Exception:
                    # TODO: temporary workaround for when storing the new grid spec
                    # fails (e.g. the accessor cannot serialise it). Leaving the
                    # original _earthkit attribute in place would be worse than
                    # having none at all, since it still describes the input grid
                    # and would make the regridded result look like it was on the
                    # source grid. As a safeguard we drop the attribute instead.
                    # This should be revisited once the grid spec is handled
                    # properly in xarray.
                    if isinstance(ds, xr.Dataset):
                        for var in ds.data_vars.values():
                            if "_earthkit" in var.attrs:
                                del var.attrs["_earthkit"]

                    elif isinstance(ds, xr.DataArray):
                        if "_earthkit" in ds.attrs:
                            del ds.attrs["_earthkit"]

        return ds

    def regrid(self, values, in_grid=None, out_grid=None, **kwargs):
        """Regrid an xarray Dataset or DataArray onto a new grid.

        Parameters
        ----------
        values : xr.Dataset or xr.DataArray
            The data to regrid.
        in_grid : Any, optional
            The input grid spec. When not provided, it is determined from
            ``values`` (e.g. from earthkit-data metadata or CF coordinates).
        out_grid : Any, optional
            The output grid spec.
        **kwargs
            Extra keyword arguments, including optional ``in_dims`` and
            ``out_dims`` (input/output geographical dimension names) and any
            arguments forwarded to the underlying point-to-point regridding
            method.

        Returns
        -------
        xr.Dataset or xr.DataArray
            The regridded data, with updated geographical coordinates and
            (where possible) an updated grid_spec attribute. The return type
            matches the type of ``values``.

        Raises
        ------
        ValueError
            If the input grid or input dimensions cannot be determined and are not provided.
        """
        ds = values
        kwargs = kwargs.copy()

        backend = self.backend_from_kwargs(kwargs)
        in_grid = create_grid_object(in_grid)
        out_grid = create_grid_object(out_grid)

        if out_grid is None:
            raise ValueError("out_grid must be specified")

        in_dims_arg = kwargs.pop("in_dims", None)
        out_dims_arg = kwargs.pop("out_dims", None)

        import xarray as xr

        from .loader import variables as get_variables

        input_is_dataset = isinstance(ds, xr.Dataset)
        if not input_is_dataset:
            ds = ds.to_dataset()

        variables = get_variables(ds, user_ek_grid=in_grid)

        for v in variables:
            if v.ek_grid is None:
                if in_grid is None:
                    raise ValueError(
                        f"Could not determine grid for variable {v.name} from dataset. Please provide an "
                        f"'in_grid' argument."
                    )
                else:
                    raise ValueError("Could not determine grid from 'in_grid' argument.")
            if not v.geo_dims:
                if in_dims_arg is None:
                    raise ValueError(
                        f"Could not determine grid dimensions for variable {v.name} from dataset. Please provide "
                        "an 'in_dims' argument."
                    )
                else:
                    raise ValueError(
                        f"Dimensions for variable {v.name} from dataset do not match the provided 'in_dims' argument."
                    )

        # the output geography builder which can provide the output grid and the output coordinates
        out_geo = XarrayOutputGeographyBuilder(out_grid)

        out_dims = out_dims_arg
        if out_dims is None:
            out_dims = out_geo.geo_dims()

        if out_dims is None:
            raise ValueError(f"Could not determine geography related output dimensions: {values.dims}")

        out_dims = ensure_list(out_dims)

        ds_out = xr.Dataset()

        res_out_grid = None
        for v in variables:
            ds_out[v.name], res_out_grid_v = self._regrid_variable(
                backend, v, out_grid, in_dims_arg, out_dims, **kwargs
            )
            if res_out_grid is None:
                res_out_grid = res_out_grid_v

        # for a DataArray input will return a single DataArray instead of a Dataset
        if not input_is_dataset:
            ds_out = ds_out[list(ds.keys())[0]]

        # The output geography might have changed, so we need to create a new geography builder
        # with the new grid spec
        out_grid = create_grid_object(res_out_grid)
        out_geo = XarrayOutputGeographyBuilder(out_grid)
        ds_out = self.add_geo_coords(ds_out, out_geo.coords())
        ds_out = self.update_attributes(ds_out, out_grid)

        return ds_out

    def get_grid(self, data, in_grid=None, **kwargs):
        """Return the grid an xarray Dataset or DataArray is defined on.

        When ``in_grid`` is given it takes precedence over the data, exactly
        as in :meth:`regrid`: it is returned as a ``Grid`` object (see
        :func:`~earthkit.geo.grids._data.utils.create_grid_object`)
        without inspecting ``data``. Otherwise the geographical variables are
        discovered with :func:`~.loader.variables` (a DataArray is converted
        to a Dataset first, under a temporary name when it is unnamed) and
        the grid of the first one is returned, provided all variables share
        it (compared with ``Grid.uid``). Unlike ``regrid``, a projected grid
        is kept as it is: it is not scattered to its lat/lon points.

        Parameters
        ----------
        data : xr.Dataset or xr.DataArray
            The data to find the grid for.
        in_grid : Any, optional
            The input grid or grid spec. When given, it is returned as a
            ``Grid`` without inspecting ``data``.
        **kwargs : dict
            Unused, accepted for the uniform handler interface.

        Returns
        -------
        eckit.geo.Grid
            The grid ``data`` is defined on.

        Raises
        ------
        ValueError
            If no grid can be determined from ``data`` (suggesting an
            ``in_grid`` argument), or if the variables of ``data`` are on
            different grids.
        """
        # An explicitly given grid takes precedence over the data and needs no
        # inspection of it (the loader finds no variable in coordinate-free data).
        if in_grid is not None:
            return create_grid_object(in_grid)

        import xarray as xr

        from .loader import variables as get_variables

        ds = data
        if isinstance(ds, xr.DataArray):
            # a bare to_dataset() fails for an unnamed DataArray
            if ds.name is None:
                ds = ds.to_dataset(name=TMP_DATAARRAY_NAME)
            else:
                ds = ds.to_dataset()

        variables = get_variables(ds)

        if not variables:
            raise ValueError(
                "Could not determine a grid from the xarray data: no geographical variable was found. "
                "Please provide an 'in_grid' argument."
            )

        grid = None
        grid_name = None
        for v in variables:
            if v.ek_grid is None:
                raise ValueError(
                    f"Could not determine grid for variable {v.name} from dataset. Please provide an "
                    f"'in_grid' argument."
                )
            if grid is None:
                grid = v.ek_grid
                grid_name = v.name
            elif v.ek_grid.uid != grid.uid:
                raise ValueError(
                    f"Variables {grid_name} and {v.name} of the dataset are defined on different grids "
                    f"({grid.uid} and {v.ek_grid.uid}). The data must be on a single grid."
                )

        return grid

    def map_values(self, data, func, in_grid=None, in_dims=None, **kwargs):
        """Call ``func`` with the grid and the values of each variable of xarray data.

        The geographical variables are discovered with
        :func:`~.loader.variables` (a DataArray is converted to a Dataset
        first, under a temporary name when it is unnamed) and ``func`` is
        called once per variable as ``func(grid, values)``. Each variable uses
        its own grid: unlike :meth:`get_grid`, variables on different grids are
        supported. ``values`` is a NumPy array with the points of the grid on
        its LAST axis, flattened in the order of the variable's ``geo_dims``
        (the same point order :meth:`regrid` gives the backends); leading
        dimensions such as time or level are kept. Auxiliary, non-geographical
        variables are skipped. Unlike ``regrid``, no backend is involved and a
        projected grid is kept as it is (it is not scattered, see
        :meth:`get_grid`).

        When ``in_grid`` is given it takes precedence over the grid detected
        from the data and is used as the grid of every selected variable, with
        its number of points checked against the grid dimensions of each of
        them.

        When ``in_dims`` is given it takes precedence over the grid dimensions
        detected from the data, as ``in_grid`` does for the grid: every variable
        defined on all of them is selected, even one whose grid dimensions
        cannot be detected, and its values are flattened in the order the names
        are given in, which therefore must be the point order of its grid. A
        variable missing any of them is left out, which is only an error when no
        variable has them all.

        Parameters
        ----------
        data : xr.Dataset or xr.DataArray
            The data to take the grids and the values from.
        func : callable
            Called once per geographical variable as ``func(grid, values)``.
            Its return value is the result for that variable.
        in_grid : Any, optional
            The input grid or grid spec. When given, it is used as the grid of
            every selected variable instead of the grid detected from it.
        in_dims : str, List[str] or None, optional
            The names of the geographical dimensions of the data, in the order
            the points of their grid are laid out in. When given, they are used
            for every selected variable instead of the dimensions detected from
            it.
        **kwargs : dict
            Unused, accepted for the uniform handler interface.

        Returns
        -------
        Any
            The single result of ``func`` for a DataArray, or, for a Dataset, a
            dict keyed by variable name with the result of ``func`` for each
            geographical variable (auxiliary variables do not appear).

        Raises
        ------
        ValueError
            If ``in_dims`` is not one or several distinct dimension names, if no
            geographical variable can be determined from ``data`` (an
            ``in_grid`` argument is suggested), if no variable of ``data`` is
            defined on all the ``in_dims`` dimensions, if the grid of a variable
            cannot be determined, or if the number of points a variable spans in
            its grid dimensions does not match the grid it is defined on.
        """
        import numpy as np
        import xarray as xr

        from .loader import variables as get_variables

        in_dims = _check_in_dims(in_dims)

        ds = data
        input_is_dataset = isinstance(ds, xr.Dataset)
        if isinstance(ds, xr.DataArray):
            # a bare to_dataset() fails for an unnamed DataArray
            if ds.name is None:
                ds = ds.to_dataset(name=TMP_DATAARRAY_NAME)
            else:
                ds = ds.to_dataset()

        # the loader takes in_grid as the grid of every variable it finds, and,
        # unless in_dims names the grid dimensions, only returns the variables
        # whose grid dimensions it can identify
        variables = get_variables(ds, user_ek_grid=in_grid, user_geo_dims=in_dims)

        if not variables:
            if in_dims is not None:
                available = sorted({str(d) for name in ds.data_vars for d in ds[name].dims})
                raise ValueError(
                    "None of the variables of the xarray data is defined on all the dimensions of "
                    f"'in_dims'={in_dims}. Dimensions available in its data variables: {available or 'none'}"
                )
            if in_grid is None:
                raise ValueError(
                    "Could not determine a grid from the xarray data: no geographical variable was found. "
                    "Please provide an 'in_grid' argument."
                )
            raise ValueError(
                "Could not map values over the xarray data: no geographical variable with grid "
                "dimensions was found, even with the given 'in_grid' argument"
            )

        results = []
        for v in variables:
            if v.ek_grid is None:
                raise ValueError(
                    f"Could not determine grid for variable {v.name} from dataset. Please provide an "
                    f"'in_grid' argument."
                )
            if not v.geo_dims:
                raise ValueError(
                    f"Could not determine the grid dimensions of variable {v.name} from dataset: its values "
                    "cannot be laid out on a grid. Please provide an 'in_grid' argument."
                )

            var = v.variable
            geo_dims = list(v.geo_dims)
            leading_dims = [d for d in var.dims if d not in geo_dims]
            n_points = int(np.prod([var.sizes[d] for d in geo_dims]))
            if n_points != v.ek_grid.size():
                raise ValueError(
                    f"Variable {v.name} has {n_points} points in its grid dimensions {geo_dims}, which does "
                    f"not match the {v.ek_grid.size()} points of the grid it is defined on"
                )

            # the geo dims are flattened in the order of geo_dims, as regrid does,
            # with the leading dimensions (e.g. time) kept in front of them
            values = var.transpose(*leading_dims, *geo_dims).values
            values = values.reshape(*(var.sizes[d] for d in leading_dims), n_points)

            results.append(func(v.ek_grid, values))

        if input_is_dataset:
            return {v.name: result for v, result in zip(variables, results)}

        # for a DataArray input a single result is returned, as in regrid
        return results[0]

    def _regrid_variable(self, backend, variable, out_grid, in_dims_arg, out_dims, **kwargs):
        """Regrid a single variable using ``xarray.apply_ufunc``.

        Parameters
        ----------
        backend : Any
            The backend providing the ``regrid`` method.
        variable : Variable
            The variable to regrid, as produced by :func:`~.loader.variables`.
        out_grid : Any
            The output grid.
        in_dims_arg : Optional[List[str]]
            Fallback input grid dimension names, used when they cannot be
            determined from ``variable``.
        out_dims : List[str]
            The output grid dimension names.
        **kwargs
            Extra keyword arguments forwarded to
            ``XarrayDataHandler.regrid``.

        Returns
        -------
        Tuple[xr.DataArray, Any]
            The regridded ``xr.DataArray`` and the (possibly updated) output
            grid spec as returned by the point-to-point regrid method.
        """

        # regrid() can change the specified output gridspec.
        # This is a workaround to get the returned output gridscpec from regrid().
        class _RegridMethod:
            """Callable wrapping ``backend.regrid`` that records the returned output grid.

            ``xarray.apply_ufunc`` only returns the regridded values, so this
            wrapper is used to also capture the (possibly backend-adjusted)
            output grid spec via its ``out_grid`` attribute, updated on each
            call.
            """

            def __init__(self, in_grid, out_grid, **kwargs):
                """Initialise the wrapper.

                Parameters
                ----------
                in_grid : Any
                    The input grid, bound to ``backend.regrid``.
                out_grid : Any
                    The output grid, bound to ``backend.regrid`` and used as
                    the initial value of :attr:`out_grid`.
                **kwargs : dict
                    Extra keyword arguments bound to ``backend.regrid``.
                """
                self.out_grid = out_grid
                self.method = functools.partial(
                    backend.regrid,
                    in_grid=in_grid,
                    out_grid=out_grid,
                    **kwargs,
                )

            def __call__(self, vals):
                """Regrid ``vals``, updating :attr:`out_grid` with the backend's result.

                Parameters
                ----------
                vals : numpy.ndarray
                    The values to regrid.

                Returns
                -------
                numpy.ndarray
                    The regridded values.
                """
                # TODO: ensure it is thread safe
                vals, self.out_grid = self.method(vals)
                return vals

        var = variable.variable
        in_dims = variable.geo_dims
        if in_dims is None:
            in_dims = in_dims_arg

        in_dims = ensure_list(in_dims)

        exclude_dims = set()
        if set(in_dims) == set(out_dims):
            exclude_dims = set(in_dims)

        # Backends cannot be expected to parse a PROJ-source projected input grid
        # (e.g. the regular_xy grid the loader detects from a CF grid mapping), so
        # the handler converts it here into the unstructured lat/lon grid of its
        # points, which every backend reads (see scatter_projected_grid). Only the
        # input grid is converted: the output grid must keep its own shape.
        in_grid = scatter_projected_grid(variable.ek_grid)
        out_grid_shape = out_grid.shape

        method = _RegridMethod(in_grid, out_grid, **kwargs)

        import xarray as xr

        res = xr.apply_ufunc(
            method,
            var,
            input_core_dims=[in_dims],
            output_core_dims=[out_dims],
            exclude_dims=exclude_dims,
            vectorize=True,
            dask="parallelized",
            dask_gufunc_kwargs={
                "output_sizes": {dim: out_grid_shape[i] for i, dim in enumerate(out_dims)},
                "allow_rechunk": True,
            },
            output_dtypes=[var.dtype],
            keep_attrs="identical",
        )

        res_out_grid = method.out_grid.copy() if method.out_grid is not None else method.out_grid
        return res, res_out_grid


handler = XarrayDataHandler
