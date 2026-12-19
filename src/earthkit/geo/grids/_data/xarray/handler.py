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
an ``xarray.Dataset`` or ``xarray.DataArray``. It uses
:mod:`~earthkit.geo.grids.xarray.loader` to identify the geographical
variables and their input grid, builds the output geography via
:class:`XarrayGeographyBuilder`, and regrids each variable
with ``xarray.apply_ufunc`` (dask-aware) delegating the actual point-to-point
interpolation to ``..numpy.NumpyDataHandler``. It also implements the grid
discovery (:meth:`XarrayDataHandler.get_grid`) and the value access
(:meth:`XarrayDataHandler.map_values`) used by :mod:`earthkit.geo.search`, on
the same variables and grids.
"""

import functools
import logging

from earthkit.geo.utils import ensure_list

from ..handler import DataHandler
from ..utils import create_grid_object, scatter_projected_grid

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


def _referenced_names(ds, names) -> list:
    """The variables of a dataset which a group of its variables refer to by name.

    The four CF referring attributes (``coordinates``, ``bounds``,
    ``climatology`` and ``grid_mapping``, see
    :data:`earthkit.geo.grids.xarray.guesser.CF_REFERENCES`) name,
    whitespace-separated, the variables which describe the referring one, the
    grid mapping in its plain or in its expanded form (see
    :func:`earthkit.geo.grids.xarray.guesser.parse_grid_mapping`). A reduced
    Gaussian grid mapping names the table counting the points of its latitudes
    among its own attributes (see
    :meth:`earthkit.geo.grids.xarray.guesser.CoordinateGuesser._points_per_latitude`).
    The loader resolves every such reference against the dataset it is given:
    a variable cut out of it keeps the names but loses what they describe, so
    the referring names have to travel with it. Only names the dataset holds
    are returned, in reference order, without duplicates and never one of
    ``names`` itself.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset to read the references in.
    names : List
        The names of the variables whose references to read.

    Returns
    -------
    List
        The other variables of ``ds`` which those variables name.
    """
    from earthkit.geo.grids.xarray.guesser import (
        _POINTS_PER_LATITUDE,
        CF_REFERENCES,
        cf_reference,
        parse_grid_mapping,
    )

    given = set(names)
    found = []
    for name in names:
        holder = ds[name]
        for attr in CF_REFERENCES:
            value = cf_reference(holder, attr)
            if not value:
                continue
            if attr == "grid_mapping":
                referred = [mapping for mapping, _coords in parse_grid_mapping(value)]
            else:
                referred = value.split()
            for what in referred:
                if what in ds.variables and what not in given and what not in found:
                    found.append(what)
        # a grid mapping names the table of points per latitude among its own attributes
        for attr, _accumulated in _POINTS_PER_LATITUDE:
            what = holder.attrs.get(attr)
            if isinstance(what, str) and what in ds.variables and what not in given and what not in found:
                found.append(what)

    return found


def _map_values_variables(ds, in_grid, in_dims):
    """The geographical variables of :meth:`XarrayDataHandler.map_values`, and their grids.

    Without ``in_dims`` this is the detection of
    :func:`earthkit.geo.grids.xarray.loader.variables`, with ``in_grid`` as
    the grid of every variable it finds. With ``in_dims``, the override mode
    this branch's old loader called ``user_geo_dims``, rebuilt on top of that
    detection: every non-auxiliary data variable defined on all the given
    dimensions is kept, with its ``geo_dims`` set to them in the order given,
    even a variable whose coordinates cannot be guessed or turned into a grid
    (its grid is then simply None, and the caller decides what to make of
    that). The grid of a selected variable is detected when no grid is given;
    as in the old loader, and as decision A8 of the loader does for an
    explicitly given grid, nothing is detected when one is (by ``in_grid`` or
    by an earthkit-data accessor): the values then number that grid exactly as
    they stand, so coordinates the guesser raises on cannot defeat them. The
    detection which then remains is asked of the whole dataset first, where a
    CF grid mapping and the tables it names still sit next to the field which
    refers to them, and only the variables it does not return, or all of them
    when one bad variable defeats it, are retried variable by variable on the
    dataset reduced to the variable and the variables its CF references name.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset to take the variables from.
    in_grid : Any
        The user's ``in_grid``, or None when no grid was given.
    in_dims : Optional[List[str]]
        The user's ``in_dims`` as validated and normalised by
        :func:`_check_in_dims`: None, or the dimension names in the order the
        points of their grid are laid out in.

    Returns
    -------
    List[Variable]
        The geographical variables, in dataset order, each carrying its
        ``ek_grid`` (possibly None when it could not be detected), its
        ``geo_dims`` and, for a detected grid, the ``point_order`` and
        ``repeated_lon_dim`` that lay its values on that grid (see
        :class:`earthkit.geo.grids.xarray.loader.Variable`).
    """
    from earthkit.geo.grids.xarray.loader import (
        Variable,
        auxiliary_names,
        grid_from_earthkit,
    )
    from earthkit.geo.grids.xarray.loader import variables as get_variables
    from earthkit.geo.grids.xarray.patch import patch_dataset

    if in_dims is None:
        return get_variables(ds, user_ek_grid=in_grid)

    ds = patch_dataset(ds, {"latlon": None})

    # the grid given rather than detected: by the caller, or by an earthkit-data
    # accessor; it takes the data exactly as it stands, so nothing is guessed
    grid = create_grid_object(in_grid)
    if grid is None:
        grid = grid_from_earthkit(ds)

    # the variables defined on all the given dimensions, and not auxiliary
    # data of some other variable (as the loader itself skips them, whichever
    # dimensions happen to index them)
    skip = auxiliary_names(ds)
    wanted = [name for name in ds.data_vars if name not in skip and set(in_dims) <= set(ds[name].dims)]

    # with no grid given, the grid of every selected variable is detected: the
    # whole dataset goes to the loader first, because a CF grid mapping and the
    # tables it names are variables of the dataset which describes them, not of
    # the field they locate. What that pass does not return is then tried
    # variable by variable, tolerantly and on the dataset reduced to the
    # variable and what its references name (see _referenced_names): the user
    # has said which dimensions hold the grid, so coordinates the guesser
    # cannot make sense of must not defeat them; the grid of such a variable is
    # simply left unknown
    detected = {}
    if grid is None:
        wanted_set = set(wanted)
        try:
            for v in get_variables(ds):
                if v.name in wanted_set and v.ek_grid is not None:
                    detected[v.name] = v
        except Exception as e:
            LOG.debug("Could not detect the grids of the dataset (%s), trying it variable by variable", e)

        for name in wanted:
            if name in detected:
                continue
            # two reference hops: the variables the selected one names (its CF
            # grid mapping among them) and the variables those name in their
            # turn (the table of points per latitude of a reduced Gaussian one)
            names = [name, *_referenced_names(ds, [name])]
            names += [n for n in _referenced_names(ds, names) if n not in names]
            try:
                for v in get_variables(ds[names]):
                    if v.name == name and v.ek_grid is not None:
                        detected[name] = v
            except Exception as e:
                LOG.debug("Could not detect the grid of %s (%s), leaving it unknown", name, e)

    result = []
    for name in wanted:
        v = Variable(ds[name])
        if grid is not None:
            v.ek_grid = grid
        else:
            d = detected.get(name)
            if d is not None:
                v.ek_grid = d.ek_grid
                v.xr_grid = d.xr_grid
                v.point_order = d.point_order
                v.repeated_lon_dim = d.repeated_lon_dim
        # the dimensions are the user's, in the order given: they override the
        # order the grid, if one was detected, was built from
        v.geo_dims = list(in_dims)
        result.append(v)

    return result


def _cf_indexed_message(names) -> str:
    """The error message for data variables numbered by a reduced Gaussian index the data cannot place.

    Parameters
    ----------
    names : List
        The names of the variables which are indexed by a CF
        ``reduced_gaussian_index`` coordinate whose grid mapping and points per
        latitude the dataset does not hold (decision A7).

    Returns
    -------
    str
        A message naming the way out: the dataset which holds the tables, or the
        explicit ``in_grid`` and ``in_dims``.
    """
    listed = ", ".join(f"'{name}'" for name in names)
    return (
        f"Variable {listed} is indexed by a CF reduced Gaussian point index, but the data does not hold "
        "the grid mapping and the table of points per latitude or the gaussian_number which place the "
        "points it numbers. Pass the dataset which holds them, or give an 'in_grid' and the point "
        "dimension in 'in_dims'."
    )


def _no_grid_message(ds, in_grid, in_dims) -> str:
    """The error message for a regrid input which holds no regriddable variable.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset the variables were looked for in (a DataArray input already
        turned into one by :meth:`XarrayDataHandler.regrid`).
    in_grid : Any
        The user's ``in_grid``, or None when no grid was given.
    in_dims : Any
        The user's ``in_dims``, or None when no dimensions were given.

    Returns
    -------
    str
        A message naming the way out: the data which describes the grid, or the
        explicit ``in_grid`` and ``in_dims``.
    """
    from earthkit.geo.grids.xarray.loader import reduced_gaussian_indexed

    names = reduced_gaussian_indexed(ds)

    if names and in_grid is None:
        return _cf_indexed_message(names)

    if in_grid is not None:
        if in_dims is None:
            return (
                "The data does not describe its grid, and no 'in_dims' were given with the 'in_grid': the "
                "values can only be regridded once the dimensions they number the grid points with are named."
            )
        return (
            f"None of the data variables is regridded on the given 'in_grid': no variable is indexed by all "
            f"of the given 'in_dims' {ensure_list(in_dims)}. Check the dimension names, or pass data which "
            "describes its grid."
        )

    return (
        "Could not determine the grid of the data: no variable of the input is described by latitude and "
        "longitude coordinates or by a CF grid mapping earthkit-geo recognises. Pass data which describes "
        "its grid (e.g. the dataset holding the coordinates or the CF mapping), or give an 'in_grid' and "
        "its grid dimensions in 'in_dims'."
    )


def _input_grid_mappings(ds) -> set:
    """The CF grid mapping variables an input object refers to.

    Parameters
    ----------
    ds : xr.Dataset or xr.DataArray
        The data which is being regridded.

    Returns
    -------
    Set[Hashable]
        Every name a ``grid_mapping`` of one of the variables of the input names:
        the mapping variables of the input, in the plain form of the attribute and
        in its expanded one (see :func:`~earthkit.geo.grids.xarray.guesser.parse_grid_mapping`).

    Notes
    -----
    The reference is read from the attributes of a variable and, failing that,
    from its encoding, where xarray leaves it once the mapping has been decoded
    into a coordinate (see :func:`~earthkit.geo.grids.xarray.guesser.cf_reference`).
    A coordinate goes with the variable it describes, so a mapping decoded that way
    travels into a regridded result on its own unless it is dropped from there.

    Only a variable refers to a grid mapping in CF, so only variables are read: a
    ``grid_mapping`` of the dataset as a whole is not one, and names no mapping of
    its grid, but may well name one of the fields which are regridded with it.
    """
    import xarray as xr

    from earthkit.geo.grids.xarray.guesser import cf_reference, parse_grid_mapping

    if isinstance(ds, xr.Dataset):
        holders = list(ds.variables.values())
    else:
        holders = [ds, *ds.coords.values()]

    named = set()
    for holder in holders:
        reference = cf_reference(holder, "grid_mapping")
        if reference:
            named.update(name for name, _coords in parse_grid_mapping(reference))

    return named


def _refer_to_mapping(obj, name, names):
    """Make the regridded variables of an object refer to a grid mapping by name.

    Parameters
    ----------
    obj : xr.Dataset or xr.DataArray
        The regridded data.
    name : str
        The name of the mapping coordinate the variables refer to.
    names : List
        The regridded variables of a Dataset; ignored for a DataArray, which
        refers to the mapping itself.

    Returns
    -------
    xr.Dataset or xr.DataArray
        ``obj``, with the CF ``grid_mapping`` attribute written.
    """
    import xarray as xr

    if isinstance(obj, xr.Dataset):
        for var in names:
            obj[var].attrs["grid_mapping"] = name
    else:
        obj.attrs["grid_mapping"] = name

    return obj


def _mapping_under_the_dims(mapping, dims):
    """The copy of a target grid mapping whose axes are named after the dimensions they number.

    Parameters
    ----------
    mapping : TargetGridMapping
        The mapping of the grid, with its axes named as CF names them.
    dims : List
        The geography dimensions of the object the mapping goes into, outermost
        first: the names its caller gave them.

    Returns
    -------
    TargetGridMapping
        The same mapping, each of whose axes is named after the dimension it
        numbers. An axis written under the name of its own dimension is that
        dimension's coordinate, so no dimension has to be renamed for it.
    """
    from earthkit.geo.grids.xarray.output import TargetGridAxis, TargetGridMapping

    return TargetGridMapping(
        name=mapping.name,
        attrs=dict(mapping.attrs),
        axes=tuple(
            TargetGridAxis(str(dims[axis.index]), axis.index, str(dims[axis.index]), axis.values, dict(axis.attrs))
            for axis in mapping.axes
        ),
    )


def _check_user_in_dims(var, ek_grid, in_dims) -> None:
    """Check the user-named grid dimensions of a variable whose data does not describe them.

    Parameters
    ----------
    var : xr.DataArray
        The variable to regrid.
    ek_grid : Any
        The eckit-geo grid the values number, given explicitly by the caller.
    in_dims : List
        The dimension names taken from the user's ``in_dims`` argument.

    Raises
    ------
    ValueError
        If one of ``in_dims`` does not index the variable, or the values laid
        out along them do not fill the grid: index-only data of an explicitly
        given grid is the user's responsibility, but a size which cannot match
        the grid is a mistake worth naming (decision A8).
    """
    import numpy as np

    missing = [str(d) for d in in_dims if d not in var.sizes]
    if missing:
        raise ValueError(
            f"Variable '{var.name}' does not have the dimension(s) {missing} named by 'in_dims'; "
            f"its dimensions are {list(var.dims)}."
        )

    shape = getattr(ek_grid, "shape", None)
    if shape is not None:
        n_grid = int(np.prod(shape))
        n_values = int(np.prod([var.sizes[d] for d in in_dims]))
        if n_values != n_grid:
            raise ValueError(
                f"Variable '{var.name}' holds {n_values} values along the dimensions {list(in_dims)} named "
                f"by 'in_dims', but the given 'in_grid' has {n_grid} points: 'in_grid' and 'in_dims' do "
                "not describe the same grid."
            )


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
    def add_geo_coords(ds, out_coords, dims=None):
        """Add the geographical coordinates of the grid to a regridded object.

        Parameters
        ----------
        ds : xr.Dataset
            The regridded data.
        out_coords : Tuple
            The dimension sizes, the coordinate arrays and the dimensions each
            coordinate is defined on, as
            :meth:`~earthkit.geo.grids.xarray.output.XarrayOutputGeographyBuilder.coords`
            makes them.
        dims : Optional[List]
            The names to write those dimensions under, outermost first: the
            geography dimensions of ``ds``, which are the ones its caller named
            when it gave an ``out_dims``. The names the builder gives the geography
            of the grid, by default.

        Returns
        -------
        xr.Dataset
            ``ds``, with the coordinates of the grid on its own dimensions.

        Notes
        -----
        A coordinate of the grid is of no use on a dimension the values do not run
        along, and the values run along the dimensions of the result: the geography
        is therefore written on those, in the order of the shape of the grid.
        """
        sizes, coords, coords_dim = out_coords

        import xarray as xr

        named = dict(zip(sizes, dims)) if dims is not None and len(sizes) == len(dims) else {}

        for k, v in coords.items():
            c_dims = {named.get(x, x): sizes[x] for x in coords_dim[k]}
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
            matches the type of ``values``. Chunked (dask-backed) input stays
            lazy: the result is only computed by the caller, and its geography
            already describes the grid the backend produces (see
            :meth:`_regrid_variable`). When no ``out_dims`` are given, the
            geographical dimensions follow the grid the backend returns: they
            are derived from the requested grid and renamed to the geography
            of the returned one if the two classify it differently; a
            requested ``out_dims`` is never renamed.

            A target which is a plain reduced Gaussian grid, global or with an
            area, is encoded with the CF ``reduced_gaussian`` grid mapping: its
            points are numbered by a ``reduced_gaussian_index`` dimension
            coordinate holding their index on the global grid, in that increasing
            order, and a Dataset carries the global latitude lines, the points
            per latitude and the grid mapping alongside the regridded variables
            (decisions D2 and D3). A DataArray holds none of those tables, so it
            keeps the latitude and longitude of every point (decision D4). Any
            other target, and a reduced Gaussian grid the encoding does not
            cover, is written as it was: on a ``values`` dimension with
            per-point coordinates.

            Whatever the target, nothing of the ``grid_mapping`` the input carried
            is left in the result: neither the attribute, in the attributes or in
            the encoding of a variable, nor the variable it named (decision A6). A
            target CF describes with a grid mapping of its own — a rotated
            latitude/longitude grid, a grid in the plane of a projection or a
            HEALPix one — then gets that mapping written into the output: a scalar
            coordinate carrying the projection, the axes it needs as the dimension
            coordinates of the field, and every regridded variable referring to it,
            so that the grid the values are on is read back from the result alone,
            with no trace of the one it came from (decisions D3 and D6). A rotated
            frame is written under the names CF gives it, ``rlat`` and ``rlon``,
            which renames the geography dimensions the handler derived; dimensions
            the caller named with ``out_dims`` keep their names, and the geography
            of the grid and the axes of its mapping are written onto them.

        Raises
        ------
        ValueError
            If the input grid or input dimensions cannot be determined and are not provided, if a
            variable of the input is numbered by a CF reduced Gaussian index which the data cannot
            place and no ``in_grid`` is given, or if the CF encoding of a target grid finds a name
            it needs taken by the regridded data (decisions A9 and D3).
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

        from earthkit.geo.grids.xarray.loader import reduced_gaussian_indexed
        from earthkit.geo.grids.xarray.loader import variables as get_variables
        from earthkit.geo.grids.xarray.output import XarrayOutputGeographyBuilder

        input_is_dataset = isinstance(ds, xr.Dataset)
        if not input_is_dataset:
            ds = ds.to_dataset()

        variables = get_variables(ds, user_ek_grid=in_grid, user_in_dims=in_dims_arg)

        if not variables:
            raise ValueError(_no_grid_message(ds, in_grid, in_dims_arg))

        if in_grid is None:
            # a variable numbered by a CF reduced Gaussian index whose mapping the
            # dataset cannot resolve is not lost among the variables which did:
            # it sits on the points of a grid nobody described, and the result
            # would silently leave it out (decision A7). One with usable per-point
            # latitudes and longitudes was regridded through them, so it is in the
            # variables found; only those which are in none of them are named. A
            # variable the dataset declares auxiliary is never named: the loader
            # skips it as data whatever tables the dataset holds. An explicitly
            # given 'in_grid' takes the data as it stands (decision A8).
            regridded = {v.name for v in variables}
            unresolved = [name for name in reduced_gaussian_indexed(ds) if name not in regridded]
            if unresolved:
                raise ValueError(_cf_indexed_message(unresolved))

        for v in variables:
            if v.ek_grid is None:
                if in_grid is None:
                    raise ValueError(
                        f"Could not determine grid for variable {v.name} from dataset. Please provide an "
                        f"'in_grid' argument."
                    )
                else:
                    raise ValueError("Could not determine grid from 'in_grid' argument.")
            if not v.geo_dims and in_dims_arg is None:
                # without detected grid dimensions the variable can only be regridded
                # through the ones the caller named; a variable with neither is no
                # geographical variable at all, and the loader did not return it
                raise ValueError(
                    f"Could not determine grid dimensions for variable {v.name} from dataset. Please provide "
                    "an 'in_dims' argument."
                )

        # the output geography builder which can provide the output grid and the output coordinates
        out_geo = XarrayOutputGeographyBuilder(out_grid)

        # The output dimensions are taken from the user or, failing that, derived
        # from the REQUESTED grid; they are matched to the geography of the grid
        # the backend really returns at the end of this method.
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

        # the variables which sit on the target grid: the mapping of that grid is
        # written for them, and for nothing else the result may hold
        regridded_names = list(ds_out.data_vars)

        # a CF grid mapping names a variable of the dataset which describes it, and
        # the regridded result is not that dataset: the attribute of the input would
        # point at nothing, whatever grid the values are now on, and a mapping decoded
        # into a coordinate of the input would go on describing the grid the values
        # came from (decision A6)
        ds_out = self.drop_grid_mapping(ds_out, _input_grid_mappings(ds))

        # for a DataArray input will return a single DataArray instead of a Dataset
        if not input_is_dataset:
            ds_out = ds_out[list(ds.keys())[0]]

        # The output geography might have changed, so we need to create a new geography builder
        # with the new grid spec
        out_grid = create_grid_object(res_out_grid)
        out_geo = XarrayOutputGeographyBuilder(out_grid)

        # The dimensions to regrid onto were derived above from the REQUESTED grid,
        # while the coordinates are built from the grid the backend really returned.
        # The two can classify their geography differently (e.g. the requested
        # regular mesh becomes, after the backend adjusted it, a grid without
        # distinct latitudes/longitudes), so when the caller did not choose the
        # dimensions, follow the final geography and rename them. A rename only
        # touches the dimension labels and works on a lazy result too; a
        # user-provided out_dims always wins and is never renamed.
        if out_dims_arg is None:
            final_dims = out_geo.geo_dims()
            if final_dims != out_dims:
                if len(final_dims) != len(out_dims):
                    raise ValueError(
                        f"Cannot match the output dimensions {out_dims} of the regridded data to the "
                        f"geography dimensions {final_dims} of the grid the backend returned: they "
                        "differ in number. Please provide an 'out_dims' argument."
                    )
                clash = sorted(set(final_dims) & (set(ds_out.sizes) - set(out_dims)))
                if clash:
                    raise ValueError(
                        f"Cannot rename the output dimensions {out_dims} of the regridded data to "
                        f"{final_dims}: the result already has the dimensions {clash}. Please "
                        "provide an 'out_dims' argument."
                    )
                ds_out = ds_out.rename(dict(zip(out_dims, final_dims)))
        else:
            final_dims = out_dims

        # A plain reduced Gaussian target is written as a CF reduced Gaussian grid,
        # which also says how its values are ordered; anything else, and a reduced
        # Gaussian grid the encoding does not cover (decision A10), keeps the
        # per-point coordinates of the geography (decisions D3 and D4).
        if out_geo.cf_reduced_gaussian is not None and len(final_dims) == 1 and final_dims[0] in ds_out.dims:
            ds_out = out_geo.add_cf_reduced_gaussian(ds_out, final_dims[0], as_dataset=input_is_dataset)
        else:
            # the geography of the grid, on the dimensions the result has: whatever
            # those are named, the caller's names included, the coordinates of the
            # grid locate the values and so go on the dimensions the values run along
            ds_out = self.add_geo_coords(ds_out, out_geo.coords(), final_dims)

        # The grid the values are now on, written into them the way CF describes it:
        # what lets the reader find the target grid in the output alone (decision D3).
        ds_out = self.add_cf_target_mapping(ds_out, out_geo, final_dims, regridded_names, derived=out_dims_arg is None)

        ds_out = self.update_attributes(ds_out, out_grid)

        return ds_out

    def get_grid(self, data, in_grid=None, **kwargs):
        """Return the grid an xarray Dataset or DataArray is defined on.

        When ``in_grid`` is given it takes precedence over the data, exactly
        as in :meth:`regrid`: it is returned as a ``Grid`` object (see
        :func:`~earthkit.geo.grids._data.utils.create_grid_object`)
        without inspecting ``data``. Otherwise the geographical variables are
        discovered with
        :func:`~earthkit.geo.grids.xarray.loader.variables` (a DataArray is
        converted to a Dataset first, under a temporary name when it is
        unnamed) and the grid of the first one is returned, provided all
        variables share it (compared with ``Grid.uid``). Unlike ``regrid``, a
        projected grid is kept as it is: it is not scattered to its lat/lon
        points.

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

        from earthkit.geo.grids.xarray.loader import variables as get_variables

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
        :func:`earthkit.geo.grids.xarray.loader.variables` through
        :func:`_map_values_variables` (a DataArray is converted to a Dataset
        first, under a temporary name when it is unnamed) and ``func`` is
        called once per variable as ``func(grid, values)``. Each variable uses
        its own grid: unlike :meth:`get_grid`, variables on different grids are
        supported. ``values`` is a NumPy array with the points of the grid on
        its LAST axis, flattened in the order of the variable's ``geo_dims``
        (the same point order :meth:`regrid` gives the backends); leading
        dimensions such as time or level are kept. A grid detected from a CF
        reduced Gaussian sub-area, or whose longitude axis holds both edges of
        the globe, is laid out through the variable's ``point_order`` and
        ``repeated_lon_dim``, so the values number the points of the grid in
        its own order (see :meth:`_regrid_variable`, which consumes the two
        the same way for the backends). Auxiliary, non-geographical variables
        are skipped. Unlike ``regrid``, no backend is involved and a projected
        grid is kept as it is (it is not scattered, see :meth:`get_grid`).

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
        variable has them all (see :func:`_map_values_variables`).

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
        variables = _map_values_variables(ds, in_grid, in_dims)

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

            # the values must number the points of the grid in the order the
            # grid scans them, as _regrid_variable arranges it for the
            # backends: a detected grid whose longitude axis holds both edges
            # of the globe repeats its first meridian as its last column, which
            # the grid counts as that meridian rather than as one of its own
            # points (see the loader's repeated_lon_dim), and the points of a
            # detected CF reduced Gaussian sub-area sit in the order of the
            # file's index, which the grid may scan in another one (its
            # point_order). Both only come with a detected grid: an explicitly
            # given one takes the data as it stands (decision A8).
            if v.repeated_lon_dim is not None:
                var = var.isel({v.repeated_lon_dim: slice(0, -1)})
            if v.point_order is not None:
                if len(geo_dims) != 1:
                    raise ValueError(
                        f"Variable '{v.name}' is reordered onto its grid along its single grid "
                        f"dimension, but is laid out along {len(geo_dims)} dimensions {geo_dims}."
                    )
                var = var.isel({geo_dims[0]: v.point_order})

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

    @staticmethod
    def drop_grid_mapping(ds, mappings=()):
        """Remove every trace of the CF grid mapping the input carried from a regridded object.

        The attribute names the variable of the input dataset which carries the
        attributes of the grid the values came from. The result is on another grid
        and holds nothing that variable described, so the reference would dangle
        (decision A6). Everything the reference is made of goes with it: the
        attribute, whether it sits in the attributes of a variable or in its
        encoding, and the coordinate it names — a mapping decoded into a coordinate
        travels with the field it describes, and would otherwise be regridded data
        pointing at the grid it left behind. No data variable of the result is ever
        dropped: the values it holds are the ones the caller asked for. A Dataset on
        a grid with a CF encoding gets the mapping of its target back, from
        :meth:`~earthkit.geo.grids.xarray.output.XarrayOutputGeographyBuilder.add_cf_reduced_gaussian`
        or from :meth:`add_cf_target_mapping`.

        Parameters
        ----------
        ds : xr.Dataset or xr.DataArray
            The regridded data.
        mappings : Iterable
            The names of the mapping variables the input refers to, as
            :func:`_input_grid_mappings` collects them. Only those of them which are
            a coordinate of ``ds`` are dropped.

        Returns
        -------
        xr.Dataset or xr.DataArray
            The object without the mappings: a new one, because dropping variables
            copies the data which held them.
        """
        import itertools

        import xarray as xr

        if isinstance(ds, xr.Dataset):
            variables = ds.variables.values()
        else:
            variables = itertools.chain([ds.variable], ds.coords.values())

        for var in variables:
            for holder in (var.attrs, var.encoding):
                holder.pop("grid_mapping", None)
        for holder in (ds.attrs, ds.encoding):
            holder.pop("grid_mapping", None)

        # Only a coordinate of the result can be the mapping the input named: a data
        # variable of it holds the values which were just regridded, however the input
        # referred to it, and a dimension is the shape of those values, not the grid
        # which describes them.
        if isinstance(ds, xr.Dataset):
            candidates = set(ds.variables) - set(ds.data_vars)
        else:
            candidates = set(ds.coords)
        taken = candidates - set(ds.dims) - {getattr(ds, "name", None)}
        drop = sorted(str(name) for name in set(mappings) & taken)

        return ds.drop_vars(drop) if drop else ds

    @staticmethod
    def add_cf_target_mapping(obj, out_geo, dims, names, derived):
        """Write the CF grid mapping of the target grid into a regridded object.

        The mapping says which grid the regridded values sit on, and the axes which
        go with it say where the points of that grid are: together they are what
        lets :func:`~earthkit.geo.grids.xarray.loader.variables` detect the target
        again in the output alone, without the input it came from (decision D3).
        The targets CF describes this way are a rotated latitude/longitude grid, a
        grid in the plane of a projection and a HEALPix one; a plain regular grid, a
        scattered one and a reduced Gaussian one are not written here — the first
        two by their coordinates, the last by
        :meth:`~earthkit.geo.grids.xarray.output.XarrayOutputGeographyBuilder.add_cf_reduced_gaussian`.

        Parameters
        ----------
        obj : xr.Dataset or xr.DataArray
            The regridded data, its geography already written into it.
        out_geo : XarrayOutputGeographyBuilder
            The builder of the grid the backend returned.
        dims : List
            The geography dimensions of ``obj``, outermost first.
        names : List
            The regridded variables of ``obj`` which sit on the grid.
        derived : bool
            Whether these dimensions are the ones the handler derived from the grid,
            rather than the ones the caller named with ``out_dims``.

        Returns
        -------
        xr.Dataset or xr.DataArray
            ``obj``, with the mapping written into it, or as it was when the grid has
            no CF mapping of its own.

        Raises
        ------
        ValueError
            If a name the mapping needs is taken by the data already, or an axis
            holds another number of points than the dimension it is written on.

        Notes
        -----
        Derived dimensions follow the names CF gives the axes of the grid they
        number, so the frame of a rotated output is named ``rlat`` and ``rlon``
        (decision D6). Named ones keep the caller's names: the mapping is still
        written, with its axes as the dimension coordinates of the field under the
        names the caller gave the dimensions they number. Nothing here renames a
        dimension a caller named.
        """
        from earthkit.geo.grids.xarray.output import cf_target_clash

        mapping = out_geo.cf_target_mapping(dims)
        if mapping is None:
            return obj

        if derived:
            return out_geo.add_cf_target_mapping(obj, dims=dims, variables=names)

        mapping = _mapping_under_the_dims(mapping, dims)

        clash = cf_target_clash(obj, mapping)
        if clash:
            raise ValueError(
                f"Cannot write the CF grid mapping '{mapping.name}' of the grid '{out_geo.grid.spec}' "
                f"into the regridded data: the mapping writes {', '.join(clash)}."
            )

        for axis in mapping.axes:
            size = obj.sizes.get(axis.dim)
            if size is None or size != len(axis.values):
                raise ValueError(
                    f"Cannot write the '{axis.name}' axis of the CF grid mapping '{mapping.name}' of "
                    f"the grid '{out_geo.grid.spec}' into the regridded data: the axis holds "
                    f"{len(axis.values)} points, the dimension '{axis.dim}' of the data has {size}."
                )

        return _refer_to_mapping(obj.assign_coords(mapping.coords(dims)), mapping.name, names)

    def _regrid_variable(self, backend, variable, out_grid, in_dims_arg, out_dims, **kwargs):
        """Regrid a single variable using ``xarray.apply_ufunc``.

        Parameters
        ----------
        backend : Any
            The backend providing the ``regrid`` method.
        variable : Variable
            The variable to regrid, as produced by
            :func:`~earthkit.geo.grids.xarray.loader.variables`.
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

        Notes
        -----
        A backend may interpolate onto another grid than the one that was asked
        for (see :meth:`~earthkit.geo.grids._regrid.backends.mir.MirBackend.regrid`),
        so the grid spec of the result is the one it reports, not the requested
        one. ``apply_ufunc`` only learns it while running the backend, which for
        a dask-backed variable happens when the graph is computed, long after the
        output sizes of the graph have been fixed. For that case the backend is
        therefore run once here on a dummy slice of the geographical dimensions
        before the graph is built, and the output sizes and the result grid come
        from the spec that probe returns. Eager variables are untouched by this:
        their backend is called exactly as often as before.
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

        if variable.geo_dims is None:
            # the grid dimensions are only what the user named: they must index
            # the variable and hold exactly as many values as the grid has
            # points (index-only data, see the loader fallback and decision A8)
            _check_user_in_dims(var, variable.ek_grid, in_dims)

        # A detected grid whose longitude axis holds both edges of the globe
        # repeats its first meridian as its last column, which eckit counts as
        # that meridian rather than as one of the grid's own: the values have to
        # leave the column out to number the grid's points, or the backend gets
        # one more of them than the grid has (see the loader's
        # repeated_lon_dim, set by the detection). The cut stays lazy for a
        # dask-backed variable, and the probe below sizes its dummy slice on the
        # trimmed variable; the output is rebuilt on the output grid, which
        # holds no repeated column.
        if variable.repeated_lon_dim is not None:
            var = var.isel({variable.repeated_lon_dim: slice(0, -1)})

        # The points of a CF reduced Gaussian sub-area are held in the order of
        # the file's index, which the detected eckit grid of its area may scan
        # in another order: gather the values into the order of the grid the
        # backend is given (decision A2). The loader only hands out a point
        # order for a grid it detected itself, so values of an explicitly given
        # grid are regridded as they stand (decision A8); the indexing stays
        # lazy for a dask-backed variable.
        if variable.point_order is not None:
            if len(in_dims) != 1:
                raise ValueError(
                    f"Variable '{variable.name}' is reordered onto its grid along its single grid "
                    f"dimension, but is regridded along {len(in_dims)} dimensions {in_dims}."
                )
            var = var.isel({in_dims[0]: variable.point_order})

        exclude_dims = set()
        if set(in_dims) == set(out_dims):
            exclude_dims = set(in_dims)

        # Backends cannot be expected to parse a PROJ-source projected input grid
        # (e.g. the regular_xy grid the loader detects from a CF grid mapping), so
        # the handler converts it here into the unstructured lat/lon grid of its
        # points, which every backend reads (see scatter_projected_grid). Only the
        # input grid is converted: the output grid must keep its own shape.
        in_grid = scatter_projected_grid(variable.ek_grid)

        method = _RegridMethod(in_grid, out_grid, **kwargs)

        # With a dask-backed variable apply_ufunc() does not run the backend while
        # it builds the graph, so the grid the backend really produces is still
        # unknown at that point (see the Notes above). Ask for it with one dummy
        # call on a slice of the geographical dimensions only, in the in_dims order
        # the backend is handed the data in. The probe costs one full spatial
        # interpolation of one slice; whether MIR reuses the weights it computed
        # for it depends on its configuration and on the worker process, so
        # correctness must not rely on that reuse.
        lazy = var.chunks is not None
        if lazy:
            import numpy as np

            method(np.zeros(tuple(var.sizes[dim] for dim in in_dims), dtype=var.dtype))

        # The shape the output sizes of the graph are taken from: the grid of the
        # probe when there was one, and the requested grid otherwise, whose shape
        # the backend cannot disagree with before apply_ufunc() has run it.
        if lazy and method.out_grid is not None:
            out_grid_shape = create_grid_object(method.out_grid).shape
        else:
            out_grid_shape = out_grid.shape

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

        # The grid spec the backend reported, which the caller builds the output
        # geography from. Only a plain spec is copied: it is the value the method
        # keeps updating, and a Grid has no copy() to take a defensive copy with.
        res_out_grid = method.out_grid
        if isinstance(res_out_grid, dict):
            res_out_grid = res_out_grid.copy()
        return res, res_out_grid


handler = XarrayDataHandler
