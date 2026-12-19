# (C) Copyright 2022 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Coordinate and grid guessing for xarray datasets.

Defines :class:`CoordinateGuesser`, an abstract base that inspects an
``xarray.Dataset``'s coordinate variables (using CF-convention attributes
such as ``standard_name``, ``axis``, ``long_name`` and ``units``, plus
common naming fallbacks) and classifies each one into a
:class:`~.coordinates.Coordinate` subclass (latitude, longitude, x, y,
point, scalar, or unsupported). It also assembles the resulting
coordinates into a :class:`~.grid.Grid`/:class:`~.grid.XarrayGrid` for a
given variable; a variable whose points are not described by coordinates of
their own, but numbered by a CF reduced Gaussian or HEALPix grid mapping, gets
its grid from :meth:`CoordinateGuesser.reduced_gaussian_grid` or
:meth:`CoordinateGuesser.healpix_grid`. A variable refers to its grid mapping by
the ``grid_mapping`` attribute, which :func:`cf_reference` reads from the
attributes of the variable and, failing that, from its encoding, and a reference
which names no variable of the dataset is reported by a warning: the projection
it would have described is lost to that variable (:meth:`CoordinateGuesser._grid_mapping`).
:class:`DefaultCoordinateGuesser` is the concrete
implementation used by :mod:`~.loader`; :class:`RulesCoordinateGuesser`
classifies the geography coordinates from user-supplied rules (the format
of an earthkit-data flavour ``rules`` section). Subclasses extend the
classification through the :meth:`CoordinateGuesser._guess_non_geo`,
:meth:`CoordinateGuesser._scalar`, :meth:`CoordinateGuesser._unsupported`
and :meth:`CoordinateGuesser._grid_cache_key` hooks.
"""

import logging
import warnings
from abc import ABC, abstractmethod
from typing import Any, Dict, Hashable, Optional, Set, Tuple

import xarray as xr

from earthkit.geo.utils.dotdict import DotDict

from .coordinates import (
    Coordinate,
    LatitudeCoordinate,
    LongitudeCoordinate,
    PointCoordinate,
    ScalarCoordinate,
    UnsupportedCoordinate,
    XCoordinate,
    YCoordinate,
    is_scalar,
)
from .grid import (
    Grid,
    HealpixGrid,
    MeshedGrid,
    MeshedXYGrid,
    MeshProjectionGrid,
    ReducedGaussianGrid,
    SelectiveHealpixGrid,
    SelectiveReducedGaussianGrid,
    UnstructuredGrid,
    UnstructuredProjectionGrid,
    UnstructuredXYGrid,
    XarrayGrid,
)
from .healpix import SUBSET as HEALPIX_SUBSET  # the subset kind of the HEALPix helpers
from .healpix import cf_healpix_grid, cf_healpix_subset
from .reduced_gaussian import (
    SELECTIVE,
    cf_reduced_gaussian_grid_name,
    cf_reduced_gaussian_number,
    cf_reduced_gaussian_number_grid_name,
    cf_reduced_gaussian_subset,
)

# CoordinateAttributes = namedtuple("CoordinateAttributes", ["axis", "name", "long_name", "standard_name", "units"])


LOG = logging.getLogger(__name__)

# the two CF attributes by which a reduced Gaussian grid mapping names the variable
# counting its points per latitude, and whether that variable holds the running
# total of them rather than the counts themselves (Appendix F, "Reduced Gaussian")
_POINTS_PER_LATITUDE = (("points_per_latitude", False), ("accumulated_points_per_latitude", True))


def parse_grid_mapping(attr: str) -> list:
    """Split a CF ``grid_mapping`` attribute into its mappings and their coordinates.

    Parameters
    ----------
    attr : str
        The value of a variable's ``grid_mapping`` attribute.

    Returns
    -------
    list of tuple
        ``(name, coordinates)`` pairs, in the order the attribute spells them:
        the name of each grid mapping variable and the names of the coordinates
        it locates. The plain form of the attribute (CF 1.6 and earlier, and what
        almost every file still writes) is a single name and gives one pair with
        an empty coordinate list.

    Notes
    -----
    The expanded form of CF 5.6 ("Appendix H, Expanded form of grid_mapping
    attribute") reads ``crsOSGB: x y crsWGS84: lat lon``: every mapping name is
    the token ending in a colon, followed by the coordinates it describes. A
    token which is not a name before any name has been opened makes the whole
    attribute a single name, as it was before the expanded form existed: nothing
    is guessed from a string which is no valid list of pairs.
    """
    tokens = attr.split()
    if not tokens:
        return []

    if all(not token.endswith(":") for token in tokens):
        return [(attr.strip(), ())]

    entries = []
    current = None
    for token in tokens:
        if token.endswith(":"):
            current = (token[:-1], [])
            entries.append(current)
        elif current is None:
            # coordinates before any mapping name: not the expanded form
            return [(attr.strip(), ())]
        else:
            current[1].append(token)

    return [(name, tuple(coords)) for name, coords in entries]


# the CF attributes by which a variable names other variables of the object it
# sits in: its auxiliary coordinates, its cell bounds, the variable its
# climatology lives in, and the grid mapping which locates its points
CF_REFERENCES = ("coordinates", "bounds", "climatology", "grid_mapping")


def cf_reference(variable: Any, attribute: str) -> Optional[str]:
    """The variables a CF attribute of a variable refers to, read from its attributes or its encoding.

    Parameters
    ----------
    variable : Any
        The variable to read, e.g. an ``xr.DataArray``.
    attribute : str
        The name of the referring attribute, one of :data:`CF_REFERENCES`.

    Returns
    -------
    Optional[str]
        The whitespace-separated names the attribute holds, or ``None`` when the
        variable holds no usable reference under that name.

    Notes
    -----
    The reference is looked for in the variable's ``attrs`` and, failing that, in
    its ``encoding``: when xarray turns the variable an attribute names into a
    coordinate of the dataset, as it does for the grid mapping of
    ``xr.open_dataset(path, decode_coords="all")``, it moves the attribute out of
    the attributes of the referring variable, which describe the data, and into
    its encoding, which describe how the data was read, to be restored when the
    data is written back. A reader which only looks at the attributes sees no
    reference at all in a dataset opened that way.
    """
    for holder in (getattr(variable, "attrs", None), getattr(variable, "encoding", None)):
        if not hasattr(holder, "get"):
            continue

        value = holder.get(attribute)
        if isinstance(value, str) and value.strip():
            return value

    return None


class CoordinateAttributes(DotDict):
    """Dict-with-attribute-access holding a coordinate's CF-relevant attributes.

    Populated with ``axis``, ``name``, ``long_name``, ``standard_name`` and
    ``units`` by :meth:`CoordinateGuesser._guess`.
    """

    pass


class CoordinateGuesser(ABC):
    """Class to guess the type of coordinates in a dataset."""

    def __init__(self, ds: xr.Dataset) -> None:
        """Initializes the CoordinateGuesser.

        Parameters
        ----------
        ds : xr.Dataset
            The dataset to guess coordinates from.
        """
        self.ds = ds
        self._coordinate_cache: Dict[Hashable, Coordinate] = {}
        # the grids are keyed by their coordinate names, their dimensions and the
        # variable's grid mapping (see _mapping_key): two variables sharing one
        # coordinate pair only share a grid when they declare the same mapping
        self._grid_cache: Dict[Hashable, Grid] = {}
        # the grids of the variables whose points a reduced Gaussian grid mapping
        # numbers, keyed the same way; a mapping is read and its point index
        # checked once, whatever number of variables sit on it
        self._reduced_gaussian_cache: Dict[Hashable, Optional[XarrayGrid]] = {}
        # the grids of the variables whose points a HEALPix grid mapping numbers,
        # keyed the same way, checked once each
        self._healpix_cache: Dict[Hashable, Optional[XarrayGrid]] = {}
        # the variables whose grid mapping was reported missing, so that a
        # variable which is asked for its grid several times over, as the loader
        # walks the mapping paths one after the other, is warned about once
        self._missing_mappings: Set[Hashable] = set()

    def guess(self, c: xr.DataArray, coord: Hashable) -> Coordinate:
        """Guesses the type of a coordinate.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to guess.
        coord : Hashable
            The name of the coordinate.

        Returns
        -------
        Coordinate
            The guessed coordinate type.
        """
        if coord not in self._coordinate_cache:
            self._coordinate_cache[coord] = self._guess(c, coord)
        return self._coordinate_cache[coord]

    def _guess(self, coordinate: xr.DataArray, coord: Hashable) -> Coordinate:
        """Internal method to guess the type of a coordinate.

        Parameters
        ----------
        coordinate : xr.DataArray
            The coordinate to guess.
        coord : Hashable
            The name of the coordinate.

        Returns
        -------
        Coordinate
            The guessed coordinate type.
        """
        name = coordinate.name
        standard_name = getattr(coordinate, "standard_name", "").lower()
        axis = getattr(coordinate, "axis", "")
        long_name = getattr(coordinate, "long_name", "").lower()
        units = getattr(coordinate, "units", "")

        attributes = CoordinateAttributes(
            axis=axis,
            name=name,
            long_name=long_name,
            standard_name=standard_name,
            units=units,
        )

        d: Optional[Coordinate] = None

        d = self._is_point(coordinate, attributes)
        if d is not None:
            return d

        d = self._is_longitude(coordinate, attributes)
        if d is not None:
            return d

        d = self._is_latitude(coordinate, attributes)
        if d is not None:
            return d

        d = self._is_x(coordinate, attributes)
        if d is not None:
            return d

        d = self._is_y(coordinate, attributes)
        if d is not None:
            return d

        d = self._guess_non_geo(coordinate, attributes)
        if d is not None:
            return d

        if coordinate.shape in ((1,), tuple()):
            return self._scalar(coordinate)

        # LOG.warning(
        #     f"Coordinate {coord} not supported\n{axis=}, {name=},"
        #     f" {long_name=}, {standard_name=}, units\n\n{coordinate}\n\n{type(coordinate.values)} {coordinate.shape}"
        # )

        return self._unsupported(coordinate)

    def _guess_non_geo(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[Coordinate]:
        """Classify a coordinate that is not geography.

        Extension hook called by :meth:`_guess` after all geography
        matchers have declined the coordinate and before the scalar /
        unsupported fallback. The base implementation classifies nothing;
        subclasses may return a :class:`~.coordinates.Coordinate` (e.g. a
        time, step, level or ensemble coordinate of their own) or None to
        let the fallback apply.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to classify.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[Coordinate]
            The classified coordinate, or None.
        """
        return None

    def _scalar(self, c: xr.DataArray) -> ScalarCoordinate:
        """Build the coordinate for an unmatched scalar coordinate.

        Factory used by :meth:`_guess`; subclasses may override it to
        return their own :class:`~.coordinates.ScalarCoordinate` subclass.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to wrap.

        Returns
        -------
        ScalarCoordinate
            The scalar coordinate.
        """
        return ScalarCoordinate(c)

    def _unsupported(self, c: xr.DataArray) -> UnsupportedCoordinate:
        """Build the coordinate for an unmatched non-scalar coordinate.

        Factory used by :meth:`_guess`; subclasses may override it to
        return their own :class:`~.coordinates.UnsupportedCoordinate` subclass.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to wrap.

        Returns
        -------
        UnsupportedCoordinate
            The unsupported coordinate.
        """
        return UnsupportedCoordinate(c)

    def _grid_cache_key(
        self, first: Coordinate, second: Coordinate, dim_vars: Tuple[Hashable, ...], variable: Any
    ) -> tuple:
        """Build the key under which a coordinate pair's grid is cached.

        Factory used by :meth:`_lat_lon_provided` and :meth:`_x_y_provided`.
        The default combines the two coordinate names, the variable's grid
        dimensions and the variable's grid-mapping identity (see
        :meth:`_mapping_key`); a subclass that lets the grid depend on
        anything else from the variable must override this so the cache
        cannot mix up two variables whose grids differ.

        Parameters
        ----------
        first : Coordinate
            The first coordinate of the pair, in cache key order: ``lat``
            for a latitude/longitude pair, ``x`` for an x/y pair.
        second : Coordinate
            The second coordinate of the pair (``lon``, respectively ``y``).
        dim_vars : Tuple[Hashable, ...]
            The variable's grid dimensions.
        variable : Any
            The variable the grid is being derived for.

        Returns
        -------
        tuple
            A hashable cache key.
        """
        return (first.name, second.name, dim_vars, self._mapping_key(variable))

    def grid(self, coordinates: Any, variable: Any) -> Any:
        """Determines the grid type for the given coordinates and variable.

        Parameters
        ----------
        coordinates : Any
            The coordinates to determine the grid from.
        variable : Any
            The variable to determine the grid from.

        Returns
        -------
        Any
            The determined grid type.
        """
        lat = [c for c in coordinates if c.is_lat]
        lon = [c for c in coordinates if c.is_lon]

        latlon_grid = None
        if len(lat) == 1 and len(lon) == 1:
            latlon_grid = self._lat_lon_provided(lat, lon, variable)

        x = [c for c in coordinates if c.is_x]
        y = [c for c in coordinates if c.is_y]

        xy_grid = None
        if len(x) == 1 and len(y) == 1:
            xy_grid = self._x_y_provided(x, y, variable, strict=latlon_grid is None)

        if latlon_grid is not None or xy_grid is not None:
            return XarrayGrid(latlon_grid=latlon_grid, xy_grid=xy_grid)

        raise NotImplementedError(f"Cannot establish grid {coordinates}")

    def _check_dims(self, variable: Any, x_or_lon: Any, y_or_lat: Any) -> Tuple[Any, bool]:
        """Checks the dimensions of the variable against the coordinates.

        Parameters
        ----------
        variable : Any
            The variable to check.
        x_or_lon : Any
            The x or longitude coordinate.
        y_or_lat : Any
            The y or latitude coordinate.

        Returns
        -------
        Tuple[Any, bool]
            The checked dimensions and a flag indicating if the grid is unstructured.
        """
        x_dims = set(x_or_lon.variable.dims)
        y_dims = set(y_or_lat.variable.dims)
        variable_dims = set(variable.dims)

        if not (x_dims <= variable_dims) or not (y_dims <= variable_dims):
            raise ValueError(
                f"Dimensions do not match {variable.name}{variable.dims} !="
                f" {x_or_lon.name}{x_or_lon.variable.dims} and {y_or_lat.name}{y_or_lat.variable.dims}"
            )

        variable_dims = tuple(v for v in variable.dims if v in (x_dims | y_dims))
        if x_dims == y_dims:
            # It's unstructured
            return variable_dims, True

        if len(x_dims) == 1 and len(y_dims) == 1:
            # It's a mesh
            return variable_dims, False

        raise ValueError(
            f"Cannot establish grid for {variable.name}{variable.dims},"
            f" {x_or_lon.name}{x_or_lon.variable.dims},"
            f" {y_or_lat.name}{y_or_lat.variable.dims}"
        )

    def _grid_mapping(self, variable: Any, coord_names: Any = ()) -> Optional[Dict[str, Any]]:
        """Resolve the CF grid mapping attributes of a variable.

        The variable's ``grid_mapping`` attribute names the (scalar)
        variable in the dataset carrying the mapping's attributes, e.g. a
        ``rotated_latitude_longitude`` or a ``lambert_azimuthal_equal_area``
        grid description. The attribute is read from the variable's attributes
        and, failing that, from its encoding, which is where xarray leaves it
        once the mapping it names has been decoded into a coordinate (see
        :func:`cf_reference`). The expanded form of the attribute (CF 5.6, e.g.
        ``"crsOSGB: x y crsWGS84: lat lon"``) names several mappings and pairs
        each with the coordinates it locates (see :func:`parse_grid_mapping`);
        of those, the mapping returned is the one so paired with
        ``coord_names``, failing that the one paired with a projection
        coordinate, failing that the first which names a variable of the
        dataset.

        A reference which names no variable of the dataset is reported by
        :meth:`_warn_missing_mapping`, and answers None like any other
        reference the resolver cannot use.

        Parameters
        ----------
        variable : Any
            The variable to inspect.
        coord_names : Any, optional
            Names of coordinates the resolved mapping should locate, used to
            pick from an expanded attribute; empty, the default, when the
            caller has none to offer.

        Returns
        -------
        Dict[str, Any] or None
            The grid mapping attributes, or None if the variable carries no
            usable ``grid_mapping`` reference.
        """
        attr = cf_reference(variable, "grid_mapping")
        if attr is None:
            return None

        entries = parse_grid_mapping(attr)
        found = [(name, coords) for name, coords in entries if name in self.ds.variables]
        if not found:
            self._warn_missing_mapping(variable, entries)
            return None

        name = self._pick_mapping(found, coord_names)
        return dict(self.ds[name].attrs)

    def _warn_missing_mapping(self, variable: Any, entries: list) -> None:
        """Report a variable whose ``grid_mapping`` names no variable of the dataset.

        The names the attribute spells are reported, and the ways to keep the
        mapping with the variable which refers to it. The report is made once per
        variable per guesser, whatever number of the grid paths leading to a
        mapping are walked over it.

        Parameters
        ----------
        variable : Any
            The variable which refers to mappings the dataset does not hold.
        entries : list
            The ``(name, coordinates)`` pairs of its attribute, none of which
            names a variable of the dataset.
        """
        name = getattr(variable, "name", None)
        key = name if name is not None else str(entries)
        if key in self._missing_mappings:
            return
        self._missing_mappings.add(key)

        missing = ", ".join(f"'{str(mapping)}'" for mapping, _ in entries)
        who = f"variable '{name}'" if name is not None else "a variable without a name"
        warnings.warn(
            f"Grid mapping {missing} of {who} names no variable of the dataset,"
            f" so the projection it describes cannot be read: the grid of the variable is"
            f" detected from its coordinates alone. Keep the mapping with the variable"
            f" which refers to it, by passing the whole Dataset, by"
            f" earthkit.geo.grids.xarray.promote_grid_mappings(ds) or by opening the file"
            f" with xr.open_dataset(..., decode_coords='all'). A variable of a reduced"
            f" Gaussian grid needs the whole Dataset: the table of points per latitude its"
            f" mapping names runs along the latitudes of the grid and can never be a"
            f" coordinate of the variable.",
            UserWarning,
            stacklevel=2,
        )

    def _pick_mapping(self, found: list, coord_names: Any) -> Hashable:
        """The name of the mapping, from the entries of a resolved attribute, that locates ``coord_names``.

        An entry names the coordinate when the coordinate appears under its own
        name, or under a standard name which says it is a projection coordinate
        (:meth:`_projection_coordinate`) — the expanded attribute describes where
        the points are, and a projection coordinate is where a projection lands.
        With no such match, the first entry, as the plain attribute has always
        been read as one.
        """
        wanted = set(coord_names)

        for name, coords in found:
            if wanted & set(coords):
                return name

        for name, coords in found:
            if any(self._is_projection_coordinate(coord) for coord in coords):
                return name

        return found[0][0]

    def _is_projection_coordinate(self, name: Hashable) -> bool:
        """Whether the dataset holds a coordinate so named carrying a projection standard name."""
        if name not in self.ds.variables:
            return False

        standard_name = str(self.ds[name].attrs.get("standard_name", "")).strip().lower()
        return standard_name.startswith("projection_x_") or standard_name.startswith("projection_y_")

    def _mapping_key(self, variable: Any) -> tuple:
        """Hashable identity of what a variable declares about its grid, for the grid cache key.

        The grid derived for a coordinate pair can depend on the variable that uses
        it: an unstructured lat/lon grid carries the variable's resolved grid
        mapping (see :meth:`_grid_mapping`), and the projected or plain x/y grid
        follows the variable's own ``grid_mapping`` attribute, wherever xarray
        left it, falling back to its ``crs`` attribute or to a candidate probed
        from the dataset. Everything the
        resolution takes from the variable is in those two attributes and in its
        ``GRIB_*`` keys — the keys of the message a variable was decoded from, which
        describe its projection when the file holds no mapping to describe it (see
        :mod:`~.grib_keys`) — and everything it takes from the dataset is the same
        for every variable of one call, so a key carrying them cannot mix up two
        variables whose grids differ, whatever order they are looked up in.

        Parameters
        ----------
        variable : Any
            The variable the grid is being derived for.

        Returns
        -------
        tuple
            A hashable standing for the variable's grid mapping declaration and
            the GRIB keys which may stand for one.
        """
        attrs = variable.attrs
        grib_keys = tuple(sorted((k, repr(v)) for k, v in attrs.items() if k.startswith("GRIB_")))

        return (repr(cf_reference(variable, "grid_mapping")), repr(attrs.get("crs")), grib_keys)

    def _lat_lon_provided(self, lat: Any, lon: Any, variable: Any) -> Any:
        """Determines the grid type when latitude and longitude are provided.

        Parameters
        ----------
        lat : Any
            The latitude coordinate.
        lon : Any
            The longitude coordinate.
        variable : Any
            The variable to determine the grid from.

        Returns
        -------
        Any
            The determined grid type.
        """
        lat = lat[0]
        lon = lon[0]

        dim_vars, unstructured = self._check_dims(variable, lon, lat)

        # the grid of a coordinate pair keeps the variable's grid mapping, so the
        # cache cannot be keyed by the coordinates alone
        key = self._grid_cache_key(lat, lon, dim_vars, variable)

        if key in self._grid_cache:
            return self._grid_cache[key]

        grid: Grid = (
            UnstructuredGrid(lat, lon, dim_vars, grid_mapping=self._grid_mapping(variable), attrs=variable.attrs)
            if unstructured
            else MeshedGrid(lat, lon, dim_vars)
        )

        self._grid_cache[key] = grid

        return grid

    def _x_y_provided(self, x: Any, y: Any, variable: Any, strict: bool = False) -> Any:
        """Determines the grid type when x and y coordinates are provided.

        Parameters
        ----------
        x : Any
            The x coordinate.
        y : Any
            The y coordinate.
        variable : Any
            The variable to determine the grid from.

        Returns
        -------
        Any
            The determined grid type.
        """
        x = x[0]
        y = y[0]

        dim_vars, unstructured = self._check_dims(variable, x, y)

        # the grid of a coordinate pair keeps the variable's grid mapping, so the
        # cache cannot be keyed by the coordinates alone
        key = self._grid_cache_key(x, y, dim_vars, variable)

        if key in self._grid_cache:
            return self._grid_cache[key]

        grid_mapping = cf_reference(variable, "grid_mapping")
        mapping: Any = None

        if grid_mapping is not None:
            # the attribute names the mapping, or, in the expanded form, several of
            # them: the one to use is the one locates these coordinates (see
            # :meth:`_grid_mapping`). An attribute which names nothing of the
            # dataset is no reference at all, and nothing else is consulted for it
            mapping = self._grid_mapping(variable, coord_names=(x.name, y.name))
        else:
            LOG.debug(f"No 'grid_mapping' attribute provided for '{variable.name}'")
            LOG.debug("Trying to guess...")

            PROBE = {
                "prime_meridian_name",
                "reference_ellipsoid_name",
                "crs_wkt",
                "horizontal_datum_name",
                "semi_major_axis",
                "spatial_ref",
                "inverse_flattening",
                "semi_minor_axis",
                "geographic_crs_name",
                "GeoTransform",
                "grid_mapping_name",
                "longitude_of_prime_meridian",
            }
            candidate = None
            for v in self.ds.variables:
                var = self.ds[v]
                if not is_scalar(var):
                    continue

                if PROBE.intersection(var.attrs.keys()):
                    if candidate:
                        raise ValueError(f"Multiple candidates for 'grid_mapping': {candidate} and {v}")
                    candidate = v

            if candidate:
                LOG.debug(f"Using '{candidate}' as 'grid_mapping'")
                mapping = dict(self.ds[candidate].attrs)
            else:
                LOG.debug("Could not find a candidate for 'grid_mapping'")

                # a file written by GDAL or rioxarray may describe its projection by a
                # "crs" attribute holding a definition string, with no mapping variable
                # of its own: the string then stands in the place the other paths use
                # the attributes of the variable named by "grid_mapping"
                crs = self.ds[variable.name].attrs.get("crs", None)
                if crs is None:
                    crs = self.ds.attrs.get("crs", None)
                if isinstance(crs, str) and crs.strip():
                    crs = crs.strip()
                    if crs in self.ds.variables:
                        LOG.debug(f"Using grid mapping '{crs}' named by the CRS attribute")
                        mapping = dict(self.ds[crs].attrs)
                    else:
                        LOG.debug(f"Using CRS {crs} from the attributes")
                        mapping = crs

        grid: Optional[Grid] = None
        if mapping is not None:
            if unstructured:
                grid = UnstructuredProjectionGrid(x, y, mapping, variable_dims=dim_vars)
            else:
                grid = MeshProjectionGrid(x, y, mapping, variable_dims=dim_vars)
        else:
            if unstructured:
                grid = UnstructuredXYGrid(x, y, dim_vars)
            else:
                grid = MeshedXYGrid(x, y, dim_vars)

        if grid is not None:
            self._grid_cache[key] = grid
            return grid

        LOG.debug("Could not find a candidate for 'grid_mapping'")

        if strict:
            raise NotImplementedError(f"Unstructured grid {x.name} {y.name}")
        else:
            return None

    def reduced_gaussian_grid(self, variable: Any) -> Optional[XarrayGrid]:
        """Determines the grid of a variable whose points a reduced Gaussian grid mapping numbers.

        A CF reduced Gaussian grid (Appendix F, "Reduced Gaussian") describes its
        points with a ``reduced_gaussian`` grid mapping and a
        ``reduced_gaussian_index`` coordinate instead of the latitude/longitude
        coordinates :meth:`grid` derives a grid from. The mapping and the table of
        points per latitude it names are read off the dataset, the point index
        among the coordinates of the variable itself; the two together locate the
        variable's points on the *global* grid the mapping describes. Where the
        data no longer holds that table — a variable cut from a dataset keeps its
        mapping but not the table running along the grid's latitudes — the
        mapping's ``gaussian_number`` names the same global grid on its own; where
        both are held the table decides and the number only has to agree with it,
        and a table which is held but cannot be used says no grid either, number
        or none. The whole index yields the :class:`~.grid.ReducedGaussianGrid` of
        that grid, the indices of a rectangular sub-area the same grid with an
        ``area`` in its
        spec — and with a :attr:`~.grid.ReducedGaussianGrid.point_order`
        permutation when eckit iterates the area in another order than the file —
        and any other valid subset the unstructured points of a
        :class:`~.grid.SelectiveReducedGaussianGrid`. Metadata an eckit grid
        cannot be built from — an unusable mapping, table or number, a point index
        which is no subset of the named grid — yields ``None``, like a dataset
        which does not describe such a grid at all.

        Parameters
        ----------
        variable : Any
            The variable to determine the grid from.

        Returns
        -------
        Optional[XarrayGrid]
            The grid the variable's points sit on, or ``None`` when the variable
            is not on a recognised reduced Gaussian grid.
        """
        mapping = self._grid_mapping(variable)
        if not isinstance(mapping, dict) or mapping.get("grid_mapping_name") != "reduced_gaussian":
            return None

        found = self._index_coordinate(variable)
        if found is None:
            return None
        name, dim = found

        # the mapping and the dimension the points are numbered by say all there is
        # to the grid, so two variables on one grid only check their index once:
        # a coordinate of one name holds one array of index values in one dataset,
        # and two variables indexing different point sets do it through
        # differently named coordinates, which the key tells apart
        key = (self._mapping_key(variable), name, dim)
        if key in self._reduced_gaussian_cache:
            return self._reduced_gaussian_cache[key]

        grid: Optional[XarrayGrid] = None

        # a few files spell the meridian their first point sits on as
        # longitude_of_first_point rather than the CF name
        # longitude_of_first_meridian: whichever a file uses, eckit builds an
        # O<n> grid from the Greenwich meridian, so it must be that one
        if "longitude_of_first_meridian" not in mapping and "longitude_of_first_point" in mapping:
            mapping = dict(mapping, longitude_of_first_meridian=mapping["longitude_of_first_point"])

        # the table of points per latitude names the grid when the data holds it;
        # the gaussian_number the same mapping may carry names it when the data no
        # longer holds the table, and is only weighed against it when it does
        table, unusable = self._points_per_latitude(mapping)
        present, number = cf_reduced_gaussian_number(mapping)

        named = None
        if table is not None:
            counts, accumulated = table

            named = cf_reduced_gaussian_grid_name(mapping, counts, accumulated=accumulated)
            if named is None:
                LOG.debug("The mapping of '%s' describes no global reduced Gaussian grid", variable.name)
            elif present and (number is None or 2 * number != counts.size):
                # the number is there and it is not the one the table holds: the
                # metadata contradicts itself and names no grid
                LOG.debug(
                    "The 'gaussian_number' of the mapping of '%s' is not the resolution of its table",
                    variable.name,
                )
                named = None
        elif unusable:
            # a table the data holds but cannot read: a number cannot mend
            # metadata which is there and wrong, it only stands in for one which
            # is not there at all
            LOG.debug("The mapping of '%s' names no usable table of points per latitude", variable.name)
        elif present:
            named = cf_reduced_gaussian_number_grid_name(mapping)
            if named is None:
                LOG.debug(
                    "The 'gaussian_number' of the mapping of '%s' names no global reduced Gaussian grid",
                    variable.name,
                )

        if named is not None:
            subset = cf_reduced_gaussian_subset(named[0], self.ds[name].values)
            if subset is None:
                LOG.debug("The points numbered by '%s' are no subset of the grid '%s'", name, named[0])
            elif subset.kind == SELECTIVE:
                grid = SelectiveReducedGaussianGrid(subset.lats, subset.lons, (dim,))
            else:
                # GLOBAL or RECTANGULAR: the subset's spec places its points,
                # and its order says whether eckit iterates them the way the
                # file holds them
                grid = ReducedGaussianGrid(subset.spec, (dim,), point_order=subset.order)

        self._reduced_gaussian_cache[key] = grid
        return grid

    def healpix_grid(self, variable: Any) -> Optional[XarrayGrid]:
        """Determines the grid of a variable whose cells a HEALPix grid mapping numbers.

        A CF HEALPix grid (1.14 draft, Appendix F, "HEALPix") describes its
        cells with a ``healpix`` grid mapping and a ``healpix_index``
        coordinate instead of the latitude/longitude coordinates :meth:`grid`
        derives a grid from. The refinement level and indexing scheme are read
        off the mapping, the cell index among the coordinates of the variable
        itself; together they locate the variable's cells on the sphere. The
        whole index yields the :class:`~.grid.HealpixGrid` of that sphere,
        whose eckit gridspec — ``{"grid": "H<n>"}`` for ring, the same with
        ``"order": "nested"`` — iterates the cells in the file's order; any
        increasing subset of them the unstructured cell centres of a
        :class:`~.grid.SelectiveHealpixGrid`, an eckit HEALPix grid having no
        sub-area of its own. Metadata an eckit grid cannot be built from — an
        unusable or ellipsoidal mapping, a level-mixing scheme, a point index
        which is no increasing sequence of cell numbers — yields ``None``,
        like a dataset which does not describe such a grid at all.

        Parameters
        ----------
        variable : Any
            The variable to determine the grid from.

        Returns
        -------
        Optional[XarrayGrid]
            The grid the variable's cells sit on, or ``None`` when the
            variable is not on a recognised HEALPix grid.
        """
        mapping = self._grid_mapping(variable)
        if not isinstance(mapping, dict) or mapping.get("grid_mapping_name") != "healpix":
            return None

        found = self._index_coordinate(variable, standard_name="healpix_index")
        if found is None:
            return None
        name, dim = found

        # the mapping and the dimension the cells are numbered by say all there
        # is to the grid, so two variables on one grid only check their index
        # once, keyed as the reduced Gaussian grids are
        key = (self._mapping_key(variable), name, dim)
        if key in self._healpix_cache:
            return self._healpix_cache[key]

        grid: Optional[XarrayGrid] = None

        healpix = cf_healpix_grid(mapping)
        if healpix is None:
            LOG.debug("The mapping of '%s' describes no HEALPix grid eckit can build", variable.name)
        else:
            subset = cf_healpix_subset(healpix, self.ds[name].values)
            if subset is None:
                LOG.debug("The cells numbered by '%s' are no increasing subset of the grid '%s'", name, healpix.grid)
            elif subset.kind == HEALPIX_SUBSET:
                grid = SelectiveHealpixGrid(subset.lats, subset.lons, (dim,))
            else:
                grid = HealpixGrid(subset.spec, (dim,))

        self._healpix_cache[key] = grid
        return grid

    def _index_coordinate(
        self, variable: Any, standard_name: str = "reduced_gaussian_index"
    ) -> Optional[Tuple[Hashable, Hashable]]:
        """The coordinate numbering the points of a CF indexed variable, and the dimension it sits on.

        A CF reduced Gaussian grid numbers its points west to east and north to
        south with a ``reduced_gaussian_index``, a HEALPix grid its cells along
        its indexing scheme with a ``healpix_index`` (Appendix F): the 1D
        coordinate of the variable carrying that standard name, on a dimension
        the variable is indexed by. It is looked for among the coordinates the
        variable is associated with rather than among the dataset's variables:
        a variable of the dataset which happens to hold the same standard name
        says nothing about how the points of this one are numbered, and neither
        do two of them, with no way to tell which one the data follows.

        Parameters
        ----------
        variable : Any
            The variable to look the index coordinate up for.
        standard_name : str
            The CF standard name the numbering coordinate must carry.

        Returns
        -------
        Optional[Tuple[Hashable, Hashable]]
            The name of the index coordinate and the name of its dimension, or
            ``None`` when the variable is associated with no such coordinate, or
            with more than one.
        """
        candidates = []

        for name in variable.coords:
            if name not in self.ds.variables:
                continue

            c = self.ds[name]
            if c.ndim != 1:
                continue

            if str(c.attrs.get("standard_name", "")).strip().lower() != standard_name:
                continue

            if c.dims[0] not in variable.dims:
                continue

            candidates.append((name, c.dims[0]))

        if len(candidates) != 1:
            if len(candidates) > 1:
                names = [str(name) for name, _ in candidates]
                LOG.debug(f"Variable '{variable.name}' is indexed by more than one {standard_name}: {names}")
            return None

        return candidates[0]

    def _points_per_latitude(self, mapping: Dict[str, Any]) -> Tuple[Optional[Tuple[Any, bool]], bool]:
        """The longitude points per latitude a reduced Gaussian mapping names, and whether they are accumulated.

        Either of the two CF attributes names the variable the mapping counts the
        points of its lines with, along the dimension its ``latitude_dimension``
        names, when the mapping carries one.

        Parameters
        ----------
        mapping : Dict[str, Any]
            The attributes of the grid mapping, as resolved by :meth:`_grid_mapping`.

        Returns
        -------
        Tuple[Optional[Tuple[Any, bool]], bool]
            ``(table, unusable)``: the values of the table as a 1D array and
            whether they are the accumulated points per latitude, and ``False``,
            when the mapping names a usable table; ``(None, False)`` when it names
            no table at all, or names the variable of one the data does not hold —
            a variable cut from its dataset keeps the mapping and loses the table
            running along the grid's latitudes; ``(None, True)`` when it names a
            table the data holds but cannot read, one which is not 1D or does not
            run along the named dimension. The last two cases are told apart
            because only an absent table leaves the naming of the grid to the
            mapping's ``gaussian_number``: one which is held and broken names no
            grid, number or none.
        """
        for attr, accumulated in _POINTS_PER_LATITUDE:
            name = mapping.get(attr)
            if not isinstance(name, str) or not name:
                continue

            if name not in self.ds.variables:
                LOG.debug(f"Points per latitude variable '{name}' not found in dataset")
                return None, False

            pl = self.ds[name]
            if pl.ndim != 1:
                LOG.debug(f"Points per latitude variable '{name}' is not 1D")
                return None, True

            latitude = mapping.get("latitude_dimension")
            if isinstance(latitude, str) and latitude and latitude not in pl.dims:
                LOG.debug(f"Points per latitude variable '{name}' is not along '{latitude}'")
                return None, True

            return (pl.values, accumulated), False

        return None, False

    @abstractmethod
    def _is_point(self, c: xr.DataArray, attributes: CoordinateAttributes) -> PointCoordinate | None:
        """Check if the coordinate identifies point/station data.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[PointCoordinate]
            The PointCoordinate if matched, else None.
        """
        pass

    @abstractmethod
    def _is_longitude(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[LongitudeCoordinate]:
        """Checks if the coordinate is a longitude.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[LongitudeCoordinate]
            The LongitudeCoordinate if matched, else None.
        """
        pass

    @abstractmethod
    def _is_latitude(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[LatitudeCoordinate]:
        """Checks if the coordinate is a latitude.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[LatitudeCoordinate]
            The LatitudeCoordinate if matched, else None.
        """
        pass

    @abstractmethod
    def _is_x(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[XCoordinate]:
        """Checks if the coordinate is an x coordinate.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[XCoordinate]
            The XCoordinate if matched, else None.
        """
        pass

    @abstractmethod
    def _is_y(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[YCoordinate]:
        """Checks if the coordinate is a y coordinate.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[YCoordinate]
            The YCoordinate if matched, else None.
        """
        pass


class DefaultCoordinateGuesser(CoordinateGuesser):
    """Default implementation of CoordinateGuesser."""

    def __init__(self, ds: xr.Dataset) -> None:
        """Initializes the DefaultCoordinateGuesser.

        Parameters
        ----------
        ds : xr.Dataset
            The dataset to guess coordinates from.
        """
        super().__init__(ds)

    def _is_point(self, c: xr.DataArray, attributes: CoordinateAttributes) -> PointCoordinate | None:
        """Check if the coordinate identifies point/station data.

        Matches on ``standard_name`` or ``name`` being one of
        ``"location"``, ``"cell"``, ``"id"``, ``"station"``, ``"poi"`` or
        ``"point"``.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[PointCoordinate]
            The PointCoordinate if matched, else None.
        """
        if attributes.standard_name in ["location", "cell", "id", "station", "poi", "point"]:
            return PointCoordinate(c)

        if attributes.name in ["location", "cell", "id", "station", "poi", "point"]:  # WeatherBench
            return PointCoordinate(c)

        return None

    def _is_longitude(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[LongitudeCoordinate]:
        """Checks if the coordinate is a longitude.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[LongitudeCoordinate]
            The LongitudeCoordinate if matched, else None.
        """
        # https://cfconventions.org/Data/cf-conventions/cf-conventions-1.12/cf-conventions.html#longitude-coordinate

        if attributes.standard_name == "longitude":
            return LongitudeCoordinate(c)

        if attributes.long_name == "longitude" and attributes.units == "degrees_east":
            return LongitudeCoordinate(c)

        if attributes.name == "longitude":  # WeatherBench
            return LongitudeCoordinate(c)

        if attributes.name in ("lon", "grid_longitude"):
            return LongitudeCoordinate(c)

        return None

    def _is_latitude(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[LatitudeCoordinate]:
        """Checks if the coordinate is a latitude.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[LatitudeCoordinate]
            The LatitudeCoordinate if matched, else None.
        """
        # https://cfconventions.org/Data/cf-conventions/cf-conventions-1.12/cf-conventions.html#latitude-coordinate

        if attributes.standard_name == "latitude":
            return LatitudeCoordinate(c)

        if attributes.long_name == "latitude" and attributes.units == "degrees_north":
            return LatitudeCoordinate(c)

        if attributes.name == "latitude":  # WeatherBench
            return LatitudeCoordinate(c)

        if attributes.name in ("lat", "grid_latitude"):
            return LatitudeCoordinate(c)

        return None

    def _is_x(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[XCoordinate]:
        """Checks if the coordinate is an x coordinate.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[XCoordinate]
            The XCoordinate if matched, else None.
        """
        if attributes.standard_name in [
            "projection_x_coordinate",
            "projection_x_angular_coordinate",
            "grid_longitude",
        ]:
            return XCoordinate(c)

        if attributes.name == "x":
            return XCoordinate(c)

        return None

    def _is_y(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[YCoordinate]:
        """Checks if the coordinate is a y coordinate.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[YCoordinate]
            The YCoordinate if matched, else None.
        """
        if attributes.standard_name in [
            "projection_y_coordinate",
            "projection_y_angular_coordinate",
            "grid_latitude",
        ]:
            return YCoordinate(c)

        if attributes.name == "y":
            return YCoordinate(c)

        return None


class RulesCoordinateGuesser(CoordinateGuesser):
    """Implementation of CoordinateGuesser that matches geography coordinates against rules.

    The ``rules`` mapping has the same format as the ``rules`` section of an
    earthkit-data flavour (a mapping from a coordinate key to a single rule
    or a list of rules, each rule a mapping from coordinate attributes --
    ``axis``, ``name``, ``long_name``, ``standard_name``, ``units`` -- to the
    string values they must equal for the rule to match). Only the geography
    keys ``point``, ``longitude``, ``latitude``, ``x`` and ``y`` are consulted
    here; other keys (e.g. ``time`` or ``level``) are ignored and should be
    handled by a subclass through :meth:`~.CoordinateGuesser._guess_non_geo`
    or its own matchers.

    Unlike :class:`DefaultCoordinateGuesser`, the geography matchers use
    *only* the rules: a coordinate that matches no rule is classified by the
    :meth:`~.CoordinateGuesser._guess_non_geo` hook or falls back to
    scalar/unsupported, without the CF-convention heuristics.
    """

    def __init__(self, ds: xr.Dataset, rules: Optional[Dict[str, Any]] = None) -> None:
        """Initializes the RulesCoordinateGuesser.

        Parameters
        ----------
        ds : xr.Dataset
            The dataset to guess coordinates from.
        rules : Dict[str, Any], optional
            The rules to use for guessing, keyed by coordinate role
            (``"point"``, ``"longitude"``, ``"latitude"``, ``"x"``, ``"y"``
            and, for subclasses, further non-geography keys).
        """
        super().__init__(ds)
        self.rules: Dict[str, Any] = dict(rules) if rules else {}

    def _match(self, c: xr.DataArray, key: str, attributes: CoordinateAttributes) -> Optional[Dict[str, Any]]:
        """Matches the coordinate against the rules.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to match.
        key : str
            The key to match in the rules.
        attributes : CoordinateAttributes
            The values to match against.

        Returns
        -------
        Optional[Dict[str, Any]]
            The matched rule if any, else None.
        """
        if key not in self.rules:
            return None

        rules = self.rules[key]

        if not isinstance(rules, list):
            rules = [rules]

        for rule in rules:
            ok = True
            for k, v in rule.items():
                if isinstance(v, str) and attributes.get(k) != v:
                    ok = False
            if ok:
                return rule

        return None

    def _is_point(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[PointCoordinate]:
        """Checks if the coordinate is a point coordinate using the rules.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[PointCoordinate]
            The PointCoordinate if matched, else None.
        """
        if self._match(c, "point", attributes):
            return PointCoordinate(c)

        return None

    def _is_longitude(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[LongitudeCoordinate]:
        """Checks if the coordinate is a longitude using the rules.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[LongitudeCoordinate]
            The LongitudeCoordinate if matched, else None.
        """
        if self._match(c, "longitude", attributes):
            return LongitudeCoordinate(c)

        return None

    def _is_latitude(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[LatitudeCoordinate]:
        """Checks if the coordinate is a latitude using the rules.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[LatitudeCoordinate]
            The LatitudeCoordinate if matched, else None.
        """
        if self._match(c, "latitude", attributes):
            return LatitudeCoordinate(c)

        return None

    def _is_x(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[XCoordinate]:
        """Checks if the coordinate is an x coordinate using the rules.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[XCoordinate]
            The XCoordinate if matched, else None.
        """
        if self._match(c, "x", attributes):
            return XCoordinate(c)

        return None

    def _is_y(self, c: xr.DataArray, attributes: CoordinateAttributes) -> Optional[YCoordinate]:
        """Checks if the coordinate is a y coordinate using the rules.

        Parameters
        ----------
        c : xr.DataArray
            The coordinate to check.
        attributes : CoordinateAttributes
            The attributes of the coordinate.

        Returns
        -------
        Optional[YCoordinate]
            The YCoordinate if matched, else None.
        """
        if self._match(c, "y", attributes):
            return YCoordinate(c)

        return None
