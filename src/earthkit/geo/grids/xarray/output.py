# (C) Copyright 2023 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

import logging
from dataclasses import dataclass, field
from typing import Any, Optional

from earthkit.geo.grids._regrid.data.utils import create_grid_object

LOG = logging.getLogger(__name__)

# The names the CF "reduced_gaussian" encoding of a regridded output writes its
# grid under, as in the reference file of a reduced Gaussian NetCDF: the point
# dimension and its dimension coordinate of the same name (decision D2), the
# global latitude lines the points per latitude are counted along, the table of
# those counts, and the scalar variable carrying the grid mapping.
CF_POINT_DIM = "reduced_gaussian_index"
CF_LATITUDE_DIM = "lat"
CF_PL_NAME = "pl"
CF_MAPPING_NAME = "reduced_gaussian"

# the names of the tables the encoding writes, the point dimension aside
CF_TABLE_NAMES = (CF_LATITUDE_DIM, CF_PL_NAME, CF_MAPPING_NAME)


# the CF attributes of the variables the encodings write, keyed by their role
_CF_ATTRS = {
    "index": {"standard_name": "reduced_gaussian_index", "units": "1"},
    "latitude": {"standard_name": "latitude", "units": "degrees_north"},
    "longitude": {"standard_name": "longitude", "units": "degrees_east"},
    "pl": {"long_name": "number of points per latitude", "units": "1"},
    "mapping": {"grid_mapping_name": "reduced_gaussian"},
    # the axes of the other target grid mappings (see TargetGridMapping)
    "grid_latitude": {"standard_name": "grid_latitude", "units": "degrees"},
    "grid_longitude": {"standard_name": "grid_longitude", "units": "degrees"},
    "projection_x": {"standard_name": "projection_x_coordinate", "units": "m"},
    "projection_y": {"standard_name": "projection_y_coordinate", "units": "m"},
    "healpix_index": {"standard_name": "healpix_index", "units": "1"},
}

# the names the CF grid mappings of a target grid are written under: the mapping
# coordinate of a rotated grid, the frame axes of that grid, the plane axes of a
# projected one, and the index and mapping of a HEALPix one. The mapping coordinate
# of a projected grid is named after the ``grid_mapping_name`` pyproj reads off its
# CRS, the same way the reduced Gaussian one is named after its grid.
CF_ROTATED_MAPPING_NAME = "rotated_latitude_longitude"
CF_ROTATED_LATITUDE_NAME = "rlat"
CF_ROTATED_LONGITUDE_NAME = "rlon"
CF_PROJECTION_X_NAME = "x"
CF_PROJECTION_Y_NAME = "y"
CF_HEALPIX_MAPPING_NAME = "healpix"
CF_HEALPIX_INDEX_NAME = "healpix_index"

# the two indexing schemes CF names and eckit builds, the schemes of the HEALPix mapping
CF_HEALPIX_SCHEMES = ("ring", "nested")

# the EPSG codes of the eckit named projections a target grid can carry, the same
# ones the reader resolves a Swiss ``crs_wkt`` back to (``_SWISS_EPSG`` in grid_spec.py)
_NAMED_PROJECTION_EPSG = {"swisslv95": 2056, "swisslv03": 21781}


@dataclass(frozen=True)
class TargetGridAxis:
    """One axis coordinate a target grid mapping writes.

    Attributes
    ----------
    name : str
        The name of the coordinate.
    index : int
        Which of the geography dimensions of the output it runs along: ``0`` the
        outermost (the rows, ``y``), ``1`` the innermost (the columns, ``x``) and
        ``0`` the single point dimension of a 1D grid.
    dim : str
        The name of that dimension when the output geography builder names them.
    values : Any
        The values of the axis, one per point of that dimension, in the order the
        grid scans it — which is the order the regridded values hold them in.
    attrs : dict
        The CF attributes of the coordinate.
    """

    name: str
    index: int
    dim: str
    values: Any = field(repr=False)
    attrs: dict = field(repr=False)


@dataclass(frozen=True)
class TargetGridMapping:
    """The CF grid mapping of a target grid, and the axes which locate its points.

    A regridded output which carries a mapping like this one says what grid its
    values sit on in CF alone: the mapping is written as a scalar coordinate named
    after its ``grid_mapping_name``, which the variables refer to by the CF
    ``grid_mapping`` attribute (:meth:`XarrayOutputGeographyBuilder.add_cf_target_mapping`),
    and the axes say where the points of the grid are. Together they let
    :func:`~earthkit.geo.grids.xarray.loader.variables` detect the grid again.

    Attributes
    ----------
    name : str
        The name of the mapping coordinate.
    attrs : dict
        The CF attributes of the mapping: its ``grid_mapping_name`` and the
        parameters which describe the projection or the numbering it names.
    axes : Tuple[TargetGridAxis, ...]
        The axis coordinates the mapping needs, in the order they are written.
    """

    name: str
    attrs: dict = field(repr=False)
    axes: tuple = field(repr=False)

    def coords(self, dims=None) -> dict:
        """The mapping and its axes, as ``xr.Variable`` objects.

        Parameters
        ----------
        dims : Optional[Sequence[Hashable]]
            The geography dimensions of the object the coordinates go into, named by
            its caller rather than by the builder: the dimensions are taken in the
            order of the grid's shape, as :meth:`TargetGridAxis.index` counts them.
            The names the builder gives them, by default.

        Returns
        -------
        Dict[Hashable, xr.Variable]
            The scalar mapping coordinate, and one coordinate per axis.
        """
        import numpy as np
        import xarray as xr

        coords = {self.name: xr.Variable((), np.int64(0), dict(self.attrs))}
        for axis in self.axes:
            dim = axis.dim if dims is None else tuple(dims)[axis.index]
            coords[axis.name] = xr.Variable((dim,), axis.values, dict(axis.attrs))
        return coords


def _centred_longitude(value: float) -> float:
    """The longitude ``value`` degrees east of Greenwich, as CF states it: in [-180, 180)."""
    centred = (float(value) + 180.0) % 360.0 - 180.0
    return centred + 360.0 if centred == -180.0 else centred


def _cf_attrs(role: str, **extra) -> dict:
    """The CF attributes of a variable playing ``role``, a fresh dictionary each time.

    xarray keeps the dictionary it is handed, so two variables must not share one;
    the attributes of a grid mapping also name the table and the latitude dimension
    of *that* grid.
    """
    return dict(_CF_ATTRS[role], **extra)


# This is a temporary wrapper for the Grid interface
class GridWrapper:
    """Thin wrapper around an ``eckit.geo.Grid`` used to build output geography.

    Normalises access to a grid built from a grid spec (or an existing
    ``Grid`` instance) and adds helpers to extract flat or distinct
    lat/lon arrays for a given field shape.
    """

    def __init__(self, grid):
        """Initialise the wrapper.

        Parameters
        ----------
        grid_spec : Any
            A grid spec (dict/str) or an existing ``eckit.geo.Grid`` instance.
        """
        self._grid = create_grid_object(grid)
        self._latlons = None

    def __getattr__(self, name):
        """Delegate unknown attribute access to the wrapped ``Grid``."""
        return getattr(self._grid, name)

    def to_latlons(self):
        """Get the flat latitude and longitude arrays for the grid.

        The arrays are computed by the grid once and then cached: the
        geography builder asks for them while deciding the output dimensions
        and again while building the coordinates, and computing them can be
        expensive on a large grid.

        Returns
        -------
        Tuple[np.ndarray, np.ndarray]
            The latitude and longitude arrays.
        """
        if self._latlons is None:
            import numpy as np

            lat, lon = self._grid.to_latlons()
            self._latlons = (np.array(lat), np.array(lon))
        return self._latlons

    def is_spectral(self):
        """bool: Whether the grid is spectral (always False here)."""
        return False

    def to_distinct_latlons(self, field_shape):
        """Get the distinct (1D) latitude and longitude arrays for a 2D field.

        The grid is a regular mesh when its latitudes are constant along
        every row of the field and its longitudes constant along every
        column (which a rotated grid is not, however few points its rows
        and columns have); the distinct arrays are then the latitude of
        each row and the longitude of each column.

        Parameters
        ----------
        field_shape : Tuple[int, int]
            The shape of the field the grid is used for.

        Returns
        -------
        Tuple[Optional[np.ndarray], Optional[np.ndarray]]
            The distinct latitude and longitude arrays, or ``(None, None)``
            if the grid is not a regular mesh matching ``field_shape``.
        """
        import numpy as np

        if len(self._grid.shape) == 2:
            lat, lon = self.to_latlons()
            lat = lat.reshape(self._grid.shape)
            lon = lon.reshape(self._grid.shape)
            if (
                np.allclose(lat, lat[:, :1])
                and np.allclose(lon, lon[:1, :])
                and lat.shape[0] == field_shape[0]
                and lon.shape[1] == field_shape[1]
            ):
                return lat[:, 0], lon[0, :]

        return None, None


class XarrayOutputGeographyBuilder:
    """Builds output geography (dims/coords) for a regridded xarray variable.

    Wraps an output grid spec and derives the dimension names, coordinate
    arrays and coordinate-to-dimension mapping to attach to the regridded
    result.
    """

    def __init__(self, grid):
        """Initialise the builder with the given output grid.

        Parameters
        ----------
        grid : Any
            The output grid spec (dict/str) or an ``eckit.geo.Grid`` instance.
        """
        self.grid = GridWrapper(grid)
        self._distinct = None
        self._cf = None
        self._cf_checked = False
        self._target = None
        self._target_checked = False

    @property
    def shape(self):
        """Tuple[int, ...]: The shape of the output grid."""
        return self.grid.shape

    @property
    def cf_reduced_gaussian(self):
        """Optional[ReducedGaussianEncoding]: How to write the grid as a CF reduced Gaussian.

        A plain octahedral ``O<n>`` or classical ``N<n>`` grid, global or with an
        area, is encoded with the CF ``reduced_gaussian`` grid mapping: the index
        of every point on the global grid, the global latitude lines and the table
        of points per latitude say everything about it (see
        :func:`~.reduced_gaussian.cf_reduced_gaussian_encoding`). Any other grid —
        a regular one, a HEALPix one, a reduced Gaussian one with a rotation or a
        table of its own — has no encoding, and its output keeps the per-point
        coordinates it always had (decision A10).

        The encoding is computed when it is first asked for, and cached: it reads
        the points of the grid, which a large grid does not take a moment to do.
        """
        if not self._cf_checked:
            from earthkit.geo.grids.xarray.reduced_gaussian import cf_reduced_gaussian_encoding

            self._cf_checked = True
            try:
                self._cf = cf_reduced_gaussian_encoding(self.grid)
            except Exception as e:
                LOG.debug("Could not encode the output grid as a CF reduced Gaussian: %s", e)
                self._cf = None
        return self._cf

    def _distinct_latlons(self):
        """Decide whether the grid carries distinct 1D latitudes and longitudes.

        This is the decision :meth:`coords` makes between latitude/longitude
        coordinates on their own dimensions and 2D ones on ``(y, x)``, cached
        so that :meth:`geo_dims` and :meth:`coords` share it, as well as the
        latitudes and longitudes the grid computes for it.

        Returns
        -------
        Tuple[Optional[np.ndarray], Optional[np.ndarray]]
            The distinct latitude and longitude arrays when the grid is a
            regular mesh matching its shape, or ``(None, None)``.
        """
        if self._distinct is None:
            lat = lon = None
            if len(self.shape) == 2:
                try:
                    d_lat, d_lon = self.grid.to_distinct_latlons(self.shape)
                except Exception as e:
                    LOG.debug("Could not extract distinct lat/lon coordinates: %s", e)
                else:
                    if (
                        d_lat is not None
                        and d_lon is not None
                        and len(d_lat) == self.shape[0]
                        and len(d_lon) == self.shape[1]
                    ):
                        lat, lon = d_lat, d_lon
            self._distinct = (lat, lon)
        return self._distinct

    def geo_dims(self):
        """Determine the geographical dimensions of the dataset.

        The decision is the one :meth:`coords` makes, shared through
        :meth:`_distinct_latlons`: a 2D grid has distinct 1D latitudes and
        longitudes (constant along every row and column, which a rotated
        grid is not) only when its coordinates are built on the ``latitude``
        and ``longitude`` dimensions; any other 2D grid carries 2D
        coordinates on ``(y, x)``. A 1D grid has a single point dimension,
        named after the index which numbers its points when the grid is
        encoded as a CF reduced Gaussian one (decision D2).

        Returns
        -------
        List[str]
            ``["latitude", "longitude"]`` for a 2D grid with distinct 1D
            latitudes and longitudes, ``["y", "x"]`` for any other 2D grid
            (e.g. a rotated one), and ``["reduced_gaussian_index"]`` or
            ``["values"]`` for a 1D grid.

        Raises
        ------
        ValueError
            If the grid has no geography this builder supports.
        """
        num = len(self.shape)
        if num >= 2:
            lat, lon = self._distinct_latlons()
            if lat is not None and lon is not None:
                return ["latitude", "longitude"]
            return ["y", "x"]
        if num == 1:
            return [self.point_dim]

        raise ValueError("Geography is not supported.")

    @property
    def point_dim(self):
        """Hashable: The name of the dimension the points of a 1D grid are numbered by.

        ``reduced_gaussian_index`` for a grid the CF encoding writes, the point
        dimension of the reference file (decision D2); ``values`` for any other
        1D grid, as it has always been.
        """
        return CF_POINT_DIM if self.cf_reduced_gaussian is not None else "values"

    def cf_indices(self):
        """np.ndarray: The global index of every point of the grid, in the order a CF file holds them.

        That is the increasing order the
        :attr:`~.reduced_gaussian.ReducedGaussianEncoding.order` of
        :attr:`cf_reduced_gaussian` sorts the points of the grid into (decision
        A3), the order :meth:`add_cf_reduced_gaussian` gathers the values into.
        """
        import numpy as np

        encoding = self.cf_reduced_gaussian
        if encoding is None:
            raise ValueError("The grid is not a plain reduced Gaussian one, and has no CF index.")

        indices = np.asarray(encoding.indices, dtype=np.int64).reshape(-1)
        if encoding.order is not None:
            indices = indices[np.asarray(encoding.order, dtype=np.int64).reshape(-1)]

        # the reference file numbers the points of its grid with 32 bit integers,
        # and an index which cannot be held by them is beyond any grid a machine
        # holds in memory: widened, never wrapped
        if indices.size and int(indices[-1]) < np.iinfo(np.int32).max:
            indices = indices.astype(np.int32)

        return indices

    def cf_coords(self, point_dim=None, as_dataset=True) -> dict:
        """The CF coordinates which locate a grid on the points it numbers, as ``xr.Variable`` objects.

        Parameters
        ----------
        point_dim : Optional[Hashable]
            The name of the point dimension, :attr:`point_dim` by default. A
            caller who named the output dimensions names them too.
        as_dataset : bool
            Whether the object to encode is a Dataset: its points are located by
            the global latitude lines the ``pl`` table counts (decision D3), the
            points of a DataArray by their own latitude and longitude (decision
            A4), which is all a DataArray can hold of a grid mapping.

        Returns
        -------
        Dict[Hashable, xr.Variable]
            The index coordinate, holding the increasing global index of every
            point, and either the latitude lines of the global grid or the
            latitude and longitude of every point of this one.
        """
        import numpy as np
        import xarray as xr

        point_dim = self.point_dim if point_dim is None else point_dim

        coords = {point_dim: xr.Variable((point_dim,), self.cf_indices(), _cf_attrs("index"))}
        if as_dataset:
            coords[CF_LATITUDE_DIM] = xr.Variable(
                (CF_LATITUDE_DIM,),
                np.asarray(self.cf_reduced_gaussian.latitudes, dtype=np.float64),
                _cf_attrs("latitude"),
            )
            return coords

        lat, lon = self.grid.to_latlons()
        if lat is None or lon is None:
            raise ValueError(f"The grid '{self.grid.spec}' gives no latitude and longitude for its points.")

        order = self.cf_reduced_gaussian.order
        if order is not None:
            order = np.asarray(order, dtype=np.int64).reshape(-1)
            lat, lon = np.asarray(lat).reshape(-1)[order], np.asarray(lon).reshape(-1)[order]

        coords["latitude"] = xr.Variable((point_dim,), np.asarray(lat), _cf_attrs("latitude"))
        coords["longitude"] = xr.Variable((point_dim,), np.asarray(lon), _cf_attrs("longitude"))
        return coords

    def cf_data_vars(self) -> dict:
        """The CF data variables which describe a reduced Gaussian grid: its ``pl`` table and its mapping.

        Returns
        -------
        Dict[Hashable, xr.Variable]
            The number of points on every latitude line of the *global* grid,
            along the latitude dimension the mapping names, and the scalar grid
            mapping naming the grid, its subtype, the resolution its
            ``gaussian_number`` states and those two variables — the tables a
            Dataset holds to place its points (decision D3). Empty for a grid
            with no CF encoding.
        """
        import numpy as np
        import xarray as xr

        encoding = self.cf_reduced_gaussian
        if encoding is None:
            return {}

        # gaussian_number is N of the grid name, the rows of one hemisphere:
        # the mapping names the global grid even once a variable cut from the
        # dataset has left its table of points per latitude behind
        gaussian_number = int(len(np.asarray(encoding.pl).reshape(-1)) // 2)

        return {
            CF_PL_NAME: xr.Variable(
                (CF_LATITUDE_DIM,),
                np.asarray(encoding.pl, dtype=np.int32),
                _cf_attrs("pl"),
            ),
            CF_MAPPING_NAME: xr.Variable(
                (),
                np.int64(0),
                _cf_attrs(
                    "mapping",
                    grid_subtype=encoding.subtype,
                    latitude_dimension=CF_LATITUDE_DIM,
                    points_per_latitude=CF_PL_NAME,
                    gaussian_number=gaussian_number,
                ),
            ),
        }

    def add_cf_reduced_gaussian(self, obj, point_dim=None, as_dataset=True):
        """Gather a regridded object onto the CF point order, and encode its grid in it.

        The values of ``obj`` number the points of the grid in the order of the
        grid itself; a CF file must hold them in the increasing order of their
        global index, so they are gathered with that permutation first (decision
        A3) — an indexing which leaves a chunked object as lazy as it was.

        A Dataset is then encoded in full (decision D3): the index coordinate
        naming every point, the global latitude lines as the ``lat`` coordinate,
        the ``pl`` table and the grid mapping as data variables, and a
        ``grid_mapping`` attribute on each of the regridded variables. It holds no
        per-point latitude or longitude: the mapping and the index say where its
        points are. A DataArray can hold neither the table nor the mapping a
        variable refers to, so it is encoded partially (decisions D4 and A4): its
        index coordinate, and the latitude and longitude of every point.

        Parameters
        ----------
        obj : xr.Dataset or xr.DataArray
            The regridded object, its values on the points of the grid.
        point_dim : Optional[Hashable]
            The name of the point dimension of ``obj``, which a caller who named
            its ``out_dims`` has chosen over :attr:`point_dim`.
        as_dataset : bool
            Whether ``obj`` is a Dataset, and can therefore hold the tables.

        Returns
        -------
        xr.Dataset or xr.DataArray
            ``obj``, gathered onto the CF order and encoded.

        Raises
        ------
        ValueError
            If the grid has no CF encoding, or a name the encoding writes is
            already taken by the regridded data (decision A9).
        """
        import numpy as np

        encoding = self.cf_reduced_gaussian
        if encoding is None:
            raise ValueError("The grid is not a plain reduced Gaussian one, and has no CF encoding to write.")

        point_dim = self.point_dim if point_dim is None else point_dim
        clash = _cf_name_clash(obj, point_dim, as_dataset)
        if clash:
            raise ValueError(
                f"Cannot encode the reduced Gaussian grid '{encoding.grid}' in the regridded data: "
                f"the encoding writes {', '.join(clash)}. Name the points with an 'out_dims' "
                "dimension which leaves those names free, or rename the data which takes them."
            )

        if encoding.order is not None:
            obj = obj.isel({point_dim: np.asarray(encoding.order, dtype=np.int64).reshape(-1)})

        if not as_dataset:
            return obj.assign_coords(self.cf_coords(point_dim, as_dataset=False))

        names = list(obj.data_vars)
        obj = obj.assign_coords(self.cf_coords(point_dim))
        for name, var in self.cf_data_vars().items():
            obj[name] = var
        for name in names:
            obj[name].attrs["grid_mapping"] = CF_MAPPING_NAME

        return obj

    def coords(self):
        """Build the output coordinate arrays for the grid.

        Returns
        -------
        Tuple[Dict[str, int], Dict[str, np.ndarray], Dict[str, Tuple[str, ...]]]
            The output dimension sizes, the coordinate arrays (e.g.
            ``latitude``/``longitude``), and the dimensions each coordinate
            is defined on.

        Notes
        -----
        A grid the CF reduced Gaussian encoding writes is located by the index of
        its points and the global latitude lines, not by the latitude and
        longitude of every point (decision D3); :meth:`cf_coords` hands those out
        with the attributes a CF file requires of them.
        """
        import math

        field_shape = self.grid.shape

        coords = {}
        dims = {}
        coords_dim = {}

        if self.grid.is_spectral():
            if len(field_shape) == 1:
                dims["values"] = field_shape[0]
        else:
            if len(field_shape) == 1:
                point_dim = self.point_dim
                if self.cf_reduced_gaussian is not None:
                    for name, var in self.cf_coords().items():
                        coords[name] = var.data
                        coords_dim[name] = var.dims
                        for d in var.dims:
                            dims[d] = var.sizes[d]
                else:
                    dims[point_dim] = field_shape[0]
                    try:
                        lat, lon = self.grid.to_latlons()
                        if lat is not None and lon is not None:
                            coords["latitude"] = lat
                            coords["longitude"] = lon
                            coords_dim = {k: (point_dim,) for k in coords}
                    except Exception:
                        pass
            elif len(field_shape) == 2:
                lat, lon = self._distinct_latlons()
                if lat is not None and lon is not None:
                    coords["latitude"] = lat
                    coords["longitude"] = lon
                    coords_dim["latitude"] = ("latitude",)
                    coords_dim["longitude"] = ("longitude",)
                    dims["latitude"] = lat.size
                    dims["longitude"] = lon.size

                if not coords or not dims:
                    lat, lon = self.grid.to_latlons()
                    # print("to_latlons:", type(lat), type(lon))
                    if lat is not None and lon is not None:
                        lat = lat.reshape(field_shape)
                        lon = lon.reshape(field_shape)
                        coords["latitude"] = lat
                        coords["longitude"] = lon
                        coords_dim = {k: ("y", "x") for k in coords}
                        dims["y"] = field_shape[0]
                        dims["x"] = field_shape[1]
                        # print("field_shape:", field_shape, lat.shape, lon.shape)
                        assert coords["latitude"].shape == field_shape
                        assert coords["longitude"].shape == field_shape
            else:
                raise ValueError(f"Unsupported field shape {field_shape}")

        for k, v in coords.items():
            assert k in coords_dim, f"{k=}, {coords_dim=}"
            assert all(x in dims for x in coords_dim[k]), f"{k=}, {coords_dim=} {dims=}"
            assert v.size == math.prod([dims[x] for x in coords_dim[k]])

        return dims, coords, coords_dim

    @property
    def cf_target(self) -> Optional[TargetGridMapping]:
        """Optional[TargetGridMapping]: How to write the target grid as a CF grid mapping.

        The grid a regridded variable is left on is described in CF by a mapping which
        names it — the rotation of a rotated latitude/longitude grid, the projection of a
        grid in the plane of one, the scheme and refinement level of a HEALPix one — and
        by the axes which say where its points are: the rotated latitudes and longitudes
        of a rotated grid, the metres of the plane of a projected one, the index of every
        cell of a HEALPix one. The mapping of a projected grid, and the name of its
        coordinate, are read off the CRS of its projection with pyproj, so a grid on a
        projection CF knows gets the CF attributes of that projection
        (``lambert_azimuthal_equal_area``, ``oblique_mercator``, ...).

        A plain regular latitude/longitude or regular Gaussian target has no mapping, and
        neither has a grid CF cannot describe: the output of those keeps the coordinates
        it always had (decision D4). A reduced Gaussian target is written by
        :attr:`cf_reduced_gaussian`, which says more about its grid than a mapping of its
        points can; nothing here writes that grid a second way.

        The axes are read off the grid itself, in the order it scans them, so that they
        match the values the regridded variable holds whichever way the grid runs: a grid
        scanned north to south is written with its latitudes descending.

        The mapping is computed when it is first asked for, and cached: reading the CRS of
        a projection is not free, and a Dataset and every variable of it ask for the same one.
        """
        if not self._target_checked:
            self._target_checked = True
            try:
                self._target = self._build_cf_target()
            except Exception as e:
                LOG.debug("Could not write a CF grid mapping for the output grid: %s", e)
                self._target = None
        return self._target

    def _build_cf_target(self) -> Optional[TargetGridMapping]:
        """The CF mapping of the grid the builder was given, or ``None`` when it has none."""
        shape = self.shape

        if len(shape) == 2:
            lat, lon = self._distinct_latlons()
            if lat is not None and lon is not None:
                # the points sit on the true latitudes and longitudes of the grid: a
                # regular latitude/longitude or regular Gaussian one, which CF describes
                # without a mapping, and which the output already holds its axes for (D4)
                return None

            projection = self._projection_spec()
            attrs = _cf_rotation_mapping(projection)
            if attrs is not None:
                return self._cf_frame_mapping(
                    CF_ROTATED_MAPPING_NAME,
                    attrs,
                    ((CF_ROTATED_LATITUDE_NAME, "grid_latitude"), (CF_ROTATED_LONGITUDE_NAME, "grid_longitude")),
                )

            if getattr(self.grid, "type", None) == "regular_xy":
                attrs = dict(_cf_projection_mapping(getattr(self.grid, "projection", None)) or {})
                name = attrs.get("grid_mapping_name")
                if not name:
                    return None
                return self._cf_frame_mapping(
                    name,
                    attrs,
                    ((CF_PROJECTION_Y_NAME, "projection_y"), (CF_PROJECTION_X_NAME, "projection_x")),
                )

            return None

        if len(shape) == 1:
            return self._cf_healpix_mapping()

        return None

    def _projection_spec(self) -> Any:
        """The eckit spec of the projection of the grid, a dict, a name or ``None``.

        The spec the grid itself reports, which eckit has normalised: a rotation the
        grid was asked for as ``"rotation": [latitude, longitude]`` is reported as its
        ``{"type": "rotation", "south_pole": [longitude, latitude]}`` projection.
        """
        spec = getattr(self.grid, "spec", None)
        if not isinstance(spec, dict):
            return None
        return spec.get("projection")

    def _cf_frame_axes(self) -> Optional[tuple]:
        """The two 1D axes of the grid's own frame, in the order the grid scans them.

        The frame of a rotated grid is its rotated latitudes and longitudes, the frame
        of a projected one the x and y of the plane it sits in: either way the grid
        knows the axes it is scanned with, and scans its points with the outer one slow
        and the inner one fastest — the order the regridded values hold them in.

        Returns
        -------
        Optional[Tuple[Any, Any]]
            ``(outer, inner)``, the values of the axis the rows of the grid are scanned
            along and of the axis its columns are, or ``None`` when the grid gives no
            such pair of axes, or they do not number its points.
        """
        import numpy as np

        shape = self.shape
        try:
            outer = np.asarray(self.grid.y(), dtype=np.float64).reshape(-1)
            inner = np.asarray(self.grid.x(), dtype=np.float64).reshape(-1)
        except Exception:
            return None

        if outer.size != shape[0] or inner.size != shape[1]:
            return None

        return outer, inner

    def _cf_frame_mapping(self, name: str, attrs: dict, axes: tuple) -> Optional[TargetGridMapping]:
        """The mapping of a 2D grid, with the axes of the frame it is scanned in.

        Parameters
        ----------
        name : str
            The name of the mapping coordinate.
        attrs : dict
            Its CF attributes.
        axes : Tuple[Tuple[str, str], Tuple[str, str]]
            The ``(name, role)`` of the outer axis and of the inner one, named as CF
            knows them and keyed into :data:`_CF_ATTRS`.

        Returns
        -------
        Optional[TargetGridMapping]
            The mapping with its two axes, or ``None`` when the grid gives no pair of
            frame axes to write (see :meth:`_cf_frame_axes`).
        """
        values = self._cf_frame_axes()
        if values is None:
            return None

        outer, inner = values
        dims = self.geo_dims()

        return TargetGridMapping(
            name=name,
            attrs=attrs,
            axes=(
                TargetGridAxis(axes[0][0], 0, dims[0], outer, _cf_attrs(axes[0][1])),
                TargetGridAxis(axes[1][0], 1, dims[1], inner, _cf_attrs(axes[1][1])),
            ),
        )

    def _cf_healpix_mapping(self) -> Optional[TargetGridMapping]:
        """The mapping of a HEALPix target grid, with the index coordinate of its cells."""
        import numpy as np

        if getattr(self.grid, "type", "").lower() != "healpix":
            return None

        scheme = getattr(self.grid, "order", None)
        scheme = scheme.strip().lower() if isinstance(scheme, str) else None
        if scheme not in CF_HEALPIX_SCHEMES:
            return None

        total = int(self.shape[0])
        if total % 12:
            return None
        nside = round((total // 12) ** 0.5)
        if 12 * nside * nside != total:
            # the cells of the grid are not the whole sphere of a whole nside: the
            # numbering of these points is no HEALPix index of a grid CF can name
            return None
        if nside < 1 or nside & (nside - 1):
            # CF gives the resolution of a HEALPix grid as a refinement level, the
            # base-2 logarithm of its nside: a grid of no power-of-two nside has none
            return None

        attrs = {
            "grid_mapping_name": CF_HEALPIX_MAPPING_NAME,
            "indexing_scheme": scheme,
            "refinement_level": int(nside.bit_length() - 1),
        }
        index = np.arange(total, dtype=np.int32 if total < np.iinfo(np.int32).max else np.int64)

        return TargetGridMapping(
            name=CF_HEALPIX_MAPPING_NAME,
            attrs=attrs,
            axes=(
                TargetGridAxis(
                    CF_HEALPIX_INDEX_NAME,
                    0,
                    self.point_dim,
                    index,
                    _cf_attrs("healpix_index"),
                ),
            ),
        )

    def cf_target_mapping(self, dims=None) -> Optional[TargetGridMapping]:
        """The CF grid mapping of the target grid, with its axes on the given dimensions.

        Parameters
        ----------
        dims : Optional[Sequence[Hashable]]
            The geography dimensions the mapping is written onto, outermost first: the
            ``y`` and ``x`` of a 2D grid, or the single point dimension of a 1D one. The
            dimensions :meth:`geo_dims` names, by default; a caller who chose the
            ``out_dims`` of its result names those.

        Returns
        -------
        Optional[TargetGridMapping]
            The mapping of the grid, or ``None`` when CF does not describe it (decision
            D4): a plain regular latitude/longitude or regular Gaussian target, a
            reduced Gaussian one (which :attr:`cf_reduced_gaussian` writes its own way),
            an unstructured or ORCA one, or a HEALPix one of no power-of-two nside.

        Notes
        -----
        The mapping is a scalar coordinate named after its ``grid_mapping_name``, which
        a variable refers to by the CF ``grid_mapping`` attribute, and the axes are the
        coordinates which say where the points of the grid are, in the order the grid
        scans them. :meth:`add_cf_target_mapping` writes both into an object.
        """
        mapping = self.cf_target
        if mapping is None:
            return None
        if dims is None:
            return mapping

        dims = tuple(dims)
        needed = 1 + max(axis.index for axis in mapping.axes)
        if len(dims) < needed:
            raise ValueError(
                f"The CF grid mapping '{mapping.name}' of the grid '{self.grid.spec}' is written on "
                f"{needed} geography dimensions, {len(dims)} were given: {list(dims)}."
            )

        return TargetGridMapping(name=mapping.name, attrs=dict(mapping.attrs), axes=_cf_target_axes_on(mapping, dims))

    def add_cf_target_mapping(self, obj, dims=None, variables=None):
        """Write the CF grid mapping of the target grid into a regridded object.

        The mapping goes in as a scalar coordinate, the axes as one coordinate per
        dimension of the grid, and every regridded variable is left referring to the
        mapping by its CF ``grid_mapping`` attribute, which is how the reader of
        :func:`~earthkit.geo.grids.xarray.loader.variables` finds the mapping of a
        variable and, through it, the grid its values sit on.

        Parameters
        ----------
        obj : xr.Dataset or xr.DataArray
            The regridded object, its values on the points of the grid.
        dims : Optional[Sequence[Hashable]]
            The geography dimensions of ``obj``, outermost first: the names a caller
            which chose its ``out_dims`` gave them. Those of :meth:`geo_dims`, by default.
        variables : Optional[Sequence[Hashable]]
            The names of the regridded variables of a Dataset which sit on the grid,
            which are the ones the mapping refers to. Every data variable of ``obj``,
            by default; ignored for a DataArray, which refers to it itself.

        Returns
        -------
        xr.Dataset or xr.DataArray
            ``obj``, with the mapping and its axes written into it. Returned as it is
            when the grid has no CF mapping: nothing is written, and nothing is renamed.

        Raises
        ------
        ValueError
            If a name the mapping or one of its axes needs is taken by the object
            already, or one of the dimensions the axes are written onto is not a
            dimension of the object with the size the axis holds.

        Notes
        -----
        The axes of the frame of a 2D grid are written as the dimension coordinates
        of that frame, under the names CF gives them — ``rlat`` and ``rlon``, ``x``
        and ``y`` — so where an axis names its dimension otherwise the dimension is
        renamed to it. That is the layout CF files hold rotated grids with, and the
        one :func:`~earthkit.geo.grids.xarray.variables` reads them back by: the
        frame of a grid is carried by the dimension coordinates of its field.
        """
        import xarray as xr

        mapping = self.cf_target_mapping(dims)
        if mapping is None:
            return obj

        clash = cf_target_clash(obj, mapping)
        if clash:
            raise ValueError(
                f"Cannot write the CF grid mapping '{mapping.name}' of the grid '{self.grid.spec}' "
                f"into the regridded data: the mapping writes {', '.join(clash)}."
            )

        for axis in mapping.axes:
            size = obj.sizes.get(axis.dim)
            if size is None or size != len(axis.values):
                raise ValueError(
                    f"Cannot write the '{axis.name}' axis of the CF grid mapping '{mapping.name}' of "
                    f"the grid '{self.grid.spec}' into the regridded data: the axis holds "
                    f"{len(axis.values)} points, the dimension '{axis.dim}' of the data has {size}."
                )

        if isinstance(obj, xr.Dataset):
            names = [str(name) for name in obj.data_vars] if variables is None else [str(name) for name in variables]
            missing = [name for name in names if name not in obj.data_vars]
            if missing:
                raise ValueError(
                    f"Cannot refer the CF grid mapping '{mapping.name}' to the variables {missing} of "
                    f"the regridded data: it holds no such data variables."
                )

        obj = obj.assign_coords(mapping.coords(dims))

        if len(mapping.axes) == 2:
            # the frame axes name the dimensions they run along: rlat/rlon, x/y
            swapped = {axis.dim: axis.name for axis in mapping.axes if axis.dim != axis.name}
            if swapped:
                obj = obj.swap_dims(swapped)

        if isinstance(obj, xr.Dataset):
            for name in names:
                obj[name].attrs["grid_mapping"] = mapping.name
        else:
            obj.attrs["grid_mapping"] = mapping.name

        return obj


def _cf_rotation_mapping(projection: Any) -> Optional[dict]:
    """The CF attributes of a rotated latitude/longitude grid, from its eckit projection.

    Parameters
    ----------
    projection : Any
        The ``projection`` entry of the spec of the grid: eckit states a rotation as
        ``{"type": "rotation", "south_pole": [longitude, latitude]}``, the pair CF's
        north pole seen from the other side of the globe.

    Returns
    -------
    Optional[dict]
        The attributes of a ``rotated_latitude_longitude`` mapping, or ``None`` when
        ``projection`` describes no rotation CF can name.

    Notes
    -----
    This is the inverse of :func:`~.grid_spec.rotation_projection`, which reads the
    north pole CF names off the south pole eckit holds: the pole of the mapping is the
    antipode of the pole of the grid, its longitude stated in the degrees CF keeps to
    the range ``[-180, 180)``. A rotation eckit describes with more than its south pole
    turns the grid about an axis CF's two attributes cannot say, and is left unwritten.
    """
    if not isinstance(projection, dict) or projection.get("type") != "rotation":
        return None

    if set(projection) - {"type", "south_pole"}:
        return None

    pole = projection.get("south_pole")
    try:
        south_longitude, south_latitude = (float(value) for value in pole)
    except (TypeError, ValueError):
        return None

    return {
        "grid_mapping_name": CF_ROTATED_MAPPING_NAME,
        "grid_north_pole_latitude": -south_latitude,
        "grid_north_pole_longitude": _centred_longitude(south_longitude + 180.0),
    }


def _cf_projection_mapping(projection: Any) -> Optional[dict]:
    """The CF grid mapping attributes of a projection, read off its CRS with pyproj.

    Parameters
    ----------
    projection : Any
        The ``projection`` of the grid: an eckit ``Projection``, which knows its own
        definition — an EPSG code for a named projection such as ``swisslv95``, a PROJ
        string for one given as a PROJ source — or that definition itself.

    Returns
    -------
    Optional[dict]
        The CF attributes of the CRS (see :meth:`pyproj.CRS.to_cf`), which name the
        projection with its ``grid_mapping_name`` and carry its parameters and its
        ``crs_wkt``; ``None`` when there is no CRS to ask, or it is no projection.

    Notes
    -----
    pyproj warns about what a CRS cannot say in CF at all — the angle of the rectified
    grid of a Swiss projection, mainly (the note on ``_SWISS_GRID_MAPPINGS`` in
    :mod:`~.grid_spec`); the reader of a Swiss mapping is told to look at its
    ``crs_wkt``, which says everything, so the warning is of no use here and is silenced.
    """
    import warnings

    crs = _target_crs(projection)
    if crs is None:
        return None

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            attrs = dict(crs.to_cf())
        except Exception:
            return None

    name = attrs.get("grid_mapping_name")
    if not isinstance(name, str) or not name.strip():
        return None

    return attrs


def _target_crs(projection: Any) -> Any:
    """The :class:`pyproj.CRS` of a projection, or ``None`` when pyproj reads no projected CRS from it."""
    from pyproj import CRS

    sources = []

    proj_str = getattr(projection, "proj_str", None)
    if isinstance(proj_str, str):
        sources.append(proj_str)

    spec = getattr(projection, "spec", projection)
    if isinstance(spec, dict):
        # eckit 2.5.1 spells a projection's definition "target"; "source" is
        # the older key, kept so specs in that form still read
        entries = []
        for key in ("target", "source", "projection"):
            entry = spec.get(key)
            if isinstance(entry, dict):
                entries += [entry.get("target"), entry.get("source")]
            else:
                entries.append(entry)
        for entry in entries:
            if isinstance(entry, (str, dict)) and entry not in sources:
                sources.append(entry)
    elif isinstance(spec, str):
        sources.append(spec)

    for source in sources:
        try:
            crs = CRS(source)
        except Exception:
            continue
        if crs.is_projected:
            return crs

    return None


def _cf_target_axes_on(mapping: TargetGridMapping, dims) -> tuple:
    """The axes of a mapping, named for the dimensions ``dims`` gives them."""
    dims = tuple(dims)
    return tuple(
        TargetGridAxis(axis.name, axis.index, dims[axis.index], axis.values, dict(axis.attrs)) for axis in mapping.axes
    )


def cf_target_clash(obj, mapping: TargetGridMapping) -> list:
    """The names a target grid mapping needs which a regridded object has taken already.

    Parameters
    ----------
    obj : xr.Dataset or xr.DataArray
        The regridded data the mapping is about to be written into.
    mapping : TargetGridMapping
        The mapping of the grid the data sits on.

    Returns
    -------
    List[str]
        One phrase per name in the way, empty when the mapping fits. A dimension the
        axis of the mapping is written onto is not in the way of that axis — an axis
        named like its own dimension is exactly the dimension coordinate it should be,
        and the object has no such coordinate yet — but a dimension of that name which
        the axis is *not* written onto is, because xarray will not hold a coordinate of
        that name on another dimension.

    Notes
    -----
    Writing a mapping over data which holds one of those names would silently drop the
    regridded variable, or describe the grid with the attributes of something else; the
    clash is refused instead, as the reduced Gaussian encoding refuses its own (decision
    A9, :func:`_cf_name_clash`).
    """
    import xarray as xr

    if isinstance(obj, xr.Dataset):
        taken = set(obj.variables)
        named = set(obj.dims)
    else:
        taken = set(obj.coords)
        named = set(obj.dims)
        if obj.name is not None:
            taken.add(obj.name)

    clash = []
    if mapping.name in taken or mapping.name in named:
        clash.append(f"a variable, coordinate or dimension named '{mapping.name}' taking the name of the mapping")

    for axis in mapping.axes:
        if axis.name in taken:
            clash.append(f"a variable or coordinate named '{axis.name}' taking the name of its axis")
        elif axis.name in named and axis.dim != axis.name:
            clash.append(f"a dimension named '{axis.name}' which its axis is not written onto")

    return clash


def _cf_name_clash(obj, point_dim, as_dataset=True) -> list:
    """The names of the CF reduced Gaussian encoding a regridded object has taken already.

    Parameters
    ----------
    obj : xr.Dataset or xr.DataArray
        The regridded data the encoding is about to be written into.
    point_dim : Hashable
        The dimension the points are numbered by, which takes a coordinate of its
        own name.
    as_dataset : bool
        Whether ``obj`` is a Dataset, which writes the tables next to the points.

    Returns
    -------
    List[str]
        One phrase per name in the way, empty when the encoding fits. The
        dimension of the points is not in the way of its own coordinate, so a
        variable which merely sits on it is no clash; a variable or coordinate
        NAMED like it is, because xarray has made the dimension coordinate of
        that name out of it, or will refuse the result.

    Notes
    -----
    Writing a table over data which holds one of those names would silently drop
    the regridded variable, or place the grid's latitude lines on the points of
    the grid: the clash is refused instead (decision A9). A regridded variable
    named like the point dimension has already been turned into its dimension
    coordinate when the result was assembled, and the index coordinate the
    encoding writes would overwrite it.
    """
    if not as_dataset:
        # a DataArray writes no tables, but the index coordinate of its point
        # dimension goes into it all the same, over any name it finds there
        if obj.name == point_dim or point_dim in obj.coords:
            return [f"a variable or coordinate named '{point_dim}' taking the name of its point dimension"]
        return []

    taken = (set(obj.variables) | set(obj.dims)) - {point_dim}

    clash = [f"a variable, coordinate or dimension named '{name}'" for name in CF_TABLE_NAMES if name in taken]
    if point_dim in obj.variables:
        clash.append(f"a variable or coordinate named '{point_dim}' taking the name of its point dimension")
    if point_dim in CF_TABLE_NAMES:
        clash.append(f"the name of a table as the name of its point dimension ('{point_dim}')")

    return clash
