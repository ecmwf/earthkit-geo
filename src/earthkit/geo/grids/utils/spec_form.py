# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""The form of a gridspec which ``eckit.geo.Grid`` always parses.

A dict spec goes over to eckit as its own JSON string: the one conversion,
shared by every module handing a spec to ``Grid`` (see
:func:`eckit_spec_form` for why).
"""

from __future__ import annotations

import json
from typing import Any


def eckit_spec_form(spec: Any) -> Any:
    """A dict grid spec as its own JSON string, the form eckit always parses.

    Parameters
    ----------
    spec : Any
        The spec to hand to ``eckit.geo.Grid``.

    Returns
    -------
    Any
        ``json.dumps(spec, default=float)`` for a dict, ``spec`` for anything
        else.

    Notes
    -----
    eckit 2.5.1 parses a dict spec and the JSON string of that same dict
    differently: its dict reader feeds a string value which starts with ``+``
    (a PROJ definition, as the ``target`` of a ``{"type": "proj"}`` projection
    commonly is) to the spec stream parser and refuses it, while the JSON
    string, with the value quoted like every other value, builds. The
    serialisation spells the same spec either way. ``default=float`` keeps
    numpy scalars — a float32 axis step, say — serialisable, which plain
    :func:`json.dumps` would refuse.
    """
    if isinstance(spec, dict):
        return json.dumps(spec, default=float)
    return spec


def eckit_grid_from_spec(spec: Any) -> Any:
    """The ``eckit.geo.Grid`` of a gridspec, dicts handed over as their own JSON.

    Parameters
    ----------
    spec : Any
        The candidate gridspec: a dict, a JSON string or an eckit grid.

    Returns
    -------
    eckit.geo.Grid
        The grid eckit builds from :func:`eckit_spec_form` ``spec``.
    """
    from eckit.geo import Grid

    return Grid(eckit_spec_form(spec))
