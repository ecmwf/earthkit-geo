# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Make the grid box figure used by ``docs/concepts/grid_box_areas.rst``.

The figure shows one grid box (the part of a sphere between the meridians
``west``/``east`` and the parallels ``south``/``north``) on an orthographic view
of the Earth, with the graticule, the angle ``dlon`` at the equator and the
radius ``R`` labelled. It is written to ``docs/_static/grid-box.svg``:

    source ~/venv/dev/bin/activate
    python tools/docs/make_grid_box_svg.py

Only the standard library is used. All geometry is computed here: every line is
a meridian or parallel arc sampled point by point and projected with the
orthographic projection centred on ``(VIEW_LON, VIEW_LAT)``, and the parts on
the far side of the sphere are left out. The highlighted box is a closed path
through its four edges, each sampled every ``BOX_STEP`` degrees.

The SVG has a transparent background and mid-tone colours, so that it reads on
both the light and the dark page of the docs. The view and box parameters at
the top of the file are chosen so that the whole box is on the visible
hemisphere (the script asserts that); moving it towards the limb needs new
label placements.
"""

import math
from pathlib import Path

# Geometry: degrees. The box is near the centre of the visible hemisphere.
VIEW_LON = 42.0  # longitude of the viewer
VIEW_LAT = 15.0  # latitude of the viewer, slightly above the equator
WEST = 10.0  # west edge of the box
EAST = 74.0  # east edge
SOUTH = 18.0  # south edge
NORTH = 58.0  # north edge
DLON_LAT = -6.0  # the arc marking dlon is drawn just south of the equator
MERIDIANS = tuple(range(0, 360, 30))  # light graticule
PARALLELS = (-60.0, -30.0, 30.0, 60.0)  # the equator is drawn separately

# Canvas (SVG units; the image is shown about 450 px wide in the docs).
WIDTH = 560.0
HEIGHT = 470.0
CX = 280.0  # centre of the sphere = centre of the view
CY = 225.0
RAD = 185.0  # radius of the sphere in canvas units

# Colours: mid-tones, readable on white and on the dark page (#1a1c1e).
INK = "#5e7186"  # lines and text referring to the geometry
FAINT = "#96a4b5"  # graticule
ACCENT = "#e1891f"  # the grid box
ACCENT_FILL = "#f2a03d"
ACCENT_TEXT = "#b06f1a"

GRID_STEP = 1.0  # sampling of the graticule arcs, degrees
BOX_STEP = 0.5  # sampling of the box edges, degrees


def project(lat, lon):
    """Orthographic projection, viewer at ``(VIEW_LON, VIEW_LAT)``.

    Returns the canvas point and the cosine of the angular distance from the
    viewer; the point is on the visible hemisphere when that cosine is > 0.
    """
    d = math.radians(lon - VIEW_LON)
    p = math.radians(lat)
    v = math.radians(VIEW_LAT)
    x = math.cos(p) * math.sin(d)
    y = math.sin(p) * math.cos(v) - math.cos(p) * math.sin(v) * math.cos(d)
    cos_c = math.sin(p) * math.sin(v) + math.cos(p) * math.cos(v) * math.cos(d)
    return CX + RAD * x, CY - RAD * y, cos_c


def degrees(t0, t1, step):
    """The values t0, t0 + step, ... , t1 (both ends included)."""
    n = round(abs(t1 - t0) / step)
    return [t0 + (t1 - t0) * i / n for i in range(n + 1)]


def arc(lat_lon):
    """The visible part(s) of an arc given as a list of (lat, lon) points.

    Returns a list of point lists; one per stretch of the arc on the near side
    of the sphere.
    """
    arcs, run = [], []
    for lat, lon in lat_lon:
        x, y, cos_c = project(lat, lon)
        if cos_c > 0:
            run.append((x, y))
        elif run:
            arcs.append(run)
            run = []
    if run:
        arcs.append(run)
    return [points for points in arcs if len(points) > 1]


def points_of(points):
    """The ``points`` attribute of a polyline."""
    return " ".join(f"{x:.2f},{y:.2f}" for x, y in points)


def meridian(lon):
    """The visible arc(s) of the meridian ``lon``, sampled every GRID_STEP."""
    return arc([(lat, lon) for lat in degrees(-90.0, 90.0, GRID_STEP)])


def parallel(lat):
    """The visible arc(s) of the parallel ``lat``, sampled every GRID_STEP."""
    return arc([(lat, lon) for lon in degrees(-180.0, 180.0, GRID_STEP)])


def polyline(points, stroke, width):
    return f'<polyline points="{points_of(points)}" fill="none" stroke="{stroke}" stroke-width="{width}"/>'


def box_path():
    """The closed outline of the grid box, its four edges sampled finely."""
    pts = []
    pts += [(SOUTH, lon) for lon in degrees(WEST, EAST, BOX_STEP)]
    pts += [(lat, EAST) for lat in degrees(SOUTH, NORTH, BOX_STEP)]
    pts += [(NORTH, lon) for lon in degrees(EAST, WEST, BOX_STEP)]
    pts += [(lat, WEST) for lat in degrees(NORTH, SOUTH, BOX_STEP)]
    assert all(cos_c > 0 for *_, cos_c in (project(*ll) for ll in pts)), "the box must be on the visible hemisphere"
    return "M " + " L ".join(f"{x:.2f},{y:.2f}" for x, y, _ in (project(lat, lon) for lat, lon in pts)) + " Z"


def text(x, y, body, fill, size=16, anchor="middle", weight="normal"):
    return (
        f'<text x="{x:.2f}" y="{y:.2f}" font-family="sans-serif" font-size="{size}"'
        f' font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">{body}</text>'
    )


def label_point(lat, lon):
    """The canvas point of (lat, lon), for placing a label."""
    x, y, cos_c = project(lat, lon)
    assert cos_c > 0, "labels must be placed on the visible hemisphere"
    return x, y


def shift(point, dx, dy):
    """A label point moved by (dx, dy) canvas units."""
    return point[0] + dx, point[1] + dy


def make_svg():
    """The whole figure, as an SVG string."""
    out = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        "<!-- Generated by tools/docs/make_grid_box_svg.py, do not edit by hand. -->",
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH:.0f} {HEIGHT:.0f}"'
        f' width="{WIDTH * 0.8:.0f}" height="{HEIGHT * 0.8:.0f}">',
    ]
    add = out.append

    # The sphere and its graticule, hidden parts left out.
    add(f'<circle cx="{CX}" cy="{CY}" r="{RAD}" fill="none" stroke="{INK}" stroke-width="2"/>')
    for lon in MERIDIANS:
        for points in meridian(lon):
            add(polyline(points, FAINT, 1))
    for lat in PARALLELS:
        for points in parallel(lat):
            add(polyline(points, FAINT, 1))
    for points in parallel(0.0):
        add(polyline(points, INK, 1.4))  # the equator
    for lon in (WEST, EAST):
        for points in meridian(lon):
            add(polyline(points, INK, 1.4))  # the meridians of the box edges

    # The dlon arc, just south of the equator, between the two meridians.
    for points in arc([(DLON_LAT, lon) for lon in degrees(WEST, EAST, GRID_STEP)]):
        add(polyline(points, ACCENT, 2.2))

    # The highlighted box.
    add(
        f'<path d="{box_path()}" fill="{ACCENT_FILL}" fill-opacity="0.32"'
        f' stroke="{ACCENT}" stroke-width="2.6" stroke-linejoin="round"/>'
    )

    # The radius: from the centre of the sphere to its surface, down-left.
    ex, ey = CX - RAD * 0.7071, CY + RAD * 0.7071
    add(f'<line x1="{CX}" y1="{CY}" x2="{ex:.2f}" y2="{ey:.2f}" stroke="{INK}" stroke-width="2"/>')
    add(f'<circle cx="{CX}" cy="{CY}" r="3.5" fill="{INK}"/>')

    # Labels. north and south sit inside the box, against their edges; west
    # and east sit against their meridians; dlon is under its arc.
    x, y = label_point((SOUTH + NORTH) / 2, VIEW_LON)
    add(text(x, y, "grid box", ACCENT_TEXT, 17, weight="bold"))
    add(text(*shift(label_point(SOUTH, VIEW_LON), 0, -15), "south", ACCENT_TEXT))
    add(text(*shift(label_point(NORTH, VIEW_LON), 0, 17), "north", ACCENT_TEXT))
    add(text(*shift(label_point((SOUTH + NORTH) / 2, WEST), -8, 6), "west", INK, anchor="end"))
    add(text(*shift(label_point((SOUTH + NORTH) / 2, EAST), 8, 6), "east", INK, anchor="start"))
    add(text(*shift(label_point(DLON_LAT, VIEW_LON), 0, 20), "dlon", ACCENT))
    add(text(CX - RAD * 0.79, CY + RAD * 0.885, "R", INK, 17))
    add(text(CX, HEIGHT - 12, "area = R\u00b2 \u00d7 dlon \u00d7 (sin(north) \u2212 sin(south))", INK, 15))

    add("</svg>")
    return "\n".join(out) + "\n"


def main():
    target = Path(__file__).resolve().parents[2] / "docs" / "_static" / "grid-box.svg"
    target.write_text(make_svg(), encoding="utf-8")
    print(f"wrote {target}")


if __name__ == "__main__":
    main()
