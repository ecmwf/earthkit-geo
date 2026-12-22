# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Make the grid box figures of ``docs/concepts/grid_box_areas.rst``, one per grid type.

Each figure has two panels drawn on longitude/latitude axes: the left one shows
what a sub-area does to the boxes -- for HEALPix, which is global only, the
whole grid --, the right one what a pole does. The figures are written to
``docs/_static/``:

    source ~/venv/dev/bin/activate
    python tools/docs/make_grid_box_illustrations.py

matplotlib is used because the SVGs are committed and the docs build does not
run this script, so building the docs needs no extra dependency.

The boxes are never typed in: they are computed from the points of the grid
(``eckit.geo.Grid``) with the page's rules for its grid type -- an edge halfway
to the neighbouring point, stopped at the poles and, for a regular lat/lon
sub-area only, cut at its edges; for a Gaussian grid latitude edges from the
quadrature weights; for HEALPix edges halfway between the ring latitudes --
and the script asserts that the area of every drawn box,
``R**2 * dlon * (sin(north) - sin(south))``, equals what
:func:`earthkit.geo.grids.grid_box_areas` gives for the same point. When a rule
does not reproduce MIR, the script stops rather than draw the difference away.

The SVGs have a transparent background and mid-tone colours, so that they read
on both the light and the dark page of the docs, and they are reproducible:
fixed ids (``svg.hashsalt``) and no date (``metadata={"Date": None}``).
"""

import math
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from eckit.geo import Grid
from matplotlib.colors import to_rgba

from earthkit.geo.grids import grid_box_areas

# Style: the mid-tones of tools/docs/make_grid_box_svg.py, readable on white and
# on the dark page (#1a1c1e).
INK = "#5e7186"  # lines and text referring to the geometry
FAINT = "#96a4b5"  # secondary lines (the area, the whole-box ghosts) and notes
ACCENT = "#e1891f"  # the cut boxes
ACCENT_FILL = "#f2a03d"
ACCENT_TEXT = "#b06f1a"  # accent colour, dark enough for text on both pages

BOX_LINE_WIDTH = 1.1
CUT_LINE_WIDTH = 1.5
POINT_SIZE = 3.4
BOX_FILL = to_rgba(INK, 0.1)
CUT_FILL = to_rgba(ACCENT_FILL, 0.32)
GHOST_STYLE = dict(fill=False, edgecolor=FAINT, linestyle=(0, (3, 2.2)), linewidth=0.8, zorder=1)

# A lighter box style for the panels that draw hundreds of boxes (HEALPix).
BOX_LINE_WIDTH_LIGHT = 0.7
BOX_FILL_LIGHT = to_rgba(INK, 0.05)
POINT_SIZE_LIGHT = 2.2

# Canvas: two panels side by side of about 300 units each, drawn at 4.5 units
# per degree so that both panels share one scale. The HEALPix figure draws whole
# longitude circles and needs a wide canvas; at one figure inch per 45 degrees of
# longitude it keeps the same physical box size as UNIT = 4.5 on the others, and
# the 8 inch width is still rendered whole by macOS' SVG thumbnailer.
UNIT = 4.5
FIGURE = (6.6, 3.0)  # inches, at dpi 100: a 660 x 300 unit viewBox
H_UNIT = 0.8
H_FIGURE = (8.0, 3.0)  # a 800 x 300 unit viewBox

# The MIR Earth radius; a box measures R**2 * dlon * (sin(north) - sin(south))
# (docs/concepts/grid_box_areas.rst, "What is a grid box").
R = 6371229.0

# The specs of the regular lat/lon figure, and the latitudes of the rows the
# pole panel shows of the global grid (north to south, as grid_box_areas does).
SUB_SPEC = {"grid": [10, 10], "area": [60, 0, 30, 40]}
GLOBAL_SPEC = {"grid": [10, 10]}
POLE_ROWS = (90.0, 80.0)

# The specs of the Gaussian figure: a sub-area of F16 (32 Gaussian rows, 64
# columns of 5.625 degrees) and the global grid its pole panel shows. The pole
# panel is drawn at a larger scale so that the gap between a point and the
# centre of its box, under a degree on F16, is visible.
G_SUB_SPEC = {"grid": "F16", "area": [60, 0, 30, 40]}
G_GLOBAL_SPEC = {"grid": "F16"}
G_POLE_ROWS = 3
G_POLE_UNIT = 6.0

# The spec of the HEALPix figure: the whole H4 grid, 192 points in 15 rings.
# HEALPix grids are global only.
H_SPEC = {"grid": "H4"}
H_CAP_RINGS = 4

# The HEALPix pole panel shows only lon 0 to 180, at a larger scale than the
# globe panel (which spans the whole canvas), so that its four edge labels are
# clear of one another by more than a line height.
H_POLE_UNIT = 2.0


def box_area(west, south, east, north):
    """The area in m2 of the lat/lon rectangle between its four edges (degrees)."""
    return R**2 * math.radians(east - west) * (math.sin(math.radians(north)) - math.sin(math.radians(south)))


def ll_box(lat, lon, dlat, dlon, area=None):
    """The grid box of a point of a regular lat/lon grid: ``(west, south, east, north)``.

    The edges are half a grid step from the point, stopped at the poles and, for
    a sub-area ``[north, west, south, east]``, cut at the edges of the area.
    """
    west, east = lon - dlon / 2, lon + dlon / 2
    north, south = min(lat + dlat / 2, 90.0), max(lat - dlat / 2, -90.0)
    if area is not None:
        north = min(north, area[0])
        south = max(south, area[2])
        west = max(west, area[1])
        east = min(east, area[3])
    return west, south, east, north


def grid_points(spec):
    """The points of a spec as ``(lats, lons)`` arrays shaped as the grid, north to south."""
    grid = Grid(spec)
    lats, lons = (np.asarray(values, dtype=np.float64).reshape(grid.shape) for values in grid.to_latlons())
    return lats, lons


def check_boxes(lats, lons, areas, dlat, dlon, area=None):
    """Assert that the box of every point of ``(lats, lons)`` has the area MIR gives it.

    ``areas`` is ``grid_box_areas`` of the same spec: its entry ``[i, j]`` is the
    box of the point ``[i, j]``, the grids being ordered alike (north to south,
    west to east, which is checked here once). Returns the largest relative
    difference found.
    """
    if lats.shape[0] > 1:
        assert np.all(np.diff(lats[:, 0]) < 0), "the rows of to_latlons must go north to south"
    if lats.shape[1] > 1:
        assert np.all(np.diff(lons[0, :]) > 0), "the columns of to_latlons must go west to east"
    worst = 0.0
    for i, j in np.ndindex(lats.shape):
        west, south, east, north = ll_box(lats[i, j], lons[i, j], dlat, dlon, area)
        drawn = box_area(west, south, east, north)
        difference = abs(drawn - areas[i, j]) / areas[i, j]
        worst = max(worst, difference)
        assert difference < 1e-9, f"box of ({lats[i, j]}, {lons[i, j]}): {drawn} vs {areas[i, j]}"
    return worst


def gauss_edges(n_rows):
    """The Gaussian rows of a global grid of ``n_rows`` rows: ``(lats, north, south)``.

    The row latitudes are the Gauss-Legendre nodes ``sin(lat)`` of degree
    ``n_rows``, north to south. The latitude edges come from the quadrature
    weights, normalised to sum to 1: the edge south of a row is
    ``asin(1 - 2 * s)``, with ``s`` the sum of the weights of that row and of
    all rows north of it (docs/concepts/grid_box_areas.rst, "Gaussian (regular
    and reduced)"). The edge north of a row is the edge south of the row above,
    and the first edge is the pole.
    """
    nodes, weights = np.polynomial.legendre.leggauss(n_rows)
    order = np.argsort(nodes)[::-1]  # north to south
    lats = np.degrees(np.arcsin(np.clip(nodes[order], -1.0, 1.0)))
    s = np.clip(1.0 - 2.0 * np.cumsum(weights[order] / 2.0), -1.0, 1.0)
    south = np.degrees(np.arcsin(s))
    north = np.concatenate(([90.0], south[:-1]))
    return lats, north, south


def gauss_box(row, lon, dlon, north, south):
    """The grid box ``(west, south, east, north)`` of a Gaussian-grid point."""
    return (float(lon) - dlon / 2, float(south[row]), float(lon) + dlon / 2, float(north[row]))


def healpix_rings(lats, lons):
    """Group ring-ordered HEALPix points into ``[(lat, lons), ...]``, north to south.

    Asserts the pairing of ``to_latlons`` with the flattened ``grid_box_areas``
    result: the points come ring by ring from the north, west to east inside a
    ring, so the ``k``-th point is the ``k``-th entry of that result.
    """
    assert len(lats.shape) == 1 and np.all(np.diff(lats) <= 0.0), "HEALPix rings must go north to south"
    starts = [0] + [i for i in range(1, len(lats)) if lats[i] < lats[i - 1]]
    rings = [(float(lats[i]), lons[i:j]) for i, j in zip(starts, starts[1:] + [len(lats)])]
    for _, ring_lons in rings:
        assert np.all(np.diff(ring_lons) > 0), "the points of a ring must go west to east"
    return rings


def healpix_edges(rings):
    """The ``(north, south)`` edge latitudes of each ring.

    An edge is halfway between the latitudes of two neighbouring rings; the
    first ring's boxes reach the north pole and the last one the south pole
    (docs/concepts/grid_box_areas.rst, "HEALPix").
    """
    lat = np.array([ring[0] for ring in rings])
    middle = (lat[:-1] + lat[1:]) / 2
    return np.concatenate(([90.0], middle)), np.concatenate((middle, [-90.0]))


def healpix_boxes(rings, north, south):
    """The grid box ``(west, south, east, north)`` of every HEALPix point.

    Each ring is divided into boxes of equal width, 360 over its number of
    points, and the point sits at the centre of its box in longitude. Flat list
    in ring order, as ``to_latlons`` returns it.
    """
    boxes = []
    for k, (_, ring_lons) in enumerate(rings):
        dlon = 360.0 / len(ring_lons)
        for lon in ring_lons:
            boxes.append((float(lon) - dlon / 2, float(south[k]), float(lon) + dlon / 2, float(north[k])))
    return boxes


def check_areas(boxes, expected):
    """Assert that every drawn box has the area MIR gives at its point.

    ``boxes`` and ``expected`` are paired by position, in the order of the
    grid's points. Returns the largest relative difference found.
    """
    expected = np.asarray(expected, dtype=np.float64).ravel()
    assert len(boxes) == len(expected), "boxes and areas are not the same number"
    worst = 0.0
    for box, want in zip(boxes, expected):
        drawn = box_area(*box)
        difference = abs(drawn - want) / want
        worst = max(worst, difference)
        assert difference < 1e-9, f"box {box}: {drawn} vs {want}"
    return worst


def setup_style():
    """Shared matplotlib settings: plain sans-serif, text kept as text, reproducible ids."""
    matplotlib.use("Agg")  # the figures are only saved, never shown
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "svg.fonttype": "none",
        "svg.hashsalt": "grid-box-illustrations",
    })


def new_figure(size=FIGURE):
    """A figure sized in units of UNIT per degree, background left transparent."""
    return plt.figure(figsize=size, dpi=100)


def add_panel(fig, rect, xlim, ylim, anchor="bottom", size=FIGURE, unit=UNIT):
    """A lon/lat axes drawn at ``unit`` units per degree, inside ``rect`` (figure units).

    The axes take the size its data limits need at that scale; ``anchor`` says
    whether it sits at the bottom or at the top of ``rect``.
    """
    x, y, w, h = rect
    width = (xlim[1] - xlim[0]) * unit / (size[0] * 100)
    height = (ylim[1] - ylim[0]) * unit / (size[1] * 100)
    assert width <= w + 1e-9 and height <= h + 1e-9, "a panel does not fit the rectangle given to it"
    if anchor == "top":
        y += h - height
    ax = fig.add_axes([x, y, width, height])
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=2.6, width=0.8, pad=2, colors=INK, labelsize=7.5, labelcolor=FAINT)
    return ax


def draw_box(ax, box, cut, light=False):
    """One grid box as a rectangle: plain, light (for panels with many boxes),
    or in the accent colour when cut or reaching a pole.
    """
    west, south, east, north = box
    if cut:
        facecolor, edgecolor, linewidth, zorder = CUT_FILL, ACCENT, CUT_LINE_WIDTH, 3
    elif light:
        facecolor, edgecolor, linewidth, zorder = BOX_FILL_LIGHT, INK, BOX_LINE_WIDTH_LIGHT, 2
    else:
        facecolor, edgecolor, linewidth, zorder = BOX_FILL, INK, BOX_LINE_WIDTH, 2
    ax.add_patch(
        plt.Rectangle(
            (west, south),
            east - west,
            north - south,
            facecolor=facecolor,
            edgecolor=edgecolor,
            linewidth=linewidth,
            joinstyle="round",
            zorder=zorder,
        )
    )


def draw_point(ax, lon, lat, size=POINT_SIZE):
    """One grid point as a dot, on top of the boxes."""
    ax.plot(
        [lon],
        [lat],
        marker="o",
        markersize=size,
        linestyle="none",
        markerfacecolor=INK,
        markeredgecolor=INK,
        zorder=5,
    )


def draw_centre(ax, lon, lat, centre):
    """The open marker at the centre of a box, joined to its point by a thin line."""
    ax.plot(
        [lon],
        [centre],
        marker="o",
        markersize=3.2,
        linestyle="none",
        markerfacecolor="none",
        markeredgecolor=FAINT,
        markeredgewidth=0.8,
        zorder=4,
    )
    ax.plot([lon, lon], [lat, centre], linestyle="solid", linewidth=0.8, color=FAINT, zorder=4)


def draw_edge_labels(ax, left, right, edges):
    """A dashed line and a right-hand label for each ``(lat, text, colour)`` edge."""
    for lat, text, colour in edges:
        ax.plot([left, right], [lat, lat], linestyle=(0, (4, 2.4)), linewidth=0.9, color=FAINT, zorder=1)
        ax.text(right + 1.6, lat, text, fontsize=7.5, color=colour, ha="left", va="center", clip_on=False)


def figure_title(fig, x, title, subtitle):
    """The title of a panel, with a small grey line of its own below it."""
    fig.text(x, 0.95, title, fontsize=12, fontweight="bold", color=INK, ha="left", va="center")
    fig.text(x, 0.9, subtitle, fontsize=8, color=FAINT, ha="left", va="center")


def short_label(value, pos=None):
    """A tick label: the value with at most three decimals, trailing zeros removed."""
    return f"{value:.3f}".rstrip("0").rstrip(".")


def point_box_legend(ax, area_label=None):
    """The legend under a left panel: a point, a box and, when ``area_label`` is given, the dashed outline."""
    handles = [
        plt.Line2D(
            [], [], linestyle="none", marker="o", markersize=POINT_SIZE, markerfacecolor=INK, markeredgecolor=INK
        ),
        plt.Rectangle((0, 0), 1, 1, facecolor=BOX_FILL, edgecolor=INK, linewidth=BOX_LINE_WIDTH),
    ]
    labels = ["point", "box"]
    if area_label is not None:
        handles.append(plt.Line2D([], [], linestyle=(0, (4, 2.4)), linewidth=1.3, color=FAINT))
        labels.append(area_label)
    legend = ax.legend(
        handles=handles,
        labels=labels,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.15),
        ncol=len(labels),
        frameon=False,
        fontsize=8,
        columnspacing=1.4,
        handletextpad=0.5,
        borderaxespad=0,
    )
    for text in legend.get_texts():
        text.set_color(INK)


def draw_area_rect(ax, area):
    """The dashed outline of a requested area ``[north, west, south, east]``."""
    north, west, south, east = area
    ax.add_patch(
        plt.Rectangle(
            (west, south),
            east - west,
            north - south,
            fill=False,
            edgecolor=FAINT,
            linestyle=(0, (4, 2.4)),
            linewidth=1.3,
            zorder=4,
        )
    )


def save_figure(fig, name):
    """Write a figure to ``docs/_static/``, transparent and reproducible.

    The trailing whitespace matplotlib leaves in the SVG is stripped here, so
    that the committed file is what the repo's pre-commit hooks would write.
    """
    target = Path(__file__).resolve().parents[2] / "docs" / "_static" / name
    fig.savefig(target, transparent=True, metadata={"Date": None})
    svg = "\n".join(line.rstrip() for line in target.read_text(encoding="utf-8").splitlines()) + "\n"
    target.write_text(svg, encoding="utf-8")
    return target


def make_sub_area_panel(fig):
    """The left panel: the boxes of a sub-area, the edge ones cut at its edges."""
    lats, lons = grid_points(SUB_SPEC)
    dlat = float(lats[0, 0] - lats[1, 0])  # the grid step, from the points themselves
    dlon = float(lons[0, 1] - lons[0, 0])
    north, west, south, east = SUB_SPEC["area"]

    worst = check_boxes(lats, lons, grid_box_areas(SUB_SPEC), dlat, dlon, area=SUB_SPEC["area"])
    print(f"sub-area: max relative difference of the drawn boxes to grid_box_areas: {worst:.2e}")

    # half a step of margin all around, for the ghost boxes and the tick labels
    ax = add_panel(
        fig,
        (0.06, 0.2, 0.4, 0.66),
        (west - dlon * 0.8, east + dlon * 0.8),
        (south - dlat * 0.65, north + dlat * 0.75),
    )
    ax.set_xticks(list(lons[0, :]))
    ax.set_yticks(list(lats[:, 0]))

    for i, j in np.ndindex(lats.shape):
        box = ll_box(lats[i, j], lons[i, j], dlat, dlon, SUB_SPEC["area"])
        whole = ll_box(lats[i, j], lons[i, j], dlat, dlon)
        cut = whole != box
        if cut:  # what the box would have covered without the cut, in ghost
            w0, s0, e0, n0 = whole
            ax.add_patch(plt.Rectangle((w0, s0), e0 - w0, n0 - s0, **GHOST_STYLE))
        draw_box(ax, box, cut)
        draw_point(ax, lons[i, j], lats[i, j])

    # the outline of the area, over the ghosts and the box fills
    ax.add_patch(
        plt.Rectangle(
            (west, south),
            east - west,
            north - south,
            fill=False,
            edgecolor=FAINT,
            linestyle=(0, (4, 2.4)),
            linewidth=1.3,
            zorder=4,
        )
    )

    figure_title(fig, 0.06, "sub-area", "edge boxes are cut at the area edge")
    legend = ax.legend(
        handles=[
            plt.Line2D(
                [], [], linestyle="none", marker="o", markersize=POINT_SIZE, markerfacecolor=INK, markeredgecolor=INK
            ),
            plt.Rectangle((0, 0), 1, 1, facecolor=BOX_FILL, edgecolor=INK, linewidth=BOX_LINE_WIDTH),
            plt.Rectangle((0, 0), 1, 1, facecolor=CUT_FILL, edgecolor=ACCENT, linewidth=CUT_LINE_WIDTH),
        ],
        labels=["point", "box", "cut box"],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.15),
        ncol=3,
        frameon=False,
        fontsize=8,
        columnspacing=1.4,
        handletextpad=0.5,
        borderaxespad=0,
    )
    for text in legend.get_texts():
        text.set_color(INK)


def make_pole_panel(fig):
    """The right panel: the boxes of the pole row, and of the row below it."""
    lats, lons = grid_points(GLOBAL_SPEC)
    dlat = float(lats[0, 0] - lats[1, 0])
    dlon = float(lons[0, 1] - lons[0, 0])
    areas = grid_box_areas(GLOBAL_SPEC)

    # The pole row and the row below it: the point of the pole row is on the
    # edge of its box, which spans 90 to 85; the point of the row below is at
    # the centre of its box, which spans 85 to 75. The assertion runs over all
    # the columns of both rows, the panel draws a few of them.
    rows = [int(np.flatnonzero(np.isclose(lats[:, 0], lat))[0]) for lat in POLE_ROWS]
    worst = 0.0
    for row in rows:
        worst = max(worst, check_boxes(lats[[row]], lons[[row]], areas[[row]], dlat, dlon))
    print(f"pole: max relative difference of the drawn boxes to grid_box_areas: {worst:.2e}")

    drawn_lons = [float(lons[0, j]) for j in range(5)]  # lon 0 to 40
    left, right = drawn_lons[0] - dlon / 2, drawn_lons[-1] + dlon / 2  # the boxes' west and east edge
    ax = add_panel(
        fig,
        (0.515, 0.2, 0.4, 0.66),
        (left - dlon * 0.3, right + dlon * 0.3),
        (lats[rows[-1], 0] - dlat / 2 - 2.2, lats[rows[0], 0] + 2.5),
        anchor="top",
    )
    ax.set_xticks(drawn_lons)

    for row in rows:
        pole_row = math.isclose(lats[row, 0], 90.0)
        for lon in drawn_lons:
            draw_box(ax, ll_box(lats[row, 0], lon, dlat, dlon), cut=pole_row)
            draw_point(ax, lon, lats[row, 0])

    # the pole and the edge latitudes of the pole row's boxes
    for lat, label in [(90.0, "90\u00b0 the pole"), (85.0, "85\u00b0 box edge"), (75.0, "75\u00b0 box edge")]:
        ax.plot([left, right], [lat, lat], linestyle=(0, (4, 2.4)), linewidth=0.9, color=FAINT, zorder=1)
        ax.text(
            right + 1.2, lat, label, fontsize=7.5, color=ACCENT_TEXT if lat == 90.0 else FAINT, ha="left", va="center"
        )

    figure_title(fig, 0.515, "pole", "the pole point sits on the edge of its box")
    fig.text(
        0.706,
        0.36,
        "on the sphere, the boxes of the\npole row meet at the pole",
        fontsize=7.5,
        color=FAINT,
        ha="center",
        va="center",
    )


def make_regular_ll():
    """``grid-box-regular-ll.svg``: a regular lat/lon sub-area, and the north pole."""
    fig = new_figure()
    make_sub_area_panel(fig)
    make_pole_panel(fig)
    target = save_figure(fig, "grid-box-regular-ll.svg")
    plt.close(fig)
    print(f"wrote {target}")


def make_gaussian_sub_area_panel(fig):
    """The left panel: the F16 points and boxes of a requested area, none of them cut.

    A Gaussian sub-area keeps the global boxes: the latitude edges come from the
    quadrature weights of the global grid, so the boxes of the edge rows and
    columns reach past the requested area, which is drawn dashed for reference.
    """
    lats, lons = grid_points(G_SUB_SPEC)
    assert np.all(np.diff(lats[:, 0]) < 0), "the rows of to_latlons must go north to south"
    assert np.all(np.diff(lons[0, :]) > 0), "the columns of to_latlons must go west to east"
    dlon = float(lons[0, 1] - lons[0, 0])

    # the sub-area rows are rows of the global grid: check that, and pair each
    # drawn box with its entry in grid_box_areas (which is ordered like the points)
    global_lats = grid_points(G_GLOBAL_SPEC)[0][:, 0]
    g_lats, g_north, g_south = gauss_edges(len(global_lats))
    assert np.max(np.abs(g_lats - global_lats)) < 1e-9, "the Gauss-Legendre rows are not the latitudes of F16"
    rows = [int(np.argmin(np.abs(g_lats - lat))) for lat in lats[:, 0]]
    assert np.all(np.diff(rows) == 1), "the sub-area rows are not a block of the global rows"
    assert np.max(np.abs(g_lats[rows] - lats[:, 0])) < 1e-9, "the sub-area rows are not global Gaussian rows"

    areas = np.asarray(grid_box_areas(G_SUB_SPEC), dtype=np.float64)
    drawn = [gauss_box(rows[i], lons[i, j], dlon, g_north, g_south) for i, j in np.ndindex(lats.shape)]
    worst = check_areas(drawn, areas)
    print(f"Gaussian sub-area: max relative difference of the drawn boxes to grid_box_areas: {worst:.2e}")

    north, west, south, east = G_SUB_SPEC["area"]
    ax = add_panel(
        fig,
        (0.095, 0.2, 0.4, 0.66),
        (west - 5.0, east + 5.0),
        (float(g_south[rows[-1]]) - 1.8, float(g_north[rows[0]]) + 1.5),
    )
    ax.set_xticks(list(lons[0, ::2]))  # every other column, so the labels do not run together
    ax.set_yticks(list(lats[:, 0]))
    ax.xaxis.set_major_formatter(short_label)
    ax.yaxis.set_major_formatter(short_label)

    for box, (i, j) in zip(drawn, np.ndindex(lats.shape)):
        draw_box(ax, box, cut=False)
        draw_point(ax, float(lons[i, j]), float(lats[i, j]))
    draw_area_rect(ax, G_SUB_SPEC["area"])

    figure_title(fig, 0.09, "sub-area", f"F16, area [{north:g}, {west:g}, {south:g}, {east:g}]: no box is cut")
    point_box_legend(ax, "area")


def make_gaussian_pole_panel(fig):
    """The right panel: the top rows of F16, zoomed so the point-to-centre gap shows.

    The box of the first row reaches the pole; its south edge is
    ``asin(1 - 2 * w1)``. The point of a Gaussian row is a quadrature node, not
    the middle of its box: on the latitude axis it is below the centre of the
    box -- 0.84 degrees below it for the F16 pole row.
    """
    lats, lons = grid_points(G_GLOBAL_SPEC)
    assert np.all(np.diff(lats[:, 0]) < 0), "the rows of to_latlons must go north to south"
    assert np.all(np.diff(lons[0, :]) > 0), "the columns of to_latlons must go west to east"
    dlon = float(lons[0, 1] - lons[0, 0])
    g_lats, g_north, g_south = gauss_edges(len(lats))
    assert np.max(np.abs(g_lats - lats[:, 0])) < 1e-9, "the Gauss-Legendre rows are not the latitudes of F16"

    # the check runs over all 64 columns of the three rows the panel draws
    areas = np.asarray(grid_box_areas(G_GLOBAL_SPEC), dtype=np.float64)
    drawn = [gauss_box(r, lons[r, j], dlon, g_north, g_south) for r in range(G_POLE_ROWS) for j in range(lons.shape[1])]
    worst = check_areas(drawn, areas[:G_POLE_ROWS])
    print(f"Gaussian pole: max relative difference of the drawn boxes to grid_box_areas: {worst:.2e}")

    drawn_lons = [float(lons[0, j]) for j in range(5)]  # lon 0 to 22.5
    left, right = drawn_lons[0] - dlon / 2, drawn_lons[-1] + dlon / 2  # the boxes' west and east edge
    ax = add_panel(
        fig,
        (0.505, 0.2, 0.455, 0.66),
        (left - 2.8, 39.5),
        (float(g_south[G_POLE_ROWS - 1]) - 1.6, 92.2),
        anchor="top",
        unit=G_POLE_UNIT,
    )
    ax.set_xticks(drawn_lons[::2])  # every other column, so the labels do not run together
    ax.xaxis.set_major_formatter(short_label)

    centres = [(float(g_north[r]) + float(g_south[r])) / 2 for r in range(G_POLE_ROWS)]
    for r in range(G_POLE_ROWS):
        for lon in drawn_lons:
            draw_box(ax, gauss_box(r, lon, dlon, g_north, g_south), cut=(r == 0))
            draw_point(ax, lon, float(lats[r, 0]))
    for lon in drawn_lons:  # the top row: its centre is far enough from the point to mark
        draw_centre(ax, lon, float(lats[0, 0]), centres[0])

    edges = [(90.0, "90\u00b0 the pole", ACCENT_TEXT)] + [
        (float(g_south[r]), f"{float(g_south[r]):.2f}\u00b0 box edge", FAINT) for r in range(G_POLE_ROWS)
    ]
    draw_edge_labels(ax, left, right, edges)

    figure_title(fig, 0.505, "pole", "the point sits near, not at, the centre of its box")
    gap = centres[0] - float(lats[0, 0])
    fig.text(
        0.727,
        0.325,
        f"open circle: the centre of a pole-row box,\n{gap:.2f}\u00b0 above its point",
        fontsize=7.5,
        color=FAINT,
        ha="center",
        va="center",
    )


def make_gaussian():
    """``grid-box-gaussian.svg``: a Gaussian F16 sub-area, and the F16 pole rows."""
    fig = new_figure()
    make_gaussian_sub_area_panel(fig)
    make_gaussian_pole_panel(fig)
    target = save_figure(fig, "grid-box-gaussian.svg")
    plt.close(fig)
    print(f"wrote {target}")


def make_healpix_whole_grid_panel(fig):
    """The left panel: all 192 boxes of the whole H4 grid over the globe.

    HEALPix grids are global only, so this panel shows the grid in full.
    """
    lats, lons = grid_points(H_SPEC)
    areas = np.asarray(grid_box_areas(H_SPEC), dtype=np.float64)

    rings = healpix_rings(lats, lons)
    edge_north, edge_south = healpix_edges(rings)
    boxes = healpix_boxes(rings, edge_north, edge_south)
    worst = check_areas(boxes, areas)  # all 192 boxes, paired with the areas by position
    total = sum(box_area(*box) for box in boxes)
    assert abs(total - 4 * math.pi * R**2) / (4 * math.pi * R**2) < 1e-9, "the boxes do not tile the sphere"
    print(f"HEALPix grid: max relative difference of the drawn boxes to grid_box_areas: {worst:.2e}")

    ax = add_panel(fig, (0.035, 0.2, 0.4, 0.66), (-13.2, 373.2), (-93.5, 93.5), size=H_FIGURE, unit=H_UNIT)
    ax.set_xticks([0, 90, 180, 270, 360])
    ax.set_yticks([-90, -60, -30, 0, 30, 60, 90])

    for box, lat, lon in zip(boxes, lats, lons):
        west, _, east, _ = box
        for shift in (0.0, 360.0) if west < 0 else (0.0,):  # a box across Greenwich, drawn on both sides
            draw_box(ax, (west + shift, box[1], east + shift, box[3]), cut=False, light=True)
            draw_point(ax, float(lon) + shift, float(lat), size=POINT_SIZE_LIGHT)

    figure_title(fig, 0.035, "whole grid", f"H4, a global grid: {len(boxes)} boxes")
    point_box_legend(ax)


def make_healpix_pole_panel(fig):
    """The right panel: the northernmost H4 rings over lon 0 to 180; ring 1 reaches the pole.

    Only the left half of the cap is drawn, at ``H_POLE_UNIT``, a larger scale
    than the globe panel's: at that scale the latitude edges of the four rings
    are more than a line height apart. The area assertion still covers all
    ``H_CAP_RINGS`` rings, the 40 boxes of the whole cap, half of them here.
    """
    lats, lons = grid_points(H_SPEC)
    areas = np.asarray(grid_box_areas(H_SPEC), dtype=np.float64)
    rings = healpix_rings(lats, lons)
    edge_north, edge_south = healpix_edges(rings)
    boxes = healpix_boxes(rings, edge_north, edge_south)

    count = sum(len(ring_lons) for _, ring_lons in rings[:H_CAP_RINGS])  # the 40 boxes of the cap
    worst = check_areas(boxes[:count], areas[:count])
    print(f"HEALPix pole: max relative difference of the drawn boxes to grid_box_areas: {worst:.2e}")

    # half of each ring: the 20 boxes whose centre is at a longitude between 0 and 180
    drawn, k = [], 0
    for r, (lat, ring_lons) in enumerate(rings[:H_CAP_RINGS]):
        for lon in ring_lons:
            if 0.0 < lon < 180.0:
                drawn.append((r, float(lat), float(lon), boxes[k]))
            k += 1
    assert len(drawn) == count // 2, "not half of the cap's boxes fall between lon 0 and 180"

    ax = add_panel(
        fig,
        (0.45, 0.2, 0.49, 0.66),
        (-1.5, 182.0),
        (float(edge_south[H_CAP_RINGS - 1]) - 2.2, 92.4),
        anchor="top",
        size=H_FIGURE,
        unit=H_POLE_UNIT,
    )
    ax.set_xticks([0, 45, 90, 135, 180])

    for r, lat, lon, box in drawn:
        draw_box(ax, box, cut=(r == 0), light=(r != 0))
        draw_point(ax, lon, lat, size=POINT_SIZE_LIGHT)

    edges = [(90.0, "90\u00b0 the pole", ACCENT_TEXT)] + [
        (float(edge_south[r]), f"{float(edge_south[r]):.2f}\u00b0", FAINT) for r in range(H_CAP_RINGS)
    ]
    draw_edge_labels(ax, 0.0, 180.0, edges)

    figure_title(fig, 0.45, "pole", "the first ring's boxes reach the pole")
    fig.text(
        0.68,
        0.315,
        "left half of the north cap, lon 0 to 180;\none row of boxes per ring, of equal width;\n"
        "the dashed lines are the boxes' edges;\nthese grid boxes are not the HEALPix pixels",
        fontsize=7.5,
        color=FAINT,
        ha="center",
        va="center",
        linespacing=1.4,
    )


def make_healpix():
    """``grid-box-healpix.svg``: the whole HEALPix H4 grid, and the north pole."""
    fig = new_figure(H_FIGURE)
    make_healpix_whole_grid_panel(fig)
    make_healpix_pole_panel(fig)
    target = save_figure(fig, "grid-box-healpix.svg")
    plt.close(fig)
    print(f"wrote {target}")


def main():
    setup_style()
    make_regular_ll()
    make_gaussian()
    make_healpix()
    print(f"matplotlib {matplotlib.__version__}, backend {matplotlib.get_backend()}")


if __name__ == "__main__":
    main()
