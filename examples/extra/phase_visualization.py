"""Plot phase diagrams/GIFs and compile synchronized grid videos.

For each TDB, computes G_mix on a composition grid, finds the lower
convex hull to identify two-phase (miscibility gap) regions, shades them, and
overlays results for multiple temperatures — all on one plot.

Works for binary, ternary, and higher-order systems, including phases with
configurable fixed and variable sublattices.

The two workflows are independently controlled by ``run_phase_plots`` and
``run_phase_grid`` below. This file runs directly with its in-file defaults;
``full_framework.py`` can instead inject values from TOML.

Usage:
    pixi run python examples/extra/phase_visualization.py
"""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "blade_matplotlib"))

import contextlib

import imageio.v2 as imageio
import matplotlib.cm as mcm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import cm, tri
from PIL import Image, ImageDraw, ImageFont
from pycalphad import Database, Model, calculate
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import ConvexHull

from blade.analysis.blade_visual import BladeVisualizer

viz = BladeVisualizer()

# Run either workflow independently or run both in sequence.
run_phase_plots = True
run_phase_grid = True

# ------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------
path0 = Path("/Users/chasekatz/Desktop/School/Research")
path1 = path0 / "BLADE"

comps_dir = path1 / "Files" / "Comps"
output_dir = path1 / "Files" / "Phase_Diagrams"
output_dir.mkdir(parents=True, exist_ok=True)
gif_dir = output_dir

# ------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------
t_start = 200  # K
t_end = 2000  # K
t_step = 200  # K increment per overlay/per-temperature plot

# True = plot only from existing CSV data; False = use CSV data and calculate missing temperatures.
skip = False

# GIF/movie settings
make_gif = True  # save animated GIF of diagram evolving over temperature
# Save computed G_mix to gmix_data/*.csv for re-plotting without recalculation. Large for
# 5-metal systems (~3 GB each at n_grid = 40); False keeps only the PNG/GIF outputs.
write_gmix_cache = True
gif_t_step = 10  # K per GIF frame; set smaller for smoother GIFs
gif_fps = 20  # frames per second

# Fixed sublattice elements (excluded from composition axes)
fixed_elements: set[str] = {"B"}

# Total fraction occupied by the variable composition axes. This example uses
# 1/3; use 1.0 for a phase with no fixed structural species.
metal_fraction = 1 / 3

# Composition grid density — more points = sharper boundaries but slower
n_grid = 40
# Grid divisions for systems with >= 5 metals. The full-dimensional hull costs ~70 s per
# temperature at n_grid = 40 for 5 metals (135,751 points); 20 gives 10,626 points, <1 s.
n_grid_high_order = 20
# For >= 5 metals no 2-D point is a single composition; points are binned on this grid
# (polygon radius = 1) and each bin is shaded by its two-phase fraction.
projection_bin_size = 0.05

# Minimum G above convex hull (J/mol) to classify as two-phase
two_phase_threshold = 5.0

pressure = 101325.0

# None means every top-level TDB under comps_dir. The combined runner injects
# the configured TDB systems before files are opened.
selected_systems: set[str] | None = None

# Number of parallel worker processes for phase plotting (1 = sequential).
# Set to os.cpu_count() // 2 or higher for large runs; uses fork-based multiprocessing.
n_workers = 1

# Generate a 2-D (y_a × y_b) stable-phase map for 2+2 MAX systems (both sublattices
# have exactly 2 metals).  Set False to skip.
plot_2d_map = True

# Temperatures (K) at which to generate the 2-D phase map.  None → midpoint of t_start/t_end.
map_2d_temperatures: list[float] | None = None

# Grid-video settings
panel_w = 150
panel_h = 130
n_cols = None
fps = 20
bg_color = (255, 255, 255)
header_h = 40
cbar_w = 60
t_start_gif = 200
t_end_gif = 2000
grid_t_step = 10

temperatures = np.arange(t_start_gif, t_end_gif + grid_t_step, grid_t_step)
cmap = mcm.plasma
norm = mcolors.Normalize(vmin=t_start_gif, vmax=t_end_gif)


# ------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------
def get_variable_elements(tdb: Database, fixed: set[str]) -> list[str]:
    return sorted(el for el in tdb.elements if el.upper() not in {f.upper() for f in fixed} and el != "VA")


def generate_polygon_vertices(n: int, radius: float = 1.0, center=(0, 0)) -> np.ndarray:
    """Generate vertices of a regular n-gon.

    Matches the notebook's generate_regular_pentagon logic:
      n=4: uses π/n start so edges are horizontal/vertical (square, not diamond)
      other n: uses π/2 start (apex at top)
    """
    if n == 4:
        angles = np.linspace(np.pi / n, 2 * np.pi + np.pi / n, n, endpoint=False)
    else:
        angles = np.linspace(np.pi / 2, 2 * np.pi + np.pi / 2, n, endpoint=False)
    return np.array([[center[0] + radius * np.cos(a), center[1] + radius * np.sin(a)] for a in angles])


def barycentric_to_cartesian(barycentric_coords: np.ndarray, vertices: np.ndarray) -> np.ndarray:
    """Project N-D barycentric coords to 2D via dot product (from notebook)."""
    return np.dot(barycentric_coords, vertices)


def simplex_grid(n_metals: int, n: int, x_total: float) -> np.ndarray:
    """Grid of compositions summing to x_total on N-metal simplex.

    Uses recursive generation — O(C(n+n_metals-1, n_metals-1)) iterations
    instead of O((n+1)^n_metals). Scales to any n_metals.
    """
    step = x_total / n
    pts: list[tuple] = []

    def _recurse(remaining: int, dims_left: int, current: list) -> None:
        if dims_left == 1:
            pts.append(tuple(current + [remaining * step]))
            return
        for i in range(remaining + 1):
            _recurse(remaining - i, dims_left - 1, current + [i * step])

    _recurse(n, n_metals, [])
    return np.array(pts)


def compositions_to_xy(grid: np.ndarray, x_total: float) -> tuple[np.ndarray, np.ndarray]:
    """Project N-metal composition grid to 2D via affine polygon projection."""
    n_metals = grid.shape[1]
    vertices = generate_polygon_vertices(n_metals)
    # Normalize to barycentric (fractions summing to 1)
    bary = grid / x_total
    xy = barycentric_to_cartesian(bary, vertices)
    return xy[:, 0], xy[:, 1]


def draw_polygon_frame(ax, labels: list[str]) -> np.ndarray:
    """Draw polygon frame: gainsboro fill, black outline, labels outside each vertex.

    Matches notebook approach — filled Polygon patch behind data, labels at
    radius_adjustment=0.2 outside every vertex (no special-casing for top).
    """
    from matplotlib.patches import Polygon as MplPolygon

    n = len(labels)
    vertices = generate_polygon_vertices(n)

    # Gray filled polygon behind data (same as notebook Polygon patch)
    poly_patch = MplPolygon(vertices, closed=True, edgecolor="k", facecolor="none", linewidth=2, zorder=0)
    ax.add_patch(poly_patch)

    # Labels outside each vertex — radius_adjustment=0.2 (matches notebook)
    for j, label in enumerate(labels):
        theta = np.arctan2(vertices[j, 1], vertices[j, 0])
        radius_adjustment = 0.2
        nx = vertices[j, 0] + radius_adjustment * np.cos(theta)
        ny = vertices[j, 1] + radius_adjustment * np.sin(theta)
        ax.text(nx, ny, label, fontsize=12, ha="center", va="center", fontweight="bold")

    ax.set_aspect("equal")
    ax.axis("off")
    # Axis limits: accommodate labels + room for title above
    pad = 0.35
    ax.set_xlim(vertices[:, 0].min() - pad, vertices[:, 0].max() + pad)
    ax.set_ylim(vertices[:, 1].min() - pad, vertices[:, 1].max() + pad + 0.2)
    return vertices


def temperature_values(step: int) -> np.ndarray:
    temperatures = np.arange(t_start, t_end + 1, step, dtype=int)
    if temperatures.size == 0 or temperatures[-1] != t_end:
        temperatures = np.append(temperatures, t_end)
    return temperatures


def _gmix_cache_path(data_dir: Path) -> Path:
    # v2: G_mix evaluated at the actual grid compositions (site-fraction points).
    # Older gmix_data.csv files hold values from pycalphad's random sampling and are
    # deliberately not read.
    return data_dir / "gmix_data_v2.csv"


def _load_cached_gmix(data_dir: Path, grid, x_cart, y_cart) -> dict[int, np.ndarray]:
    cache_path = _gmix_cache_path(data_dir)
    if not cache_path.exists():
        return {}

    data = np.genfromtxt(cache_path, delimiter=",", names=True)
    if data.size == 0:
        return {}
    if data.shape == ():
        data = data.reshape(1)

    n_metals = grid.shape[1]
    x_cols = [f"x{i + 1}" for i in range(n_metals)]
    required_cols = {"temperature_K", "x_cart", "y_cart", "g_mix"} | set(x_cols)
    cols = set(data.dtype.names or [])
    missing_cols = required_cols - cols
    if missing_cols:
        raise ValueError(f"missing columns: {sorted(missing_cols)}")

    cached: dict[int, np.ndarray] = {}
    for raw_T in np.unique(data["temperature_K"]):
        rows = data[np.isclose(data["temperature_K"], raw_T)]
        T = int(round(float(raw_T)))

        if len(rows) != len(grid):
            raise ValueError(f"{T} K has {len(rows)} rows, expected {len(grid)}")

        cached_grid = np.column_stack([rows[c] for c in x_cols])
        cached_xy = np.column_stack([rows["x_cart"], rows["y_cart"]])
        current_xy = np.column_stack([x_cart, y_cart])
        if not np.allclose(cached_grid, grid, rtol=0.0, atol=1e-12):
            raise ValueError(f"{T} K grid does not match current n_grid/metal_fraction settings")
        if not np.allclose(cached_xy, current_xy, rtol=0.0, atol=1e-12):
            raise ValueError(f"{T} K plot coordinates do not match current settings")

        cached[T] = np.asarray(rows["g_mix"], dtype=float)

    return cached


def _write_cached_gmix(
    data_dir: Path,
    cached: dict[int, np.ndarray],
    grid,
    x_cart,
    y_cart,
) -> None:
    if not cached:
        return

    data_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for T in sorted(cached):
        g_mix = cached[T]
        if len(g_mix) != len(grid):
            continue
        n_metals = grid.shape[1]
        cols = [np.full(len(grid), int(T), dtype=int)]
        cols += [grid[:, i] for i in range(n_metals)]
        cols += [x_cart, y_cart, g_mix]
        rows.append(np.column_stack(cols))

    if not rows:
        return

    n_metals = grid.shape[1]
    x_headers = ",".join(f"x{i + 1}" for i in range(n_metals))
    header = f"temperature_K,{x_headers},x_cart,y_cart,g_mix"
    fmt = ["%d"] + ["%.16g"] * (n_metals + 3)
    np.savetxt(_gmix_cache_path(data_dir), np.vstack(rows), delimiter=",", header=header, comments="", fmt=fmt)


def phase_site_fraction_points(tdb, all_comps, phase, metals, metal_x) -> np.ndarray:
    """Convert overall metal mole fractions to pycalphad site-fraction ``points``.

    ``pycalphad.calculate`` only evaluates user compositions when ``points`` is an
    array of the phase's internal degrees of freedom (site fractions, in
    ``Model.site_fractions`` order). A dict keyed by element names is silently
    ignored and pycalphad falls back to its own random sampling, so G would be
    evaluated at compositions unrelated to the plotted grid.

    Metals must share a single sublattice; sublattices without metals are filled
    evenly by their non-vacancy constituents (e.g. the B sublattice of a diboride).

    Args:
        tdb: pycalphad Database.
        all_comps: Components passed to ``calculate`` (incl. ``"VA"``).
        phase: Phase name.
        metals: Variable metal names as they appear in the TDB (e.g. ``"CR"``).
        metal_x: Array of shape (n_pts, n_metals) of metal mole fractions; each row
            is normalized to metal-site fractions, so any constant total is fine.

    Returns:
        Array of shape (n_pts, n_dof) of site fractions.
    """
    mod = Model(tdb, all_comps, phase)
    metal_x = np.atleast_2d(np.asarray(metal_x, dtype=float))
    y_metal = metal_x / metal_x.sum(axis=1, keepdims=True)
    metal_idx = {m.upper(): i for i, m in enumerate(metals)}
    # For multi-sublattice phases (e.g. MAX: M on sublattice 0, A on sublattice 1),
    # metals should contain only the elements being varied on the primary axis.
    # Species not in metal_idx (including fixed-sublattice elements and A-site fills)
    # receive equal fill = 1 / n_occupants on their sublattice.
    cols = []
    for sv in mod.site_fractions:
        name = sv.species.name.upper()
        if name in metal_idx:
            cols.append(y_metal[:, metal_idx[name]])
        else:
            occupants = [
                o for o in mod.site_fractions if o.sublattice_index == sv.sublattice_index and o.species.name.upper() != "VA"
            ]
            fill = 0.0 if name == "VA" else 1.0 / len(occupants)
            cols.append(np.full(len(y_metal), fill))
    pts = np.clip(np.column_stack(cols), 1e-12, None)
    # renormalize each sublattice after clipping
    for sub in {sv.sublattice_index for sv in mod.site_fractions}:
        idx = [k for k, sv in enumerate(mod.site_fractions) if sv.sublattice_index == sub]
        pts[:, idx] /= pts[:, idx].sum(axis=1, keepdims=True)
    return pts


def _gm_values_by_temperature(result, n_points: int) -> tuple[np.ndarray, np.ndarray]:
    gm = result.GM
    indexer = {dim: 0 for dim in gm.dims if dim not in {"T", "points"}}
    if indexer:
        gm = gm.isel(indexer)
    gm = gm.transpose("T", "points")
    temperatures = np.asarray(gm.coords["T"].values, dtype=float)
    values = np.asarray(gm.values, dtype=float)[:, :n_points]
    return temperatures, values


def compute_gmix(tdb, all_comps, metals, phases, T, grid, x_fixed_val) -> np.ndarray:
    """Compute G_mix relative to pure endmembers on full grid via calculate. Works for N metals."""
    n_metals = len(metals)
    n_pts = len(grid)

    pts = phase_site_fraction_points(tdb, all_comps, phases[0], metals, grid)
    result = calculate(tdb, all_comps, phases[0], T=float(T), P=pressure, points=pts)
    gm = result.GM.values.ravel()
    if gm.size != n_pts:
        raise RuntimeError(f"pycalphad returned {gm.size} points for {n_pts} requested")

    # Pure endmember GMs — one per metal
    end_pts = phase_site_fraction_points(tdb, all_comps, phases[0], metals, np.eye(n_metals))
    r = calculate(tdb, all_comps, phases[0], T=float(T), P=pressure, points=end_pts)
    g_ends = list(r.GM.values.ravel())

    # G_mix = G - sum(xᵢ/x_total * Gᵢ_endmember)
    g_mix = np.array([gm[i] - sum(grid[i, j] / metal_fraction * g_ends[j] for j in range(n_metals)) for i in range(n_pts)])
    return g_mix


def compute_gmix_many(tdb, all_comps, metals, phases, temperatures, grid, x_fixed_val) -> dict[int, np.ndarray]:
    """Compute G_mix for several temperatures in one pycalphad call when possible."""
    temperatures = np.asarray(temperatures, dtype=float)
    if temperatures.size == 0:
        return {}

    n_metals = len(metals)
    n_pts = len(grid)

    try:
        pts = phase_site_fraction_points(tdb, all_comps, phases[0], metals, grid)
        result = calculate(tdb, all_comps, phases[0], T=temperatures, P=pressure, points=pts)
        calc_temperatures, gm = _gm_values_by_temperature(result, n_pts)
        if gm.shape[1] != n_pts:
            raise RuntimeError(f"pycalphad returned {gm.shape[1]} points for {n_pts} requested")

        end_pts = phase_site_fraction_points(tdb, all_comps, phases[0], metals, np.eye(n_metals))
        r = calculate(tdb, all_comps, phases[0], T=temperatures, P=pressure, points=end_pts)
        _, endmember_gm = _gm_values_by_temperature(r, n_metals)

        weights = grid / metal_fraction
        baseline = endmember_gm @ weights.T
        g_mix = gm - baseline
        return {int(round(T)): g_mix[i] for i, T in enumerate(calc_temperatures)}
    except Exception as e:
        print(f"    Batch calculation failed ({e}); falling back to per-temperature calculations.")

    computed = {}
    for T in temperatures:
        try:
            computed[int(round(float(T)))] = compute_gmix(tdb, all_comps, metals, phases, T, grid, x_fixed_val)
        except Exception as e:
            print(f"    {int(T)} K calculation failed: {e}")
    return computed


def load_or_compute_gmix(
    tdb,
    all_comps,
    metals,
    phases,
    temperatures,
    grid,
    x_cart,
    y_cart,
    x_fixed_val,
    data_dir: Path,
) -> dict[int, np.ndarray]:
    requested = [int(T) for T in temperatures]
    cache_path = _gmix_cache_path(data_dir)

    try:
        cached = _load_cached_gmix(data_dir, grid, x_cart, y_cart)
    except ValueError as e:
        cached = {}
        print(f"    Ignoring incompatible CSV cache ({cache_path.name}): {e}")
        if skip:
            print("    skip=True, so no recalculation will be attempted.")

    gmix_by_t = {T: cached[T] for T in requested if T in cached}
    missing = [T for T in requested if T not in cached]

    if missing and skip:
        missing_str = ", ".join(f"{T}K" for T in missing)
        print(f"    Missing cached CSV data for: {missing_str}")
        return gmix_by_t

    if missing:
        print(f"    Calculating {len(missing)} temperature(s); saving CSV cache to {cache_path}")
        computed = compute_gmix_many(tdb, all_comps, metals, phases, missing, grid, x_fixed_val)
        cached.update(computed)
        gmix_by_t.update({T: computed[T] for T in missing if T in computed})
        if write_gmix_cache:
            _write_cached_gmix(data_dir, cached, grid, x_cart, y_cart)
    elif gmix_by_t:
        print(f"    Loaded CSV cache: {cache_path}")

    return gmix_by_t


def find_two_phase_mask(x_cart, y_cart, g_mix, threshold) -> np.ndarray:
    """Points above lower convex hull by > threshold are in two-phase region."""
    pts_3d = np.column_stack([x_cart, y_cart, g_mix])
    pts_2d = np.column_stack([x_cart, y_cart])

    try:
        hull = ConvexHull(pts_3d)
    except Exception:
        return np.zeros(len(g_mix), dtype=bool)

    # Collect lower hull vertices (facet normals with negative z-component)
    lower_verts = set()
    for simplex, eq in zip(hull.simplices, hull.equations, strict=False):
        if eq[2] < 0:
            lower_verts.update(simplex)

    if len(lower_verts) < 3:
        return np.zeros(len(g_mix), dtype=bool)

    lower_idx = np.array(list(lower_verts))
    interp = LinearNDInterpolator(pts_3d[lower_idx, :2], pts_3d[lower_idx, 2])
    g_convex = interp(pts_2d)

    # Fill NaN at hull boundary with the G_mix value (not above hull)
    nan_mask = np.isnan(g_convex)
    g_convex[nan_mask] = g_mix[nan_mask]

    gap = g_mix - g_convex
    return gap > threshold


def grid_divisions(n_metals: int) -> int:
    """Composition-grid divisions to use for an ``n_metals`` system."""
    return n_grid_high_order if n_metals >= 5 else n_grid


def unique_projection(x_cart, y_cart, bin_size: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Collapse projected points that coincide in 2-D (or fall in the same bin).

    For 4+ metals the polygon projection is many-to-one (e.g. 12,341 quaternary
    compositions land on 1,681 distinct 2-D points), so plotting per-composition
    values on a 2-D triangulation mixes unrelated compositions. For 5+ metals
    unrelated compositions land *near* each other rather than exactly on top, so
    ``bin_size`` snaps them to a regular grid of bins (centroid of members is used).

    Returns:
        (x_unique, y_unique, inverse) where ``inverse[i]`` is the unique-point index of
        composition ``i``.
    """
    xy = np.column_stack([x_cart, y_cart])
    key = np.round(xy / bin_size) if bin_size else np.round(xy, 9)
    _, inverse = np.unique(key, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    n = inverse.max() + 1
    counts = np.bincount(inverse, minlength=n)
    cx = np.bincount(inverse, weights=xy[:, 0], minlength=n) / counts
    cy = np.bincount(inverse, weights=xy[:, 1], minlength=n) / counts
    return cx, cy, inverse


def two_phase_mask_nd(grid: np.ndarray, g_mix: np.ndarray, threshold: float) -> np.ndarray:
    """Two-phase test against the lower convex hull in the full composition space.

    The hull is built over the (n_metals − 1) independent composition coordinates plus
    G_mix, so only genuinely neighbouring compositions are compared. (Building it on the
    2-D projection, as :func:`find_two_phase_mask` does, is only valid for ≤ 3 metals.)

    Args:
        grid: Compositions, shape (n_pts, n_metals).
        g_mix: Mixing Gibbs energy per composition (J/mol), shape (n_pts,).
        threshold: Height above the hull (J/mol) counted as two-phase.

    Returns:
        Boolean array, True where the composition lies above the hull by > threshold.
    """
    ok = np.isfinite(g_mix)
    out = np.zeros(len(g_mix), dtype=bool)
    if ok.sum() <= grid.shape[1] + 1:
        return out
    X = (grid / grid.sum(axis=1, keepdims=True))[ok][:, :-1]
    g = g_mix[ok]
    try:
        hull = ConvexHull(np.column_stack([X, g]))
    except Exception:
        return out
    lower = hull.equations[hull.equations[:, -2] < -1e-6]  # facets facing down in G
    height = np.full(len(g), -np.inf)
    for chunk in np.array_split(lower, max(1, len(lower) // 2000)):
        planes = -(X @ chunk[:, :-2].T + chunk[:, -1]) / chunk[:, -2]
        height = np.maximum(height, planes.max(axis=1))
    out[ok] = (g - height) > threshold
    return out


def two_phase_fraction(grid, g_mix, inverse, n_unique: int, threshold: float) -> np.ndarray:
    """Fraction of the compositions projected onto each unique 2-D point that are two-phase."""
    mask = two_phase_mask_nd(grid, g_mix, threshold)
    counts = np.bincount(inverse, minlength=n_unique)
    return np.bincount(inverse, weights=mask.astype(float), minlength=n_unique) / np.maximum(counts, 1)


def _mask_outside_simplex(triang, x_cart, y_cart, x_total: float, n_metals: int):
    """Mask Delaunay triangles whose centroid lies outside the simplex polygon.

    Uses matplotlib Path.contains_points — works for any n_metals without the
    underdetermined barycentric issue that occurs for n≥4 with lstsq.
    """
    from matplotlib.path import Path

    cx = x_cart[triang.triangles].mean(axis=1)
    cy = y_cart[triang.triangles].mean(axis=1)
    vertices = generate_polygon_vertices(n_metals)
    closed = np.vstack([vertices, vertices[0]])
    poly_path = Path(closed)
    inside = poly_path.contains_points(np.column_stack([cx, cy]), radius=1e-6)
    triang.set_mask(~inside)
    return triang


def _clip_to_simplex(ax, n_metals: int) -> None:
    """Clip all ax collections and lines to the simplex polygon boundary."""
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path

    verts = generate_polygon_vertices(n_metals)
    closed = np.vstack([verts, verts[0]])
    clip_path = Path(closed)
    clip_patch = PathPatch(clip_path, transform=ax.transData)
    for coll in ax.collections:
        coll.set_clip_path(clip_patch)
    for line in ax.lines:
        line.set_clip_path(clip_patch)


def _plot_single_phase(ax, triang, g_mix, grid, inverse, metals, T, color=None):
    """Plot one temperature's two-phase shading onto ax. Returns True if two-phase found.

    Shades 2-D points where at least half of the compositions projected there are
    two-phase (for ≤ 3 metals each point is exactly one composition).
    """
    frac = two_phase_fraction(grid, g_mix, inverse, len(triang.x), two_phase_threshold)
    two_phase = frac >= 0.5
    c = color or "steelblue"
    if two_phase.any():
        shade_vals = frac
        ax.tricontourf(triang, shade_vals, levels=[0.5, 1.5], colors=[c], alpha=0.35)
        ax.tricontour(triang, shade_vals, levels=[0.5], colors=[c], linewidths=1.2, alpha=0.9)
        _clip_to_simplex(ax, len(metals))
    return bool(two_phase.any())


def plot_phase_overlay(
    tdb,
    metals,
    phases,
    output_path,
    per_t_dir: Path | None = None,
    data_dir: Path | None = None,
):
    all_comps = list(tdb.elements) + ["VA"]
    temperatures = temperature_values(t_step)
    cmap = cm.plasma
    norm = plt.Normalize(vmin=t_start, vmax=t_end)

    phase_grid = simplex_grid(len(metals), grid_divisions(len(metals)), metal_fraction)
    x_cart, y_cart = compositions_to_xy(phase_grid, metal_fraction)
    x_fixed_val = 1.0 - metal_fraction
    ux, uy, inverse = unique_projection(x_cart, y_cart, projection_bin_size if len(metals) >= 5 else None)
    triang = tri.Triangulation(ux, uy)
    # Mask spurious Delaunay triangles that fall outside the simplex.
    # These form at boundary edges and create artifacts in the phase map.
    triang = _mask_outside_simplex(triang, ux, uy, metal_fraction, len(metals))
    label_str = "-".join(m.title() for m in metals)
    data_dir = data_dir or output_path.parent / "gmix_data"
    gmix_by_t = load_or_compute_gmix(
        tdb, all_comps, metals, phases, temperatures, phase_grid, x_cart, y_cart, x_fixed_val, data_dir
    )

    fig_ov, ax_ov = plt.subplots(figsize=(9, 8))
    draw_polygon_frame(ax_ov, [m.title() for m in metals])
    any_two_phase = False
    plotted_any = False

    for T_raw in temperatures:
        T = int(T_raw)
        g_mix = gmix_by_t.get(T)
        if g_mix is None:
            print(f"    {T} K: no CSV data")
            continue

        color = cmap(norm(T))
        try:
            if np.isnan(g_mix).all():
                print(f"    {int(T)} K: all NaN")
                continue

            plotted_any = True
            found = _plot_single_phase(ax_ov, triang, g_mix, phase_grid, inverse, metals, T, color)
            if found:
                any_two_phase = True
                print(f"    {int(T)} K: two-phase ({(g_mix > 0).sum()} pts above hull)")
            else:
                print(f"    {int(T)} K: single phase")

            # Individual per-temperature plot
            if per_t_dir is not None:
                fig_t, ax_t = plt.subplots(figsize=(7, 6))
                draw_polygon_frame(ax_t, [m.title() for m in metals])
                _plot_single_phase(ax_t, triang, g_mix, phase_grid, inverse, metals, T, color=color)
                note = "two-phase (shaded)" if found else "single phase"
                ax_t.set_title(f"{label_str}  {int(T)} K  —  {note}", fontsize=11, fontweight="bold")
                fig_t.tight_layout()
                fig_t.savefig(per_t_dir / f"{int(T)}K.png", dpi=150, bbox_inches="tight")
                plt.close(fig_t)

        except Exception as e:
            print(f"    {int(T)} K failed: {e}")

    if not plotted_any:
        plt.close(fig_ov)
        print("  No phase map data plotted.")
        return False

    sm = cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = fig_ov.colorbar(sm, ax=ax_ov, pad=0.02, shrink=0.7)
    cbar.set_label("Temperature (K)", fontsize=11)
    note = "shaded = two-phase" if any_two_phase else "single phase across all T"
    ax_ov.set_title(
        f"{label_str}  {int(t_start)}-{int(t_end)} K  (every {int(t_step)} K)\n{note}",
        fontsize=12,
        fontweight="bold",
    )
    fig_ov.tight_layout()
    fig_ov.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig_ov)
    print(f"  Saved overlay: {output_path.name}")
    return True


def make_phase_gif(tdb, metals, phases, gif_path: Path, data_dir: Path | None = None) -> None:
    """Render one frame per gif_t_step K and save as animated GIF.

    Works for binary, ternary, or higher-order systems.
    """
    import tempfile

    all_comps = list(tdb.elements) + ["VA"]
    temperatures = temperature_values(gif_t_step)
    x_fixed_val = 1.0 - metal_fraction
    label_str = "-".join(m.title() for m in metals)

    phase_grid = simplex_grid(len(metals), grid_divisions(len(metals)), metal_fraction)
    x_cart, y_cart = compositions_to_xy(phase_grid, metal_fraction)
    ux, uy, inverse = unique_projection(x_cart, y_cart, projection_bin_size if len(metals) >= 5 else None)
    triang = tri.Triangulation(ux, uy)
    triang = _mask_outside_simplex(triang, ux, uy, metal_fraction, len(metals))

    frames = []
    clean_frames = []
    tmpdir = tempfile.mkdtemp()
    print(f"  Generating {len(temperatures)} GIF frames ({int(gif_t_step)} K steps)...")

    cmap = cm.plasma
    norm = plt.Normalize(vmin=t_start, vmax=t_end)
    data_dir = data_dir or gif_path.parent / "gmix_data"
    gmix_by_t = load_or_compute_gmix(
        tdb, all_comps, metals, phases, temperatures, phase_grid, x_cart, y_cart, x_fixed_val, data_dir
    )

    for idx, T_raw in enumerate(temperatures):
        T = int(T_raw)
        g_mix = gmix_by_t.get(T)
        color = cmap(norm(T))
        has_data = g_mix is not None and not np.isnan(g_mix).all()

        if not has_data:
            # No G_mix data — still emit a clean frame (empty triangle) for grid sync
            fig_c, ax_c = plt.subplots(figsize=(4, 3.5))
            ax_c.set_facecolor("white")
            fig_c.patch.set_facecolor("white")
            _v = generate_polygon_vertices(len(metals))
            _cv = np.vstack([_v, _v[0]])
            ax_c.plot(_cv[:, 0], _cv[:, 1], "k-", lw=1.2)
            _p = 0.15
            ax_c.set_xlim(_v[:, 0].min() - _p, _v[:, 0].max() + _p)
            ax_c.set_ylim(_v[:, 1].min() - _p, _v[:, 1].max() + _p)
            ax_c.set_aspect("equal")
            ax_c.axis("off")
            fig_c.tight_layout(pad=0)
            clean_path = Path(tmpdir) / f"clean_{idx:04d}.png"
            fig_c.savefig(clean_path, dpi=80)
            plt.close(fig_c)
            clean_frames.append(clean_path)
            continue

        shade_vals = two_phase_fraction(phase_grid, g_mix, inverse, len(ux), two_phase_threshold)
        two_phase = shade_vals >= 0.5

        # Labeled frame (with title + colorbar)
        fig, axes = plt.subplots(1, 2, figsize=(7, 5.5), gridspec_kw={"width_ratios": [6, 0.4]})
        ax, cax = axes
        draw_polygon_frame(ax, [m.title() for m in metals])
        if two_phase.any():
            ax.tricontourf(triang, shade_vals, levels=[0.5, 1.5], colors=[color], alpha=0.45)
            ax.tricontour(triang, shade_vals, levels=[0.5], colors=["black"], linewidths=1.5)
            _clip_to_simplex(ax, len(metals))
            note = "two-phase"
        else:
            note = "single phase"
        ax.set_title(f"{label_str}  {int(T)} K  —  {note}", fontsize=11, fontweight="bold")
        sm = cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cb = fig.colorbar(sm, cax=cax)
        cb.set_label("T (K)", fontsize=9)
        cax.axhline(norm(T), color="white", linewidth=2.5)
        cax.axhline(norm(T), color="black", linewidth=1.0)
        fig.tight_layout()
        frame_path = Path(tmpdir) / f"frame_{idx:04d}.png"
        fig.savefig(frame_path, dpi=100)
        plt.close(fig)
        frames.append(frame_path)

        # Clean frame — use same coords as data (generate_polygon_vertices)
        fig_c, ax_c = plt.subplots(figsize=(4, 3.5))
        ax_c.set_facecolor("white")
        fig_c.patch.set_facecolor("white")
        _verts = generate_polygon_vertices(len(metals))
        _closed = np.vstack([_verts, _verts[0]])
        ax_c.plot(_closed[:, 0], _closed[:, 1], "k-", lw=1.2)
        if two_phase.any():
            ax_c.tricontourf(triang, shade_vals, levels=[0.5, 1.5], colors=[color], alpha=0.45)
            ax_c.tricontour(triang, shade_vals, levels=[0.5], colors=["black"], linewidths=1.0)
            _clip_to_simplex(ax_c, len(metals))
        _pad = 0.15
        ax_c.set_xlim(_verts[:, 0].min() - _pad, _verts[:, 0].max() + _pad)
        ax_c.set_ylim(_verts[:, 1].min() - _pad, _verts[:, 1].max() + _pad)
        ax_c.set_aspect("equal")
        ax_c.axis("off")
        fig_c.tight_layout(pad=0)
        clean_path = Path(tmpdir) / f"clean_{idx:04d}.png"
        fig_c.savefig(clean_path, dpi=80)
        plt.close(fig_c)
        clean_frames.append(clean_path)

    # Save clean GIF first — always, even if no labeled frames exist
    if clean_frames:
        from PIL import Image as _PILImg

        h0, w0 = imageio.imread(clean_frames[0]).shape[:2]
        clean_imgs = []
        for cf in clean_frames:
            img = imageio.imread(cf)
            if img.shape[:2] != (h0, w0):
                img = np.array(_PILImg.fromarray(img).resize((w0, h0)))
            clean_imgs.append(img)
        clean_gif_path = gif_path.with_name(gif_path.stem + "_clean.gif")
        imageio.mimsave(clean_gif_path, clean_imgs, fps=gif_fps, loop=0)
        print(
            f"  Saved clean GIF: {clean_gif_path.name} ({len(clean_imgs)} frames, {clean_gif_path.stat().st_size / 1e3:.0f} KB)"
        )

    if not frames:
        print("  No labeled frames — skipping labeled GIF and MP4")
        return

    imgs = [imageio.imread(f) for f in frames]
    imageio.mimsave(gif_path, imgs, fps=gif_fps, loop=0)

    # MP4 via ffmpeg — high CRF (smaller file, minor quality loss)
    if shutil.which("ffmpeg"):
        mp4_path = gif_path.with_suffix(".mp4")
        frame0 = imgs[0]
        h, w = frame0.shape[:2]
        mp4_cmd = [
            "ffmpeg",
            "-y",
            "-f",
            "rawvideo",
            "-vcodec",
            "rawvideo",
            "-s",
            f"{w}x{h}",
            "-pix_fmt",
            "rgb24",
            "-r",
            str(gif_fps),
            "-i",
            "-",
            "-vcodec",
            "libx264",
            "-crf",
            "28",
            "-pix_fmt",
            "yuv420p",
            "-vf",
            f"scale={w // 2 * 2}:{h // 2 * 2},setpts=PTS/1.5",  # 3x speed
            str(mp4_path),
        ]
        mp4_proc = subprocess.Popen(mp4_cmd, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL)
        for img_raw in imgs:
            img = img_raw[:, :, :3] if img_raw.shape[2] == 4 else img_raw
            mp4_proc.stdin.write(img.tobytes())
        mp4_proc.stdin.close()
        mp4_proc.wait()
        print(f"  Saved MP4: {mp4_path.name} ({mp4_path.stat().st_size / 1e3:.0f} KB)")
    else:
        print("  Skipping MP4: ffmpeg not found on PATH")

    for f in frames + clean_frames:
        with contextlib.suppress(OSError):
            Path(f).unlink()
    Path(tmpdir).rmdir()
    print(f"  Saved GIF: {gif_path.name} ({len(imgs)} frames @ {gif_fps} fps)")


def _plot_binary_phase_diagram(tdb, metals, phase, fixed_sp, temperatures, out_path):
    """Custom T-x binary phase diagram using G_mix convex hull to detect miscibility gaps."""
    from pycalphad import equilibrium
    from pycalphad import variables as v

    m1, m2 = metals[0].upper(), metals[1].upper()
    comps = [m1, m2] + [el.upper() for el in fixed_sp]
    x_fixed = 1.0 - metal_fraction  # exact
    metal_frac = metal_fraction
    n_pts = 150
    x_site = np.linspace(1e-4, 1 - 1e-4, n_pts)
    x_m2 = np.clip(x_site * metal_frac, 1e-5, metal_frac - 1e-5)

    fig, ax = plt.subplots(figsize=(10, 7))
    two_phase_regions = []  # (T, x_lo, x_hi)

    for T in sorted(temperatures):
        # Fix non-metal elements as scalars, sweep metal_2 as array
        conds = {v.N: 1, v.P: pressure, v.T: float(T), v.X(m2): x_m2}
        for el, _frac in fixed_sp.items():  # use exact fraction
            conds[v.X(el.upper())] = x_fixed / len(fixed_sp)
        result = equilibrium(tdb, comps, [phase], conds, output="GM")
        gm = np.squeeze(result.GM.values)
        if np.isnan(gm).all():
            continue
        g0, g1 = gm[0], gm[-1]
        dgmix = gm - ((1 - x_site) * g0 + x_site * g1)

        # Convex hull of (x, dgmix) — points above hull = two-phase region
        from scipy.spatial import ConvexHull as _CH

        try:
            pts = np.column_stack([x_site, dgmix])
            hull = _CH(pts)
            lower_verts = sorted(
                {v_idx for simplex, eq in zip(hull.simplices, hull.equations, strict=False) if eq[1] < 0 for v_idx in simplex}
            )
            if len(lower_verts) >= 2:
                hull_x = x_site[lower_verts]
                hull_g = dgmix[lower_verts]
                from scipy.interpolate import interp1d

                hull_interp = interp1d(hull_x, hull_g, kind="linear", bounds_error=False, fill_value="extrapolate")
                gap = dgmix - hull_interp(x_site)
                in_gap = gap > two_phase_threshold
                # find contiguous two-phase spans
                changes = np.diff(in_gap.astype(int))
                starts = np.where(changes == 1)[0] + 1
                ends = np.where(changes == -1)[0] + 1
                if in_gap[0]:
                    starts = np.concatenate([[0], starts])
                if in_gap[-1]:
                    ends = np.concatenate([ends, [n_pts]])
                for s, e in zip(starts, ends, strict=False):
                    two_phase_regions.append((T, x_site[s], x_site[e - 1]))
        except Exception:
            pass

    # Draw two-phase regions as horizontal bars
    cmap_fn = cm.plasma
    norm_T = plt.Normalize(vmin=min(temperatures), vmax=max(temperatures))
    for T, xlo, xhi in two_phase_regions:
        ax.fill_betweenx(
            [T - (temperatures[1] - temperatures[0]) / 2, T + (temperatures[1] - temperatures[0]) / 2],
            xlo,
            xhi,
            color=cmap_fn(norm_T(T)),
            alpha=0.6,
            linewidth=0,
        )

    # Draw phase boundary lines
    if two_phase_regions:
        ax.plot([r[1] for r in sorted(two_phase_regions)], [r[0] for r in sorted(two_phase_regions)], "k-", lw=1.5)
        ax.plot([r[2] for r in sorted(two_phase_regions)], [r[0] for r in sorted(two_phase_regions)], "k-", lw=1.5)

    sm = plt.cm.ScalarMappable(cmap=cmap_fn, norm=norm_T)
    sm.set_array([])
    fig.colorbar(sm, ax=ax, label="Temperature (K)")
    ax.set_xlabel(rf"Metal-site fraction $x_{{{m2}}}$", fontsize=14)
    ax.set_ylabel("Temperature (K)", fontsize=14)
    ax.set_title(rf"$({m1},{m2})$ Phase Diagram — Miscibility Gap", fontsize=15)
    ax.set_xlim(0, 1)
    ax.set_ylim(min(temperatures), max(temperatures))
    ax.grid(True, alpha=0.2)
    fig.tight_layout()
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def _plot_binary_gmix(tdb, metals, phase, fixed_sp, temperatures, out_path):
    """Custom binary G_mix plot — includes VA in components to avoid NaN."""
    from pycalphad import equilibrium
    from pycalphad import variables as v

    m1, m2 = metals[0].upper(), metals[1].upper()
    comps = [m1, m2] + [el.upper() for el in fixed_sp]
    x_fixed = 1.0 - metal_fraction  # exact
    metal_frac = metal_fraction
    x_site = np.linspace(0.0, 1.0, 201)
    x_m2 = np.clip(x_site * metal_frac, 1e-5, metal_frac - 1e-5)

    cmap_fn = cm.plasma
    norm_T = plt.Normalize(vmin=min(temperatures), vmax=max(temperatures))
    fig, ax = plt.subplots(figsize=(10, 7))

    for T in temperatures:
        conds = {v.N: 1, v.P: pressure, v.T: float(T), v.X(m2): x_m2}
        for el, _frac in fixed_sp.items():  # use exact fraction
            conds[v.X(el.upper())] = x_fixed / len(fixed_sp)
        result = equilibrium(tdb, comps, [phase], conds, output="GM")
        gm = np.squeeze(result.GM.values)
        if np.isnan(gm).all():
            continue
        g0, g1 = gm[0], gm[-1]
        dgmix = gm - ((1 - x_site) * g0 + x_site * g1)
        color = cmap_fn(norm_T(T))
        ax.plot(x_site, dgmix, linewidth=2, color=color, label=f"{int(T)} K")

    ax.axhline(0, color="black", linewidth=0.8, linestyle="--")
    sm = plt.cm.ScalarMappable(cmap=cmap_fn, norm=norm_T)
    sm.set_array([])
    fig.colorbar(sm, ax=ax, label="Temperature (K)")
    ax.set_xlabel(rf"Metal-site fraction $x_{{{m2}}}$", fontsize=14)
    ax.set_ylabel(r"$\Delta G_{\rm mix}$ (J/mol)", fontsize=14)
    ax.set_title(rf"$\Delta G_{{\rm mix}}$ — $({m1},{m2})$ Phase", fontsize=15)
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------
# 2-D phase-stability map for 2+2 MAX systems
def _plot_2d_phase_map(
    tdb: Database,
    subl_metals_by_index: dict[int, list[str]],
    split_phase: str,
    ratios: list[float],
    out_path: Path,
    ref_T: float,
) -> None:
    """Plot a y_a × y_b stable-phase grid for a 2+2 MAX system.

    Args:
        tdb: Loaded pycalphad Database.
        subl_metals_by_index: {sublattice_index: [metal_symbols_upper]}, exactly 2 keys each with 2 metals.
        split_phase: Phase name in ``tdb`` that owns the two mixing sublattices.
        ratios: Sublattice multiplicities (from ``tdb.phases[split_phase].sublattices``).
        out_path: Output PNG path.
        ref_T: Reference temperature in K.
    """
    from pycalphad import equilibrium
    from pycalphad import variables as v

    si0, si1 = sorted(subl_metals_by_index.keys())
    metals_a = [m.title() for m in subl_metals_by_index[si0]]  # M-site (2 metals)
    metals_b = [m.title() for m in subl_metals_by_index[si1]]  # A-site (2 metals)
    m_a0, m_a1 = metals_a[0], metals_a[1]
    m_b0, m_b1 = metals_b[0], metals_b[1]

    total_mult = sum(ratios)
    mult_a = ratios[si0]
    mult_b = ratios[si1]

    # Fixed species fracs (e.g. C = 1/4 for MAX)
    fixed_sp_fracs: dict[str, float] = {}
    for _si, _subl in enumerate(tdb.phases[split_phase].constituents):
        if _si in (si0, si1):
            continue
        _occ = [sp.name for sp in _subl if sp.name != "VA"]
        for _name in _occ:
            fixed_sp_fracs[_name.title()] = fixed_sp_fracs.get(_name.title(), 0.0) + ratios[_si] / total_mult / max(len(_occ), 1)

    comps = [m_a0.upper(), m_a1.upper(), m_b0.upper(), m_b1.upper()] + [el.upper() for el in fixed_sp_fracs]
    phases = list(tdb.phases.keys())

    n_pts = 21
    y_vals = np.linspace(0.02, 0.98, n_pts)
    # n_active_grid: number of composition sets with NP > 1e-6 at each grid point.
    # Coloring by count (not phase name) makes miscibility gaps visible as n_active > 1 regions.
    n_active_grid = np.zeros((n_pts, n_pts), dtype=int)
    _n_errors = 0

    for i, y_a in enumerate(y_vals):
        x_ma0 = float(y_a * mult_a / total_mult)
        x_ma1 = float((1.0 - y_a) * mult_a / total_mult)
        x_mb0_arr = y_vals * mult_b / total_mult  # shape (n_pts,) — vectorise over y_b

        # pycalphad needs N-1 independent mole-fraction conditions for N components.
        # 5 components (m_a0, m_a1, m_b0, m_b1, fixed): set 4; m_b1 inferred as remainder.
        conds: dict = {v.N: 1, v.P: pressure, v.T: ref_T, v.X(m_a0.upper()): x_ma0}
        conds[v.X(m_a1.upper())] = x_ma1
        conds[v.X(m_b0.upper())] = x_mb0_arr
        for el, frac in fixed_sp_fracs.items():
            conds[v.X(el.upper())] = frac

        try:
            result = equilibrium(tdb, comps, phases, conds)
            # result.NP shape: (..., vertex)
            np_vals = np.asarray(result.NP.values)
            # Flatten leading dims to (n_pts, vertex)
            np_vals = np_vals.reshape(-1, np_vals.shape[-1])
            for j in range(min(n_pts, np_vals.shape[0])):
                row_np = np_vals[j]
                n_active_grid[j, i] = int(np.sum(~np.isnan(row_np) & (row_np > 1e-6)))
        except Exception as _exc:
            n_active_grid[:, i] = 0
            _n_errors += 1
            if _n_errors <= 3:
                print(f"  2D map equilibrium error (y_a={y_a:.2f}): {_exc}")

    if _n_errors > 0:
        print(f"  2D map: {_n_errors}/{n_pts} columns failed equilibrium")

    # Suppress noisy cells: 3×3 majority filter — replace any cell whose value is
    # the strict minority among its (up to 9) neighbors (including itself).
    _grid = n_active_grid.copy()
    for _i in range(1, n_pts - 1):
        for _j in range(1, n_pts - 1):
            _patch = _grid[_i - 1 : _i + 2, _j - 1 : _j + 2].ravel()
            _vals, _counts = np.unique(_patch, return_counts=True)
            _majority = _vals[_counts.argmax()]
            if _majority != _grid[_i, _j] and _counts.max() > len(_patch) // 2:
                n_active_grid[_i, _j] = _majority

    # Discrete colormap: 0 = no solution (grey), 1 = single phase, 2+ = miscibility gap
    max_n = max(int(n_active_grid.max()), 2)
    _cmap_base = plt.colormaps.get_cmap("Blues") if hasattr(plt, "colormaps") else plt.cm.Blues
    _colors = {0: (0.85, 0.85, 0.85), 1: (0.98, 0.93, 0.68)}  # grey / yellow-cream
    for _k in range(2, max_n + 1):
        _colors[_k] = _cmap_base(0.3 + 0.7 * (_k - 2) / max(max_n - 1, 1))[:3]

    img = np.ones((n_pts, n_pts, 3)) * 0.85
    for i in range(n_pts):
        for j in range(n_pts):
            img[i, j] = _colors.get(n_active_grid[i, j], (0.5, 0.5, 0.5))

    fig, ax = plt.subplots(figsize=(7, 6))
    ax.imshow(img, origin="lower", extent=[0, 1, 0, 1], aspect="auto", interpolation="nearest")

    tick_pos = [0.0, 0.25, 0.5, 0.75, 1.0]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels([f"pure {m_a1}", "0.25", "0.5", "0.75", f"pure {m_a0}"], fontsize=9)
    ax.set_yticks(tick_pos)
    ax.set_yticklabels([f"pure {m_b1}", "0.25", "0.5", "0.75", f"pure {m_b0}"], fontsize=9)
    ax.set_xlabel(rf"$y_{{{m_a0}}}$ (M-site)", fontsize=13)
    ax.set_ylabel(rf"$y_{{{m_b0}}}$ (A-site)", fontsize=13)
    ax.set_title(rf"Miscibility map — {m_a0}–{m_a1} × {m_b0}–{m_b1} @ {int(ref_T)} K", fontsize=13)

    from matplotlib.patches import Patch

    legend_entries = [(0, "no solution"), (1, "single phase")] + [(_k, f"{_k} comp. sets (gap)") for _k in range(2, max_n + 1)]
    patches = [Patch(color=_colors[_k], label=_lbl) for _k, _lbl in legend_entries if _k in _colors]
    if patches:
        ax.legend(handles=patches, loc="upper right", fontsize=9, framealpha=0.85)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------
# Main plotting workflow
def _process_single_tdb(tdb_path: Path) -> None:
    """Process one TDB: compute G_mix, plot phase maps/GIFs for all mixable sections."""
    comp_name = tdb_path.parent.name
    print(f"Processing: {comp_name} / {tdb_path.name}")

    try:
        tdb = Database(str(tdb_path))
    except Exception as e:
        print(f"  Failed to load TDB: {e}")
        return

    metals = get_variable_elements(tdb, fixed_elements)
    phases = list(tdb.phases.keys())
    print(f"  Elements: {metals}  |  Phases: {phases}")

    # Detect per-sublattice structure for multi-sublattice phases (e.g. MAX).
    # Scan each phase independently so LIQUID (all metals on one sublattice) doesn't
    # collapse the per-phase sublattice structure of the structural phase.
    _metals_upper = {m.upper() for m in metals}
    _best_subl_metals: dict[int, list[str]] = {}
    for _pname in phases:
        if _pname not in tdb.phases:
            continue
        _phase_subl: dict[int, list[str]] = {}
        for _si, _subl in enumerate(tdb.phases[_pname].constituents):
            for _sp in _subl:
                if _sp.name in _metals_upper:
                    _phase_subl.setdefault(_si, [])
                    if _sp.name not in _phase_subl[_si]:
                        _phase_subl[_si].append(_sp.name)
        if len(_phase_subl) > len(_best_subl_metals):
            _best_subl_metals = _phase_subl

    # Build sections_to_plot: each entry is (metals_for_section, fixed_sp, sublattice_label).
    # Single-sublattice phases produce one unlabelled section.
    # Multi-sublattice phases with ≥2 metals on multiple sublattices (e.g. 2+2 MAX)
    # produce one section per mixable sublattice so both compositional axes are plotted.
    sections_to_plot: list[tuple[list[str], dict[str, float], str]] = []

    if len(_best_subl_metals) > 1:
        _split_phase = next(
            p
            for p in phases
            if p in tdb.phases
            and {
                si: [sp.name for sp in subl if sp.name in _metals_upper]
                for si, subl in enumerate(tdb.phases[p].constituents)
                if any(sp.name in _metals_upper for sp in subl)
            }.keys()
            == _best_subl_metals.keys()
        )
        _ratios = [float(r) for r in tdb.phases[_split_phase].sublattices]
        _total = sum(_ratios)
        _subl_letter = {0: "a", 1: "b", 2: "c", 3: "d"}

        for _target_si, _target_metals in sorted(_best_subl_metals.items()):
            if len(_target_metals) < 2:
                continue
            # Overall fracs for all other sublattices (held at equal fill within each).
            _sec_fixed: dict[str, float] = {}
            for _si, _subl in enumerate(tdb.phases[_split_phase].constituents):
                if _si == _target_si:
                    continue
                _occ = [sp.name for sp in _subl if sp.name != "VA"]
                for _name in _occ:
                    _sec_fixed[_name.title()] = _sec_fixed.get(_name.title(), 0.0) + _ratios[_si] / _total / len(_occ)
            _letter = _subl_letter.get(_target_si, str(_target_si))
            sections_to_plot.append((_target_metals, _sec_fixed, _letter))

        if not sections_to_plot:
            # All sublattices have only 1 metal; fall back to the largest.
            _primary_si = max(_best_subl_metals, key=lambda k: len(_best_subl_metals[k]))
            _sec_fixed = {}
            for _si, _subl in enumerate(tdb.phases[_split_phase].constituents):
                if _si == _primary_si:
                    continue
                _occ = [sp.name for sp in _subl if sp.name != "VA"]
                for _name in _occ:
                    _sec_fixed[_name.title()] = _sec_fixed.get(_name.title(), 0.0) + _ratios[_si] / _total / len(_occ)
            sections_to_plot.append((_best_subl_metals[_primary_si], _sec_fixed, _subl_letter.get(_primary_si, str(_primary_si))))

        print(
            f"  Multi-sublattice: {len(sections_to_plot)} section(s) "
            f"({', '.join(f'site-{lbl}: {m}' for m, _, lbl in sections_to_plot)})"
        )
    else:
        _sec_fixed = (
            {el.title(): (1.0 - metal_fraction) / max(len(fixed_elements), 1) for el in fixed_elements} if fixed_elements else {}
        )
        sections_to_plot.append((metals, _sec_fixed, ""))

    comp_out = output_dir / comp_name
    comp_out.mkdir(parents=True, exist_ok=True)

    _add_label = len(sections_to_plot) > 1
    T_list = [int(T) for T in temperature_values(t_step)]

    for _sec_metals, _fixed_sp, _sec_label in sections_to_plot:
        metals_title = [m.title() for m in _sec_metals]
        name_str = "".join(metals_title) + (f"_site{_sec_label}" if _add_label else "")

        if len(_sec_metals) == 2:
            ge_path = comp_out / f"{name_str}_Gibbs_Energy.png"
            gmx_path = comp_out / f"{name_str}_Gibbs_Mixing.png"
            pd_path = comp_out / f"{name_str}_Phase_Diagram.png"

            if not (skip and ge_path.exists()):
                viz.plot_gibbs_energy(
                    tdb=tdb,
                    metals=metals_title,
                    phase=phases[0],
                    fixed_species=_fixed_sp,
                    temperatures=T_list,
                    output_path=ge_path,
                )
                print(f"  Gibbs energy: {ge_path.name}")

            if not (skip and gmx_path.exists()):
                viz.plot_gibbs_mixing(
                    tdb=tdb,
                    metals=metals_title,
                    phase=phases[0],
                    fixed_species=_fixed_sp,
                    temperatures=T_list,
                    output_path=gmx_path,
                )
                print(f"  Gibbs mixing: {gmx_path.name}")

            if not (skip and pd_path.exists()):
                viz.plot_binary_phase_diagram(
                    tdb=tdb,
                    metals=metals_title,
                    phases=phases,
                    fixed_species=_fixed_sp,
                    temperature_range=(300, 4500, 50),
                    output_path=pd_path,
                )
                print(f"  Phase diagram: {pd_path.name}")

        elif len(_sec_metals) >= 3:
            n_label = f"{len(_sec_metals)}-component"
            per_t_dir = comp_out / "per_temperature"
            per_t_dir.mkdir(exist_ok=True)
            out_path = comp_out / f"{name_str}_phase_map.png"
            data_dir = comp_out / "gmix_data" / tdb_path.stem
            plotted = plot_phase_overlay(tdb, _sec_metals, phases, out_path, per_t_dir=per_t_dir, data_dir=data_dir)
            if plotted:
                print(f"  {n_label} phase map: {out_path.name}")
            if make_gif:
                gif_name = f"{name_str}_phase_evolution.gif"
                make_phase_gif(tdb, _sec_metals, phases, comp_out / gif_name, data_dir=data_dir)
        else:
            print(f"  Skipping section {_sec_label!r}: {len(_sec_metals)} variable element(s) (need ≥2)")

    # 2-D (y_a × y_b) map — only for 2+2 systems (each mixing sublattice has exactly 2 metals)
    if plot_2d_map and len(_best_subl_metals) == 2 and all(len(v) == 2 for v in _best_subl_metals.values()):
        _map_temps = map_2d_temperatures if map_2d_temperatures else [(t_start + t_end) / 2]
        for _map_T in _map_temps:
            _t_suffix = f"_T{int(_map_T)}K" if len(_map_temps) > 1 else ""
            map_path = comp_out / f"{comp_name}_2d_phase_map{_t_suffix}.png"
            if not (skip and map_path.exists()):
                try:
                    _plot_2d_phase_map(
                        tdb=tdb,
                        subl_metals_by_index=_best_subl_metals,
                        split_phase=_split_phase,
                        ratios=_ratios,
                        out_path=map_path,
                        ref_T=float(_map_T),
                    )
                    print(f"  2-D phase map: {map_path.name}")
                except Exception as exc:
                    print(f"  2-D phase map failed (T={int(_map_T)} K): {exc}")


def run_phase_plotting() -> None:
    tdb_files = sorted(p for p in comps_dir.rglob("*.tdb") if p.parent.parent == comps_dir)
    if selected_systems is not None:
        tdb_files = [p for p in tdb_files if p.parent.name in selected_systems]
    if not tdb_files:
        print(f"No selected TDB files found under {comps_dir}")
        return
    print(f"Found {len(tdb_files)} selected TDB files\n")

    if n_workers > 1:
        import multiprocessing
        from concurrent.futures import ProcessPoolExecutor, as_completed

        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as pool:
            futs = {pool.submit(_process_single_tdb, p): p for p in tdb_files}
            for fut in as_completed(futs):
                try:
                    fut.result()
                except Exception as exc:
                    print(f"  Error processing {futs[fut].name}: {exc}")
    else:
        for tdb_path in tdb_files:
            _process_single_tdb(tdb_path)

    print("\nDone.")


# Helpers
# ------------------------------------------------------------------
def load_font(size: int):
    try:
        return ImageFont.load_default(size=size)
    except TypeError:
        return ImageFont.load_default()


def parse_elements(gif_path: Path) -> list[str]:
    """Extract element list from filename.

    Example:
        CrHfNb_phase_evolution_clean.gif -> ['Cr', 'Hf', 'Nb']
    """
    stem = gif_path.stem.replace("_phase_evolution_clean", "").replace("_phase_evolution", "")
    return re.findall(r"[A-Z][a-z]?", stem)


def overlay_element_triangle(
    img: Image.Image,
    elements: list[str],
    panel_w: int,
    panel_h: int,
) -> Image.Image:
    """Draw element labels in the top-right of panel."""
    if len(elements) != 3:
        return img

    draw = ImageDraw.Draw(img)
    font = load_font(11)

    cx = panel_w - 28
    cy = 14

    positions = {
        elements[2]: (cx, cy),  # top
        elements[0]: (cx - 16, cy + 16),  # bottom-left
        elements[1]: (cx + 16, cy + 16),  # bottom-right
    }

    for el, (x, y) in positions.items():
        draw.text((x + 1, y + 1), el, fill=(0, 0, 0), font=font, anchor="mm")
        draw.text((x, y), el, fill=(255, 255, 255), font=font, anchor="mm")

    return img


def get_gif_frame(reader: Image.Image, frame_index: int) -> Image.Image:
    """Get GIF frame safely using PIL.

    If requested frame is beyond available frames, use the final frame.
    """
    max_frame = getattr(reader, "n_frames", 1) - 1
    reader.seek(min(frame_index, max_frame))
    return reader.convert("RGB")


# ------------------------------------------------------------------
# Main writer
# ------------------------------------------------------------------
def write_grid(gif_paths: list[Path], out_mp4: Path, label: str) -> None:
    if not shutil.which("ffmpeg"):
        print(f"  Skipping grid MP4 ({label}): ffmpeg not found on PATH")
        return
    n = len(gif_paths)

    nc = n_cols if n_cols is not None else math.ceil(math.sqrt(n))
    nr = math.ceil(n / nc)

    gw = nc * panel_w + cbar_w
    gh = nr * panel_h + header_h
    cbar_h = nr * panel_h

    print(f"\n{label}: {n} GIFs  grid {nc}×{nr}  {gw}×{gh}px")

    # Open GIFs with PIL
    readers: list[Image.Image] = []
    n_frames_list: list[int] = []

    for p in gif_paths:
        im = Image.open(p)
        nf = getattr(im, "n_frames", 1)
        readers.append(im)
        n_frames_list.append(nf)

    unique_counts = sorted(set(n_frames_list))
    expected_frames = len(temperatures)

    print(f"  frame counts found: {unique_counts}")
    print(f"  expected frames from temperature range: {expected_frames}")

    if len(unique_counts) != 1:
        # Mixed frame counts are expected when binary and ternary systems appear in the
        # same grid: each produces the same temperature range but section-based binary
        # systems may differ. get_gif_frame() already holds the last frame for shorter GIFs.
        print(f"  Note: mixed frame counts {unique_counts}; shorter GIFs hold last frame.")

    # Use expected temperature frames unless every GIF is shorter
    n_frames = min(expected_frames, max(n_frames_list))

    print(f"  using {n_frames} frames")

    # Colorbar strip
    cbar_arr = np.zeros((cbar_h, cbar_w, 3), dtype=np.uint8)

    for row_px in range(cbar_h):
        frac = 1.0 - row_px / cbar_h
        rgba = cmap(frac)
        cbar_arr[row_px, :] = [
            int(rgba[0] * 255),
            int(rgba[1] * 255),
            int(rgba[2] * 255),
        ]

    ffmpeg_cmd = [
        "ffmpeg",
        "-y",
        "-f",
        "rawvideo",
        "-vcodec",
        "rawvideo",
        "-s",
        f"{gw}x{gh}",
        "-pix_fmt",
        "rgb24",
        "-r",
        str(fps),
        "-i",
        "-",
        "-vcodec",
        "libx264",
        "-crf",
        "23",
        "-pix_fmt",
        "yuv420p",
        str(out_mp4),
    ]

    proc = subprocess.Popen(
        ffmpeg_cmd,
        stdin=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
    )

    if proc.stdin is None:
        raise RuntimeError("Could not open ffmpeg stdin.")

    try:
        for f in range(n_frames):
            T = temperatures[f] if f < len(temperatures) else t_end_gif

            if f % 50 == 0:
                print(f"  Frame {f}/{n_frames}  T={int(T)} K")

            canvas = np.full((gh, gw, 3), bg_color, dtype=np.uint8)

            # Header
            rgba = cmap(norm(T))
            hdr_color = [
                int(rgba[0] * 255),
                int(rgba[1] * 255),
                int(rgba[2] * 255),
            ]

            canvas[:header_h, :] = hdr_color

            hdr_img = Image.fromarray(canvas[:header_h].copy())
            draw = ImageDraw.Draw(hdr_img)

            draw.text(
                (gw // 2, header_h // 2),
                f"{label}  |  T = {int(T)} K",
                fill=(255, 255, 255),
                anchor="mm",
                font=load_font(24),
            )

            canvas[:header_h] = np.array(hdr_img)

            # Panels
            for idx, (reader, gif_path) in enumerate(zip(readers, gif_paths, strict=False)):
                row = idx // nc
                col = idx % nc

                els = parse_elements(gif_path)

                try:
                    img = get_gif_frame(reader, f)
                    img = img.resize((panel_w, panel_h), Image.LANCZOS)
                    img = overlay_element_triangle(img, els, panel_w, panel_h)
                    panel = np.array(img)

                except Exception:
                    panel = np.full(
                        (panel_h, panel_w, 3),
                        bg_color,
                        dtype=np.uint8,
                    )

                y0 = header_h + row * panel_h
                x0 = col * panel_w

                canvas[y0 : y0 + panel_h, x0 : x0 + panel_w] = panel

            # Grid lines
            for row in range(nr):
                for col in range(nc):
                    y0 = header_h + row * panel_h
                    x0 = col * panel_w

                    canvas[y0, x0 : x0 + panel_w] = [80, 80, 80]
                    canvas[y0 + panel_h - 1, x0 : x0 + panel_w] = [80, 80, 80]
                    canvas[y0 : y0 + panel_h, x0] = [80, 80, 80]
                    canvas[y0 : y0 + panel_h, x0 + panel_w - 1] = [80, 80, 80]

            # Colorbar
            canvas[header_h : header_h + cbar_h, nc * panel_w :] = cbar_arr

            marker_y = header_h + int((1.0 - norm(T)) * cbar_h)
            marker_y = max(header_h, min(header_h + cbar_h - 1, marker_y))

            canvas[marker_y - 1 : marker_y + 2, nc * panel_w :] = [255, 255, 255]
            canvas[marker_y, nc * panel_w :] = [0, 0, 0]

            proc.stdin.write(canvas.tobytes())

    finally:
        proc.stdin.close()
        proc.wait()

        for r in readers:
            r.close()

    print(f"  Saved: {out_mp4.name}  ({out_mp4.stat().st_size / 1e6:.1f} MB)")


# ------------------------------------------------------------------


# Main grid-compilation workflow
def run_phase_grid_compilation() -> None:
    # ------------------------------------------------------------------
    all_gifs = sorted(gif_dir.rglob("*_phase_evolution_clean.gif"))
    if selected_systems is not None:
        all_gifs = [p for p in all_gifs if p.parent.name in selected_systems]

    print(f"Found {len(all_gifs)} selected clean GIFs")

    if not all_gifs:
        print("No clean GIFs found; enable phase plotting first or provide cached GIFs.")
        return

    groups: dict[int, list[Path]] = defaultdict(list)

    for p in all_gifs:
        els = parse_elements(p)
        groups[len(els)].append(p)

    size_names = {
        2: "binary",
        3: "ternary",
        4: "quaternary",
        5: "quinary",
        6: "senary",
        7: "septenary",
        8: "octonary",
        9: "nonary",
        10: "denary",
    }

    # ------------------------------------------------------------------
    # ------------------------------------------------------------------
    for n_el in sorted(groups.keys()):
        gifs = sorted(groups[n_el])
        size_label = size_names.get(n_el, f"{n_el}-component")
        mp4_out = gif_dir / f"grid_{size_label}.mp4"

        write_grid(gifs, mp4_out, size_label)

    print("\nAll grid videos saved.")


if run_phase_plots:
    run_phase_plotting()
if run_phase_grid:
    run_phase_grid_compilation()
if not run_phase_plots and not run_phase_grid:
    print("Phase plotting and grid compilation are both disabled.")
