# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Veronica Massara
"""Extra coverage for freelattice.engine: mid-surface, density grading,
grid-size estimate and edge cases (density at the 10% / 70% limits,
cells larger than the part).

Kept in a separate file from test_engine.py so it does not collide with
open pull requests that edit that file.

The pipeline tests here shift the grid off the part faces on purpose: the
case "part face lying exactly on grid nodes" is a separate problem, tested
in test_engine.py (test_grid_aligned_faces_give_manifold_mesh, PR #5).
"""

import numpy as np
import pytest

from freelattice import engine

TYPES = list(engine.TPMS.keys())

# Grid offset (mm) that keeps the demo-box faces off the grid nodes.
_OFF_NODE = 0.13


# ----------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------

def _edge_counts(T):
    E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    E = np.sort(E, axis=1)
    _, counts = np.unique(E, axis=0, return_counts=True)
    return counts


def _tri_areas(V, T):
    P = V[T]
    return 0.5 * np.linalg.norm(
        np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1)


def _box_grid(side, s):
    n = int(round((side + 4 * s) / s)) + 1
    ax = np.linspace(-side / 2 - 2 * s + _OFF_NODE,
                     side / 2 + 2 * s + _OFF_NODE, n, dtype=np.float32)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    return ax, X, Y, Z


def _box_field(tpms, side, cell, shell, s, rho_ext, rho_int=None):
    """Demo box field built the way commands.generate() builds it,
    including the optional skin -> core density grading."""
    ax, X, Y, Z = _box_grid(side, s)
    sdf = engine.sdf_box_demo(X, Y, Z, side)
    t_ext = engine.density_to_isovalue(rho_ext, tpms)
    if rho_int is None:
        thickness = t_ext
    else:
        t_int = engine.density_to_isovalue(rho_int, tpms)
        sdf_pos = np.maximum(sdf, 0.0)
        u = engine.smoothstep(sdf_pos / float(sdf_pos.max()))
        thickness = (t_ext + (t_int - t_ext) * u).astype(np.float32)
    gy = engine.tpms_field(X, Y, Z, cell, thickness, tpms)
    F = engine.final_field(sdf, gy, shell, 0.5).astype(np.float32)
    F += np.float32(1.0e-4) * s
    return ax, X, Y, Z, F


def _mesh(ax, F, s):
    tris = engine.marching_tetrahedra(ax, ax, ax, F)
    V, T = engine.weld_vertices(tris, s * 1e-3)
    return engine.clean_mesh(V, T)


def _solid_fraction_in_box(X, Y, Z, F, side):
    inside = ((np.abs(X) < side / 2) & (np.abs(Y) < side / 2) &
              (np.abs(Z) < side / 2))
    return float((F[inside] > 0).mean())


# ----------------------------------------------------------------------
# estimate_points: must match the grid generate() really allocates
# ----------------------------------------------------------------------

def _allocated_points(bb_min, bb_max, s):
    pad = 2 * s
    n = 1
    for a in range(3):
        n *= len(engine._axis_samples(bb_min[a] - pad, bb_max[a] + pad, s))
    return n


def test_estimate_points_regression_exact_multiple_extent():
    """Bug: on the z axis the padded extent is exactly 24 spacings; the
    old formula got 24.000000000000004 (-> 26 planes) while the real grid
    got 23.999999999999996 (-> 25 planes), so the dialog over-estimated
    the grid by one plane."""
    bb_min, bb_max, s = (-6.1, 32.3, -32.9), (1.9, 42.3, -18.9), 0.7
    assert (engine.estimate_points(bb_min, bb_max, s) ==
            _allocated_points(bb_min, bb_max, s) == 17 * 20 * 25)


def test_estimate_points_matches_allocated_grid():
    rng = np.random.default_rng(1)
    for _ in range(3000):
        s = float(rng.choice([0.05, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.7,
                              1.0]))
        dec = int(rng.integers(0, 3))
        lo = np.round(rng.uniform(-50, 50, 3), dec)
        hi = lo + np.round(rng.uniform(0.1, 80, 3), dec)
        bb_min, bb_max = tuple(lo.tolist()), tuple(hi.tolist())
        assert (engine.estimate_points(bb_min, bb_max, s) ==
                _allocated_points(bb_min, bb_max, s)), (bb_min, bb_max, s)


def test_estimate_points_minimum_and_scaling():
    # parts much smaller than the spacing still get 8 samples per axis
    assert engine.estimate_points((0, 0, 0), (0.01, 0.01, 0.01), 1.0) == 512
    # halving the spacing roughly multiplies the points by 8
    big = engine.estimate_points((0, 0, 0), (40, 40, 40), 0.25)
    small = engine.estimate_points((0, 0, 0), (40, 40, 40), 0.5)
    assert 7.0 < big / small < 8.5


# ----------------------------------------------------------------------
# mid-surface (FEM export)
# ----------------------------------------------------------------------

# Area of the nodal surface g = 0 per cubic cell, divided by L^2.
# Measured with this engine at spacing L/40 (converged within ~0.3%);
# the gyroid value matches the classic ~3.09 for the gyroid surface.
_MID_AREA_PER_CELL = {"gyroid": 3.09, "schwarz_p": 2.35, "diamond": 3.84}


@pytest.mark.parametrize("tpms", TYPES)
def test_mid_surface_is_the_tpms_mid_surface(tpms):
    L, s = 10.0, 0.5
    V, T = engine.mid_surface((0, 0, 0), (2 * L, 2 * L, 2 * L), L, s,
                              tpms_type=tpms)
    assert len(T) > 0

    # every vertex lies on g = 0 (distance ~ |g| / |grad g| << spacing)
    k = 2 * np.pi / L
    g = engine.TPMS[tpms]["g"](k * V[:, 0], k * V[:, 1], k * V[:, 2])
    dist = np.abs(g) / (k * engine.TPMS[tpms]["c_forma"])
    assert dist.max() < 0.25 * s

    # single wall: no edge shared by more than two triangles
    assert _edge_counts(T).max() <= 2

    # area inside the 2x2x2-cell box matches the surface of this TPMS
    cen = V[T].mean(axis=1)
    inside = np.all((cen >= 0) & (cen <= 2 * L), axis=1)
    area = _tri_areas(V, T)[inside].sum() / (8 * L * L)
    assert area == pytest.approx(_MID_AREA_PER_CELL[tpms], rel=0.03)


@pytest.fixture(scope="module")
def sphere_part():
    """Tessellated sphere (r = 6 mm), standing in for Shape.tessellate()."""
    r = 6.0
    ax = np.linspace(-8, 8, 57, dtype=np.float32)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    F = (r - np.sqrt(X * X + Y * Y + Z * Z)).astype(np.float32)
    P, Fc = _mesh(ax, F, float(ax[1] - ax[0]))
    return r, P, Fc


@pytest.mark.parametrize("tpms", TYPES)
def test_mid_surface_clipped_to_part_has_no_skin_patches(tpms, sphere_part):
    """Regression: clipping used to set g = +1000 outside the part, so
    wherever g < 0 just inside the skin the marching also extracted a
    spurious surface ALONG the part skin (17-30% of the area, up to
    1.3 mm off g = 0) that went into the FEM shell mesh. Clipped to a
    sphere, the mid-surface must be the g = 0 surface only, nothing
    outside the part, and the same area as the unclipped mid-surface
    cut exactly at the sphere."""
    r, P, Fc = sphere_part
    L, s = 5.0, 0.4
    bb = (-r, -r, -r), (r, r, r)
    V, T = engine.mid_surface(bb[0], bb[1], L, s, Fc, P, tpms_type=tpms)
    assert len(T) > 0

    k = 2 * np.pi / L
    g = engine.TPMS[tpms]["g"](k * V[:, 0], k * V[:, 1], k * V[:, 2])
    dist = np.abs(g) / (k * engine.TPMS[tpms]["c_forma"])
    assert dist.max() < 0.25 * s, "vertices off the g = 0 surface"

    cen = V[T].mean(axis=1)
    assert np.linalg.norm(cen, axis=1).max() < r + s

    Vu, Tu = engine.mid_surface(bb[0], bb[1], L, s, tpms_type=tpms)
    cu = Vu[Tu].mean(axis=1)
    exact = _tri_areas(Vu, Tu)[np.linalg.norm(cu, axis=1) < r].sum()
    assert _tri_areas(V, T).sum() == pytest.approx(exact, rel=0.05)


def test_mid_surface_cell_much_larger_than_part_without_surface():
    """Schwarz P: g = 3 at the origin, so a 60 mm cell centred on a 10 mm
    part has no mid-surface inside it. Current behaviour: a clear
    RuntimeError (shown to the user), not a crash elsewhere."""
    with pytest.raises(RuntimeError, match="Nessuna superficie"):
        engine.mid_surface((-5, -5, -5), (5, 5, 5), 60.0, 0.5,
                           tpms_type="schwarz_p")


def test_mid_surface_no_surface_inside_part_raises():
    """g = 0 crosses the grid but not the part (small sphere at a gyroid
    maximum, large bounding box): clear RuntimeError instead of an empty
    mesh that would fail later in export_fem()."""
    L = 40.0
    c = np.array([25.0, 25.0, 25.0])          # g = +1.5 here
    ax = np.linspace(-2, 2, 33, dtype=np.float32)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    F = (1.0 - np.sqrt(X * X + Y * Y + Z * Z)).astype(np.float32)
    P, Fc = _mesh(ax, F, 0.125)
    P = P + c
    with pytest.raises(RuntimeError, match="Nessuna superficie"):
        engine.mid_surface(tuple(c - 8), tuple(c + 8), L, 0.5, Fc, P,
                           tpms_type="gyroid")


def test_mid_surface_cell_much_larger_than_part_with_surface():
    # the gyroid passes through the origin: a large cell still gives a
    # (nearly flat) piece of surface
    V, T = engine.mid_surface((-5, -5, -5), (5, 5, 5), 60.0, 0.5,
                              tpms_type="gyroid")
    assert len(T) > 0
    assert _edge_counts(T).max() <= 2


# ----------------------------------------------------------------------
# grading: wall thickness as a field
# ----------------------------------------------------------------------

def test_smoothstep_shape():
    x = np.linspace(-1, 2, 301)
    y = engine.smoothstep(x)
    assert y[x <= 0].max() == 0.0 and y[x >= 1].min() == 1.0
    assert np.all(np.diff(y) >= 0)
    assert engine.smoothstep(0.5) == pytest.approx(0.5)


@pytest.mark.parametrize("tpms", TYPES)
def test_tpms_field_constant_array_equals_scalar(tpms):
    ax = np.linspace(0, 10, 24, dtype=np.float32)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    t = engine.density_to_isovalue(0.3, tpms)
    a = engine.tpms_field(X, Y, Z, 10.0, t, tpms)
    b = engine.tpms_field(X, Y, Z, 10.0, np.full(X.shape, t, np.float32),
                          tpms)
    assert np.allclose(a, b, rtol=1e-5, atol=1e-6)


def test_tpms_field_zero_thickness_is_finite():
    ax = np.linspace(0, 10, 12)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    f = engine.tpms_field(X, Y, Z, 10.0, np.zeros(X.shape), "gyroid")
    assert np.all(np.isfinite(f))
    # zero thickness is clamped to 1e-6: material only where |g| < 1e-6,
    # i.e. on isolated nodes that fall exactly on g = 0
    assert (f > 0).mean() < 0.01


@pytest.mark.parametrize("tpms", TYPES)
def test_graded_thickness_gives_local_density(tpms):
    """Thickness field: 15% for one cell, linear ramp over two cells, 55%
    for one cell. Each constant end cell must have its calibrated
    density, and the ramp must sit in between."""
    L, n = 10.0, 48
    rho_a, rho_b = 0.15, 0.55
    t_a = engine.density_to_isovalue(rho_a, tpms)
    t_b = engine.density_to_isovalue(rho_b, tpms)
    xs = (np.arange(4 * n) + 0.5) * L / n
    ys = (np.arange(n) + 0.5) * L / n
    X, Y, Z = np.meshgrid(xs, ys, ys, indexing="ij")
    u = np.clip((X - L) / (2 * L), 0.0, 1.0)
    f = engine.tpms_field(X, Y, Z, L, t_a + (t_b - t_a) * u, tpms)
    solid = f > 0
    assert solid[:n].mean() == pytest.approx(rho_a, abs=0.01)
    assert solid[-n:].mean() == pytest.approx(rho_b, abs=0.01)
    assert rho_a + 0.05 < solid[n:3 * n].mean() < rho_b - 0.05


@pytest.mark.parametrize("tpms", TYPES)
def test_generate_style_grading_on_demo_box(tpms):
    """Skin -> core grading as commands.generate() does it: closed mesh,
    and the solid fraction lies between the uniform-skin and the
    uniform-core lattices."""
    side, cell, shell, s = 16.0, 8.0, 1.0, 0.4
    rho_ext, rho_int = 0.60, 0.20
    ax, X, Y, Z, F = _box_field(tpms, side, cell, shell, s, rho_ext, rho_int)
    V, T = _mesh(ax, F, s)
    assert np.all(_edge_counts(T) == 2), "mesh has open/non-manifold edges"
    assert engine._signed_volume(V, T) > 0

    graded = _solid_fraction_in_box(X, Y, Z, F, side)
    _, _, _, _, F_ext = _box_field(tpms, side, cell, shell, s, rho_ext)
    _, _, _, _, F_int = _box_field(tpms, side, cell, shell, s, rho_int)
    assert (_solid_fraction_in_box(X, Y, Z, F_int, side) < graded <
            _solid_fraction_in_box(X, Y, Z, F_ext, side))


# ----------------------------------------------------------------------
# edge cases: density limits, cells larger than the part
# ----------------------------------------------------------------------

@pytest.mark.parametrize("tpms", TYPES)
@pytest.mark.parametrize("rho", [engine.RHO_MIN, engine.RHO_MAX])
def test_measured_density_at_recommended_limits(tpms, rho):
    L, n = 10.0, 72
    ax = (np.arange(n, dtype=np.float64) + 0.5) * L / n
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    t = engine.density_to_isovalue(rho, tpms)
    assert engine.TPMS[tpms]["cal_t"][0] <= t <= engine.TPMS[tpms]["cal_t"][-1]
    f = engine.tpms_field(X, Y, Z, L, t, tpms)
    assert float((f > 0).mean()) == pytest.approx(rho, abs=0.01)


# Thin 10% walls (0.16-0.25 mm on a 6 mm cell) sampled at 0.4 mm put
# field values within the weld tolerance of grid nodes INSIDE the lattice,
# not only on grid-aligned part faces: weld_vertices() then merges
# vertices of different edges and gyroid/diamond get 12 edges shared by
# 4 faces. Same root cause as PR #5 (edge vertices clamped away from the
# nodes, engine._T_EDGE_MIN), which fixes it; until that is merged the
# case is an expected failure (not strict: Schwarz P already passes).
# Once PR #5 is in, the condition is False and the case runs normally.
_THIN_WALL_FIX = hasattr(engine, "_T_EDGE_MIN")


@pytest.mark.parametrize("tpms", TYPES)
@pytest.mark.parametrize("rho", [
    pytest.param(engine.RHO_MIN, marks=pytest.mark.xfail(
        not _THIN_WALL_FIX, strict=False,
        reason="thin-wall vertices welded together; fixed by PR #5")),
    engine.RHO_MAX,
])
def test_demo_box_at_density_limits_is_closed(tpms, rho):
    side, cell, shell, s = 12.0, 6.0, 1.0, 0.4
    ax, X, Y, Z, F = _box_field(tpms, side, cell, shell, s, rho)
    V, T = _mesh(ax, F, s)
    assert np.all(_edge_counts(T) == 2), "mesh has open/non-manifold edges"
    assert engine._signed_volume(V, T) > 0


@pytest.mark.parametrize("tpms", TYPES)
def test_demo_box_solid_fraction_at_density_limits(tpms):
    side, cell, shell, s = 12.0, 6.0, 1.0, 0.4
    frac = []
    for rho in (engine.RHO_MIN, engine.RHO_MAX):
        _, X, Y, Z, F = _box_field(tpms, side, cell, shell, s, rho)
        frac.append(_solid_fraction_in_box(X, Y, Z, F, side))
    shell_only = 1.0 - ((side - 2 * shell) / side) ** 3
    assert shell_only < frac[0] < frac[1] < 1.0


@pytest.mark.parametrize("tpms", TYPES)
@pytest.mark.parametrize("cell", [30.0, 60.0])
def test_demo_box_with_cell_larger_than_part(tpms, cell):
    """Cell 1.5x and 3x the part: still a closed, outward mesh, at least
    the shell volume and never more than the full box."""
    side, shell, s = 16.0, 1.0, 0.5
    ax, X, Y, Z, F = _box_field(tpms, side, cell, shell, s, 0.30)
    V, T = _mesh(ax, F, s)
    assert np.all(_edge_counts(T) == 2), "mesh has open/non-manifold edges"
    frac = engine._signed_volume(V, T) / side ** 3
    shell_only = 1.0 - ((side - 2 * shell) / side) ** 3
    assert shell_only - 0.02 < frac < 1.0
