# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Veronica Massara
"""Unit tests for freelattice.engine (no FreeCAD required).

Run with:  python -m pytest -q
"""

import math

import numpy as np
import pytest

from freelattice import engine

TYPES = list(engine.TPMS.keys())


# ----------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------

def _grid(lo, hi, n):
    ax = np.linspace(lo, hi, n, dtype=np.float32)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    return ax, X, Y, Z


def _edge_counts(T):
    E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    E = np.sort(E, axis=1)
    _, counts = np.unique(E, axis=0, return_counts=True)
    return counts


def _mesh_from_field(ax, F, spacing):
    tris = engine.marching_tetrahedra(ax, ax, ax, F)
    V, T = engine.weld_vertices(tris, spacing * 1e-3)
    return engine.clean_mesh(V, T)


# ----------------------------------------------------------------------
# calibration tables
# ----------------------------------------------------------------------

@pytest.mark.parametrize("tpms", TYPES)
def test_calibration_tables_are_monotonic(tpms):
    d = engine.TPMS[tpms]
    t = np.asarray(d["cal_t"])
    rho = np.asarray(d["cal_rho"])
    assert len(t) == len(rho)
    assert np.all(np.diff(t) > 0)
    assert np.all(np.diff(rho) > 0)
    assert 0.0 < rho[0] < 0.1
    assert rho[-1] == pytest.approx(1.0)


@pytest.mark.parametrize("tpms", TYPES)
@pytest.mark.parametrize("rho", [0.10, 0.25, 0.40, 0.55, 0.70])
def test_density_isovalue_round_trip(tpms, rho):
    t = engine.density_to_isovalue(rho, tpms)
    assert engine.isovalue_to_density(t, tpms) == pytest.approx(rho, abs=1e-9)


@pytest.mark.parametrize("tpms", TYPES)
@pytest.mark.parametrize("rho", [0.15, 0.30, 0.50])
def test_measured_density_matches_calibration(tpms, rho):
    """Volume fraction of the two-sheet field over one periodic cell
    must match the calibrated target (tables were measured on 220^3)."""
    L, n = 10.0, 72
    ax = (np.arange(n, dtype=np.float64) + 0.5) * L / n
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    t = engine.density_to_isovalue(rho, tpms)
    f = engine.tpms_field(X, Y, Z, L, t, tpms)
    assert float((f > 0).mean()) == pytest.approx(rho, abs=0.01)


# ----------------------------------------------------------------------
# wall thickness / printability
# ----------------------------------------------------------------------

@pytest.mark.parametrize("tpms", TYPES)
def test_wall_thickness_round_trip(tpms):
    for cell in (4.0, 8.0, 15.0):
        for w in (0.2, 0.4, 1.0):
            t = engine.isovalue_from_thickness(w, cell, tpms)
            assert engine.wall_thickness_mm(t, cell, tpms) == pytest.approx(w)


@pytest.mark.parametrize("tpms", TYPES)
def test_min_printable_density_trends(tpms):
    # bigger nozzle -> thicker minimum wall -> higher minimum density
    assert (engine.min_printable_density(8.0, 0.6, tpms) >
            engine.min_printable_density(8.0, 0.4, tpms))
    # bigger cell -> same wall is a smaller fraction -> lower min density
    assert (engine.min_printable_density(12.0, 0.4, tpms) <
            engine.min_printable_density(6.0, 0.4, tpms))


@pytest.mark.parametrize("tpms", TYPES)
def test_recommended_spacing_bounds(tpms):
    for cell in (3.0, 8.0, 20.0):
        for rho in (0.10, 0.30, 0.60):
            s = engine.recommended_spacing(cell, rho, tpms)
            assert 0.05 <= s <= cell / 15.0 + 1e-12


# ----------------------------------------------------------------------
# implicit field operators
# ----------------------------------------------------------------------

def test_smooth_max_bounds():
    rng = np.random.default_rng(0)
    a = rng.uniform(-2, 2, 1000)
    b = rng.uniform(-2, 2, 1000)
    k = 0.5
    s = engine.smooth_max(a, b, k)
    assert np.all(s >= np.maximum(a, b) - 1e-12)
    assert np.all(s <= np.maximum(a, b) + 0.25 * k + 1e-12)
    far = np.abs(a - b) >= k
    assert np.allclose(s[far], np.maximum(a, b)[far])
    assert np.array_equal(engine.smooth_max(a, b, 0.0), np.maximum(a, b))


def test_tpms_field_sign_matches_slab():
    ax, X, Y, Z = _grid(0, 10, 40)
    t = 0.4
    f = engine.tpms_field(X, Y, Z, 10.0, t, "gyroid")
    k = 2 * np.pi / 10.0
    g = engine.TPMS["gyroid"]["g"](k * X, k * Y, k * Z)
    assert np.array_equal(f > 0, np.abs(g) < t)


# ----------------------------------------------------------------------
# meshing pipeline
# ----------------------------------------------------------------------

def test_sphere_mesh_is_watertight_with_correct_volume():
    r, s = 5.0, 0.25
    n = int(round(14.0 / s)) + 1
    ax, X, Y, Z = _grid(-7, 7, n)
    F = (r - np.sqrt(X * X + Y * Y + Z * Z)).astype(np.float32)
    V, T = _mesh_from_field(ax, F, s)
    assert np.all(_edge_counts(T) == 2), "mesh has open/non-manifold edges"
    vol = engine._signed_volume(V, T)
    assert vol == pytest.approx(4.0 / 3.0 * math.pi * r ** 3, rel=0.03)


@pytest.mark.parametrize("tpms", TYPES)
def test_box_lattice_pipeline_watertight(tpms):
    """Demo box + shell + fillet + lattice, as commands.generate() does."""
    side, cell, rho, shell, s = 20.0, 10.0, 0.30, 1.0, 0.4
    n = int(round((side + 4 * s) / s)) + 1
    ax, X, Y, Z = _grid(-side / 2 - 2 * s, side / 2 + 2 * s, n)
    sdf = engine.sdf_box_demo(X, Y, Z, side)
    t = engine.density_to_isovalue(rho, tpms)
    gy = engine.tpms_field(X, Y, Z, cell, t, tpms)
    F = engine.final_field(sdf, gy, shell, r_blend=0.5).astype(np.float32)
    V, T = _mesh_from_field(ax, F, s)

    assert np.all(_edge_counts(T) == 2), "mesh has open/non-manifold edges"
    vol = engine._signed_volume(V, T)
    assert vol > 0, "normals point inwards"
    frac = vol / side ** 3
    # shell alone is ~27% of a 20 mm cube with 1 mm walls; infill adds rho
    # of the core volume -> expect roughly 0.27 + 0.73*0.30 ~= 0.49
    assert 0.35 < frac < 0.65


def _box_tris(side):
    """Closed, outward-oriented 12-triangle cube [0, side]^3."""
    P = np.array([[x, y, z] for x in (0.0, side) for y in (0.0, side)
                  for z in (0.0, side)])
    F = np.array([[0, 1, 3], [0, 3, 2], [4, 6, 7], [4, 7, 5],
                  [0, 4, 5], [0, 5, 1], [2, 3, 7], [2, 7, 6],
                  [0, 2, 6], [0, 6, 4], [1, 5, 7], [1, 7, 3]])
    return P, F


@pytest.mark.parametrize("tpms", TYPES)
@pytest.mark.parametrize("side,cell,rho,shell,s", [
    (20.0, 10.0, 0.30, 1.0, 0.5),   # case caught by the FreeCAD smoke test
    (30.0, 8.0, 0.40, 1.0, 0.6),
    (10.0, 5.0, 0.15, 0.5, 0.25),
])
def test_grid_aligned_faces_give_manifold_mesh(tpms, side, cell, rho,
                                               shell, s):
    """Real-part SDF path with the part faces AND the inner shell surface
    lying exactly on grid nodes (field == 0 on thousands of nodes): the
    mesh must still be a closed 2-manifold, with no two vertices closer
    than the weld tolerance (FreeCAD's Mesh.Mesh would merge them)."""
    from scipy.spatial import cKDTree

    P, F = _box_tris(side)
    pad = 2 * s
    x = engine._axis_samples(-pad, side + pad, s)
    occ = engine.occupancy_from_tris(P, F, x, x, x, s)
    band = min(max(2.5 * s, shell + 0.5 + 1.5 * s), 10 * s)
    sdf = engine.sdf_coarse(occ, s, band + 2 * s)
    sdf = engine.refine_band(P, F, x, x, x, sdf, band)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    t = engine.density_to_isovalue(rho, tpms)
    gy = engine.tpms_field(X, Y, Z, cell, t, tpms)
    field = engine.final_field(sdf, gy, shell, 0.5).astype(np.float32)
    assert np.count_nonzero(field == 0) > 0   # the hard case is exercised

    V, T = _mesh_from_field(x, field, s)
    assert np.all(_edge_counts(T) == 2), "mesh has open/non-manifold edges"
    assert len(cKDTree(V).query_pairs(s * 1e-3)) == 0
    assert engine._signed_volume(V, T) > 0

    # Hand-off to FreeCAD: after snapping and float32 conversion (FreeCAD
    # stores float32), no vertex collapses onto another, and on every axis
    # two coordinates are either identical or farther apart than FreeCAD's
    # 1e-6 point tolerance (keeps its point-merge ordering consistent).
    facets = np.array(engine.freecad_facets(V, T), dtype=np.float32)
    P32 = facets.reshape(-1, 3)
    assert len(np.unique(P32, axis=0)) == len(V)
    for a in range(3):
        u = np.unique(P32[:, a].astype(np.float64))
        assert np.diff(u).min() > 1e-6


def test_taubin_keeps_topology_and_volume():
    r, s = 5.0, 0.35
    n = int(round(14.0 / s)) + 1
    ax, X, Y, Z = _grid(-7, 7, n)
    F = (r - np.sqrt(X * X + Y * Y + Z * Z)).astype(np.float32)
    V, T = _mesh_from_field(ax, F, s)
    v0 = engine._signed_volume(V, T)
    V2 = engine.taubin(V, T, 8)
    assert V2.shape == V.shape
    assert engine._signed_volume(V2, T) == pytest.approx(v0, rel=0.02)


def test_clean_mesh_flips_inward_normals():
    r, s = 4.0, 0.4
    n = int(round(12.0 / s)) + 1
    ax, X, Y, Z = _grid(-6, 6, n)
    F = (r - np.sqrt(X * X + Y * Y + Z * Z)).astype(np.float32)
    V, T = _mesh_from_field(ax, F, s)
    V2, T2 = engine.clean_mesh(V, T[:, ::-1].copy())
    assert engine._signed_volume(V2, T2) > 0


def test_real_part_sdf_pipeline_on_sphere():
    """Same path commands.generate() uses for a real FreeCAD part
    (tessellation -> occupancy -> coarse SDF -> refined band), fed with
    a sphere mesh instead of Shape.tessellate()."""
    r = 5.0
    ax0, X0, Y0, Z0 = _grid(-7, 7, 57)
    F0 = (r - np.sqrt(X0 ** 2 + Y0 ** 2 + Z0 ** 2)).astype(np.float32)
    P, Fc = _mesh_from_field(ax0, F0, 0.25)

    s = 0.5
    x = engine._axis_samples(-r - 2 * s, r + 2 * s, s)
    occ = engine.occupancy_from_tris(P, Fc, x, x, x, s)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    exact = r - np.sqrt(X ** 2 + Y ** 2 + Z ** 2)
    inside = exact > s          # well inside / outside: parity must agree
    outside = exact < -s
    assert occ[inside].all() and not occ[outside].any()

    band = 2.5 * s
    sdf = engine.sdf_coarse(occ, s, band + 2 * s)
    refined = np.abs(sdf) <= band          # refine_band works on this set
    sdf = engine.refine_band(P, Fc, x, x, x, sdf, band)
    # inside the refined band the distance is exact (up to the 0.25 mm
    # faceting of the input sphere mesh)
    assert np.abs(sdf[refined] - exact[refined]).max() < 0.15
    # outside it the coarse EDT is within about one voxel
    assert np.abs(sdf[~refined] - exact[~refined]).max() < s + 0.15


# ----------------------------------------------------------------------
# FEM writers (pure python)
# ----------------------------------------------------------------------

def _tiny_mesh():
    V = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    T = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    return V, T


def test_write_inp(tmp_path):
    V, T = _tiny_mesh()
    p = tmp_path / "m.inp"
    engine._write_inp(V, T, str(p))
    lines = p.read_text().splitlines()
    assert lines[0] == "*NODE"
    assert sum(1 for l in lines if l.startswith("*ELEMENT")) == 1
    assert len(lines) == 1 + len(V) + 1 + len(T)


def test_write_msh(tmp_path):
    V, T = _tiny_mesh()
    p = tmp_path / "m.msh"
    engine._write_msh(V, T, str(p))
    txt = p.read_text()
    assert "$MeshFormat\n2.2 0 8" in txt
    assert "$Nodes\n4\n" in txt and "$Elements\n4\n" in txt


def test_quality_metrics_equilateral():
    V = np.array([[0, 0, 0], [1, 0, 0], [0.5, math.sqrt(3) / 2, 0]])
    q = engine._quality_numpy(V, np.array([[0, 1, 2]]))
    assert q["n_tri"] == 1
    assert q["ang_min"] == pytest.approx(60.0, abs=1e-6)
    assert q["ang_max"] == pytest.approx(60.0, abs=1e-6)
