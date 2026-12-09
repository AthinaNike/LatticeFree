# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Veronica Massara
"""Headless FreeCAD smoke tests. Skipped when FreeCAD is not importable
(e.g. plain `pip install pytest` environments); run in CI with the
conda-forge FreeCAD build."""

import numpy as np
import pytest

App = pytest.importorskip("FreeCAD")
Part = pytest.importorskip("Part")
Mesh = pytest.importorskip("Mesh")

from freelattice import engine  # noqa: E402


def test_engine_sees_freecad():
    assert engine._HAS_FREECAD


@pytest.mark.parametrize("tpms", list(engine.TPMS.keys()))
def test_lattice_in_real_box_is_a_valid_freecad_solid(tpms):
    """Part box -> tessellate -> SDF -> lattice -> Mesh: the result must
    be a closed, manifold FreeCAD mesh (what the slicer receives)."""
    side, cell, rho, shell, s = 20.0, 10.0, 0.30, 1.0, 0.5
    box = Part.makeBox(side, side, side)
    pts, fcs = box.tessellate(0.1)
    P = np.array([[p.x, p.y, p.z] for p in pts], dtype=np.float64)
    F = np.array(fcs, dtype=np.int64)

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

    tris = engine.marching_tetrahedra(x, x, x, field)
    V, T = engine.weld_vertices(tris, s * 1e-3)
    V, T = engine.clean_mesh(V, T)

    # 1) the engine's own mesh must already be a closed 2-manifold
    E = np.sort(np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]),
                axis=1)
    _, counts = np.unique(E, axis=0, return_counts=True)
    hist = dict(zip(*np.unique(counts, return_counts=True)))
    assert set(hist) == {2}, "engine mesh edge-use histogram: {}".format(hist)

    # 2) triangle-soup hand-off (FreeCAD merges points), as commands.py,
    #    then FreeCAD's own topology analysed with numpy
    m = Mesh.Mesh([[tuple(p) for p in V[tri]] for tri in T.tolist()])
    pts, fcs = m.Topology
    FP = np.array([[p.x, p.y, p.z] for p in pts])
    FT = np.array(fcs, dtype=np.int64)
    FE = np.sort(np.concatenate([FT[:, [0, 1]], FT[:, [1, 2]],
                                 FT[:, [2, 0]]]), axis=1)
    fu, fc = np.unique(FE, axis=0, return_counts=True)
    fhist = dict(zip(*np.unique(fc, return_counts=True)))
    bad = FP[np.unique(fu[fc != 2])] if np.any(fc != 2) else FP[:0]
    info = ("engine V={} F={} | FreeCAD P={} F={} edge-use={} "
            "solid={} nonman={} | first bad points: {}".format(
                len(V), len(T), m.CountPoints, m.CountFacets, fhist,
                m.isSolid(), m.hasNonManifolds(),
                np.round(bad[:6], 5).tolist()))
    print(info)
    assert m.CountFacets == len(T), info
    assert not m.hasNonManifolds(), info
    assert m.isSolid(), info
    assert 0.0 < m.Volume < side ** 3
