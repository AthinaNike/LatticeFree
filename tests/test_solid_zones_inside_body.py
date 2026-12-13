# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Veronica Massara
"""Solid zones and shell must never grow past the original body.

Regression: the solid map / solid zones of the topology optimization were
merged with a soft union (smooth_max), which lifts the field by up to
r_blend/4 where both operands follow the part's distance field. On the
outer skin this pushed the solid regions OUTSIDE the body (visible as
raised bands on the generated part).
"""

import numpy as np
import pytest

from freelattice import engine

HALF = 10.0          # demo box half-size (mm)
SPACING = 0.25
CELL = 6.0


def _setup():
    ax = np.arange(-HALF - 1.0, HALF + 1.0 + 1e-6, SPACING,
                   dtype=np.float32)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    sdf = engine.sdf_box_demo(X, Y, Z, 2 * HALF)
    tpms = engine.TPMS_DEFAULT
    gy = engine.tpms_field(X, Y, Z, CELL,
                           engine.density_to_isovalue(0.2, tpms), tpms)
    # solid zone: the x < 0 half of the part, clipped to the part
    # (built like commands.generate builds keepF)
    keep = np.minimum(-X, sdf).astype(np.float32)
    return ax, sdf, gy, keep


def _max_extent(ax, F):
    tris = engine.marching_tetrahedra(ax, ax, ax, F.astype(np.float32))
    return float(np.abs(tris.reshape(-1, 3)).max())


@pytest.mark.parametrize("shell", [0.0, 1.2])
def test_solid_zone_does_not_bulge_out_of_part(shell):
    ax, sdf, gy, keep = _setup()
    r_blend = 2.0
    F = engine.final_field(sdf, gy, shell, r_blend, keep=keep)
    assert np.all(F <= sdf + 1e-6)
    # surface stays on the box (tolerance: marching-tets vertex nudge)
    assert _max_extent(ax, F) <= HALF + 0.05 * SPACING


def test_old_soft_union_did_bulge():
    """Documents the defect the clip fixes (old commands.generate code)."""
    ax, sdf, gy, keep = _setup()
    r_blend = 2.0
    old = engine.smooth_max(engine.final_field(sdf, gy, 1.2, r_blend),
                            keep, r_blend)
    assert _max_extent(ax, old) > HALF + 0.25 * r_blend * 0.5


def test_shell_thinner_than_fillet_stays_inside():
    ax, sdf, gy, _ = _setup()
    F = engine.final_field(sdf, gy, 0.4, 2.0)
    assert _max_extent(ax, F) <= HALF + 0.05 * SPACING


def test_solid_zone_is_solid_inside():
    ax, sdf, gy, keep = _setup()
    F = engine.final_field(sdf, gy, 1.2, 1.0, keep=keep)
    inner = (keep > 0.5) & (sdf > 0.5)
    assert inner.any()
    assert np.all(F[inner] > 0)


def test_without_keep_or_blend_field_unchanged():
    ax, sdf, gy, _ = _setup()
    F = engine.final_field(sdf, gy, 1.2, 0.0)
    skin = np.minimum(sdf, 1.2 - sdf)
    ref = np.maximum(skin, np.minimum(sdf - 1.2, gy))
    assert np.array_equal(F, ref)
