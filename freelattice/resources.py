# -*- coding: utf-8 -*-
# SPDX-License-Identifier: GPL-3.0-or-later
"""Location of the workbench resources (icons).

Paths are resolved from this file's own location, never from
App.getUserAppDataDir(): the workbench folder can have any name
(e.g. 'LatticeFree-LatticeFree---FreeCAD-workbench' when unpacked from
a GitHub ZIP) and can live in any scanned Mod directory (versioned user
dir such as v1-1, Macro/Mod, Addon Manager, additional module paths).

Deliberately free of FreeCAD imports so it can be unit-tested.
"""

import os

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ICON_DIR = os.path.join(ROOT_DIR, "Resources", "icons")
DEFAULT_ICON = "freelattice.svg"


def icon_path(name=DEFAULT_ICON):
    """Absolute path of icon `name`; falls back to the workbench icon."""
    path = os.path.join(ICON_DIR, name)
    if not os.path.isfile(path):
        path = os.path.join(ICON_DIR, DEFAULT_ICON)
    return path
