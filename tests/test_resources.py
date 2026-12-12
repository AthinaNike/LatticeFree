# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Veronica Massara
"""Icon resolution and workbench registration without FreeCAD.

Regression tests for the missing toolbar icons on Windows: icons must
be found from the package location, whatever the workbench folder is
called and wherever FreeCAD found it. FreeCAD, FreeCADGui, Part, Mesh
and PySide are replaced by minimal stubs, and InitGui.py is executed
the way FreeCAD 26.3's loader does it (compile + exec inside a function,
with 'Workbench' and 'Gui' taken from the loader's globals).
"""

import os
import shutil
import subprocess
import sys
import textwrap
import xml.etree.ElementTree as ET

import pytest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from freelattice import resources  # noqa: E402

COMMAND_ICONS = ["tpms_gyroid.svg", "tpms_schwarz_p.svg", "tpms_diamond.svg"]

# Stub environment + FreeCAD-26.3-style InitGui.py execution, run in a
# subprocess so the stubs never leak into the other tests.
_HARNESS = textwrap.dedent(r'''
    import os, sys, types, json

    root = sys.argv[1]
    sys.path.insert(0, root)          # FreeCAD puts each Mod dir on sys.path

    class _Any:
        """Accepts any attribute / call; usable as a base class."""
        def __init__(self, *a, **k): pass
        def __getattr__(self, name): return _Any()
        def __call__(self, *a, **k): return _Any()

    class _Console:
        def PrintMessage(self, s): pass
        def PrintWarning(self, s): pass
        def PrintError(self, s): sys.stderr.write(s)
        def PrintLog(self, s): pass

    app = types.ModuleType("FreeCAD")
    app.Console = _Console()
    app.ActiveDocument = None
    app.getUserAppDataDir = lambda: "/nonexistent/FreeCAD/v26-3/"

    commands = {}
    workbenches = []
    gui = types.ModuleType("FreeCADGui")
    gui.addCommand = lambda name, cmd: commands.__setitem__(name, cmd)
    gui.addWorkbench = lambda wb: workbenches.append(wb)
    gui.getMainWindow = lambda: None

    pyside = types.ModuleType("PySide")
    for sub in ("QtCore", "QtGui", "QtWidgets"):
        m = types.ModuleType("PySide." + sub)
        m.__getattr__ = lambda name: _Any
        setattr(pyside, sub, m)
        sys.modules["PySide." + sub] = m
    sys.modules.update({"FreeCAD": app, "FreeCADGui": gui, "PySide": pyside,
                        "Part": types.ModuleType("Part"),
                        "Mesh": types.ModuleType("Mesh")})

    class Workbench:                   # FreeCADGuiInit.Workbench
        Icon = None
        def appendToolbar(self, name, cmds): self.toolbar = (name, cmds)
        def appendMenu(self, name, cmds): pass

    # Module globals of FreeCAD 26.3's FreeCADGuiInit at the time it runs
    # InitGui.py: note there is no 'os' (nor 'sys').
    import builtins, re, traceback, typing, importlib, pathlib
    loader_globals = {
        "__builtins__": builtins, "__name__": "FreeCADGuiInit",
        "traceback": traceback, "typing": typing, "re": re,
        "Path": pathlib.Path, "importlib": importlib,
        "FreeCAD": app, "FreeCADGui": gui, "App": app, "Gui": gui,
        "Workbench": Workbench,
    }

    # DirModGui.run_init_gui does compile() + exec(code) inside a method:
    # top-level names of InitGui.py land in that method's locals, while
    # the functions defined in InitGui.py resolve globals in the loader.
    init_gui_py = os.path.join(root, "InitGui.py")
    source = open(init_gui_py, encoding="utf-8").read()
    exec(compile(source, init_gui_py, "exec"), loader_globals, {})
    wb = workbenches[0]
    wb.Initialize()
    out = {"wb_icon": wb.Icon, "toolbar": list(wb.toolbar[1]),
           "pixmaps": {n: c.GetResources()["Pixmap"]
                       for n, c in commands.items()}}
    print(json.dumps(out))
''')


def _copy_workbench(dest):
    shutil.copytree(REPO, dest, ignore=shutil.ignore_patterns(
        ".git", "__pycache__", ".pytest_cache", "tests"))
    return dest


def _load_in_stub_freecad(root, tmp_path):
    import json
    harness = tmp_path / "harness.py"
    harness.write_text(_HARNESS, encoding="utf-8")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    res = subprocess.run([sys.executable, str(harness), root],
                         capture_output=True, text=True, env=env,
                         cwd=str(tmp_path))
    assert res.returncode == 0, res.stderr
    return json.loads(res.stdout.strip().splitlines()[-1])


# ----------------------------------------------------------------------
# resources module
# ----------------------------------------------------------------------

def test_icon_dir_is_inside_the_package_folder():
    assert resources.ROOT_DIR == REPO
    assert os.path.isdir(resources.ICON_DIR)


@pytest.mark.parametrize("name", [resources.DEFAULT_ICON] + COMMAND_ICONS)
def test_every_icon_exists_and_is_valid_svg(name):
    path = resources.icon_path(name)
    assert os.path.isabs(path)
    assert os.path.basename(path) == name
    root = ET.parse(path).getroot()
    assert root.tag.endswith("svg")


def test_missing_icon_falls_back_to_workbench_icon():
    path = resources.icon_path("does_not_exist.svg")
    assert os.path.basename(path) == resources.DEFAULT_ICON
    assert os.path.isfile(path)


def test_resources_module_does_not_need_freecad():
    src = open(resources.__file__, encoding="utf-8").read()
    for imp in ("import FreeCAD", "import FreeCADGui", "import Part",
                "import Mesh", "from PySide"):
        assert imp not in src


@pytest.mark.parametrize("rel", ["InitGui.py",
                                 os.path.join("freelattice", "commands.py")])
def test_no_icon_path_hardcoded_on_user_app_data_dir(rel):
    src = open(os.path.join(REPO, rel), encoding="utf-8").read()
    assert "getUserAppDataDir" not in src


# ----------------------------------------------------------------------
# full registration in a stub FreeCAD, folder name != "LatticeFree"
# ----------------------------------------------------------------------

@pytest.mark.parametrize("folder", [
    "LatticeFree",
    "LatticeFree-LatticeFree---FreeCAD-workbench",   # GitHub ZIP
    "latticefree",
])
def test_icons_resolve_whatever_the_folder_name(tmp_path, folder):
    root = _copy_workbench(str(tmp_path / "Mod" / folder))
    out = _load_in_stub_freecad(root, tmp_path)

    icon_dir = os.path.join(root, "Resources", "icons")
    assert out["wb_icon"] == os.path.join(icon_dir, resources.DEFAULT_ICON)
    # V2 appends the topology-optimization command after the TPMS ones.
    assert out["toolbar"] == ["FreeLattice_Gyroid", "FreeLattice_SchwarzP",
                              "FreeLattice_Diamond", "FreeLattice_TopOpt"]
    expected = {"FreeLattice_Gyroid": "tpms_gyroid.svg",
                "FreeLattice_SchwarzP": "tpms_schwarz_p.svg",
                "FreeLattice_Diamond": "tpms_diamond.svg",
                "FreeLattice_Genera": "tpms_gyroid.svg",
                "FreeLattice_TopOpt": "topopt.svg"}
    for cmd, icon in expected.items():
        pix = out["pixmaps"][cmd]
        assert pix == os.path.join(icon_dir, icon)
        assert os.path.isfile(pix)
