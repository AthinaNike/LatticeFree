# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Veronica Massara
"""Addon Manager metadata (package.xml) must be valid and consistent.

The metadata currently ships inactive as ``package.xml.bak`` (see the
"Startup loading note" in README.md); once it is activated as
``package.xml`` the same checks apply to that file. Either way the file
must parse, carry the project licence (GPL-3.0-or-later), point at the
real default branch and declare the same version as
``freelattice.__version__``.
"""

import os
import re
import xml.etree.ElementTree as ET

import pytest

from freelattice import __version__

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
NS = {"m": "https://wiki.freecad.org/Package_Metadata"}
DEFAULT_BRANCH = "LatticeFree---FreeCAD-workbench"


def _metadata_path():
    for name in ("package.xml", "package.xml.bak"):
        path = os.path.join(REPO, name)
        if os.path.exists(path):
            return path
    pytest.fail("neither package.xml nor package.xml.bak found")


@pytest.fixture(scope="module")
def root():
    tree = ET.parse(_metadata_path())  # raises on malformed XML
    r = tree.getroot()
    assert r.tag == "{%s}package" % NS["m"]
    assert r.get("format") == "1"
    return r


def _text(root, path):
    el = root.find(path, NS)
    assert el is not None, "missing <%s>" % path
    return (el.text or "").strip()


def test_name(root):
    assert _text(root, "m:name") == "LatticeFree"


def test_version_matches_package(root):
    assert _text(root, "m:version") == __version__


def test_date_is_iso(root):
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", _text(root, "m:date"))


def test_license_is_gpl3_and_file_exists(root):
    lic = root.find("m:license", NS)
    assert lic is not None
    assert lic.text.strip() == "GPL-3.0-or-later"
    lic_file = os.path.join(REPO, lic.get("file"))
    assert os.path.isfile(lic_file)
    with open(lic_file, encoding="utf-8") as fh:
        head = fh.read(200)
    assert "GNU GENERAL PUBLIC LICENSE" in head and "Version 3" in head


def test_repository_url_and_branch(root):
    url = root.find("m:url[@type='repository']", NS)
    assert url is not None
    assert url.get("branch") == DEFAULT_BRANCH
    assert url.text.strip().rstrip("/").lower() == (
        "https://github.com/athinanike/latticefree")


def test_icons_exist(root):
    icons = [_text(root, "m:icon")]
    icons += [(e.text or "").strip()
              for e in root.findall("m:content/m:workbench/m:icon", NS)]
    for icon in icons:
        assert os.path.isfile(os.path.join(REPO, icon)), icon


def test_workbench_class_and_subdirectory(root):
    wbs = root.findall("m:content/m:workbench", NS)
    assert len(wbs) == 1
    wb = wbs[0]
    sub = wb.find("m:subdirectory", NS).text.strip()
    init_gui = os.path.join(REPO, sub, "InitGui.py")
    assert os.path.isfile(init_gui)
    classname = wb.find("m:classname", NS).text.strip()
    with open(init_gui, encoding="utf-8") as fh:
        src = fh.read()
    assert re.search(r"^class\s+%s\s*\(" % re.escape(classname), src, re.M)
    assert re.search(r"addWorkbench\(\s*%s\s*\(" % re.escape(classname), src)
