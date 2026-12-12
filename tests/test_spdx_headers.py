# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Veronica Massara
"""Every Python file in the repository declares its licence (SPDX).

The identifier must appear in the first lines of the file, before any
code: line 1, or line 2 when line 1 is a ``# -*- coding: ... -*-``
declaration (which Python requires on line 1 or 2).

``PENDING_V2`` lists the files that still lack the header on the v1.1
branch. They already carry it in the unpublished v2.0.0
(``v2-topology-optimization``, PR #2); adding it here too would make
that merge conflict on their first lines, so they are tolerated until
v2 lands. Once v2 is merged the list can be emptied: the files will
pass the normal check anyway.
"""

import os
import re
import sys

import pytest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SPDX = "# SPDX-License-Identifier: GPL-3.0-or-later"
CODING = re.compile(r"^#.*coding[:=]\s*[-\w.]+")
SKIP_DIRS = {".git", "__pycache__", ".pytest_cache", "build", "dist"}

PENDING_V2 = {
    "InitGui.py",
    "freelattice/__init__.py",
    "freelattice/commands.py",
    "freelattice/engine.py",
}


def _python_files():
    out = []
    for dirpath, dirnames, filenames in os.walk(REPO):
        dirnames[:] = [d for d in dirnames
                       if d not in SKIP_DIRS and not d.startswith(".venv")]
        for name in filenames:
            if name.endswith(".py"):
                path = os.path.join(dirpath, name)
                out.append(os.path.relpath(path, REPO).replace(os.sep, "/"))
    return sorted(out)


def _has_spdx_header(path):
    with open(os.path.join(REPO, path), encoding="utf-8") as fh:
        head = [fh.readline().rstrip("\r\n") for _ in range(2)]
    if head[0] == SPDX:
        return True
    return bool(CODING.match(head[0])) and head[1] == SPDX


PY_FILES = _python_files()


def test_python_files_found():
    # Guard against the walk silently finding nothing.
    assert "freelattice/resources.py" in PY_FILES
    assert "tests/test_spdx_headers.py" in PY_FILES


def test_pending_list_only_names_existing_files():
    assert PENDING_V2 <= set(PY_FILES)


@pytest.mark.parametrize("path", [p for p in PY_FILES
                                  if p not in PENDING_V2])
def test_spdx_header(path):
    assert _has_spdx_header(path), (
        "%s must start with '%s' (after the optional coding line)"
        % (path, SPDX))


def test_header_check_accepts_both_layouts(tmp_path, monkeypatch):
    monkeypatch.setattr(sys.modules[__name__], "REPO", str(tmp_path))
    (tmp_path / "a.py").write_text(SPDX + "\nx = 1\n", encoding="utf-8")
    (tmp_path / "b.py").write_text(
        "# -*- coding: utf-8 -*-\n" + SPDX + "\n", encoding="utf-8")
    (tmp_path / "c.py").write_text(
        '"""doc."""\n' + SPDX + "\n", encoding="utf-8")
    (tmp_path / "d.py").write_text(
        "# -*- coding: utf-8 -*-\n# GPL\n" + SPDX + "\n", encoding="utf-8")
    assert _has_spdx_header("a.py")
    assert _has_spdx_header("b.py")
    assert not _has_spdx_header("c.py")
    assert not _has_spdx_header("d.py")
