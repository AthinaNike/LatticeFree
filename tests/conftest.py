# SPDX-License-Identifier: GPL-3.0-or-later
# Make the repository root importable so `from freelattice import engine`
# works without installing the workbench.
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
