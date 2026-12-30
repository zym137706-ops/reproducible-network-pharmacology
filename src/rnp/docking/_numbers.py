"""Numeric range guards shared by docking evidence readers.

The guard lives in :mod:`rnp.strict_json` next to the other JSON number rules so that
``rnp.config`` can apply it without importing the docking package.  This module keeps
the docking import path stable.
"""

from ..strict_json import oversized_numbers

__all__ = ["oversized_numbers"]
