"""Sidecar for hand-written count pickles in tests.

`rebveal call` stops on a count pickle that does not record fragment-counted
read support when a read floor or the `eber_candidate` tier is in use. A test
fixture that writes its pickle by hand states the unit the way a 1.18.0 build
would.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Union


def mark_fragment_counted(pickle_path: Union[str, Path]) -> Path:
    """Write a sidecar saying the pickle's read support counts read pairs.

    Args:
        pickle_path: The count pickle the fixture just wrote.

    Returns:
        The sidecar path.
    """
    sidecar = Path(str(pickle_path) + ".reference.json")
    sidecar.write_text(json.dumps({"read_support_unit": "fragment"}))
    return sidecar
