# ruff: noqa: INP001
"""Atomic JSON writes for resumable benchmark studies."""

import json
import os
from contextlib import suppress
from pathlib import Path
from tempfile import NamedTemporaryFile


def write_json(path: Path, value: object, *, create_only: bool = False) -> None:
    """Write a complete document before replacing or claiming its destination."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(
        mode='w', dir=path.parent, encoding='utf-8', prefix=f'.{path.name}.', delete=False
    ) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(value, stream, allow_nan=False, separators=(',', ':'))
            stream.write('\n')
            stream.close()
            if create_only:
                with suppress(FileExistsError):
                    os.link(temporary, path)
            else:
                temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)
