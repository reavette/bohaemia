# ruff: noqa: INP001
"""Atomic JSON writes for resumable benchmark studies."""

import json
import os
import subprocess
from contextlib import suppress
from hashlib import sha256
from pathlib import Path
from platform import machine, python_version
from shutil import which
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


def checksum(path: Path) -> str:
    """Return a SHA-256 checksum for a recorded input or output."""
    return sha256(path.read_bytes()).hexdigest()


def provenance(*inputs: Path) -> dict:
    """Record the source revision, numerical source files and data checksums."""
    root = Path(__file__).resolve().parents[1]
    revision = None
    if git := which('git'):
        result = subprocess.run(  # noqa: S603
            [git, 'rev-parse', 'HEAD'], check=False, cwd=root, capture_output=True, text=True
        )
        if result.returncode == 0:
            revision = result.stdout.strip()
    source = sorted((root / 'src' / 'bohaemia').rglob('*.py')) + sorted(
        (root / 'tools').glob('*.py')
    )
    return {
        'revision': revision,
        'python': python_version(),
        'architecture': machine(),
        'source_sha256': {str(path.relative_to(root)): checksum(path) for path in source},
        'input_sha256': {
            str(path.relative_to(root)): checksum(path)
            for path in sorted({*inputs, root / 'uv.lock'})
        },
    }
