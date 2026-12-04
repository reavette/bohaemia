"""Strict JSON decoding and shared validation for scientific documents."""

import json
from contextlib import contextmanager
from typing import TYPE_CHECKING

from pydantic import BaseModel, ConfigDict, ValidationError

if TYPE_CHECKING:
    from collections.abc import Iterator
    from pathlib import Path


class CaseFormatError(ValueError):
    """A case document contains invalid or unsupported input."""


class StrictDocument(BaseModel):
    """Reject implicit coercion, unknown fields and non-finite numbers."""

    model_config = ConfigDict(strict=True, extra='forbid', allow_inf_nan=False)


def _unique_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result = {}
    for key, value in pairs:
        if key in result:
            msg = f'duplicate JSON key {key!r}'
            raise CaseFormatError(msg)
        result[key] = value
    return result


@contextmanager
def validation_context(location: str) -> Iterator[None]:
    """Add a file or field location to a validation error."""
    try:
        yield
    except (ValueError, TypeError, OverflowError) as error:
        msg = f'{location}: {error}'
        raise CaseFormatError(msg) from error


def read_json(source: Path) -> object:
    """Decode a UTF-8 document and reject duplicate object keys."""
    with validation_context(str(source)):
        return json.loads(source.read_text(encoding='utf-8'), object_pairs_hook=_unique_object)


def validate_document[Document: StrictDocument](
    model: type[Document],
    data: object,
    source: Path,
) -> Document:
    """Report typed validation errors with the file and JSON field locations."""
    try:
        return model.model_validate(data)
    except ValidationError as error:
        issues = []
        for issue in error.errors(include_url=False):
            location = '$' + ''.join(
                f'[{part}]' if isinstance(part, int) else f'.{part}' for part in issue['loc']
            )
            issues.append(f'{location}: {issue["msg"]}')
        message = f'{source}: ' + '\n'.join(issues)
        raise CaseFormatError(message) from error


def read_document[Document: StrictDocument](model: type[Document], source: Path) -> Document:
    """Load and validate a JSON document."""
    return validate_document(model, read_json(source), source)
