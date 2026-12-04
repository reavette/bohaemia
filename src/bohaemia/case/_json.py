"""Validation for JSON case fields and prescribed signals."""

from bisect import bisect_right
from contextlib import contextmanager
from dataclasses import dataclass
from enum import StrEnum
from itertools import pairwise
from math import isfinite
from typing import TYPE_CHECKING, Never, cast

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator


class CaseFormatError(ValueError):
    """A case document contains invalid or unsupported input."""


def unique_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    """Reject duplicate JSON object keys before building a case."""
    result = {}
    for key, value in pairs:
        if key in result:
            msg = f'duplicate JSON key {key!r}'
            raise CaseFormatError(msg)
        result[key] = value
    return result


def _constant(value: float) -> Callable[[float], float]:
    return lambda _: value


@dataclass(frozen=True, slots=True)
class Value:
    """A JSON value with its location in the case document."""

    data: object
    path: str = '$'

    def fail(self, message: str) -> Never:
        """Report a validation error with this field's location."""
        detail = f'{self.path}: {message}'
        raise CaseFormatError(detail)

    @contextmanager
    def context(self) -> Iterator[None]:
        """Annotate validation errors reported by numerical model constructors."""
        try:
            yield
        except CaseFormatError:
            raise
        except (ValueError, TypeError, OverflowError) as error:
            detail = f'{self.path}: {error}'
            raise CaseFormatError(detail) from error

    def record(self, required: str = '', optional: str = '') -> dict[str, Value]:
        """Read object fields and enforce the requested set when supplied."""
        if not isinstance(self.data, dict):
            self.fail('expected an object')
        # The JSON decoder supplies only string keys.
        data = cast('dict[str, object]', self.data)
        fields = {key: Value(value, f'{self.path}.{key}') for key, value in data.items()}
        if required or optional:
            required_keys = set(required.split())
            unknown = fields.keys() - required_keys - set(optional.split())
            missing = required_keys - fields.keys()
            if missing:
                self.fail(f'missing required fields: {", ".join(sorted(missing))}')
            if unknown:
                self.fail(f'unknown fields: {", ".join(sorted(unknown))}')
        return fields

    def field(self, name: str) -> Value:
        """Read a required field before its object's full shape is known."""
        fields = self.record()
        if name not in fields:
            self.fail(f'missing required field: {name}')
        return fields[name]

    def choice[Kind: StrEnum](self, kind: type[Kind]) -> Kind:
        """Read a string enumeration value."""
        text = self.text()
        try:
            return kind(text)
        except ValueError:
            allowed = ', '.join(kind)
            self.fail(f'unknown value {text!r}; expected one of {allowed}')

    def array(self) -> tuple[Value, ...]:
        """Read a JSON array."""
        if not isinstance(self.data, list):
            self.fail('expected an array')
        return tuple(Value(value, f'{self.path}[{i}]') for i, value in enumerate(self.data))

    def text(self) -> str:
        """Read a non-empty string."""
        if not isinstance(self.data, str) or not self.data.strip():
            self.fail('expected a non-empty string')
        return self.data

    def integer(self) -> int:
        """Read an integer, rejecting booleans and fractional values."""
        if isinstance(self.data, bool) or not isinstance(self.data, int):
            self.fail('expected an integer')
        return self.data

    def number(self) -> float:
        """Read a finite binary64 number."""
        message = 'expected a finite number'
        if isinstance(self.data, bool) or not isinstance(self.data, (int, float)):
            self.fail(message)
        with self.context():
            number = float(self.data)
        if not isfinite(number):
            self.fail(message)
        return number

    def signal(self) -> Callable[[float], float]:
        """Read a constant or clamped piecewise-linear signal on absolute time."""
        if not isinstance(self.data, list):
            return _constant(self.number())
        rows = [row.array() for row in self.array()]
        columns = 2
        if not rows or any(len(row) != columns for row in rows):
            self.fail('expected one or more [time, value] pairs')
        times = tuple(row[0].number() for row in rows)
        values = tuple(row[1].number() for row in rows)
        if any(a >= b or not isfinite(b - a) for a, b in pairwise(times)):
            self.fail('signal times must be strictly increasing with finite intervals')

        def interpolate(time: float) -> float:
            right = bisect_right(times, time)
            if right == 0:
                return values[0]
            if right == len(times):
                return values[-1]
            left = right - 1
            weight = (time - times[left]) / (times[right] - times[left])
            return (1 - weight) * values[left] + weight * values[right]

        return interpolate
