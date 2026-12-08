"""Shared GTF input and attribute parsing."""

import gzip
import re


_FIELD_END = re.compile(r';|"(?:[^"\\]|\\.)*(?:"|\\?$)|$')
_QUOTED_VALUE = re.compile(r'"((?:[^"\\]|\\.)*)"')
_SEPARATORS = " \t\r\n\v\f="


def open_gtf(path):
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    return opener(path, "rt", encoding="utf-8")


def parse_gtf_attr(attributes, key):
    """Find an exact key and preserve semicolons inside its quoted value."""
    start = 0
    for boundary in _FIELD_END.finditer(attributes):
        if boundary.group().startswith('"'):
            continue
        field = attributes[start:boundary.start()].strip()
        start = boundary.end()
        if not field.startswith(key):
            continue
        rest = field[len(key):]
        if not rest or rest[0] not in _SEPARATORS:
            continue
        value = rest.lstrip(_SEPARATORS)
        if value.startswith('"'):
            match = _QUOTED_VALUE.fullmatch(value)
            if match and match[1]:
                return match[1]
        elif value:
            return value
    return None
