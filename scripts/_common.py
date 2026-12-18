#!/usr/bin/env python3
"""Small shared helpers for the metadata-driven workflow scripts.

Only path/identifier validation lives here: sample, SRR and ENCODE accession
values come from user metadata and are interpolated into file paths, so they
must be single safe path components (no separators, no traversal, no shell
metacharacters).
"""

import os
import re

_SAFE_ID = re.compile(r"^[A-Za-z0-9_][A-Za-z0-9._-]*$")


def validate_id(value, kind: str) -> str:
    """Return the stripped identifier or raise ValueError when unsafe."""
    text = str(value).strip()
    if not text or text in (".", "..") or not _SAFE_ID.match(text):
        raise ValueError(
            f"invalid {kind} value {value!r}: expected a single safe path "
            "component (letters, digits, '.', '_', '-'; no separators or '..')"
        )
    return text


def remove_path(path: str) -> None:
    """Remove a stale file or symlink if present (never follows symlinks)."""
    try:
        os.remove(path)
    except FileNotFoundError:
        pass
