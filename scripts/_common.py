#!/usr/bin/env python3
"""Small shared helpers for the metadata-driven workflow scripts.

Identifier validation lives here: sample, SRR and ENCODE accession values
come from user metadata and are interpolated into file paths, so they must be
single safe path components (no separators, no traversal, no shell
metacharacters). Dump/merge marker conventions and a sample-wide recovery lock
are shared by dump_sra.py and merge_reads.py.
"""

import contextlib
import os
import re

try:
    import fcntl
except ImportError:  # pragma: no cover - non-POSIX fallback
    fcntl = None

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


def file_ready(path: str) -> bool:
    """True when path is a non-empty regular file (or symlink to one)."""
    return os.path.isfile(path) and os.path.getsize(path) > 0


def write_text_atomic(path: str, text: str) -> None:
    """Write text via a temp file in the same directory + fsync + rename."""
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    tmp = f"{path}.tmp.{os.getpid()}"
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
    finally:
        remove_path(tmp)


def dump_marker_path(sample: str) -> str:
    return os.path.join("sra", sample + ".dumped")


def merge_marker_path(sample: str, read: str) -> str:
    return os.path.join("sra", f"{sample}.merge{read}.done")


def merge_marker_paths(sample: str) -> list:
    return [merge_marker_path(sample, read) for read in ("0", "1", "2")]


def clear_merge_markers(sample: str) -> None:
    for path in merge_marker_paths(sample):
        remove_path(path)


@contextlib.contextmanager
def sample_lock(sample: str):
    """Exclusive sample-wide lock for recovery coordination.

    Serializes R1/R2 recovery so only one process runs fasterq-dump/staging
    for a sample at a time; waiters re-check inputs after acquiring the lock.
    """
    if fcntl is None:  # pragma: no cover - non-POSIX fallback
        yield
        return
    lock_dir = os.path.join("sra", ".locks")
    os.makedirs(lock_dir, exist_ok=True)
    lock_path = os.path.join(lock_dir, f"{sample}.lock")
    fd = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        except OSError:
            pass
        os.close(fd)
