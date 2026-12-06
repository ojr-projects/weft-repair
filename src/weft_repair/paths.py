"""Path resolution, SHA256 verification, and vault-guard helpers for weft-repair."""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
from typing import Sequence


def get_repo_root() -> Path:
    """Return the root directory of the weft-repair repository."""
    env_root = os.environ.get("WEFT_REPAIR_ROOT")
    if env_root:
        return Path(env_root)
    return Path(__file__).resolve().parents[2]


def get_scratch_dir() -> Path:
    """Return the local scratch dataset directory (overridable via WEFT_SCRATCH_DIR)."""
    env_scratch = os.environ.get("WEFT_SCRATCH_DIR")
    if env_scratch:
        return Path(env_scratch)
    return get_repo_root() / "scratch"


def get_weft_root() -> Path:
    """Return the external WEFT reference data root (overridable via WEFT_ROOT)."""
    return Path(os.environ.get("WEFT_ROOT", "/home/oliver/code/WEFT"))


def verify_sha256(path: Path, expected: str) -> str:
    """Compute SHA256 hex digest of ``path`` and raise RuntimeError if it does not match ``expected``."""
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    got = h.hexdigest()
    if got != expected:
        raise RuntimeError(f"SHA256 mismatch for {path}: got {got}, expected {expected}")
    return got


def guard_forbidden_tokens(path: Path, forbidden: Sequence[str]) -> None:
    """Raise RuntimeError if any forbidden token appears in ``path`` (case-insensitive)."""
    s = str(path).lower()
    for tok in forbidden:
        if tok.lower() in s:
            raise RuntimeError(f"VAULT GUARD VIOLATION: forbidden token '{tok}' in {path}")
