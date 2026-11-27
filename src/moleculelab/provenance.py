"""Provenance: run identity, content hashes, environment capture.

Everything the UI displays must be traceable to one run_id, and every run_id
must be reproducible from the recorded inputs. This module is the single place
that produces those identifiers.
"""

from __future__ import annotations

import hashlib
import json
import math
import platform
import subprocess
import sys
from dataclasses import dataclass, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from . import config


def utc_now_iso() -> str:
    """Timezone-explicit UTC timestamp. Never a naive local time."""
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path: str | Path) -> str:
    """Streaming digest so a large raw snapshot does not have to fit in RAM."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def json_safe(obj: Any) -> Any:
    """Recursively replace NaN and +/-Infinity with None.

    Python's json module emits bare ``NaN``/``Infinity`` tokens, which are
    valid in Python's dialect but rejected by strict JSON parsers including
    the browser's ``JSON.parse``. NaN is a *meaningful* value here — the
    median dummy produces a constant prediction, so its rank correlation is
    genuinely undefined — so it must survive to the client as an explicit
    null rather than being dropped or silently coerced to zero.
    """
    if isinstance(obj, float):
        return None if (math.isnan(obj) or math.isinf(obj)) else obj
    if isinstance(obj, dict):
        return {key: json_safe(value) for key, value in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(value) for value in obj]
    return obj


def dump_strict_json(obj: Any, indent: int | None = 2) -> str:
    """Serialise to strict, browser-parseable JSON.

    ``allow_nan=False`` makes any non-finite value we failed to sanitise a
    loud error rather than a file that only breaks later in a browser.
    """
    separators = (",", ":") if indent is None else None
    return json.dumps(
        json_safe(obj),
        indent=indent,
        separators=separators,
        allow_nan=False,
        default=str,
    )


def canonical_json(obj: Any) -> bytes:
    """Deterministic JSON bytes: sorted keys, no incidental whitespace.

    Used for hashing structured objects so the same content always yields the
    same digest regardless of dict insertion order.
    """
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str).encode()


def sha256_obj(obj: Any) -> str:
    return sha256_bytes(canonical_json(obj))


def _git_commit() -> str | None:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=5,
            cwd=Path(__file__).resolve().parents[2],
        )
        if out.returncode == 0:
            return out.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        pass
    return None


def _git_dirty() -> bool | None:
    try:
        out = subprocess.run(
            ["git", "status", "--porcelain"],
            capture_output=True,
            text=True,
            timeout=5,
            cwd=Path(__file__).resolve().parents[2],
        )
        if out.returncode == 0:
            return bool(out.stdout.strip())
    except (OSError, subprocess.SubprocessError):
        pass
    return None


def tool_versions() -> dict[str, str]:
    """Versions of every library whose behaviour could change a number."""
    versions: dict[str, str] = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "machine": platform.machine(),
    }
    for name, module_path in [
        ("rdkit", "rdkit"),
        ("numpy", "numpy"),
        ("pandas", "pandas"),
        ("scikit-learn", "sklearn"),
        ("scipy", "scipy"),
    ]:
        try:
            module = __import__(module_path)
            versions[name] = getattr(module, "__version__", "unknown")
        except ImportError:  # pragma: no cover - environment dependent
            versions[name] = "not installed"
    return versions


@dataclass
class RunManifest:
    """The audit record for one end-to-end pipeline execution."""

    run_id: str
    created_utc: str
    schema_version: str
    config: dict[str, Any]
    tool_versions: dict[str, str]
    git_commit: str | None = None
    git_dirty: bool | None = None
    inputs: dict[str, Any] = None  # type: ignore[assignment]
    stages: dict[str, Any] = None  # type: ignore[assignment]
    outputs: dict[str, Any] = None  # type: ignore[assignment]
    notes: list[str] = None  # type: ignore[assignment]

    def __post_init__(self) -> None:
        if self.inputs is None:
            self.inputs = {}
        if self.stages is None:
            self.stages = {}
        if self.outputs is None:
            self.outputs = {}
        if self.notes is None:
            self.notes = []

    def record_stage(self, name: str, **payload: Any) -> None:
        """Attach the measured result of one pipeline stage."""
        self.stages[name] = {"completed_utc": utc_now_iso(), **payload}

    def record_output(self, name: str, path: str | Path) -> None:
        """Register a produced artifact together with its content digest."""
        path = Path(path)
        self.outputs[name] = {
            "path": str(path),
            "sha256": sha256_file(path) if path.exists() else None,
            "bytes": path.stat().st_size if path.exists() else None,
        }

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    def write(self, path: str | Path) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(dump_strict_json(self.to_dict()) + "\n")
        return path


def new_run_manifest(
    cfg: config.PipelineConfig | None = None,
    run_id: str | None = None,
) -> RunManifest:
    """Create a manifest whose run_id encodes both time and configuration.

    The config digest in the id means two runs with different filters can never
    collide, so a stale bundle cannot silently be attributed to a new config.
    """
    cfg = cfg or config.PipelineConfig()
    cfg_dict = cfg.to_dict()
    if run_id is None:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        run_id = f"{stamp}-{sha256_obj(cfg_dict)[:8]}"
    return RunManifest(
        run_id=run_id,
        created_utc=utc_now_iso(),
        schema_version=config.SCHEMA_VERSION,
        config=cfg_dict,
        tool_versions=tool_versions(),
        git_commit=_git_commit(),
        git_dirty=_git_dirty(),
    )
