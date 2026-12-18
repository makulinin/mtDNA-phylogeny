"""Local provenance tracking for reproducible computational experiments.

Paths passed to public methods are resolved relative to project_root.
The manifest contains metadata, not copies of input/output files. Only
non-sensitive parameter values, arguments, paths and metrics should be passed.
Do not commit provenance directories with confidential data to a public repo.
"""

from __future__ import annotations

import hashlib
import json
import logging
import math
import os
import platform
import re
import subprocess
import sys
import tempfile
import time
import traceback
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path
from typing import Any
from uuid import uuid4


_SENSITIVE_KEYS = {
    "password", "passwd", "secret", "token", "access_token", "api_key",
    "apikey", "authorization", "private_key", "client_secret",
    "refresh_token", "auth_token", "credential", "credentials",
}
_REDACTED = "[REDACTED]"


def _is_sensitive(key: str) -> bool:
    normalized = key.lower().lstrip("-").replace("-", "_")
    return normalized in _SENSITIVE_KEYS


def _json_value(value: Any) -> Any:
    """Convert supported metadata values to JSON without arbitrary repr()."""
    if isinstance(value, dict):
        if not all(isinstance(key, str) for key in value):
            raise TypeError("Metadata dictionary keys must be strings")
        return {
            key: _REDACTED if _is_sensitive(key) else _json_value(item)
            for key, item in value.items()
        }
    if isinstance(value, (list, tuple)):
        return [_json_value(item) for item in value]
    if isinstance(value, Path):
        return value.as_posix()
    if isinstance(value, datetime):
        return value.isoformat()
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("Metadata must not contain NaN or infinity")
        return value
    # NumPy scalar values, when present, without importing NumPy.
    if type(value).__module__.startswith("numpy") and getattr(value, "ndim", None) == 0:
        return _json_value(value.item())
    raise TypeError(f"Unsupported metadata type: {type(value).__name__}")


def _redact_command(command: list[str]) -> list[str]:
    """Mask common secret-bearing options; never run the modified command."""
    result = []
    mask_next = False
    for argument in command:
        if mask_next:
            result.append(_REDACTED)
            mask_next = False
            continue
        key, separator, _ = argument.partition("=")
        if _is_sensitive(key):
            if separator:
                result.append(f"{key}={_REDACTED}")
            else:
                result.append(argument)
                mask_next = True
        else:
            result.append(argument)
    return result


class ExperimentRun:
    """Record the provenance of one experiment.

    Use as a context manager for automatic start, finish and failure handling.
    Alternatively, call start() and finish() explicitly. One instance is
    single-use; create a new instance for every independent run.

    Parameters
    ----------
    name : str
        Experiment name, suitable for a directory name.
    project_root : Path
        Root for resolving project-relative paths.
    provenance_dir : Path
        Directory for provenance records, relative to the project root or
        absolute.
    parameters : dict, optional
        Effective experiment parameters (not just configuration defaults).
    description : str
        Human-readable purpose of the experiment.
    script_path : Path, optional
        Executing script; defaults to sys.argv[0].
    """

    SCHEMA_VERSION = 1
    CHUNK_SIZE = 1024 * 1024
    VERSION_TIMEOUT = 15
    PYTHON_PACKAGES = (
        "numpy", "pandas", "scipy", "biopython", "pyyaml",
        "networkx", "dendropy", "matplotlib", "pyarrow",
    )

    def __init__(
        self,
        name: str,
        project_root: Path,
        provenance_dir: Path,
        parameters: dict[str, Any] | None = None,
        description: str = "",
        *,
        script_path: Path | None = None,
    ) -> None:
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
            raise ValueError("Use letters, digits, dots, underscores or hyphens in name")

        self.name = name
        self.description = description
        self.project_root = Path(project_root).expanduser().resolve()
        if not self.project_root.is_dir():
            raise NotADirectoryError(self.project_root)

        self.provenance_dir = self._resolve_path(provenance_dir)
        self.run_id = self._generate_run_id()
        self.run_dir = self.provenance_dir / "runs" / name / self.run_id
        self.manifest_path = self.run_dir / "manifest.json"
        self.script_path = (
            self._resolve_path(script_path)
            if script_path is not None
            else Path(sys.argv[0]).resolve()
        )
        self.status = "initialized"
        self.started_at: datetime | None = None
        self.finished_at: datetime | None = None
        self.duration: float | None = None
        self._start_counter: float | None = None

        self.parameters = _json_value(dict(parameters or {}))
        self.inputs: list[dict[str, Any]] = []
        self.outputs: list[dict[str, Any]] = []
        self.metrics: dict[str, Any] = {}
        self.git_info: dict[str, Any] = {}
        self.environment: dict[str, Any] = {}
        self.tools: dict[str, Any] = {}
        self.commands: list[dict[str, Any]] = []
        self.parent_runs: list[str] = []
        self.error: dict[str, Any] | None = None

        self.logger = logging.getLogger(f"provenance.{self.run_id}")
        self.logger.propagate = False
        self.logger.setLevel(logging.INFO)
        self._handler: logging.FileHandler | None = None

    def __enter__(self) -> ExperimentRun:
        self.start()
        return self

    def __exit__(self, exc_type, exc_value, exc_traceback) -> bool:
        status = "success"
        if exc_type is not None:
            if issubclass(exc_type, (KeyboardInterrupt, SystemExit)):
                status = "interrupted"
            else:
                status = "failed"
            self._record_error(exc_type, exc_value, exc_traceback)

        try:
            self.finish(status)
        except Exception:
            if exc_type is None:
                raise
            # Never hide the original experiment failure.
            print(
                "Warning: failed to finalize provenance manifest.",
                file=sys.stderr,
            )
        return False

    @staticmethod
    def _generate_run_id() -> str:
        timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        return f"{timestamp}_{uuid4().hex[:12]}"

    def _resolve_path(self, path: str | Path) -> Path:
        path = Path(path).expanduser()
        if not path.is_absolute():
            path = self.project_root / path
        return path.resolve()

    def _display_path(self, path: Path) -> str:
        """Use project-relative paths where possible."""
        try:
            return path.resolve().relative_to(self.project_root).as_posix()
        except ValueError:
            return path.resolve().as_posix()

    def _require_running(self) -> None:
        if self.status != "running":
            raise RuntimeError(f"Experiment is not running (status={self.status})")

    def start(self) -> None:
        """Create the run directory and persist an initial manifest."""
        if self.status != "initialized":
            raise RuntimeError("ExperimentRun instances cannot be reused")

        # Collect Git state before creating any provenance files.
        self.started_at = datetime.now(timezone.utc)
        self._start_counter = time.perf_counter()
        self.git_info = self._collect_git_info()
        self.run_dir.mkdir(parents=True, exist_ok=False, mode=0o700)
        self.status = "running"
        try:
            self._setup_logger()
            self.environment = self._collect_environment()
            self.save()
            self.logger.info("Experiment started: %s", self.name)
        except BaseException:
            self.status = "failed"
            self._close_logger()
            raise

    def finish(self, status: str = "success") -> None:
        """Persist the final state and release the log handler."""
        self._require_running()
        if status not in {"success", "failed", "interrupted"}:
            raise ValueError(f"Invalid final status: {status}")

        self.finished_at = datetime.now(timezone.utc)
        assert self._start_counter is not None
        self.duration = time.perf_counter() - self._start_counter
        self.status = status
        try:
            self.logger.info("Experiment finished: %s (%.3f s)", status, self.duration)
            self.save()
        finally:
            self._close_logger()

    def _setup_logger(self) -> None:
        handler = logging.FileHandler(
            self.run_dir / "run.log", mode="x", encoding="utf-8"
        )
        formatter = logging.Formatter(
            "%(asctime)sZ %(levelname)s %(message)s",
            datefmt="%Y-%m-%dT%H:%M:%S",
        )
        formatter.converter = time.gmtime
        handler.setFormatter(formatter)
        self.logger.addHandler(handler)
        self._handler = handler

    def _close_logger(self) -> None:
        if self._handler is not None:
            self.logger.removeHandler(self._handler)
            self._handler.close()
            self._handler = None

    def _git(self, *args: str) -> str | None:
        try:
            result = subprocess.run(
                ["git", *args],
                cwd=self.project_root,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=self.VERSION_TIMEOUT,
                check=True,
            )
        except (OSError, subprocess.SubprocessError):
            return None
        return result.stdout.strip()

    def _collect_git_info(self) -> dict[str, Any]:
        commit = self._git("rev-parse", "HEAD")
        branch = self._git("symbolic-ref", "--quiet", "--short", "HEAD")
        porcelain = self._git("status", "--porcelain", "--untracked-files=normal")
        return {
            "commit": commit,
            "branch": branch,
            "dirty": bool(porcelain) if porcelain is not None else None,
        }

    def _collect_environment(self) -> dict[str, Any]:
        packages = {}
        for package in self.PYTHON_PACKAGES:
            try:
                packages[package] = metadata.version(package)
            except metadata.PackageNotFoundError:
                continue

        return {
            "python_version": platform.python_version(),
            "python_implementation": platform.python_implementation(),
            "os": platform.system(),
            "os_release": platform.release(),
            "architecture": platform.machine(),
            "cpu_count": os.cpu_count(),
            "packages": packages,
        }

    @classmethod
    def _calculate_checksum(cls, path: Path) -> str:
        digest = hashlib.sha256()
        with path.open("rb") as file:
            for chunk in iter(lambda: file.read(cls.CHUNK_SIZE), b""):
                digest.update(chunk)
        return digest.hexdigest()

    def _get_file_metadata(
        self,
        path: str | Path,
        checksum: bool,
    ) -> dict[str, Any]:
        resolved = self._resolve_path(path)
        if not resolved.is_file():
            raise FileNotFoundError("Expected an existing regular file")

        before = resolved.stat()
        sha256 = self._calculate_checksum(resolved) if checksum else None
        after = resolved.stat()
        if (
            before.st_size, before.st_mtime_ns, before.st_ino
        ) != (
            after.st_size, after.st_mtime_ns, after.st_ino
        ):
            raise RuntimeError("File changed while collecting metadata")

        return {
            "path": self._display_path(resolved),
            "size_bytes": after.st_size,
            "modified_at": datetime.fromtimestamp(
                after.st_mtime, tz=timezone.utc
            ).isoformat(),
            "sha256": sha256,
        }

    @staticmethod
    def _upsert_file(
        records: list[dict[str, Any]],
        record: dict[str, Any],
    ) -> None:
        for index, previous in enumerate(records):
            if previous["path"] == record["path"]:
                records[index] = record
                return
        records.append(record)

    def add_input(self, path: Path, checksum: bool = True) -> None:
        """Register an input file before using it."""
        self._require_running()
        self._upsert_file(self.inputs, self._get_file_metadata(path, checksum))

    def add_output(self, path: Path, checksum: bool = True) -> None:
        """Register an output file after writing it."""
        self._require_running()
        self._upsert_file(self.outputs, self._get_file_metadata(path, checksum))

    def add_parameter(self, name: str, value: Any) -> None:
        self._require_running()
        self.parameters.update(_json_value({name: value}))

    def add_metric(self, name: str, value: Any) -> None:
        self.add_metrics({name: value})

    def add_metrics(self, metrics: dict[str, Any]) -> None:
        self._require_running()
        self.metrics.update(_json_value(metrics))

    def add_parent(self, run_id: str) -> None:
        self._require_running()
        if not run_id or run_id == self.run_id:
            raise ValueError("Invalid parent run identifier")
        if run_id not in self.parent_runs:
            self.parent_runs.append(run_id)

    def _get_tool_version(self, command: list[str]) -> dict[str, Any]:
        try:
            result = subprocess.run(
                command,
                cwd=self.project_root,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=self.VERSION_TIMEOUT,
                check=False,
            )
        except (OSError, subprocess.SubprocessError) as exc:
            return {
                "version": None,
                "returncode": None,
                "error": type(exc).__name__,
            }

        # Some tools (e.g. MAFFT) write their version to stderr.
        output = "\n".join(
            part.strip() for part in (result.stdout, result.stderr) if part.strip()
        )
        return {
            "version": output[:1000] or None,
            "returncode": result.returncode,
        }

    def add_tool(self, name: str, version_command: list[str]) -> None:
        """Register a software version; a failed probe is documented."""
        self._require_running()
        if not isinstance(version_command, list) or not version_command or not all(
            isinstance(arg, str) for arg in version_command
        ):
            raise ValueError("Version command must be a nonempty list of strings")
        self.tools[name] = {
            "version_command": _redact_command(version_command),
            **self._get_tool_version(version_command),
        }
        if self.tools[name]["version"] is None:
            self.logger.warning("Version unavailable for tool: %s", name)

    def run_command(
        self,
        command: list[str],
        stdout_path: Path | None = None,
        cwd: Path | None = None,
    ) -> None:
        """Run a command without a shell, documenting time and exit status.

        If stdout_path is specified, stream stdout to a new file rather
        than holding it in memory. Existing files are never overwritten
        by this redirection. Stderr is inherited, not saved in metadata.
        A partial stdout file may remain after a failed command.
        """
        self._require_running()
        if not isinstance(command, list) or not command or not all(
            isinstance(arg, str) for arg in command
        ):
            raise ValueError("Command must be a nonempty list of strings")

        working_dir = self._resolve_path(cwd) if cwd is not None else self.project_root
        output = self._resolve_path(stdout_path) if stdout_path is not None else None
        record = {
            "command": _redact_command(command),
            "cwd": self._display_path(working_dir),
            "stdout_path": self._display_path(output) if output is not None else None,
            "started_at": datetime.now(timezone.utc).isoformat(),
            "status": "running",
            "returncode": None,
            "duration_seconds": None,
        }
        self.commands.append(record)
        self.save()
        counter = time.perf_counter()
        try:
            if output is None:
                result = subprocess.run(command, cwd=working_dir, check=True)
            else:
                output.parent.mkdir(parents=True, exist_ok=True)
                with output.open("xb") as stream:
                    result = subprocess.run(
                        command, cwd=working_dir, stdout=stream, check=True
                    )
            record["returncode"] = result.returncode
            record["status"] = "success"
        except BaseException as exc:
            record["status"] = (
                "interrupted"
                if isinstance(exc, (KeyboardInterrupt, SystemExit))
                else "failed"
            )
            record["error_type"] = type(exc).__name__
            if isinstance(exc, subprocess.CalledProcessError):
                record["returncode"] = exc.returncode
            # Preserve the original failure even if saving metadata fails.
            record["duration_seconds"] = time.perf_counter() - counter
            try:
                self.save()
            except Exception:
                self.logger.error("Failed to persist command failure")
            raise
        else:
            record["duration_seconds"] = time.perf_counter() - counter
            self.save()

    def _record_error(
        self,
        exc_type: type[BaseException],
        exc_value: BaseException,
        exc_traceback,
    ) -> None:
        # Exception messages and source lines can contain confidential data.
        self.error = {
            "type": exc_type.__name__,
            "frames": [
                {
                    "file": self._display_path(Path(frame.filename)),
                    "line": frame.lineno,
                    "function": frame.name,
                }
                for frame in traceback.extract_tb(exc_traceback)
            ],
        }
        if isinstance(exc_value, subprocess.CalledProcessError):
            self.error["returncode"] = exc_value.returncode
        self.logger.error("Experiment exception: %s", exc_type.__name__)

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible snapshot of the experiment."""
        return _json_value({
            "schema_version": self.SCHEMA_VERSION,
            "run_id": self.run_id,
            "name": self.name,
            "description": self.description,
            "script_path": self._display_path(self.script_path),
            "status": self.status,
            "started_at": self.started_at,
            "finished_at": self.finished_at,
            "duration_seconds": self.duration,
            "git": self.git_info,
            "environment": self.environment,
            "parameters": self.parameters,
            "inputs": self.inputs,
            "outputs": self.outputs,
            "metrics": self.metrics,
            "tools": self.tools,
            "commands": self.commands,
            "parent_runs": self.parent_runs,
            "error": self.error,
        })

    def _write_manifest(self, data: dict[str, Any]) -> Path:
        """Write to the same directory and atomically replace the manifest."""
        temporary_path: Path | None = None
        try:
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                dir=self.run_dir,
                prefix=".manifest-",
                suffix=".tmp",
                delete=False,
            ) as stream:
                temporary_path = Path(stream.name)
                json.dump(data, stream, indent=2, ensure_ascii=False, allow_nan=False)
                stream.write("\n")
                stream.flush()
                os.fsync(stream.fileno())
            os.replace(temporary_path, self.manifest_path)
            return self.manifest_path
        finally:
            if temporary_path is not None:
                temporary_path.unlink(missing_ok=True)

    def save(self) -> Path:
        """Persist a snapshot, also usable for manual checkpoints."""
        if self.status == "initialized":
            raise RuntimeError("Call start() before save()")
        return self._write_manifest(self.to_dict())
