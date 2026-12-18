"""Regression tests for the provenance module (unittest and pytest compatible)."""

import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from utils.provenance import ExperimentRun


class TestExperimentRun(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def new_run(self, **kwargs):
        return ExperimentRun("test", self.root, Path("provenance"), **kwargs)

    @staticmethod
    def read(run):
        return json.loads(run.manifest_path.read_text(encoding="utf-8"))

    def test_success_and_initial_manifest(self):
        with self.new_run(parameters={"threads": 8, "seed": 42}) as run:
            initial = self.read(run)
            self.assertEqual(initial["status"], "running")
            self.assertIsNone(initial["finished_at"])
            run.add_parameter("model", "GTR+F+G4")
            run.add_metrics({"n_sequences": 1000, "alignment_length": 16569})
            run.add_parent("previous-run")
            run.add_parent("previous-run")
            run.add_tool("python", [sys.executable, "--version"])
            run.save()
            self.assertEqual(self.read(run)["metrics"]["n_sequences"], 1000)

        final = self.read(run)
        self.assertEqual(final["status"], "success")
        self.assertEqual(final["parameters"]["model"], "GTR+F+G4")
        self.assertEqual(final["parent_runs"], ["previous-run"])
        self.assertGreaterEqual(final["duration_seconds"], 0)
        self.assertIsNotNone(final["finished_at"])
        self.assertIn("Python", final["tools"]["python"]["version"])
        self.assertTrue((run.run_dir / "run.log").exists())
        self.assertIsNone(run._handler)

    def test_file_metadata_and_no_checksum(self):
        path = self.root / "input.fasta"
        path.write_bytes(b">one\nACGT\n")
        with self.new_run() as run:
            run.add_input(Path("input.fasta"))
            run.add_input(path)
            run.add_output(path, checksum=False)
        document = self.read(run)
        record = document["inputs"][0]
        self.assertEqual(len(document["inputs"]), 1)
        self.assertEqual(record["path"], "input.fasta")
        self.assertEqual(record["size_bytes"], path.stat().st_size)
        self.assertEqual(record["sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
        self.assertIsNone(document["outputs"][0]["sha256"])

    def test_error_does_not_disclose_exception_message(self):
        run = self.new_run()
        with self.assertRaisesRegex(ValueError, "patient-secret"):
            with run:
                raise ValueError("patient-secret")
        final = self.read(run)
        self.assertEqual(final["status"], "failed")
        self.assertEqual(final["error"]["type"], "ValueError")
        self.assertTrue(final["error"]["frames"])
        self.assertNotIn("patient-secret", run.manifest_path.read_text())
        self.assertIsNone(run._handler)

    def test_interruption(self):
        run = self.new_run()
        with self.assertRaises(KeyboardInterrupt):
            with run:
                raise KeyboardInterrupt
        self.assertEqual(self.read(run)["status"], "interrupted")

    def test_external_command_and_stdout(self):
        with self.new_run() as run:
            run.run_command(
                [sys.executable, "-c", "print('ACGT')"],
                stdout_path=Path("output.txt"),
            )
            run.add_output(Path("output.txt"))
        self.assertEqual((self.root / "output.txt").read_text().strip(), "ACGT")
        command = self.read(run)["commands"][0]
        self.assertEqual(command["status"], "success")
        self.assertEqual(command["returncode"], 0)
        self.assertGreaterEqual(command["duration_seconds"], 0)

    def test_external_command_failure(self):
        run = self.new_run()
        with self.assertRaises(subprocess.CalledProcessError):
            with run:
                run.run_command([sys.executable, "-c", "raise SystemExit(7)"])
        document = self.read(run)
        self.assertEqual(document["status"], "failed")
        self.assertEqual(document["commands"][0]["returncode"], 7)
        self.assertEqual(document["commands"][0]["status"], "failed")

    def test_existing_stdout_not_overwritten(self):
        path = self.root / "output.txt"
        path.write_text("original")
        run = self.new_run()
        with self.assertRaises(FileExistsError):
            with run:
                run.run_command([sys.executable, "-c", "print(1)"], stdout_path=path)
        self.assertEqual(path.read_text(), "original")
        self.assertEqual(self.read(run)["commands"][0]["status"], "failed")

    def test_sensitive_key_redaction(self):
        with self.new_run(parameters={"nested": {"api_key": "secret123"}}) as run:
            run.run_command(
                [sys.executable, "-c", "pass", "--token", "secret456"],
                stdout_path=Path("output.txt"),
            )
        document = self.read(run)
        self.assertEqual(document["parameters"]["nested"]["api_key"], "[REDACTED]")
        self.assertEqual(document["commands"][0]["command"][-1], "[REDACTED]")
        self.assertNotIn("secret123", run.manifest_path.read_text())
        self.assertNotIn("secret456", run.manifest_path.read_text())

    def test_concurrent_runs_have_distinct_directories(self):
        def execute(index):
            with self.new_run() as run:
                run.add_metric("index", index)
            return run.run_id, self.read(run)["metrics"]["index"]

        with ThreadPoolExecutor(max_workers=3) as executor:
            results = list(executor.map(execute, range(6)))
        self.assertEqual(len({identifier for identifier, _ in results}), 6)
        self.assertEqual({index for _, index in results}, set(range(6)))

    def test_invalid_metrics_and_lifecycle(self):
        run = self.new_run()
        with self.assertRaises(RuntimeError):
            run.add_metric("before_start", 1)
        with run:
            with self.assertRaises(ValueError):
                run.add_metric("nan", float("nan"))
            with self.assertRaises(TypeError):
                run.add_metric("object", object())
            with self.assertRaises(ValueError):
                run.add_parent(run.run_id)
        with self.assertRaises(RuntimeError):
            run.start()

    def test_missing_tool_version(self):
        with self.new_run() as run:
            run.add_tool("missing", ["nonexistent-provenance-tool", "--version"])
        self.assertIsNone(self.read(run)["tools"]["missing"]["version"])
        self.assertEqual(self.read(run)["status"], "success")

    def test_preserve_original_error_if_final_save_fails(self):
        run = self.new_run()
        with self.assertRaisesRegex(ValueError, "original failure"):
            with run:
                run._write_manifest = lambda data: self._raise_disk_error()
                raise ValueError("original failure")
        self.assertIsNone(run._handler)

    @staticmethod
    def _raise_disk_error():
        raise OSError("simulated disk failure")

    def test_git_state_before_provenance_creation(self):
        try:
            subprocess.run(["git", "init", "-q", str(self.root)], check=True)
        except (OSError, subprocess.CalledProcessError):
            self.skipTest("git unavailable")
        subprocess.run(
            ["git", "-C", str(self.root), "-c", "user.name=Test",
             "-c", "user.email=test@example.invalid", "commit",
             "--allow-empty", "-qm", "Initial commit"],
            check=True,
        )
        with self.new_run() as run:
            self.assertFalse(run.git_info["dirty"])
            self.assertIsNotNone(run.git_info["commit"])


if __name__ == "__main__":
    unittest.main()
