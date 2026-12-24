"""Native COW transaction controls; never use repository scientific payloads."""

from __future__ import annotations

import errno
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
try:
    spec = importlib.util.spec_from_file_location("cow_apply_tested", SCRIPTS / "apply_apfs_dedup.py")
    assert spec is not None and spec.loader is not None
    cow = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cow)
finally:
    sys.path.pop(0)


@unittest.skipUnless(sys.platform == "darwin", "Native APFS clone tooling is macOS-specific")
class CowTransactionTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="cow-transaction-test-", dir=Path(tempfile.gettempdir()).resolve())
        self.root = Path(self.temp.name)
        self.source = self.root / "source.xml"
        self.target = self.root / "target.xml"
        payload = b"same-scientific-bytes\n" * 16384
        self.source.write_bytes(payload)
        self.target.write_bytes(payload)
        self.digest = cow.prep.sha256(self.source)
        self.source_state = cow.metadata(self.source)
        self.target_state = cow.metadata(self.target)
        self.journal = cow.Journal(self.root / "journal.jsonl")
        self.fd = cow.open_verified(self.source, self.source_state, self.digest)

    def tearDown(self):
        os.close(self.fd)
        self.journal.close()
        self.temp.cleanup()

    def replace(self, fault=None):
        return cow.replace_one(self.source, self.fd, self.source_state, self.target,
                               self.target_state, self.digest, self.journal, fault)

    def test_publish_keeps_bytes_metadata_single_links(self):
        result = self.replace()
        self.assertEqual(cow.prep.sha256(self.target), self.digest)
        self.assertNotEqual(result["after"]["inode"], self.target_state["inode"])
        self.assertNotEqual(result["after"]["inode"], self.source_state["inode"])
        self.assertEqual(result["after"]["nlink"], 1)
        self.assertFalse(list(self.root.glob(".dvbfixer-cow-*")))
        with self.target.open("r+b") as stream:
            stream.write(b"independent-write")
        self.assertEqual(cow.prep.sha256(self.source), self.digest)

    def test_changed_target_refused(self):
        self.target.write_bytes(b"user update")
        with self.assertRaises(RuntimeError):
            self.replace()
        self.assertEqual(self.target.read_bytes(), b"user update")

    def test_wrong_hash_refused(self):
        with self.assertRaises(RuntimeError):
            cow.replace_one(self.source, self.fd, self.source_state, self.target,
                            self.target_state, "0" * 64, self.journal)
        self.assertEqual(cow.metadata(self.target)["inode"], self.target_state["inode"])

    def test_failure_before_publish_keeps_original(self):
        def fault(phase):
            if phase == "before_publish":
                raise RuntimeError("injected failure")
        with self.assertRaises(RuntimeError):
            self.replace(fault)
        self.assertEqual(cow.metadata(self.target)["inode"], self.target_state["inode"])
        self.assertFalse(list(self.root.glob(".dvbfixer-cow-*")))

    def test_cancellation_after_publish_rolls_back(self):
        def fault(phase):
            if phase == "after_publish":
                raise KeyboardInterrupt("injected cancellation")
        with self.assertRaises(KeyboardInterrupt):
            self.replace(fault)
        self.assertEqual(cow.prep.sha256(self.target), self.digest)
        self.assertFalse(list(self.root.glob(".dvbfixer-cow-*")))
        events = [json.loads(line)["event"] for line in (self.root / "journal.jsonl").read_text().splitlines()]
        self.assertIn("rolled_back", events)

    def test_full_disk_before_publication_keeps_original(self):
        with patch.object(cow, "clone_fd", side_effect=OSError(errno.ENOSPC, "injected full disk")):
            with self.assertRaises(OSError):
                self.replace()
        self.assertEqual(cow.metadata(self.target)["inode"], self.target_state["inode"])

    def test_preexisting_temporary_not_adopted(self):
        def existing(fd, parent, name):
            (parent / name).write_bytes(b"unrelated reservation")
            raise FileExistsError(errno.EEXIST, "injected collision")
        with patch.object(cow, "clone_fd", side_effect=existing):
            with self.assertRaises(FileExistsError):
                self.replace()
        leftovers = list(self.root.glob(".dvbfixer-cow-*"))
        self.assertEqual(len(leftovers), 1)
        self.assertEqual(leftovers[0].read_bytes(), b"unrelated reservation")
        self.assertEqual(cow.metadata(self.target)["inode"], self.target_state["inode"])

    def test_changed_source_before_publish_does_not_replace_target(self):
        def fault(phase):
            if phase == "before_publish":
                self.source.write_bytes(b"concurrent source update")
        with self.assertRaises(RuntimeError):
            self.replace(fault)
        self.assertEqual(cow.metadata(self.target)["inode"], self.target_state["inode"])
        self.assertEqual(self.source.read_bytes(), b"concurrent source update")

    def test_concurrent_published_edit_retains_backup(self):
        def fault(phase):
            if phase == "after_publish":
                self.target.write_bytes(b"concurrent target update")
                raise RuntimeError("injected verifier failure")
        with self.assertRaisesRegex(RuntimeError, "retained rollback"):
            self.replace(fault)
        self.assertEqual(self.target.read_bytes(), b"concurrent target update")
        backups = list(self.root.glob("*.backup"))
        self.assertEqual(len(backups), 1)
        self.assertEqual(cow.prep.sha256(backups[0]), self.digest)

    def test_hard_exit_after_publish_retains_recoverable_copy(self):
        payload = self.root / "case.json"
        payload.write_text(json.dumps({"source": str(self.source), "target": str(self.target),
                                       "source_state": self.source_state, "target_state": self.target_state,
                                       "digest": self.digest}))
        child = """
import json,os,sys
from pathlib import Path
import apply_apfs_dedup as c
d=json.loads(Path(sys.argv[1]).read_text())
j=c.Journal(Path(sys.argv[2]))
fd=c.open_verified(Path(d['source']),d['source_state'],d['digest'])
def fault(phase):
    if phase=='after_publish': os._exit(97)
c.replace_one(Path(d['source']),fd,d['source_state'],Path(d['target']),d['target_state'],d['digest'],j,fault)
"""
        journal_path = self.root / "crash.jsonl"
        result = subprocess.run([sys.executable, "-B", "-c", child, str(payload), str(journal_path)],
                                env={**os.environ, "PYTHONPATH": str(SCRIPTS)}, capture_output=True, text=True)
        self.assertEqual(result.returncode, 97, result.stderr)
        events = [json.loads(line) for line in journal_path.read_text().splitlines()]
        intent = next(row for row in events if row["event"] == "intent")
        published = next(row for row in events if row["event"] == "published")
        backup = Path(intent["backup"])
        self.assertTrue(backup.is_file())
        cow.restore_backup(self.target, backup, published["state"], self.target_state,
                           self.digest, self.journal, intent["tx"])
        self.assertEqual(cow.prep.sha256(self.target), self.digest)
        self.assertFalse(backup.exists())

    def test_old_inode_writer_is_preserved_and_run_stops(self):
        writer = os.open(self.target, os.O_RDWR)
        try:
            def fault(phase):
                if phase == "after_publish":
                    os.write(writer, b"concurrent-old-inode-write")
            with self.assertRaisesRegex(RuntimeError, "Concurrent old-inode"):
                self.replace(fault)
            copies = list(self.root.glob("*.concurrent"))
            self.assertEqual(len(copies), 1)
            self.assertTrue(copies[0].read_bytes().startswith(b"concurrent-old-inode-write"))
            self.assertEqual(cow.prep.sha256(self.target), self.digest)
        finally:
            os.close(writer)

    def postflight(self, partial=False, completed_groups=1, union=False, duplicate=False, uncovered=False, force_prefix=False):
        plan = self.root / "plan.json"
        summary = self.root / "summary.json"
        output = self.root / "readback.json"
        groups = [{"sha256": self.digest,
            "canonical": {"path": str(self.source), **self.source_state},
            "targets": [{"path": str(self.target), **self.target_state}]}]
        if uncovered:
            source2, target2 = self.root / "source2", self.root / "target2"
            source2.write_bytes(b"different fixture")
            target2.write_bytes(b"different fixture")
            groups.append({"sha256": cow.prep.sha256(source2),
                           "canonical": {"path": str(source2), **cow.metadata(source2)},
                           "targets": [{"path": str(target2), **cow.metadata(target2)}]})
        plan.write_text(json.dumps({"groups": groups}))
        summary.write_text(json.dumps({"status": "stopped_or_partial" if partial else "completed",
                                      "plan_sha256": cow.prep.sha256(plan), "groups_completed": completed_groups,
                                      "files_committed": 1, "start_group": 0, "groups_requested": 1}))
        args = [sys.executable, "-B", str(SCRIPTS / "verify_apfs_dedup.py"),
                "--plan", str(plan), "--summary", str(summary),
                "--journal", str(self.root / "journal.jsonl"), "--output", str(output)]
        if (partial and not union) or force_prefix:
            args.append("--committed-prefix")
        if union:
            args.append("--completed-union")
        if duplicate:
            args.extend(["--summary", str(summary), "--journal", str(self.root / "journal.jsonl")])
        result = subprocess.run(args, capture_output=True, text=True)
        return result, output

    def test_independent_postflight_accepts_original_bytes(self):
        self.replace()
        result, output = self.postflight()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(output.read_text())["target_files_verified"], 1)

    def test_independent_postflight_rejects_later_change(self):
        self.replace()
        self.target.write_bytes(b"changed after publication")
        result, output = self.postflight()
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(output.exists())

    def test_reader_gate_checks_only_pending_scope_and_records_actor(self):
        opened = {str(self.target): [{"pid": "123", "command": "fixture-reader"}]}
        cow.refuse_active(opened, [str(self.source)], self.journal)
        with self.assertRaisesRegex(RuntimeError, "Active consumer"):
            cow.refuse_active(opened, [str(self.target)], self.journal)
        events = [json.loads(line) for line in (self.root / "journal.jsonl").read_text().splitlines()]
        self.assertEqual(events[-1]["matches"][0]["readers"][0]["pid"], "123")

    def test_complete_prefix_is_not_reported_as_whole_run(self):
        self.replace()
        result, output = self.postflight(partial=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(output.read_text())["verified_scope"], "whole_completed_group_prefix_only")

    def test_partial_group_cannot_pass_prefix_postflight(self):
        self.replace()
        result, output = self.postflight(partial=True, completed_groups=0)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(output.exists())

    def test_prefix_and_union_modes_cannot_be_combined(self):
        self.replace()
        result, output = self.postflight(partial=True, union=True, force_prefix=True)
        # Prefix and union flags deliberately cannot be combined.
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(output.exists())

    def test_union_preserves_partial_original_status(self):
        self.replace()
        result, output = self.postflight(partial=True, union=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(output.read_text())["original_runs"][0]["original_run_status"], "stopped_or_partial")

    def test_complete_union_accepts_whole_scope(self):
        self.replace()
        result, output = self.postflight(union=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        data = json.loads(output.read_text())
        self.assertEqual(data["verified_scope"], "complete_plan_union_of_original_runs")
        self.assertEqual(data["original_runs"][0]["original_run_status"], "completed")

    def test_union_refuses_duplicate_run(self):
        self.replace()
        result, output = self.postflight(union=True, duplicate=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(output.exists())

    def test_union_refuses_uncovered_group(self):
        self.replace()
        result, output = self.postflight(union=True, uncovered=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
