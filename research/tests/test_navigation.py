"""Shared builds must preserve strict validation and complete generated files."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stdout
import hashlib
from io import StringIO
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from threading import Event
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import navigation
import research
from external_artifacts import sha256_file


class NavigationTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.repo = Path(temporary.name)
        self.root = self.repo / "research"
        self.root.mkdir()
        self.status = self.root / "MATH_STATUS.json"
        self.status.write_text("{}")
        self.enterContext(patch.multiple(research, ROOT=self.root, STATUS=self.status))

    def test_render_preserves_unchanged_files_and_replaces_changed_files(self):
        path = self.root / "STATUS.md"
        path.write_text("before")
        path.chmod(0o640)
        version = research.catalogue_version()
        with path.open() as old:
            research.publish_navigation({path: "after"}, version)
            self.assertEqual(old.read(), "before")
        self.assertEqual(path.read_text(), "after")
        self.assertEqual(path.stat().st_mode & 0o777, 0o640)
        inode = path.stat().st_ino
        research.publish_navigation({path: "after"}, version)
        self.assertEqual(path.stat().st_ino, inode)

    def test_late_render_cannot_overwrite_a_newer_catalogue(self):
        version = research.catalogue_version()
        self.status.write_text('{"revision": 2}')
        path = self.root / "README.md"
        path.write_text("current")
        with self.assertRaisesRegex(ValueError, "changed during rendering"):
            research.publish_navigation({path: "obsolete"}, version)
        self.assertEqual(path.read_text(), "current")

    def test_failed_staging_publishes_no_partial_pages(self):
        first = self.root / "STATUS.md"
        first.write_text("old")
        second = self.root / "README.md"
        second.symlink_to(self.status)
        with self.assertRaisesRegex(ValueError, "symlink"):
            research.publish_navigation({first: "new", second: "bad"}, research.catalogue_version())
        self.assertEqual(first.read_text(), "old")
        self.assertEqual(self.status.read_text(), "{}")

    def test_same_size_edit_and_retarget_with_restored_mtime_are_visible(self):
        subprocess.run(["git", "init", "-q"], cwd=self.repo, check=True)
        proof = self.root / "proof.md"
        proof.write_bytes(b"old")
        link = self.root / "link"
        link.symlink_to(proof)
        before = navigation.fingerprint(self.repo)
        info = proof.stat()
        sha256_file(proof)
        replacement = self.root / "new"
        replacement.write_bytes(b"new")
        os.utime(replacement, ns=(info.st_atime_ns, info.st_mtime_ns))
        replacement.replace(proof)
        self.assertEqual(sha256_file(proof), hashlib.sha256(b"new").hexdigest())
        changed = navigation.fingerprint(self.repo)
        self.assertNotEqual(before, changed)
        link.unlink()
        link.symlink_to(self.status)
        self.assertNotEqual(changed, navigation.fingerprint(self.repo))

    def test_only_overlapping_checks_share_outcomes_including_failures(self):
        started, joined = Event(), Event()
        flock = navigation.fcntl.flock

        def observe(fd, mode):
            if started.is_set():
                joined.set()
            return flock(fd, mode)

        def leader():
            started.set()
            self.assertTrue(joined.wait(5))
            return 2, "stale"

        with patch.object(navigation.fcntl, "flock", observe), redirect_stdout(StringIO()):
            with ThreadPoolExecutor(max_workers=2) as pool:
                first = pool.submit(navigation.shared_check, self.root, "key", leader)
                self.assertTrue(started.wait(5))
                other = pool.submit(navigation.shared_check, self.root, "key", self.fail)
                self.assertEqual(first.result(), (2, "stale"))
                self.assertEqual(other.result(), (2, "stale"))
        self.assertEqual(navigation.shared_check(self.root, "key", lambda: (0, "fresh")), (0, "fresh"))

    def test_abandoned_job_never_authorizes_a_pass(self):
        (self.root / "key").write_text('[0, "old success"]')
        actual = navigation.shared_check(self.root, "key", lambda: (1, "failed"))
        self.assertEqual(actual, (1, "failed"))

    def test_retry_uses_the_second_result_and_never_accepts_continuous_edits(self):
        with patch.object(navigation, "ROOT", self.root), patch.object(sys, "argv", ["navigation"]), \
                patch.object(navigation, "fingerprint", side_effect=["a", "b", "b", "b", "a", "b", "b", "c"]), \
                patch.object(navigation, "run_checks", side_effect=[(0, "old"), (1, "new"), (0, ""), (0, "")]), \
                redirect_stdout(StringIO()) as output:
            self.assertEqual(navigation.main(), 1)
            self.assertNotIn("old", output.getvalue())
            self.assertIn("new", output.getvalue())
            with self.assertRaisesRegex(SystemExit, "No stable result"):
                navigation.main()
