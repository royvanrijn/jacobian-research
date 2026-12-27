"""Coordinate overlapping navigation checks in a shared Linux checkout."""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile

from external_artifacts import artifact_manifest

ROOT = Path(__file__).resolve().parents[1]
REPOSITORY = ROOT.parent


def fingerprint(repository):
    """Detect concurrent edits, including untracked sources and linked artifacts.

    This is only a change detector. It never substitutes for the content
    digests checked by the validator or records a pass for a future command.
    """
    names = subprocess.check_output(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
        cwd=repository).decode().split("\0")
    artifact_manifest.cache_clear()
    _, external = artifact_manifest(repository)
    files = set(filter(None, names)) | external.keys()
    # Empty manuscript directories are also significant to check_portfolio.
    for directory in ("results", "results/published", "unpublished"):
        parent = repository / directory
        if parent.is_dir():
            files.update(directory + "/" + p.name for p in parent.iterdir() if p.is_dir())
    digest = hashlib.sha256(os.fsencode(sys.executable) + sys.version.encode())
    for name in sorted(files):
        path = repository / name
        digest.update(os.fsencode(name) + b"\0")
        try:
            info = path.lstat()
            if stat.S_ISDIR(info.st_mode):
                # Generated __pycache__ directories do not change paper membership.
                digest.update(b"directory")
                continue
            if stat.S_ISLNK(info.st_mode):
                digest.update(os.fsencode(os.readlink(path)) + b"\0")
                info = path.stat()
            digest.update(str((info.st_dev, info.st_ino, info.st_mode, info.st_size,
                               info.st_mtime_ns, info.st_ctime_ns)).encode())
        except FileNotFoundError:
            digest.update(b"missing")
    return digest.hexdigest()


def run_checks():
    """Run both independent gates, stopping the tests on an early validation failure."""
    with tempfile.TemporaryFile() as log, subprocess.Popen(
            [sys.executable, "-m", "unittest", "discover", "-s", "tests", "-q"],
            cwd=ROOT, stdout=log, stderr=subprocess.STDOUT) as tests:
        try:
            check = subprocess.run([sys.executable, "scripts/research.py", "check"],
                                   cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if check.returncode:
                return check.returncode, check.stdout.decode()
            status = tests.wait()
            log.seek(0)
            return status, check.stdout.decode() + log.read().decode()
        finally:
            if tests.poll() is None:
                tests.terminate()


def shared_check(directory, key, run):
    """Share only a live check. Unlink before waking peers, even on failure."""
    path = directory / key
    with path.open("a+") as job:
        fcntl.flock(job, fcntl.LOCK_EX)
        if not os.fstat(job.fileno()).st_nlink:
            # The leader removed this file before unlocking it. Only peers
            # that already had it open can read its completed result.
            job.seek(0)
            print("Joined a concurrent check of the same inputs.")
            return tuple(json.load(job))
        # A previous leader may have been interrupted. A linked file is
        # never a receipt, even if it happens to contain a complete log.
        job.truncate(0)
        status, output = run()
        json.dump((status, output), job)
        job.flush()
        path.unlink()
        return status, output


def check_index(repository):
    """Check a captured Git index, including any staged navigation changes."""
    tree = subprocess.check_output(["git", "write-tree"], cwd=repository, text=True).strip()
    objects = subprocess.check_output(
        ["git", "rev-parse", "--path-format=absolute", "--git-path", "objects"],
        cwd=repository, text=True).strip()
    print(f"Checking staged tree {tree} in a temporary directory.", flush=True)
    # Never let a caller's private Git index or worktree settings escape
    # into the exported files or the test suite's temporary Git fixtures.
    local = subprocess.check_output(["git", "rev-parse", "--local-env-vars"],
                                    cwd=repository, text=True).splitlines()
    env = {k: v for k, v in os.environ.items() if k not in local}
    with tempfile.TemporaryDirectory(prefix="navigation-index-") as directory:
        snapshot = Path(directory)
        subprocess.run(["git", "init", "-q"], cwd=snapshot, env=env, check=True)
        subprocess.run(["git", "read-tree", "-m", "-u", tree], cwd=snapshot, check=True,
                       env={**env, "GIT_ALTERNATE_OBJECT_DIRECTORIES": objects})
        # External inputs are deliberately absent from Git. Preserve their
        # exact targets and let the normal containment and hash checks run.
        _, external = artifact_manifest(snapshot)
        for name in external:
            source = repository / name
            target = snapshot / name
            if target.parent.resolve() != target.parent or target.is_symlink():
                sys.exit(f"Refusing an artifact path through a symlink: {name}")
            if target.exists():
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            if source.is_symlink():
                target.symlink_to(source.resolve())
            elif source.is_file():
                shutil.copyfile(source, target)
        return subprocess.call([sys.executable, "scripts/navigation.py"],
                               cwd=snapshot / "research", env=env)


def main():
    if not __debug__:
        sys.exit("Navigation checks require Python assertions. Remove -O or PYTHONOPTIMIZE.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", action="store_true", help="check the staged tree in isolation")
    if parser.parse_args().index:
        return check_index(REPOSITORY)
    directory = ROOT / ".cache" / "navigation"
    directory.mkdir(parents=True, exist_ok=True)
    for attempt in range(2):
        before = fingerprint(REPOSITORY)
        status, output = shared_check(directory, before, run_checks)
        if fingerprint(REPOSITORY) == before:
            print(output, end="")
            return status
        if not attempt:
            print("Navigation inputs changed during validation. Retrying once.", flush=True)
    sys.exit("Navigation inputs changed again. No stable result. Rerun make check-navigation "
             "or check a staged tree with make check-navigation-index.")


if __name__ == "__main__":
    sys.exit(main())
