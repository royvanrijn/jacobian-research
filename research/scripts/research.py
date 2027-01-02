#!/usr/bin/env python3
"""Current research scopes, proof dependencies and publication integrity; no proof replay."""

from __future__ import annotations

import argparse
import ast
from contextlib import contextmanager
import fcntl
from functools import cache
import gc
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from zipfile import ZipFile

from dependency_graph import DependencyGraph, ENDPOINT_DEFAULT_ROLES, ENDPOINT_ROLES, GraphValidationError
from external_artifacts import repository_path, sha256_file
from dependency_sources import missing_source_closure
from dependency_coverage import check_coverage, check_inventory, coverage_state, render_coverage, declarations
from dependency_bounds import bounds_records, bound_comparisons
from dependency_references import check_references, reference_state, render_references
from dependency_tex_links import tex_proof_link_report, tex_proof_registration_issues
from publication_paths import result_paper_directories

ROOT = Path(__file__).resolve().parents[1]
REPOSITORY = ROOT.parent
STATUS = ROOT / "MATH_STATUS.json"
STATES = {"proved", "partial", "falsified"}
ASSURANCES = ("independent_replay", "formal_verification", "external_review")


def load() -> dict:
    return json.loads(STATUS.read_text())


def reference(value: str, base: Path | None = None, *, directory: bool = False) -> Path:
    assert isinstance(value, str) and value, "empty source reference"
    path = Path(value)
    assert not path.is_absolute(), f"absolute source reference: {value}"
    try:
        resolved = repository_path((ROOT if base is None else base) / path, REPOSITORY.resolve())
    except ValueError as error:
        raise AssertionError(f"reference escapes repository: {value}") from error
    assert resolved.is_dir() if directory else resolved.is_file(), f"missing reference: {value}"
    return resolved


def validate(data: dict, *, graph=None, evaluation=None) -> tuple[int, int]:
    assert data["schema_version"] in {2, 3}
    assert data["authority"] == "MATH_STATUS.json"
    topics = data["topics"]
    assert isinstance(topics, list) and topics, "no current research topics"

    @cache
    def parse_checker(path):
        if path.suffix == ".py":
            ast.parse(path.read_text(), filename=str(path))

    resolve = cache(lambda value: (ROOT / value).resolve())
    topic_ids, result_ids = set(), set()
    for topic in topics:
        assert topic["id"] not in topic_ids, "duplicate topic"
        topic_ids.add(topic["id"])
        for key in ("id", "title", "summary", "status"):
            assert isinstance(topic[key], str) and topic[key].strip(), f"empty topic {key}"
        assert re.fullmatch(r"[a-z0-9-]+", topic["id"]), "invalid topic identifier"
        assert topic["readme"] == topic["id"] + "/README.md", "topic guide must be its own README"
        reference(topic["readme"])
        if "verification_note" in topic:
            assert isinstance(topic["verification_note"], str) and topic["verification_note"].strip()
        if "replay_record" in topic:
            reference(topic["replay_record"])
        assert isinstance(topic["results"], list) and isinstance(topic["open_questions"], list)
        for result in topic["results"]:
            assert result["id"] not in result_ids, f"duplicate result: {result['id']}"
            result_ids.add(result["id"])
            assert result["state"] in STATES, f"invalid state: {result['id']}"
            for key in ("title", "scope", "proof_type"):
                assert isinstance(result[key], str) and result[key].strip(), f"empty {key}: {result['id']}"
            reference(result["canonical_source"])
            for path in result["evidence"]:
                reference(path)
            for flag in ASSURANCES:
                assert isinstance(result[flag], bool), f"invalid assurance: {result['id']}/{flag}"
            checker = result["checker"]
            if checker is None:
                assert result["artifact_hash"] is None, f"hash without checker: {result['id']}"
            else:
                checker_path = reference(checker)
                expected = "sha256:" + sha256_file(checker_path)
                assert result["artifact_hash"] == expected, f"changed checker source: {result['id']}"
                parse_checker(checker_path)
            for support in result.get("additional_checkers", []):
                support_path = reference(support["path"])
                actual = sha256_file(support_path)
                assert actual == support["sha256"], f"changed supporting checker: {result['id']}"
                parse_checker(support_path)
        for question in topic["open_questions"]:
            assert isinstance(question["question"], str) and question["question"].strip()
            reference(question["source"])
    graph = dependency_graph(data) if graph is None else graph
    assert graph is not None, "schema 2+ requires an explicit dependency graph"
    if data["schema_version"] >= 3:
        assert data.get("graph", {}).get("coverage", {}).get("schema_version") == 1, (
            "schema 3 requires the current research source inventory")
    generated = {(ROOT / name).resolve() for name in
                 ["STATUS.md", "SCOPES.md", "DEPENDENCIES.md", "COVERAGE.md", "REFERENCES.md", "BOUNDS.md", "README.md",
                  *(topic["readme"] for topic in topics)]}
    for node in graph.nodes.values():
        if node["supplemental"]:
            assert node["kind"] in {"source", "claim", "gap", "goal"}, (
                f"unknown graph node kind: {node['id']}")
        for source in node.get("sources", []):
            assert resolve(source["path"]) not in generated, (
                f"generated navigation cannot establish graph evidence: {node['id']}")
    for rule in graph.rules.values():
        if rule.get("proof"):
            assert resolve(rule["proof"]["path"]) not in generated, (
                f"generated navigation cannot prove an implication: {rule['id']}")
    for topic in topics:
        assert isinstance(topic.get("scope_notes"), list) and topic["scope_notes"], (
            f"missing scope audit: {topic['id']}")
        assert isinstance(topic.get("gap_ids"), list), f"missing gap mapping: {topic['id']}"
        for node_id in topic["gap_ids"]:
            assert node_id in graph.nodes, f"unknown topic gap: {topic['id']}/{node_id}"
        for question in topic["open_questions"]:
            assert question.get("kind") in {"mathematical", "formalization", "verification", "workflow"}, (
                f"unclassified open question: {topic['id']}")
            assert question.get("node") in topic["gap_ids"], f"unmapped open question: {topic['id']}"
        for result in topic["results"]:
            assert result["id"] in graph.incoming, f"unmapped principal result: {result['id']}"
            assert result.get("dependency_coverage") in {"complete", "partial"}, (
                f"unspecified dependency coverage: {result['id']}")
    bounds_records(graph, evaluation)
    return len(topics), len(result_ids)


def dependency_graph(data: dict) -> DependencyGraph | None:
    """Fixtures without a graph can still render; schema 2 validation requires it."""
    return DependencyGraph(data, ROOT, REPOSITORY, copy_data=False) if data.get("graph") else None


def proved_named_assumptions(graph, evaluation: dict) -> list[dict]:
    """Find literal assumptions whose exact registered input is now proved.

    This is an audit suggestion, not automatic discharge: the application and
    any formal-assumption boundary still need inspection before editing a route.
    """
    rows = []
    for kind, items in (("node", graph.nodes), ("implication", graph.rules)):
        for owner, item in items.items():
            for assumption in item.get("assumptions", []):
                if assumption in graph.nodes and evaluation[assumption]["state"] == "proved":
                    rows.append({"owner": owner, "owner_kind": kind, "assumption": assumption,
                                 "already_a_premise": assumption in item.get("premises", [])})
    return rows


def topic_progress(topic: dict, evaluation: dict) -> list[str]:
    if not evaluation or not topic.get("gap_ids"):
        return []
    resolved = [node_id for node_id in topic["gap_ids"]
                if evaluation[node_id]["state"] in {"proved", "falsified"}]
    unresolved = len(topic["gap_ids"]) - len(resolved)
    lines = ["**Computed obligations:** " + str(unresolved) + " unresolved; "
             + str(len(resolved)) + " resolved within their exact scope.", ""]
    closed_questions = [question["node"] for question in topic["open_questions"]
                        if question.get("node") in resolved]
    if closed_questions:
        lines += ["**Assessment update needed:** " + ", ".join(closed_questions)
                  + " now has a resolved graph state. Read the computed states below "
                    "when the authored assessment still uses open-problem wording.", ""]
    return lines


def tracked_question(question: dict, evaluation: dict) -> str:
    node_id = question.get("node")
    state = evaluation.get(node_id, {}).get("state", "unmapped")
    resolved = state in {"proved", "falsified"}
    label = state + (" (discharged)" if state == "proved" else "")
    return ("**" + question.get("kind", "mathematical") + " / " + label + ":** "
            + ("Authored question: " if resolved else "") + "["
            + question["question"] + "](" + question["source"] + ")"
            + (" — " + node_id if node_id else ""))


def render(data: dict, evaluation: dict | None = None) -> str:
    if evaluation is None:
        graph = dependency_graph(data)
        evaluation = graph.evaluate(distinct_blockers=True) if graph else {}
    lines = ["# Current mathematical status", "",
             "<!-- Generated by scripts/research.py render from MATH_STATUS.json. -->", "",
             "This is a map of the principal results and current open questions. "
             "A result's state applies to its stated scope. Publication, internal checking, "
             "independent replay, formal verification and external review remain separate.", "",
             "[Released and submitted papers](../results/README.md) · [Manuscripts in preparation](../unpublished/README.md) · "
             "[Research topics](README.md) · [Scope and gaps](SCOPES.md) · "
             "[Implications](DEPENDENCIES.md) · [Source coverage](COVERAGE.md) · [Bounds](BOUNDS.md) · [Cited sources](REFERENCES.md)", "",
             "The authored state describes the exact statement below. Graph status is computed "
             "from declared proof routes and current source pins; it is an internal evidence "
             "classification, not an independent proof audit. A proved scoped result can coexist "
             "with an open broader conjecture. Dependency coverage can remain partial.", ""]
    for topic in data["topics"]:
        lines += ["## " + topic["title"], "", topic["summary"], "",
                  "**Authored assessment:** " + topic["status"], "",
                  "[Topic guide](" + topic["readme"] + ")", ""]
        lines += topic_progress(topic, evaluation)
        if topic["results"]:
            lines += ["| Principal result | Authored state | Graph status | Scope |", "|---|---|---|---|"]
            for result in topic["results"]:
                cell = lambda text: text.replace("|", "\\|").replace("\n", " ")
                lines.append("| [" + cell(result["title"]) + "](" + result["canonical_source"] + ") | "
                             + result["state"] + " | " + evaluation.get(result["id"], {}).get("state", "unmapped")
                             + " | " + cell(result["scope"]) + " |")
            lines.append("")
        if topic["open_questions"]:
            lines += ["Tracked obligations (computed states):", ""]
            for question in topic["open_questions"]:
                lines.append("- " + tracked_question(question, evaluation))
            lines.append("")
    lines += ["The [structured record](MATH_STATUS.json) names each retained source, checker, "
              "evidence file and assurance flag. This navigation check does not rerun mathematics.", ""]
    return "\n".join(lines)


def markdown_cell(value: str) -> str:
    return value.replace("|", "\\|").replace("\n", " ")


def topic_link(topic: dict, source: str) -> str:
    return Path(os.path.relpath(ROOT / source, (ROOT / topic["readme"]).parent)).as_posix()


def render_topic(topic: dict, evaluation: dict | None = None) -> str:
    evaluation = evaluation or {}
    lines = ["# " + topic["title"], "",
             "<!-- Generated from research/MATH_STATUS.json; run make render-navigation. -->", "",
             topic["summary"], "", "**Authored assessment:** " + topic["status"], "",
             "| Current result | Evidence / publication | Graph status | Main source |", "|---|---|---|---|"]
    for result in topic["results"]:
        source = result["canonical_source"]
        if source.startswith("../results/"):
            paper = Path(source).parent
            metadata = ROOT / paper / "metadata.json"
            paper_meta = json.loads(metadata.read_text()) if metadata.is_file() else {}
            # A chapter inherits the collection's publication record. Its current
            # proof may be newer than the separately archived public edition.
            in_collection = paper_meta.get("collection")
            if in_collection:
                collection = reference(paper_meta["collection"], metadata.parent, directory=True)
                paper_meta = json.loads((collection / "metadata.json").read_text())
            if paper_meta.get("status") == "submission-pending":
                submission = paper_meta["submission"]
                state = "Under review" if submission.get("status") == "under-review" else "Submission pending"
                state += " at " + submission["venue"]
                source = str(paper / "README.md")
            elif in_collection and paper_meta.get("hexagon"):
                state = f"[Published monograph]({paper_meta['hexagon']})"
                source = str(paper / "README.md")
            elif paper_meta.get("status") == "revision" and paper_meta.get("hexagon"):
                state = f"Local revision of [Hexagon preprint]({paper_meta['hexagon']})"
                source = str(paper / "README.md")
            elif (paper_meta.get("submission", {}).get("status") == "published"
                  and paper_meta["submission"].get("public_record_verified") and paper_meta.get("hexagon")):
                state = f"[Hexagon preprint]({paper_meta['hexagon']})"
                source = str(paper / "README.md")
            else:
                state = "Published preprints"
                source = "../results/README.md"
        elif source.startswith("../unpublished/"):
            state = "Unpublished; independent review pending"
            readme = str(Path(source).parent / "README.md")
            if (ROOT / readme).is_file():
                source = readme
        else:
            state = {"proved": "Internal result", "partial": "Partial result",
                     "falsified": "Counterexample"}[result["state"]]
        lines.append("| " + markdown_cell(result["title"]) + " | " + state
                     + " | " + evaluation.get(result["id"], {}).get("state", "unmapped")
                     + " | [Source](" + topic_link(topic, source) + ") |")
    lines.append("")
    lines += topic_progress(topic, evaluation)
    if topic.get("scope_notes"):
        lines += ["", "Scope limits:", ""]
        lines += ["- " + note for note in topic["scope_notes"]]
    if topic.get("verification_note"):
        note = topic["verification_note"]
        if topic.get("replay_record"):
            note += " [Replay record](" + topic_link(topic, topic["replay_record"]) + ")."
        lines += ["", "**Verification:** " + note]
    if topic["open_questions"]:
        lines += ["", "Tracked obligations (computed states):", ""]
        for question in topic["open_questions"]:
            relative_question = {**question, "source": topic_link(topic, question["source"])}
            lines.append("- " + tracked_question(relative_question, evaluation))
    lines += ["", "[Exact scopes and verification limits](" + topic_link(topic, "STATUS.md") + "). "
              "Publication, formal verification and independent review are separate statuses. "
              "[Dependency routes](" + topic_link(topic, "DEPENDENCIES.md") + ") and "
              "[scope audit](" + topic_link(topic, "SCOPES.md") + ") expose remaining gaps.", ""]
    return "\n".join(lines)


def render_research_index(data: dict, evaluation: dict | None = None) -> str:
    if evaluation is None:
        graph = dependency_graph(data)
        evaluation = graph.evaluate(distinct_blockers=True) if graph else {}
    lines = ["# Research", "",
             "<!-- Generated from MATH_STATUS.json; run make render-navigation. -->", "",
             "Current AI-assisted mathematics, organized by topic. "
             "[Released and submitted papers](../results/README.md) · "
             "[Manuscripts in preparation](../unpublished/README.md)", "",
             "| Topic | Scope | Authored assessment | Computed obligations |", "|---|---|---|---|"]
    for topic in data["topics"]:
        gaps = [evaluation[node_id] for node_id in topic.get("gap_ids", []) if node_id in evaluation]
        resolved = sum(record["state"] in {"proved", "falsified"} for record in gaps)
        progress = f"{len(gaps) - resolved} unresolved; {resolved} resolved"
        if any(evaluation.get(question.get("node"), {}).get("state") in {"proved", "falsified"}
               for question in topic["open_questions"]):
            progress += "; assessment update needed"
        lines.append("| [" + markdown_cell(topic["title"]) + "](" + topic["readme"] + ") | "
                     + markdown_cell(topic["summary"]) + " | " + markdown_cell(topic["status"])
                     + " | " + progress + " |")
    lines += ["", "The [current result catalogue](STATUS.md) is generated from "
              "[MATH_STATUS.json](MATH_STATUS.json). It records main statements, proof sources "
              "and verification limits. Internal proof status does not imply publication.",
              "", "[Scope and missing gaps](SCOPES.md) · [Dependency DAG](DEPENDENCIES.md) · "
              "[How to maintain implications](DEPENDENCY_GUIDE.md) · [Source coverage](COVERAGE.md) · [Bounds](BOUNDS.md) · [Cited sources](REFERENCES.md)",
              "", "[Verification commands](REPRODUCE.md)", ""]
    return "\n".join(lines)


def navigation_outputs(data: dict, *, graph=None, evaluation=None,
                       covered=None, references=None) -> dict[Path, str]:
    graph = dependency_graph(data) if graph is None else graph
    if evaluation is None:
        evaluation = graph.evaluate(distinct_blockers=True) if graph else {}
    outputs = {
        ROOT / "STATUS.md": render(data, evaluation),
        ROOT / "README.md": render_research_index(data, evaluation),
    }
    for topic in data["topics"]:
        assert re.fullmatch(r"[a-z0-9-]+", topic["id"]), "invalid topic identifier"
        assert topic["readme"] == topic["id"] + "/README.md", "topic guide must be its own README"
        outputs[ROOT / topic["readme"]] = render_topic(topic, evaluation)
    if graph:
        from dependency_views import render_dependency_report, render_scope_report
        outputs[ROOT / "DEPENDENCIES.md"] = render_dependency_report(data, graph, evaluation)
        outputs[ROOT / "SCOPES.md"] = render_scope_report(data, graph, evaluation)
        if data.get("graph", {}).get("coverage"):
            outputs[ROOT / "COVERAGE.md"] = render_coverage(data, graph, state=covered)
        outputs[ROOT / "BOUNDS.md"] = render_bounds(data, graph, evaluation)
        if data.get("graph", {}).get("external_references"):
            outputs[ROOT / "REFERENCES.md"] = render_references(data, graph, state=references)
    return outputs


@contextmanager
def navigation_lock(mode):
    """Only coordinate publication and comparison, never graph computation."""
    fd = os.open(ROOT, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, mode)
        yield
    finally:
        os.close(fd)


def catalogue_version():
    info = STATUS.stat()
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def publish_navigation(outputs, version):
    """Stage complete pages first. A late render must not replace a newer one."""
    with navigation_lock(fcntl.LOCK_EX):
        if version != catalogue_version():
            raise ValueError("MATH_STATUS.json changed during rendering; rerun make render-navigation")
        cache_dir = ROOT / ".cache"
        cache_dir.mkdir(exist_ok=True)
        with TemporaryDirectory(dir=cache_dir, prefix="render-") as directory:
            pending = {}
            for path, content in outputs.items():
                if path.is_symlink() or path.parent.resolve() != path.parent:
                    raise ValueError(f"refusing to render through a symlink: {path}")
                encoded = content.encode("utf-8")
                if path.is_file() and path.read_bytes() == encoded:
                    continue
                staged = Path(directory) / str(len(pending))
                staged.write_bytes(encoded)
                if path.exists():
                    staged.chmod(path.stat().st_mode & 0o777)
                pending[path] = staged
            if version != catalogue_version():
                raise ValueError("MATH_STATUS.json changed during rendering; rerun make render-navigation")
            for path, staged in pending.items():
                staged.replace(path)


def check_navigation(data: dict, **inputs) -> None:
    outputs = navigation_outputs(data, **inputs)
    with navigation_lock(fcntl.LOCK_SH):
        for path, expected in outputs.items():
            assert path.is_file() and path.read_text() == expected, (
                f"{path.relative_to(ROOT)} is stale; run make render-navigation")


def check_extracted_sources(meta: dict, directory: Path, sealed_names: set[str]) -> None:
    """Bind extracted publication sources to the exact deposited archive."""
    if meta["source"] in sealed_names:
        return
    archive_name = meta.get("source_bundle")
    assert archive_name in sealed_names, f"published source lacks a sealed archive: {directory.name}"
    members = meta.get("source_bundle_members")
    assert isinstance(members, dict) and meta["source"] in members, (
        f"published source is not bound to an archive member: {directory.name}")
    with ZipFile(reference(archive_name, directory)) as archive:
        for local, member in members.items():
            assert member in archive.namelist(), f"missing deposited source member: {member}"
            assert reference(local, directory).read_bytes() == archive.read(member), (
                f"extracted publication source changed: {directory.name}/{local}")


def check_zenodo_book(meta: dict, directory: Path, seal: dict) -> None:
    """Bind the complete book deposit to the retained Zenodo API response."""
    data = reference("zenodo-metadata.json", directory).read_bytes()
    assert hashlib.sha256(data).hexdigest() == seal["metadata_sha256"], "Zenodo metadata changed"
    record = json.loads(data)
    assert record["state"] == "done" and record["submitted"] is True
    assert meta["zenodo"] == f"https://zenodo.org/records/{record['id']}"
    assert record["metadata"]["resource_type"]["subtype"] == "book"
    for key in ("doi", "publication_date", "title"):
        assert record["metadata"][key] == meta[key], f"Zenodo book {key} mismatch"
    remote = {f["key"]: f["checksum"] for f in record["files"]}
    local = {item["file"]: "md5:" + item["md5"] for item in seal["files"]}
    assert local == remote and len(local) == len(seal["files"]) == len(record["files"]), (
        "Zenodo book inventory mismatch")
    if meta["source"] is None:
        # A book released with only its PDF and computation package has
        # no deposited TeX. Do not silently substitute the working source.
        package = meta["computations"]
        assert package.endswith(".zip") and set(remote) == {meta["pdf"], package, package + ".sha256"}
        digest, name = reference(package + ".sha256", directory).read_text().split()
        assert name == package and digest == hashlib.sha256(reference(package, directory).read_bytes()).hexdigest()


def check_deposit_seal(path: Path, record: str) -> tuple[dict, set[str]]:
    seal = json.loads(path.read_text())
    assert seal["record"] == record, f"deposit record mismatch: {path.parent}"
    sealed_names = set()
    for item in seal["files"]:
        contents = reference(item["file"], path.parent).read_bytes()
        assert hashlib.sha256(contents).hexdigest() == item["sha256"], f"deposit SHA mismatch: {item['file']}"
        assert hashlib.md5(contents).hexdigest() == item["md5"], f"deposit MD5 mismatch: {item['file']}"
        sealed_names.add(item["file"])
    return seal, sealed_names


def check_additional_hexagon_edition(meta: dict, directory: Path) -> None:
    """Check the versioned Hexagon files separately from the original Zenodo deposit."""
    manifest = reference(meta["hexagon_archive"], directory)
    _, sealed = check_deposit_seal(manifest, meta["hexagon"])
    assert {"paper.pdf", "source.zip", "hexagon-metadata.json"} <= sealed
    work = json.loads((manifest.parent / "hexagon-metadata.json").read_bytes())["work"]
    assert work["status"] == "published" and meta["hexagon"] == "https://hexagonmath.org/" + work["versionId"]
    assert meta["hexagon_publication_date"] == work["publishedAt"][:10]
    # The downloadable ZIP can differ from the upload. Verify its individual files.
    with ZipFile(manifest.parent / "source.zip") as sources:
        for item in work["files"]:
            if item["kind"] == "paper":
                data = (manifest.parent / "paper.pdf").read_bytes()
            elif item["kind"] in {"source", "source-asset"}:
                data = sources.read(item["filename"])
            else:
                continue
            assert hashlib.sha256(data).hexdigest() == item["sha256"], item["filename"]


def check_deposited_edition(path: Path) -> None:
    """Validate the immutable public edition separately from a local revision."""
    meta = json.loads(path.read_text())
    assert all(isinstance(meta[key], str) and meta[key].strip()
               for key in ("title", "summary", "status", "pdf")), str(path)
    assert meta["author"]["name"]
    assert re.fullmatch(r"\d{4}-\d{4}-\d{4}-[\dX]{4}", meta["author"]["orcid"])
    book = meta["status"] == "published-book" and "zenodo" in meta
    assert book or meta["status"] == "published-preprint", f"archive is not a deposited edition: {path}"
    if "zenodo" in meta:
        assert re.fullmatch(r"10\.5281/zenodo\.\d+", meta["doi"])
        assert meta["zenodo"].startswith("https://zenodo.org/records/")
        record = meta["zenodo"]
    else:
        record = meta.get("hexagon")
        assert isinstance(record, str) and re.fullmatch(
            r"https://hexagonmath\.org/(?:abs/)?\d{4}\.\d{5}v[1-9]\d*", record), (
                f"invalid versioned Hexagon publication record: {path}")
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", meta["publication_date"])
    reference("README.md", path.parent)
    has_source = not book or meta["source"] is not None
    if has_source:
        assert isinstance(meta["source"], str) and meta["source"].strip(), str(path)
        reference(meta["source"], path.parent)
    assert meta["verification"]["scope"] and meta["verification"]["limits"]
    for evidence in meta["verification"]["evidence"]:
        reference(evidence, path.parent)
    for field in ("unpublished_revision", "current_edition"):
        if meta.get(field):
            reference(meta[field], path.parent, directory=True)
    seal, sealed_names = check_deposit_seal(reference("deposited-files.json", path.parent), record)
    assert meta["pdf"] in sealed_names, f"published PDF is not the sealed deposited file: {path.parent}"
    if meta.get("hexagon_archive"):
        check_additional_hexagon_edition(meta, path.parent)
    if book:
        check_zenodo_book(meta, path.parent, seal)
    if has_source:
        check_extracted_sources(meta, path.parent, sealed_names)


def check_portfolio() -> tuple[int, int]:
    counts = []
    for collection in ("results", "unpublished"):
        directory = REPOSITORY / collection
        if collection == "results":
            paper_directories = result_paper_directories(directory)
        else:
            paper_directories = [path for path in directory.iterdir() if path.is_dir()]
        folders = sorted(paper / "metadata.json" for paper in paper_directories)
        assert all(path.is_file() for path in folders), f"uncatalogued paper directory in {collection}"
        assert folders, f"no {collection} metadata"
        counts.append(len(folders))
        for path in folders:
            meta = json.loads(path.read_text())
            assert all(isinstance(meta[key], str) and meta[key].strip()
                       for key in ("title", "summary", "status", "source", "pdf")), str(path)
            assert meta["author"]["name"]
            assert re.fullmatch(r"\d{4}-\d{4}-\d{4}-[\dX]{4}", meta["author"]["orcid"])
            reference("README.md", path.parent)
            reference(meta["source"], path.parent)
            reference(meta["pdf"], path.parent)
            for field in ("source_bundle", "abstract_source"):
                if meta.get(field):
                    reference(meta[field], path.parent)
            assert meta["published"] is False, f"current revision mislabeled as deposited: {path}"
            pending = meta["status"] == "submission-pending"
            if pending:
                assert collection == "results", f"submitted paper belongs in results: {path}"
                submission = meta.get("submission")
                assert (isinstance(submission, dict)
                        and isinstance(submission.get("venue"), str)
                        and submission["venue"].strip()), f"missing submission venue: {path}"
            else:
                assert meta["status"] in {"draft", "revision", "ready-for-review", "parked", "partial-draft"}
            assert meta["next_steps"] and all(isinstance(step, str) and step.strip() for step in meta["next_steps"])
            assert meta["verification"] and meta["build"]
            if collection == "results":
                if pending and "published_edition" not in meta:
                    assert not (path.parent / "published").exists(), (
                        f"missing published archive declaration: {path.parent}")
                    continue
                assert meta.get("published_edition") == "published/", f"missing published archive: {path.parent}"
                archive = reference("published/", path.parent, directory=True)
                check_deposited_edition(reference("metadata.json", archive))
                for earlier in archive.glob("hexagon-v*/metadata.json"):
                    check_deposited_edition(earlier)
            elif meta.get("published_edition") and "://" not in meta["published_edition"]:
                reference(meta["published_edition"], path.parent, directory=meta["published_edition"].endswith("/"))
    return tuple(counts)


def markdown_documents() -> list[Path]:
    names = subprocess.check_output(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard", "--", "*.md"],
        cwd=REPOSITORY).decode().split("\0")
    return sorted({REPOSITORY / name for name in names if name and (REPOSITORY / name).is_file()})


def retained_json_records() -> list[Path]:
    """Ask Git for retained records without walking ignored computation caches."""
    names = subprocess.check_output(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard",
         "--", "research/**/*.json"], cwd=REPOSITORY).decode().split("\0")
    return sorted({REPOSITORY / name for name in names
                   if name and (REPOSITORY / name).is_file()})


def check_current_inputs(documents: list[Path] | None = None) -> int:
    """Validate explicit current manifests; old receipt digests remain snapshots."""
    checked = 0
    for document in retained_json_records() if documents is None else documents:
        name = document.name
        if not (name == "sources.json" or name.endswith(
                ("context.json", "verification.json", "receipt.json"))):
            continue
        data = json.loads(document.read_text())
        # Some verification receipts retain a table of results as a JSON array.
        if isinstance(data, list):
            continue
        assert isinstance(data, dict), f"expected a JSON object or array: {document}"
        declarations = []
        for key in ("retained_sha256", "retained_proof_and_source_sha256"):
            for value, digest in data.get(key, {}).items():
                declarations.append((value, digest, ROOT))
        for item in data.get("local_sources", []):
            declarations.append((item["path"], item["sha256"], ROOT))
        replay = data.get("current_replay", {})
        if isinstance(replay, dict):
            for value, digest in replay.get("files", {}).items():
                declarations.append((value, digest, document.parent))
        for value, digest, base in declarations:
            path = reference(value, base)
            assert re.fullmatch(r"[0-9a-f]{64}", digest), f"invalid input digest: {document}"
            actual = sha256_file(path)
            assert actual == digest, f"changed current input: {document.relative_to(ROOT)} -> {value}"
            checked += 1
    return checked


def source_markdown_mirrors(ledgers: list[Path] | None = None) -> set[Path]:
    """Pinned upstream documents retain upstream-relative links and exact bytes."""
    mirrors = set()
    for ledger in ([p for p in retained_json_records() if p.name == "source_ledger.json"]
                   if ledgers is None else ledgers):
        data = json.loads(ledger.read_text())
        for item in data.get("cached_primary_sources", []):
            path = reference(item["file"], ledger.parent)
            assert item["url"].startswith("https://"), f"source mirror lacks upstream URL: {path}"
            actual = sha256_file(path)
            assert actual == item["sha256"], f"changed pinned upstream Markdown source: {path}"
            if path.suffix == ".md":
                mirrors.add(path)
    return mirrors


def check_links() -> tuple[int, int]:
    missing, checked = [], 0
    mirrors = source_markdown_mirrors()
    documents = [path for path in markdown_documents() if path.resolve() not in mirrors]
    fence = re.escape(chr(96) * 3)
    for path in documents:
        text = re.sub(r"(?ms)^ *" + fence + r".*?^ *" + fence + r"[^\n]*", "", path.read_text())
        text = re.sub(r"(?ms)^ *~~~.*?^ *~~~[^\n]*", "", text)
        text = re.sub(r"(?m)^(?: {4}|\t).*", "", text)
        tick = re.escape(chr(96))
        text = re.sub(r"(?s)(" + tick + r"+).*?\1", "", text)
        text = re.sub(r"(?s)\\\(.*?\\\)|\\\[.*?\\\]", "", text)
        text = re.sub(r"(?s)(?<!\\)" + re.escape(chr(36)) + r"{1,2}.*?(?<!\\)" + re.escape(chr(36)) + r"{1,2}", "", text)
        for target in re.findall(r"\[[^\]]*\]\(([^)]+)\)", text):
            target = target.strip()
            if target.startswith(("#", "mailto:", "data:")) or "://" in target:
                continue
            target = target.split(' "', 1)[0].strip("<>").split("#", 1)[0]
            if not target or ("." not in target and "/" not in target):
                continue
            checked += 1
            if not (path.parent / target).exists():
                missing.append(f"{path.relative_to(REPOSITORY)} -> {target}")
    assert not missing, "missing Markdown references:\n" + "\n".join(missing)
    return checked, len(documents)


def check_tex_proof_links(data: dict, graph: DependencyGraph) -> dict:
    report = tex_proof_link_report(data, graph)
    assert not report["issues"], "unresolved current TeX proof references: " + json.dumps(report["issues"][:20])
    registration_issues = tex_proof_registration_issues(data, graph, report["links"])
    assert not registration_issues, "unregistered or unattached TeX proof links: " + json.dumps(registration_issues[:20])
    return report

def render_bounds(data: dict, graph: DependencyGraph, evaluation=None) -> str:
    if evaluation is None:
        evaluation = graph.evaluate(distinct_blockers=True)
    rows = bounds_records(graph, evaluation)
    lines = ["# Quantitative claims and bounds", "",
             "<!-- Generated from MATH_STATUS.json; run make render-navigation. -->", "",
             "Bounds retain their exact domains and assumptions. Numeric comparisons use identical "
             "quantities, domains and parameter restrictions; conditional bounds stay separate. "
             "Symbolic criteria are displayed without guessing implication or asymptotic order. "
             "An additional bound applies only on the intersection with its stated domain. "
             "It leaves the original estimate and its proof intact. "
             "Bounds on an explicitly excluded domain remain visible as intermediate proof steps. "
             "A current proof of exclusion removes those rows from comparisons. "
             "A superseded bound remains available as a fallback. Its recorded replacement must "
             "attain the best available value under the same assumptions.", "",
             "[Dependency graph](DEPENDENCIES.md) · [Source coverage](COVERAGE.md) · [Exact scopes](SCOPES.md)", "",
             "| Claim | State | Quantity | Domain | Bound | Assumptions |", "|---|---|---|---|---|---|"]
    for row in rows:
        value = str(row["value"]) if "value" in row else row["expression"]
        if "intersection" in row:
            extra = row["intersection"]
            if extra["available"]:
                value += " (also " + str(extra["bound"]) + " when " + extra["domain"]
            else:
                value += " (additional bound unavailable"
            value += " via " + row["also_bounded_by"] + ")"
        domain = row["domain"]
        if row.get("parameters"):
            domain += "; " + json.dumps(row["parameters"], ensure_ascii=False, sort_keys=True)
        if row.get("domain_excluded_by"):
            label = "domain excluded by " if row["domain_excluded"] else "domain exclusion unavailable: "
            domain += " (" + label + row["domain_excluded_by"] + ")"
        lines.append("| " + markdown_cell(row["id"]) + " | " + row["state"] + " | "
                     + markdown_cell(row["quantity"]) + " | " + markdown_cell(domain) + " | "
                     + row["sense"] + ": " + markdown_cell(value) + " | "
                     + markdown_cell(", ".join(row["assumptions"])) + " |")
    comparisons = bound_comparisons(graph, evaluation)
    opportunities = [item for row in comparisons for item in row["opportunities"]]
    lines += ["", "## Comparable improvements", ""]
    if opportunities:
        for item in opportunities:
            lines.append("- " + item["weaker_claim"] + ": " + str(item["old_value"]) + " -> "
                         + str(item["stronger_value"]) + " via " + ", ".join(item["stronger_claims"])
                         + "; structural consumers: " + (", ".join(item["affected"]) or "none") + ".")
    else:
        lines.append("No unrecorded improvement in an identical domain.")
    recorded_updates = [item for row in comparisons for item in row["recorded_updates"]]
    if recorded_updates:
        lines += ["", "## Recorded replacements", ""]
        for item in recorded_updates:
            lines.append(f"- {item['weaker_claim']} has bound {item['old_value']}. "
                         f"{item['replacement']} improves it to {item['stronger_value']} under the same assumptions.")
    for row in comparisons:
        if row["conflict"]:
            lines += ["", "**Conflicting available bounds:** " + row["quantity"] + " in " + row["domain"] + "."]
    return "\n".join(lines) + "\n"


def graph_selection(graph: DependencyGraph, *, focus: str | None = None,
                    topic: str | None = None, depth: int | None = None,
                    direction: str = "both") -> set[str]:
    selected = set(graph.nodes)
    if topic:
        selected = {node_id for node_id, node in graph.nodes.items()
                    if node.get("topic") == topic or topic in node.get("topics", [])}
    if focus:
        if focus not in graph.nodes:
            raise GraphValidationError("unknown focus node: " + focus)
        seen, pending = {focus}, [(focus, 0)]
        while pending:
            node_id, distance = pending.pop(0)
            if depth is not None and distance >= depth:
                continue
            neighbors = set()
            if direction in {"both", "ancestors"}:
                for rule_id in graph.incoming[node_id]:
                    neighbors.update(graph.rules[rule_id]["premises"])
            if direction in {"both", "descendants"}:
                neighbors.update(graph.outgoing[node_id])
            for neighbor in sorted(neighbors - seen):
                seen.add(neighbor)
                pending.append((neighbor, distance + 1))
        selected &= seen
    return selected


def export_selected_dot(graph: DependencyGraph, selected: set[str]) -> str:
    if selected == set(graph.nodes):
        return graph.to_dot()
    quote = json.dumps
    evaluated = graph.evaluate(distinct_blockers=True)
    lines = ["digraph research {", "  rankdir=LR;"]
    for node_id in graph.order:
        if node_id in selected:
            lines.append("  " + quote(node_id) + " [shape=box,label="
                         + quote(node_id + "\n" + evaluated[node_id]["state"]) + "];")
    for rule_id, rule in graph.rules.items():
        visible = [premise for premise in rule["premises"] if premise in selected]
        if rule["conclusion"] not in selected or not visible:
            continue
        missing = len(rule["premises"]) - len(visible)
        label = rule_id + " (AND)" + (f" +{missing} omitted required premises" if missing else "")
        lines.append("  " + quote(rule_id) + " [shape=diamond,label=" + quote(label) + "];")
        lines += ["  " + quote(premise) + " -> " + quote(rule_id) + ";" for premise in visible]
        lines.append("  " + quote(rule_id) + " -> " + quote(rule["conclusion"]) + ";")
    lines.append("}")
    return "\n".join(lines) + "\n"


def print_explanation(record: dict) -> None:
    print(f"{record['id']}: {record['state']} — {record['title']}")
    print(record["scope"])
    print("Authored state: " + str(record["recorded_state"])
          + "; dependency coverage: " + record["dependency_coverage"])
    if record["assumptions"]:
        print("Assumptions: " + ", ".join(record["assumptions"]))
    seen = set()

    def provenance(current: dict, indent: str = "") -> None:
        identity = (current["id"], tuple(current["assumptions"]),
                    tuple((item["type"], item["id"]) for item in current["support"]))
        if identity in seen:
            print(indent + current["id"] + " (this proof and assumptions shown above)")
            return
        seen.add(identity)
        if indent:
            print(indent + current["id"] + ": " + current["state"])
        for source in current.get("sources", []):
            print(indent + "  Source: " + source["path"] + " :: " + source["locator"])
            print(indent + "    sha256:" + source["sha256"])
        for route in current["routes"]:
            print(indent + "  " + route["id"] + ": " + route["state"]
                  + " <= " + " AND ".join(route["premises"]))
            if route.get("proof"):
                proof = route["proof"]
                print(indent + "    " + proof["path"] + " :: " + proof["locator"])
                print(indent + "    sha256:" + proof["sha256"])
        for premise in current.get("premise_provenance", []):
            provenance(premise, indent + "    ")

    provenance(record)
    for blocker in record["blockers"]:
        print("  Blocker: " + blocker["id"] + " (" + blocker["state"] + ") via "
              + " -> ".join(blocker["path"]))
    if record.get("stale_sources"):
        print("Stale evidence: " + ", ".join(item["path"] for item in record["stale_sources"]))
    print("Internal graph status; assurance and publication flags are unchanged.")


def summary_record(record: dict) -> dict:
    """Keep route metadata without serializing the shared proof DAG as a tree."""
    return {key: value for key, value in record.items() if key != "proof_certificate"}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("render", help="render status, scope audit, DAG and topic guides")
    commands.add_parser("check", help="validate sources, graph, freshness, portfolio and local links")
    commands.add_parser("list", help="list the current research topics")
    show = commands.add_parser("show", help="read one topic, principal result or graph node")
    show.add_argument("id")
    search = commands.add_parser("search", help="search current topic, result and graph metadata")
    search.add_argument("query")
    explain = commands.add_parser("explain", help="show proof routes, assumptions and missing premises")
    explain.add_argument("id")
    explain.add_argument("--json", action="store_true")
    impact = commands.add_parser("impact", help="list descendants affected by a node or source")
    impact.add_argument("id", nargs="?")
    impact.add_argument("--source", help="research-relative evidence path")
    impact.add_argument("--json", action="store_true")
    simulate = commands.add_parser("simulate", help="read-only hypothetical propagation")
    for option in ("prove", "reopen", "falsify", "stale"):
        simulate.add_argument("--" + option, action="append", default=[], metavar="ID")
    simulate.add_argument("--json", action="store_true")
    graph_command = commands.add_parser("graph", help="export the complete implication DAG")
    graph_command.add_argument("--format", choices=("dot", "json"), default="dot")
    graph_command.add_argument("--focus", help="show a claim and its neighborhood")
    graph_command.add_argument("--topic")
    graph_command.add_argument("--depth", type=int, help="maximum edge distance from --focus")
    graph_command.add_argument("--direction", choices=("both", "ancestors", "descendants"), default="both")
    coverage = commands.add_parser("coverage", help="inspect source and declaration mapping completeness")
    coverage.add_argument("--json", action="store_true")
    references = commands.add_parser("references", help="inspect cited papers and external input verification")
    references.add_argument("query", nargs="?")
    references.add_argument("--json", action="store_true")
    references.add_argument("--antecedents", action="store_true",
                            help="inspect scoped classical-background and novelty comparisons")
    source = commands.add_parser("source", help="inspect source declarations, mapping and downstream impact")
    source.add_argument("path", help="research-relative path")
    source.add_argument("--json", action="store_true")
    opportunities = commands.add_parser("opportunities", help="collect changed inputs, missing links and comparable bounds")
    opportunities.add_argument("--json", action="store_true")
    bounds = commands.add_parser("bounds", help="inspect scoped bounds and comparable improvements")
    bounds.add_argument("--opportunities", action="store_true")
    bounds.add_argument("--json", action="store_true")
    gaps = commands.add_parser("gaps", help="inventory all explicit goals, gaps and topic obligations")
    selection = gaps.add_mutually_exclusive_group()
    selection.add_argument("--all", dest="unresolved", action="store_false", default=False,
                           help="include resolved and falsified records (default)")
    selection.add_argument("--unresolved", action="store_true",
                           help="only include currently unresolved records")
    gaps.add_argument("--topic", help="match either authored or curated topic membership")
    gaps.add_argument("--kind", choices=ENDPOINT_DEFAULT_ROLES)
    gaps.add_argument("--role", choices=sorted(ENDPOINT_ROLES))
    gaps.add_argument("--json", action="store_true")
    args = parser.parse_args()
    try:
        version = catalogue_version() if args.command in {"render", "check"} else None
        if version is not None and not __debug__:
            parser.error("navigation requires active Python assertions")
        data = load()
        inventory = None
        if args.command == "check" and (data["schema_version"] >= 3 or data.get("graph", {}).get("coverage")):
            inventory = check_inventory(data, ROOT, REPOSITORY)
        graph = dependency_graph(data)
        if args.command in {"render", "check"}:
            evaluation = graph.evaluate(distinct_blockers=True) if graph else None
            topics, results = validate(data, graph=graph, evaluation=evaluation)
            if args.command == "render":
                outputs = navigation_outputs(data, graph=graph, evaluation=evaluation)
                publish_navigation(outputs, version)
                print(f"Rendered status, scope audit, DAG and {topics} topic guides ({results} results)")
            else:
                covered = references = None
                if inventory is not None:
                    covered = check_coverage(data, graph, inventory)
                if data["schema_version"] >= 3 or data.get("graph", {}).get("external_references"):
                    references = check_references(data, graph, inventory)
                linked = None
                if data["schema_version"] >= 3:
                    linked = check_tex_proof_links(data, graph)
                conflicts = [row for row in bound_comparisons(graph, evaluation) if row["conflict"] and row["state"] == "proved"]
                assert not conflicts, "conflicting current bounds: " + json.dumps(conflicts)
                missing = missing_source_closure(graph)
                assert not missing, "unpinned local proof includes/imports: " + json.dumps(missing)
                stale = graph.stale_evidence(evaluation)
                if stale:
                    paths = sorted({item["path"] for item in stale})
                    parser.error("changed graph evidence in " + str(len(paths)) + " files / "
                                 + str(len(stale)) + " declarations: " + ", ".join(paths)
                                 + ". Use impact --source PATH and inspect the proof before accepting new pins.")
                graph.check_grounding(evaluation)
                check_navigation(data, graph=graph, evaluation=evaluation,
                                 covered=covered, references=references)
                pinned_inputs = check_current_inputs()
                released, drafts = check_portfolio()
                links, documents = check_links()
                if version != catalogue_version():
                    parser.error("MATH_STATUS.json changed during validation; rerun make check-navigation")
                print(f"PASS current research: {topics} topics, {results} principal results; sources, evidence and checker hashes")
                print(f"PASS dependency DAG: {len(graph.nodes)} nodes, {len(graph.rules)} implications; quotient acyclic, grounded, pinned and current")
                if covered:
                    print(f"PASS research inventory: {len(covered['documents'])} sources, {covered['declarations']} indexed declarations; no omissions")
                if linked:
                    print(f"PASS explicit TeX proof links: {len(linked['links'])}; cross-input prerequisites attached")
                if references:
                    print(f"PASS cited resources: {len(references['papers'])} entries; "
                          f"{references['bibliography_items']} bibliography items accounted for")
                print(f"PASS portfolio: {released} released or submitted papers, {drafts} manuscripts in preparation")
                print(f"PASS current input manifests: {pinned_inputs} pinned references; cached primary sources checked")
                print(f"PASS local links: {links} references in {documents} maintained Markdown files; no proof replay")
        elif args.command == "list":
            for topic in data["topics"]:
                print(topic["id"] + ": " + topic["title"] + " — " + topic["status"])
        elif args.command == "show":
            records = [*data["topics"], *(result for topic in data["topics"] for result in topic["results"]),
                       *data.get("graph", {}).get("nodes", [])]
            selected = next((record for record in records if record["id"] == args.id), None)
            if selected is None:
                parser.error("unknown current topic or result: " + args.id)
            reviews = [row for row in data.get("graph", {}).get("external_references", {}).get("antecedent_reviews", [])
                       if args.id in row["nodes"]]
            if reviews:
                selected = {**selected, "antecedent_reviews": reviews}
            print(json.dumps(selected, indent=2, ensure_ascii=False))
        elif args.command == "search":
            words = args.query.lower().split()
            for record in [*data["topics"], *data.get("graph", {}).get("nodes", [])]:
                if all(word in json.dumps(record, ensure_ascii=False).lower() for word in words):
                    print(record["id"] + ": " + record.get("title", record.get("label", "")))
        elif args.command == "graph":
            assert graph is not None, "no dependency graph"
            if args.depth is not None and (args.depth < 0 or not args.focus):
                parser.error("--depth requires --focus and a nonnegative value")
            if args.topic and args.topic not in {topic["id"] for topic in data["topics"]}:
                parser.error("unknown topic: " + args.topic)
            selected = graph_selection(graph, focus=args.focus, topic=args.topic, depth=args.depth,
                                       direction=args.direction)
            if args.format == "dot":
                print(export_selected_dot(graph, selected), end="")
            else:
                evaluated = graph.evaluate(distinct_blockers=True)
                rules = [rule for rule in graph.rules.values() if rule["conclusion"] in selected
                         and any(premise in selected for premise in rule["premises"])]
                print(json.dumps({"nodes": {node_id: summary_record(evaluated[node_id])
                                            for node_id in graph.order if node_id in selected},
                                  "definitions": {node_id: graph.nodes[node_id] for node_id in selected},
                                  "implications": rules,
                                  "quotient": graph.quotient() if hasattr(graph, "quotient") else None,
                                  "selection_is_complete": selected == set(graph.nodes),
                                  "omitted_premises": sorted({premise for rule in rules for premise in rule["premises"]
                                                             if premise not in selected})},
                                 indent=2, ensure_ascii=False))
        elif args.command == "explain":
            assert graph is not None, "no dependency graph"
            record = graph.explain(args.id, graph.evaluate(distinct_blockers=True))
            if args.json:
                print(json.dumps(record, indent=2, ensure_ascii=False))
            else:
                print_explanation(record)
        elif args.command == "impact":
            assert graph is not None, "no dependency graph"
            if bool(args.id) == bool(args.source):
                parser.error("impact requires either ID or --source PATH")
            affected = graph.source_impact(args.source) if args.source else graph.impact(args.id)
            evaluation = graph.evaluate(distinct_blockers=True)
            records = [summary_record(evaluation[node_id]) for node_id in affected]
            if args.json:
                print(json.dumps(records, indent=2, ensure_ascii=False))
            else:
                print("Structural descendants (including blocked alternative routes):")
                for record in records:
                    print(record["id"] + ": " + record["state"] + " — " + record["title"])
        elif args.command == "simulate":
            assert graph is not None, "no dependency graph"
            overrides = {}
            for option, state in (("prove", "proved"), ("reopen", "open"),
                                  ("falsify", "falsified"), ("stale", "stale")):
                for node_id in getattr(args, option):
                    if node_id in overrides:
                        parser.error("multiple overrides for " + node_id)
                    overrides[node_id] = state
            if not overrides:
                parser.error("simulate requires at least one --prove/--reopen/--falsify/--stale ID")
            result = graph.simulate(overrides)
            if args.json:
                print(json.dumps({**result, "nodes": {node_id: summary_record(record)
                                                     for node_id, record in result["nodes"].items()}},
                                 indent=2, ensure_ascii=False))
            else:
                print("HYPOTHETICAL — assumes overrides; catalogue and assurance flags unchanged.")
                for change in result["changes"]:
                    print(json.dumps(change, ensure_ascii=False))
                if not result["changes"]:
                    print("No effective state changes.")
        elif args.command == "coverage":
            assert graph is not None, "no dependency graph"
            state = coverage_state(data, graph)
            if args.json:
                print(json.dumps(state, indent=2, ensure_ascii=False))
            else:
                print(f"{len(state['documents'])}/{state['expected_documents']} source mappings; "
                      f"{state['declarations']} indexed declarations; {len(state['errors'])} issues")
                for error in state["errors"]:
                    print(error)
        elif args.command == "source":
            assert graph is not None, "no dependency graph"
            path = graph._path(args.path)
            assert path.is_file(), "missing source: " + args.path
            mapping = next((row for row in data.get("graph", {}).get("coverage", {}).get("documents", [])
                            if graph._path(row["path"]) == path), None)
            impact = graph.source_impact(args.path)
            evaluation = graph.evaluate(distinct_blockers=True)
            info = {"path": args.path, "current_sha256": sha256_file(path),
                    "mapping": mapping, "declarations": declarations(path),
                    "affected": [summary_record(evaluation[node_id]) for node_id in impact]}
            if args.json:
                print(json.dumps(info, indent=2, ensure_ascii=False))
            else:
                print(args.path + ": " + ("mapped" if mapping else "UNMAPPED") + "; "
                      + str(len(info["declarations"])) + " named declarations; "
                      + str(len(impact)) + " directly supported claims/descendants")
                for row in info["affected"]:
                    print(row["id"] + ": " + row["state"])
        elif args.command == "opportunities":
            assert graph is not None, "no dependency graph"
            evaluated = graph.evaluate(distinct_blockers=True)
            covered = coverage_state(data, graph)
            cited = reference_state(data, graph)
            linked = tex_proof_link_report(data, graph)
            comparisons = [row for row in bound_comparisons(graph, evaluated)
                           if row["opportunities"] or row["conflict"]]
            stale = graph.stale_evidence(evaluated)
            endpoints = graph.endpoint_inventory(evaluated)
            report = {"changed_evidence": stale,
                      "single_hypothesis_effects": graph.single_hypothesis_effects(evaluated, endpoints),
                      "unlisted_unresolved_endpoints": [
                          row["id"] for row in endpoints
                          if row["disposition"] == "unresolved" and not row["listed_in_topics"]],
                      "isolated_nodes": [
                          node_id for node_id in graph.order
                          if not graph.incoming.get(node_id) and not graph.outgoing.get(node_id)],
                      "proved_results_without_unconditional_support": [
                          {"id": row["id"], "state": row["state"], "assumptions": row["assumptions"],
                           "blockers": [item["id"] for item in row["blockers"]]}
                          for row in evaluated.values() if row["kind"] == "result"
                          and row["recorded_state"] == "proved" and row["state"] != "proved"],
                      "coverage_issues": covered["errors"],
                      "reference_issues": cited["errors"],
                      "proof_link_issues": linked["issues"]
                      + tex_proof_registration_issues(data, graph, linked["links"]),
                      "bound_improvements_or_conflicts": comparisons,
                      "proved_named_assumptions": proved_named_assumptions(graph, evaluated),
                      "pending_external_applications": [
                          {"id": paper["id"], "title": paper["title"], "verification": paper["verification"]}
                          for paper in cited["papers"] if any(use["role"] == "application_unverified"
                                                             for use in paper.get("uses", []))]}
            if args.json:
                print(json.dumps(report, indent=2, ensure_ascii=False))
            else:
                for key, items in report.items():
                    if key == "single_hypothesis_effects":
                        print(f"Tested {len(items)} open mathematical hypotheses individually.")
                        for item in items[:5]:
                            count = len(item["additional_conditional_endpoints"])
                            if count:
                                print(f"  Assuming {item['hypothesis']} reaches {count} more mathematical endpoints conditionally.")
                    else:
                        print(key.replace("_", " ") + ": " + str(len(items)))
                for row in comparisons:
                    print(json.dumps(row, ensure_ascii=False))
                print("Pending citations need application review; they are not automatically mathematical blockers.")
        elif args.command == "references":
            assert graph is not None, "no dependency graph"
            state = reference_state(data, graph)
            records = state["antecedent_reviews"] if args.antecedents else state["papers"]
            if args.query:
                words = args.query.casefold().split()
                records = [record for record in records
                           if all(word in json.dumps(record, ensure_ascii=False).casefold() for word in words)]
            if args.json:
                key = "antecedent_reviews" if args.antecedents else "papers"
                print(json.dumps({key: records, "issues": state["errors"]}, indent=2, ensure_ascii=False))
            else:
                for record in records:
                    if args.antecedents:
                        print(record["id"] + " [" + record["relation"] + "]: " + record["title"])
                        print("  Nodes: " + ", ".join(record["nodes"]))
                        for source in record["references"]:
                            print("  Source: " + source["paper_id"] + " :: " + source["locator"])
                        print("  Application: " + record["application"])
                        print("  Novelty limit: " + record["novelty_limit"])
                        print("  Remaining: " + record["remaining_obligation"])
                    else:
                        print(record["id"] + " [" + record["verification"] + "]: " + record["citation"])
                for error in state["errors"]:
                    print("ISSUE: " + error)
        elif args.command == "bounds":
            assert graph is not None, "no dependency graph"
            evaluation = graph.evaluate(distinct_blockers=True)
            records = bound_comparisons(graph, evaluation) if args.opportunities else bounds_records(graph, evaluation)
            if args.opportunities:
                records = [row for row in records if row["opportunities"] or row["conflict"]]
            if args.json:
                print(json.dumps(records, indent=2, ensure_ascii=False))
            else:
                for record in records:
                    print(json.dumps(record, ensure_ascii=False))
                if not records:
                    print("No matching bound records or comparable improvement opportunities.")
        elif args.command == "gaps":
            assert graph is not None, "no dependency graph"
            if args.topic and args.topic not in {topic["id"] for topic in data["topics"]}:
                parser.error("unknown topic: " + args.topic)
            rows = [summary_record(row) for row in graph.endpoint_inventory()
                    if (not args.topic or args.topic in row["topics"])
                    and (not args.kind or args.kind == row["kind"])
                    and (not args.role or args.role == row["role"])
                    and (not args.unresolved or row["disposition"] == "unresolved")]
            if args.json:
                print(json.dumps(rows, indent=2, ensure_ascii=False))
            else:
                print(f"Endpoint inventory ({len(rows)} matching records)")
                for row in rows:
                    topics = ", ".join(row["topics"]) or "untagged"
                    state = row["state"]
                    if row["recorded_state"] != state:
                        state += f" (recorded {row['recorded_state']})"
                    print(f"{row['id']} [{topics} | {row['kind']} | {row['role']} | {state}] — {row['scope']}")
                    if row["disposition"] == "unresolved" and row["next_action"]:
                        print(f"  Next action — {row['next_action']}")
    except (ValueError, AssertionError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    # Short-lived CLI. Avoid repeatedly tracing the entire catalogue while
    # constructing thousands of temporary checker syntax trees.
    gc.disable()
    main()
