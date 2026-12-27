"""Catalogue cited resources separately from mathematical theorem premises."""

from pathlib import Path
import re
from urllib.parse import urlsplit

from external_artifacts import sha256_file
from publication_paths import result_paper_directories

VERIFICATIONS = {"source_read", "citation_only", "application_pending"}
USE_ROLES = {"context", "mathematical_input", "application_unverified"}
ANTECEDENT_RELATIONS = {"known_result", "classical_corollary", "classical_method", "comparison_only"}


def antecedent_issues(catalogue, graph):
    """Check scoped novelty comparisons without adding mathematical proof routes."""
    errors, identifiers = [], set()
    papers = {paper["id"] for paper in catalogue.get("papers", [])}
    for review in catalogue.get("antecedent_reviews", []):
        review_id = review.get("id")
        if not isinstance(review_id, str) or not review_id or review_id in identifiers:
            errors.append("empty/duplicate antecedent review id: " + str(review_id))
        identifiers.add(review_id)
        for key in ("title", "application", "novelty_limit", "remaining_obligation", "inspection_scope"):
            if not isinstance(review.get(key), str) or not review[key].strip():
                errors.append("missing antecedent " + key + ": " + str(review_id))
        if review.get("relation") not in ANTECEDENT_RELATIONS:
            errors.append("invalid antecedent relation: " + str(review_id))
        if not review.get("nodes"):
            errors.append("antecedent review without claim nodes: " + str(review_id))
        for node_id in review.get("nodes", []):
            if node_id not in graph.nodes:
                errors.append("unknown antecedent claim node: " + str(node_id))
        if not review.get("references"):
            errors.append("antecedent review without primary references: " + str(review_id))
        for source in review.get("references", []):
            if source.get("paper_id") not in papers:
                errors.append("unknown antecedent cited resource: " + str(source.get("paper_id")))
            for key in ("locator", "statement"):
                if not isinstance(source.get(key), str) or not source[key].strip():
                    errors.append("missing antecedent reference " + key + ": " + str(review_id))
        if not review.get("proof_sources"):
            errors.append("antecedent review without inspected proof: " + str(review_id))
        for source in review.get("proof_sources", []):
            try:
                graph._source(source, review_id)
                path = graph._path(source["path"])
                if sha256_file(path) != source["sha256"]:
                    errors.append("changed antecedent proof source: " + source["path"])
            except (OSError, ValueError) as error:
                errors.append(str(error))
    return errors


def bibliography_items(root, paths):
    items = set()
    for value in paths:
        path = root / value
        if path.suffix not in {".tex", ".bib", ".bbl"}:
            continue
        text = re.sub(r"(?m)(?<!\\)%.*$", "", path.read_text())
        if path.suffix == ".bib":
            for match in re.finditer(r"@([A-Za-z]+)\s*[({]\s*([^,\s]+)\s*,", text):
                if match.group(1).lower() not in {"comment", "preamble", "string"}:
                    items.add((value, match.group(2)))
        else:
            for match in re.finditer(r"\\bibitem(?:\s*\[[^]]*\])?\s*\{([^}]+)\}", text):
                items.add((value, match.group(1)))
    return items



def normalized_url(value):
    value = value.strip().rstrip(".,;:")
    for escaped, literal in [(chr(92)+"_", "_"), (chr(92)+"&", "&"),
                             (chr(92)+"%", "%"), (chr(92)+"#", "#")]:
        value = value.replace(escaped, literal)
    while value.endswith(")") and value.count(")") > value.count("("):
        value = value[:-1]
    return value.rstrip("/").replace("http://", "https://", 1)


def authored_external_links(graph):
    """Inspect current authored prose, preserving balanced DOI parentheses."""
    records = graph.data.get("graph", {}).get("coverage", {}).get("documents", [])
    found = set()
    for record in records:
        if Path(record["path"]).suffix not in {".md", ".tex"} or record["role"] in {"documentation", "imported-source", "reference"}:
            continue
        path = graph._path(record["path"])
        if not path.is_file():
            continue
        text = path.read_text()
        fence = re.escape(chr(96) * 3)
        text = re.sub(r"(?ms)^\s*" + fence + r".*?^\s*" + fence + r"[^\n]*", "", text)
        for value in re.findall(r"https?://[^\s<>\[\]{}]+", text):
            url = normalized_url(value.strip(chr(96) + "*"))
            parsed = urlsplit(url)
            own_repository = parsed.hostname in {"github.com", "raw.githubusercontent.com"} and parsed.path.startswith("/royvanrijn/jacobian-research")
            if own_repository or parsed.hostname == "orcid.org":
                continue
            found.add((record["path"], url))
    return found



def own_publication_urls(repository):
    """Own public identifiers remain authoritative in paper metadata."""
    import json
    urls = set()
    for paper in result_paper_directories(repository / "results"):
        for path in (paper / "metadata.json", paper / "published" / "metadata.json"):
            if not path.is_file():
                continue
            meta = json.loads(path.read_text())
            pending = [meta]
            while pending:
                value = pending.pop()
                if isinstance(value, dict):
                    for key, item in value.items():
                        if key == "doi" and isinstance(item, str) and item.startswith("10."):
                            urls.add(normalized_url("https://doi.org/" + item))
                        elif key in {"zenodo", "hexagon", "publication_url"} and isinstance(item, str) and item.startswith(("http://", "https://")):
                            urls.add(normalized_url(item))
                        elif isinstance(item, (dict, list)):
                            pending.append(item)
                elif isinstance(value, list):
                    pending.extend(value)
    return urls


def reference_state(data, graph, paths=None):
    """Check identity, current retained pins and complete explicit bibitem coverage."""
    from dependency_coverage import inventory_paths
    catalogue = data.get("graph", {}).get("external_references", {})
    errors, papers, identifiers, accounted = [], catalogue.get("papers", []), set(), set()
    if catalogue.get("schema_version") != 1:
        errors.append("missing external reference catalogue")
    for paper in papers:
        paper_id = paper.get("id")
        if not isinstance(paper_id, str) or not paper_id or paper_id in identifiers:
            errors.append("empty/duplicate external reference id: " + str(paper_id))
        identifiers.add(paper_id)
        for key in ("title", "citation"):
            if not isinstance(paper.get(key), str) or not paper[key].strip():
                errors.append("missing external " + key + ": " + str(paper_id))
        if paper.get("verification") not in VERIFICATIONS:
            errors.append("invalid external verification: " + str(paper_id))
        for source in paper.get("local_sources", []):
            try:
                graph._source(source, paper_id)
                path = graph._path(source["path"])
                current = sha256_file(path)
                if current != source["sha256"]:
                    errors.append("changed external source: " + source["path"])
            except (OSError, ValueError) as error:
                errors.append(str(error))
        for use in paper.get("uses", []):
            path = graph._path(use.get("path", ""))
            if not path.is_file() or not str(use.get("locator", "")).strip():
                errors.append("missing external use source/locator: " + str(paper_id))
            if use.get("role") not in USE_ROLES:
                errors.append("invalid external use role: " + str(paper_id))
            for node_id in use.get("nodes", []):
                if node_id not in graph.nodes:
                    errors.append("unknown external use node: " + node_id)
            match = re.match(r"bib(?:item|entry)\s+(\S+)", use.get("locator", ""))
            if match:
                accounted.add((use["path"], match.group(1)))
    for use in catalogue.get("internal_citations", []):
        match = re.match(r"bib(?:item|entry)\s+(\S+)", use.get("locator", ""))
        if match:
            accounted.add((use["path"], match.group(1)))
    wanted = bibliography_items(graph.root, inventory_paths(graph.root, graph.repository) if paths is None else paths)
    for value, key in sorted(wanted - accounted):
        errors.append("unmapped bibliography item: " + value + " :: " + key)
    known_urls = {normalized_url(url) for paper in papers for url in paper.get("urls", [])}
    known_urls.update(own_publication_urls(graph.repository))
    for value, url in sorted(authored_external_links(graph)):
        if url not in known_urls:
            errors.append("unmapped external URL: " + value + " :: " + url)
    retained = {graph._path(source["path"]) for paper in papers
                for source in paper.get("local_sources", [])}
    for node in graph.nodes.values():
        if node.get("origin") != "external":
            continue
        for source in node.get("sources", []):
            path = graph._path(source["path"])
            if "sources" in Path(source["path"]).parts and path.suffix.lower() in {".pdf", ".tex", ".typ", ".html", ".txt"}:
                if path not in retained:
                    errors.append("external theorem primary/source file lacks cited-resource mapping: "
                                  + node["id"] + " :: " + source["path"])
    errors.extend(antecedent_issues(catalogue, graph))
    return {"papers": papers, "antecedent_reviews": catalogue.get("antecedent_reviews", []),
            "errors": errors, "complete": not errors,
            "bibliography_items": len(wanted), "internal_citations": catalogue.get("internal_citations", [])}


def check_references(data, graph, paths=None):
    state = reference_state(data, graph, paths)
    assert not state["errors"], "external reference catalogue incomplete/stale:\n" + "\n".join(state["errors"][:30])
    return state


def render_references(data, graph, *, state=None):
    if state is None:
        state = reference_state(data, graph)
    cell = lambda value: str(value).replace("|", "\\|").replace("\n", " ")
    lines = ["# Cited research and external inputs", "",
             "<!-- Generated from MATH_STATUS.json; run make render-navigation. -->", "",
             "Citation identity, reading a source, verifying a particular application, and proving "
             "a dependent theorem are separate. Context citations supply no mathematical premise. "
             "A source_read entry retains the stated ledger scope; it does not certify every use.", "",
             f"**Catalogue:** {len(state['papers'])} cited resources; {state['bibliography_items']} current "
             "TeX bibliography entries accounted for, including own-paper citations tracked separately.", "",
             "[Graph](DEPENDENCIES.md) · [Source coverage](COVERAGE.md) · [Scope](SCOPES.md)", ""]
    reviews = state["antecedent_reviews"]
    if reviews:
        mapped = {node_id for review in reviews for node_id in review["nodes"]}
        principal = {result["id"] for topic in data.get("topics", []) for result in topic["results"]}
        lines += ["## Classical background and novelty limits", "",
                  f"{len(reviews)} scoped comparisons name {len(mapped)} DAG nodes, including "
                  f"{len(mapped & principal)} of {len(principal)} principal results directly. "
                  "This is a partial audit of identified proof components, not a count of fully reviewed theorems. "
                  "A classical method does not establish the entire result or its priority. "
                  "Comparisons add no proof routes and change no assurance flags. "
                  "Inspected proof sources are hash-pinned; remaining obligations stay explicit.", "",
                  "| Claim / inspected proof | Classical antecedent and application | Novelty limit / remaining comparison |",
                  "|---|---|---|"]
        papers_by_id = {paper["id"]: paper for paper in state["papers"]}
        for review in reviews:
            sources = "; ".join("[" + cell(source["path"]) + "](" + source["path"] + ") :: "
                                + cell(source["locator"]) for source in review["proof_sources"])
            references = []
            for ref in review["references"]:
                paper = papers_by_id.get(ref["paper_id"], {})
                urls = paper.get("urls", [])
                title = cell(paper.get("title", ref["paper_id"]))
                linked = "[" + title + "](" + urls[0] + ")" if urls else title
                references.append(linked + " :: " + cell(ref["locator"]) + ". " + cell(ref["statement"]))
            lines.append("| **" + cell(review["title"]) + "** (" + review["id"] + "). "
                         + cell(", ".join(review["nodes"])) + ". " + sources + " | "
                         + review["relation"] + ". " + "; ".join(references) + " "
                         + cell(review["application"]) + " Inspection: " + cell(review["inspection_scope"]) + " | "
                         + cell(review["novelty_limit"]) + " Remaining: " + cell(review["remaining_obligation"]) + " |")
        lines += [""]
    if state["errors"]:
        lines += ["## Reference issues", ""]
        lines += ["- " + error for error in state["errors"]]
        lines += [""]
    lines += ["| Cited resource | Kind | Evidence status | Retained primary source | Uses / mapped inputs |",
              "|---|---|---|---|---|"]
    for paper in sorted(state["papers"], key=lambda row: row["title"].casefold()):
        urls = paper.get("urls", [])
        title = "[" + cell(paper["title"]) + "](" + urls[0] + ")" if urls else cell(paper["title"])
        sources = "; ".join("[" + cell(source["path"]) + "](" + source["path"] + ") :: "
                            + cell(source["locator"]) for source in paper.get("local_sources", []))
        uses = paper.get("uses", [])
        inputs = sorted({node_id for use in uses for node_id in use.get("nodes", [])})
        lines.append("| " + title + " | " + paper.get("resource_type", "paper") + " | "
                     + paper["verification"] + " | " + (sources or "not retained; citation/application boundary recorded")
                     + " | " + str(len(uses)) + " uses; " + cell(", ".join(inputs)) + " |")
    return "\n".join(lines) + "\n"
