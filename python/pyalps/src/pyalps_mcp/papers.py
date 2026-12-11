# Copyright (C) 2026 by the ALPS collaboration
# SPDX-License-Identifier: MIT

"""The papers listed on the website: the ALPS release papers and, for each
application, the implementation and algorithm papers to cite.

The release papers come from the website page documentation/pubs/papers.md.
The application papers come from CITATION.cff (bibliographic records) and
CITATIONS.yaml (which papers each application cites), the files the website's
Implementation and Algorithm Papers page is generated from.
"""

import re

import yaml

from .corpus import page_url

RELEASE_PAGE = "documentation/pubs/papers.md"
CITATIONS_PAGE = "documentation/pubs/refs.md"


def _authors(people):
    names = []
    for person in people or []:
        if "family-names" in person:
            names.append(f"{person.get('given-names', '')} {person['family-names']}".strip())
        else:
            names.append(person.get("name", ""))
    return ", ".join(names)


def _record(key, record):
    pages = "-".join(str(record[k]) for k in ("start", "end") if record.get(k))
    venue = record.get("journal") or record.get("collection-title")
    reference = ", ".join(str(part) for part in (
        venue, record.get("volume") and f"vol. {record['volume']}", pages and f"p. {pages}") if part)
    paper = {"key": key, "title": record.get("title"), "authors": _authors(record.get("authors")),
             "year": record.get("year"), "reference": reference or None}
    if record.get("doi"):
        paper["doi"] = f"https://doi.org/{record['doi']}"
    if record.get("url"):
        paper["url"] = record["url"]
    if record.get("status"):
        paper["status"] = record["status"]
    return paper


def _key(record):
    for identifier in record.get("identifiers", []):
        if identifier.get("description") == "ALPS reference key":
            return identifier["value"]
    return None


def release_papers(text):
    """The papers on the release-papers page, one per '### ' section."""
    papers = []
    for section in re.split(r"^### ", text, flags=re.MULTILINE)[1:]:
        lines = [line.strip() for line in section.splitlines()]
        title = next((line.strip("*") for line in lines if line.startswith("**")), lines[0])
        body = [line for line in lines[1:] if line and not line.startswith(("**", "<", "{{", "---"))]
        links = dict(re.findall(r'text="([^"]+)" link="([^"]+)"', section))
        papers.append({"release": lines[0], "title": title,
                       "authors": body[0] if body else None,
                       "reference": body[1].replace("*", "") if len(body) > 1 else None,
                       "links": {name: link for name, link in links.items() if link.startswith("http")}})
    return papers


class Papers:
    def __init__(self, cff_text, policy_text, release_text):
        cff = yaml.safe_load(cff_text)
        self.policy = yaml.safe_load(policy_text)
        records = [cff["preferred-citation"]] + cff.get("references", [])
        self.framework_key = _key(cff["preferred-citation"])
        self.records = {_key(r): _record(_key(r), r) for r in records if _key(r)}
        self.components = self.policy["components"]
        self.releases = release_papers(release_text)

    def _papers(self, keys):
        return [self.records.get(key, {"key": key, "title": "(not in CITATION.cff)"}) for key in keys]

    def overview(self):
        return {
            "policy": {k: v for k, v in self.policy["policy"].items()},
            "cite_first": self.records[self.framework_key],
            "release_papers": self.releases,
            "applications": {name: entry["name"] for name, entry in self.components.items()},
            "pages": [page_url(RELEASE_PAGE), page_url(CITATIONS_PAGE)],
            "note": "Call list_papers(application=...) for the papers an application asks you to cite.",
        }

    def application(self, name):
        if name not in self.components:
            raise ValueError(f"No application {name!r}; known applications: {', '.join(self.components)}")
        entry = self.components[name]
        result = {"application": name, "name": entry["name"],
                  "algorithm_papers": self._papers(entry.get("algorithm", [])),
                  "implementation_papers": self._papers(entry.get("implementation", [])),
                  "framework_paper": self.records[self.framework_key]}
        for used in entry.get("uses", []):
            result.setdefault("also_cite_for", {})[used] = {
                "name": self.components[used]["name"],
                "implementation_papers": self._papers(self.components[used].get("implementation", []))}
        if entry.get("note"):
            result["note"] = entry["note"]
        result["page"] = page_url(CITATIONS_PAGE)
        return result

    def search(self, query):
        words = [w.lower() for w in re.findall(r"\w+", query)]
        users = {}
        for name, entry in self.components.items():
            for key in entry.get("algorithm", []) + entry.get("implementation", []):
                users.setdefault(key, []).append(name)
        matches = []
        for paper in list(self.records.values()) + self.releases:
            if "key" in paper:
                paper = dict(paper, cited_by=users.get(paper["key"], []))
            # Application names count too, so 'worm' finds every paper the worm code cites.
            text = " ".join(str(v) for v in paper.values()).lower()
            if all(word in text for word in words):
                matches.append(paper)
        return matches
