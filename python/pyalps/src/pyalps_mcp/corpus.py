# Copyright (C) 2026 by the ALPS collaboration
# SPDX-License-Identifier: MIT

"""The documentation and source code the tools search, downloaded once and cached.

The documentation is the English part of the website repository
(ALPSim/alpsim.github.io, content/en). The source and the citation files are
from the ALPS release that matches the installed pyalps, so answers refer to
the code the user runs.
"""

import io
import math
import os
from pathlib import Path
import re
import shutil
import tarfile
import time
import urllib.request

SITE_TARBALL = "https://codeload.github.com/ALPSim/alpsim.github.io/tar.gz/refs/heads/main"
SOURCE_TARBALL = "https://codeload.github.com/ALPSim/ALPS/tar.gz/refs/tags/v{version}"
CITATION_FILE = "https://raw.githubusercontent.com/ALPSim/ALPS/v{version}/{name}"
SITE_URL = "https://alps.comp-phys.org"
# Re-download the documentation after this many seconds; a failed refresh keeps the old copy.
DOCS_MAX_AGE = 7 * 24 * 3600
SOURCE_SUFFIXES = {".C", ".c", ".cpp", ".h", ".hpp", ".ipp", ".py", ".xml", ".md",
                   ".txt", ".cmake", ".f90", ".f"}


def cache_directory():
    root = os.environ.get("ALPS_MCP_CACHE")
    if root:
        return Path(root)
    return Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "alps-mcp"


def _download(url, destination, keep):
    """Extract the members of a GitHub tarball for which keep(relative path) is true."""
    with urllib.request.urlopen(url, timeout=120) as response:
        data = response.read()
    partial = destination.with_name(destination.name + ".partial")
    shutil.rmtree(partial, ignore_errors=True)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        for member in archive:
            # GitHub tarballs have a single top-level directory, <repo>-<ref>/.
            relative = member.name.partition("/")[2]
            if not member.isfile() or not relative or ".." in Path(relative).parts:
                continue
            if keep(relative):
                target = partial / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(archive.extractfile(member).read())
    shutil.rmtree(destination, ignore_errors=True)
    partial.rename(destination)


def docs_directory():
    destination = cache_directory() / "docs"
    stale = not destination.is_dir() or time.time() - destination.stat().st_mtime > DOCS_MAX_AGE
    if stale:
        destination.parent.mkdir(parents=True, exist_ok=True)
        try:
            _download(SITE_TARBALL, destination,
                      lambda p: p.startswith("content/en/") and p.endswith(".md"))
        except OSError:
            if not destination.is_dir():
                raise
    return destination / "content" / "en"


def source_directory(version):
    destination = cache_directory() / f"source-{version}"
    if not destination.is_dir():
        destination.parent.mkdir(parents=True, exist_ok=True)
        _download(SOURCE_TARBALL.format(version=version), destination,
                  lambda p: Path(p).suffix in SOURCE_SUFFIXES or Path(p).name.startswith("parm")
                  or Path(p).name == "CMakeLists.txt")
    return destination


def citation_files(version):
    """CITATION.cff and CITATIONS.yaml of the ALPS release, as text."""
    destination = cache_directory() / f"citations-{version}"
    texts = []
    for name in ("CITATION.cff", "CITATIONS.yaml"):
        path = destination / name
        if not path.is_file():
            destination.mkdir(parents=True, exist_ok=True)
            with urllib.request.urlopen(CITATION_FILE.format(version=version, name=name), timeout=60) as response:
                data = response.read()
            path.with_name(name + ".partial").write_bytes(data)
            path.with_name(name + ".partial").rename(path)
        texts.append(path.read_text(encoding="utf-8"))
    return texts


def page_url(relative):
    """The website address of content/en/<relative>."""
    path = relative.removesuffix(".md").removesuffix("_index").removesuffix("index").strip("/")
    return f"{SITE_URL}/{path}/" if path else f"{SITE_URL}/"


_WORD = re.compile(r"[A-Za-z0-9_+#'-]+")


def _words(text):
    return [w.lower().strip("'-") for w in _WORD.findall(text)]


class DocsIndex:
    """BM25 over the sections (text between headings) of every documentation page."""

    def __init__(self, root):
        self.root = Path(root)
        self.sections = []
        for path in sorted(self.root.rglob("*.md")):
            relative = path.relative_to(self.root).as_posix()
            text = path.read_text(encoding="utf-8", errors="replace")
            title = re.search(r"^title:\s*(.+)$", text, re.MULTILINE)
            title = title.group(1).strip().strip('"') if title else relative
            text = re.sub(r"\A\s*---\n.*?\n---\n", "", text, count=1, flags=re.DOTALL)
            heading = title
            lines = []
            for line in text.splitlines() + ["# end"]:
                if re.match(r"#{1,4} ", line):
                    if "".join(lines).strip():
                        self.sections.append((relative, title, heading, "\n".join(lines)))
                    heading = line.lstrip("#").strip()
                    lines = []
                else:
                    lines.append(line)
        self.terms = [_words(f"{title} {heading} {body}") for _, title, heading, body in self.sections]
        self.average = sum(map(len, self.terms)) / max(len(self.terms), 1)
        self.frequency = {}
        for words in self.terms:
            for word in set(words):
                self.frequency[word] = self.frequency.get(word, 0) + 1

    def search(self, query, limit=8):
        query_words = set(_words(query))
        n = len(self.terms)
        scores = []
        for index, words in enumerate(self.terms):
            score = 0.0
            for word in query_words:
                count = words.count(word)
                if count:
                    idf = math.log(1 + (n - self.frequency[word] + 0.5) / (self.frequency[word] + 0.5))
                    score += idf * count * 2.2 / (count + 1.2 * (0.25 + 0.75 * len(words) / self.average))
            if score:
                scores.append((score, index))
        results = []
        for score, index in sorted(scores, reverse=True)[:limit]:
            relative, title, heading, body = self.sections[index]
            snippet = " ".join(body.split())[:300]
            results.append({"page": relative, "title": title, "section": heading,
                            "url": page_url(relative), "snippet": snippet})
        return results


def search_source(root, pattern, path_glob=None, limit=40):
    """Lines matching a regular expression (case-insensitive), as path:line: text."""
    expression = re.compile(pattern, re.IGNORECASE)
    root = Path(root)
    matches = []
    for path in sorted(root.rglob(path_glob or "*")):
        if not path.is_file():
            continue
        try:
            lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            continue
        for number, line in enumerate(lines, 1):
            if expression.search(line):
                matches.append(f"{path.relative_to(root).as_posix()}:{number}: {line.strip()[:200]}")
                if len(matches) >= limit:
                    return matches
    return matches


def read_file(root, relative, start=1, end=None, max_lines=400):
    root = Path(root).resolve()
    path = (root / relative).resolve()
    if root not in path.parents or not path.is_file():
        raise ValueError(f"No such file: {relative}")
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    end = min(end or len(lines), len(lines), start + max_lines - 1)
    body = "\n".join(f"{n:5d}  {lines[n - 1]}" for n in range(max(start, 1), end + 1))
    more = f"\n[... {len(lines) - end} more lines; ask for start={end + 1}]" if end < len(lines) else ""
    return body + more
