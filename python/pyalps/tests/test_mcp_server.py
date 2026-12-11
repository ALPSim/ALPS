# Copyright (C) 2026 by the ALPS collaboration
# SPDX-License-Identifier: MIT
"""The alps-mcp server: library readers, corpus helpers, papers and tools.

Nothing here downloads: the documentation, source and citation files are
replaced by small local copies.
"""

import asyncio
import os
import sys

import pytest

pytest.importorskip("mcp")
pytest.importorskip("yaml")

from pyalps_mcp import corpus, server  # noqa: E402
from pyalps_mcp.library import Lattices, Models  # noqa: E402
from pyalps_mcp.papers import Papers, release_papers  # noqa: E402

XML = server._xml_directory()

CFF = """\
cff-version: 1.2.0
title: ALPS
preferred-citation:
  type: article
  title: The ALPS project release 3.0
  authors:
  - family-names: Alet
    given-names: F.
  year: 2026
  doi: 10.48550/arXiv.2610.03884
  identifiers:
  - {type: other, value: alps30, description: ALPS reference key}
references:
- type: article
  title: Stochastic Series Expansion Method with Operator-Loop Update
  authors:
  - {family-names: Sandvik, given-names: A. W.}
  year: 1999
  journal: Physical Review B
  volume: '59'
  start: R14157
  doi: 10.1103/PhysRevB.59.R14157
  identifiers:
  - {type: other, value: sandvik1999, description: ALPS reference key}
- type: conference-paper
  title: Parallel Object Oriented Monte Carlo Simulations
  authors:
  - {family-names: Troyer, given-names: M.}
  year: 1998
  collection-title: Computing in Object-Oriented Parallel Environments
  doi: 10.1007/3-540-49372-7_20
  identifiers:
  - {type: other, value: troyer1998scheduler, description: ALPS reference key}
"""

POLICY = """\
policy:
  request: Please cite.
  framework: Cite the most recent release paper.
components:
  scheduler:
    name: ALPS parallel Monte Carlo scheduler
    implementation: [troyer1998scheduler]
  dirloop_sse:
    name: ALPS directed-loop stochastic series expansion
    algorithm: [sandvik1999]
    implementation: [alps30]
    uses: [scheduler]
"""

RELEASES = """\
---
title: Papers
---

### The ALPS project release 2.0 (2011)

**The ALPS project release 2.0: Open source software for strongly correlated systems**

B. Bauer, M. Troyer

*Journal of Statistical Mechanics: Theory and Experiment*, P05001 (2011)

<div class="btn-grid-4">
{{< cta-button text="arXiv" link="https://arxiv.org/abs/1101.2646" icon="science" >}}
{{< cta-button text="BibTeX" link="/data/bauer2011.bib" icon="format_quote" >}}
</div>
"""

HONEYCOMB = """\
<LATTICES>
  <LATTICE name="hex" dimension="2">
    <BASIS><VECTOR>1 0</VECTOR><VECTOR>0.5 0.866</VECTOR></BASIS>
  </LATTICE>
  <LATTICEGRAPH name="my honeycomb">
    <FINITELATTICE>
      <LATTICE ref="hex"/>
      <PARAMETER name="L"/>
      <EXTENT dimension="1" size="L"/>
      <EXTENT dimension="2" size="L"/>
      <BOUNDARY type="periodic"/>
    </FINITELATTICE>
    <UNITCELL name="cell" dimension="2">
      <VERTEX/>
      <VERTEX type="1"/>
      <EDGE><SOURCE vertex="1"/><TARGET vertex="2"/></EDGE>
      <EDGE type="1"><SOURCE vertex="2"/><TARGET vertex="1" offset="1 0"/></EDGE>
    </UNITCELL>
  </LATTICEGRAPH>
</LATTICES>
"""

HEISENBERG_RING = """\
LATTICE="chain lattice"
MODEL="spin"
local_S=0.5
J=1
L=8
CONSERVED_QUANTUMNUMBERS="Sz"
NUMBER_EIGENVALUES=1
{}
"""


def _programs_available():
    try:
        server.pyalps_cli.resolve_executable("parameter2xml")
        server.pyalps_cli.resolve_executable("sparsediag")
    except (RuntimeError, OSError):
        return False
    return (XML / "models.xml").is_file() and (XML / "lattices.xml").is_file()


needs_libraries = pytest.mark.skipif(not (XML / "models.xml").is_file(),
                                     reason="this installation has no ALPS XML libraries")
needs_programs = pytest.mark.skipif(not _programs_available(),
                                    reason="this installation has no ALPS programs")


@needs_libraries
def test_describe_builtin_model():
    models = Models(XML / "models.xml")
    assert "spin" in models.names()
    spin = models.describe("spin")
    defaults = {p["name"]: p["default"] for p in spin["parameters"]}
    assert defaults["J"] == "J0"
    assert any(term["kind"] == "BONDTERM" for term in spin["terms"])
    assert spin["site_bases"][0]["operators"]


@needs_libraries
def test_unknown_model_lists_known_names():
    with pytest.raises(ValueError, match="known models:.*spin"):
        Models(XML / "models.xml").describe("spni")


@needs_libraries
def test_describe_builtin_lattice():
    chain = Lattices(XML / "lattices.xml").describe("chain lattice")
    assert chain["kind"] == "LATTICEGRAPH"
    assert chain["lattice"]["dimension"] == "1"
    assert chain["boundaries"]


def test_custom_lattice_numbers_vertices(tmp_path):
    path = tmp_path / "lattice.xml"
    path.write_text(HONEYCOMB)
    lattices = Lattices(path)
    assert lattices.names() == {"lattice_graphs": ["my honeycomb"], "graphs": []}
    honeycomb = lattices.describe("my honeycomb")
    assert [v["id"] for v in honeycomb["unit_cell"]["vertices"]] == ["1", "2"]
    assert [v["type"] for v in honeycomb["unit_cell"]["vertices"]] == ["0", "1"]
    assert honeycomb["unit_cell"]["edges"][1] == {"type": "1", "source": "2", "target": "1", "offset": "1 0"}
    assert honeycomb["lattice"]["basis_vectors"] == ["1 0", "0.5 0.866"]


def test_broken_library_is_reported(tmp_path):
    path = tmp_path / "lattice.xml"
    path.write_text(HONEYCOMB.replace("</LATTICES>", ""))
    with pytest.raises(ValueError, match="not valid XML"):
        Lattices(path)


def test_read_file_stays_inside_root(tmp_path):
    (tmp_path / "root").mkdir()
    (tmp_path / "root/a.txt").write_text("one\ntwo\nthree\n")
    (tmp_path / "secret.txt").write_text("secret")
    assert corpus.read_file(tmp_path / "root", "a.txt", 2, 2) == "    2  two\n[... 1 more lines; ask for start=3]"
    for path in ("../secret.txt", "/etc/passwd", "missing.txt"):
        with pytest.raises(ValueError):
            corpus.read_file(tmp_path / "root", path)


def test_search_source(tmp_path):
    (tmp_path / "src").mkdir()
    (tmp_path / "src/main.C").write_text("int main() {\n  return fulldiag_evaluate();\n}\n")
    assert corpus.search_source(tmp_path, r"FULLDIAG_\w+", "*.C") == ["src/main.C:2: return fulldiag_evaluate();"]


def test_docs_index_skips_front_matter(tmp_path):
    (tmp_path / "tutorials").mkdir()
    (tmp_path / "tutorials/ed01.md").write_text(
        "---\ntitle: ED-01 Sparse Diagonalization\nweight: 1\n---\n\nIntro.\n\n"
        "## Running sparsediag\n\nRun sparsediag on the parameter file.\n")
    (tmp_path / "_index.md").write_text("---\ntitle: Home\n---\n\nWelcome to ALPS.\n")
    results = corpus.DocsIndex(tmp_path).search("sparsediag parameter")
    assert results[0]["section"] == "Running sparsediag"
    assert results[0]["url"] == "https://alps.comp-phys.org/tutorials/ed01/"
    assert "weight" not in " ".join(r["snippet"] for r in results)
    assert corpus.page_url("_index.md") == "https://alps.comp-phys.org/"


def test_papers():
    papers = Papers(CFF, POLICY, RELEASES)
    sse = papers.application("dirloop_sse")
    assert [p["key"] for p in sse["algorithm_papers"]] == ["sandvik1999"]
    assert sse["algorithm_papers"][0]["doi"] == "https://doi.org/10.1103/PhysRevB.59.R14157"
    assert sse["algorithm_papers"][0]["reference"] == "Physical Review B, vol. 59, p. R14157"
    assert sse["framework_paper"]["key"] == "alps30"
    assert [p["key"] for p in sse["also_cite_for"]["scheduler"]["implementation_papers"]] == ["troyer1998scheduler"]
    assert [p["key"] for p in papers.search("Sandvik")] == ["sandvik1999"]
    assert {p.get("key") for p in papers.search("dirloop_sse")} == {"sandvik1999", "alps30"}
    with pytest.raises(ValueError, match="known applications: scheduler, dirloop_sse"):
        papers.application("loop")


def test_release_papers():
    [paper] = release_papers(RELEASES)
    assert paper["release"] == "The ALPS project release 2.0 (2011)"
    assert paper["authors"] == "B. Bauer, M. Troyer"
    assert paper["reference"] == "Journal of Statistical Mechanics: Theory and Experiment, P05001 (2011)"
    assert paper["links"] == {"arXiv": "https://arxiv.org/abs/1101.2646"}


def test_workspace_rejects_paths():
    for name in ("../evil", "sub/file.xml", ".."):
        with pytest.raises(ValueError, match="plain names"):
            server._workspace("L=1\n", {name: ""})


@needs_programs
def test_check_input_reports_lattice_and_defaults():
    report = server.check_input(HEISENBERG_RING)
    assert report["ok"]
    [task] = report["tasks"]
    assert task["lattice"] == {"sites": 8, "bonds": 8, "site_types": ["0"], "bond_types": ["0"]}
    assert "Jxy" in task["model_parameters_at_default"]


@needs_programs
def test_check_input_catches_errors(tmp_path):
    report = server.check_input(HEISENBERG_RING.replace("chain lattice", "chain latice"))
    assert not report["ok"]
    assert "lattice_error" in report["tasks"][0]
    report = server.check_input(HEISENBERG_RING.replace('"spin"', '"spni"'))
    assert not report["ok"]
    assert "known models" in report["tasks"][0]["model_error"]


@needs_programs
def test_check_input_custom_lattice():
    parameters = 'LATTICE_LIBRARY="lattice.xml"\nLATTICE="my honeycomb"\nL=2\n{}\n'
    report = server.check_input(parameters, {"lattice.xml": HONEYCOMB})
    assert report["tasks"][0]["lattice"] == {"sites": 8, "bonds": 8, "site_types": ["0", "1"],
                                             "bond_types": ["0", "1"]}


@needs_programs
def test_run_ed_heisenberg_ring():
    result = server.run_ed(HEISENBERG_RING)
    assert result["ok"]
    # Exact ground-state energy of the 8-site S=1/2 Heisenberg ring.
    assert result["tasks"][0]["ground_state_energy"] == pytest.approx(-3.651093408937175, abs=1e-9)


def test_stdio_server_lists_tools(tmp_path):
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    environment = {key: value for key, value in os.environ.items() if key != "PYTHONHOME"}
    environment["ALPS_MCP_CACHE"] = str(tmp_path)

    async def tools():
        parameters = StdioServerParameters(command=sys.executable, args=["-m", "pyalps_mcp"], env=environment)
        async with stdio_client(parameters) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                return {tool.name for tool in (await session.list_tools()).tools}

    assert asyncio.run(asyncio.wait_for(tools(), 60)) == {
        "alps_info", "list_models", "describe_model", "list_lattices", "describe_lattice",
        "check_input", "run_ed", "search_docs", "read_doc", "list_papers", "search_papers",
        "search_source", "read_source"}
