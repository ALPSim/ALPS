# Copyright (C) 2026 by the ALPS collaboration
# SPDX-License-Identifier: MIT

"""MCP server that lets an AI assistant look up and check ALPS on the user's computer.

Nothing is sent anywhere: the assistant calls these tools locally. The model
and lattice tools read the libraries of the installed pyalps, the check and
run tools call its programs, and the search tools read a cached copy of the
website documentation and of the matching ALPS release.
"""

from functools import lru_cache, wraps
from importlib.metadata import version as package_version
import os
from pathlib import Path
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET

try:
    from mcp.server.mcpserver import MCPServer
    from mcp.server.mcpserver.exceptions import ToolError
except ImportError:  # mcp < 2
    from mcp.server.fastmcp import FastMCP as MCPServer
    from mcp.server.fastmcp.exceptions import ToolError

import pyalps_cli
from . import corpus
from .library import Lattices, Models
from .papers import RELEASE_PAGE, Papers

INSTRUCTIONS = """\
Tools for ALPS (Algorithms and Libraries for Physics Simulations), answered from the
installed pyalps and its programs, so the answers match the version the user runs.
- Look up models and lattices with list_models/describe_model and
  list_lattices/describe_lattice instead of recalling parameter names.
- Before giving the user a parameter file, run check_input on it (and on any custom
  lattice or model XML). For a small system, run_ed gives exact energies to check
  physics claims against.
- search_docs finds tutorials and documentation pages; search_source and
  read_source show the code of the installed release. Cite the page URL or the
  source path in answers.
- list_papers gives the papers to cite for an application and the ALPS release
  papers; search_papers finds a listed paper by author, title, year or topic.
"""

mcp = MCPServer("alps", instructions=INSTRUCTIONS)
TIMEOUT = 120


def tool(function):
    """Register a tool; its ValueError and OSError messages reach the assistant."""
    @wraps(function)
    def wrapper(*args, **kwargs):
        try:
            return function(*args, **kwargs)
        except (ValueError, OSError) as error:
            raise ToolError(str(error)) from error
    return mcp.tool()(wrapper)


def _version():
    return package_version("pyalps")


def _xml_directory():
    return Path(os.environ.get("ALPS_XML_PATH", pyalps_cli.runtime_directory() / "xml"))


def _environment():
    env = os.environ.copy()
    env.setdefault("ALPS_XML_PATH", str(_xml_directory()))
    env.setdefault("OMP_NUM_THREADS", "1")
    return env


def _run(program, arguments, directory, timeout=TIMEOUT):
    """Run an ALPS program: (succeeded, its output, the error lines or the end of its output)."""
    executable = pyalps_cli.resolve_executable(program)
    try:
        result = subprocess.run([str(executable), *arguments], cwd=directory, env=_environment(),
                                capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return False, "", f"{program} did not finish within {timeout} s"
    output = result.stdout + result.stderr
    errors = [line for line in output.splitlines() if "Caught exception" in line or "rror" in line]
    ok = result.returncode == 0 and not any("Caught exception" in line for line in errors)
    return ok, result.stdout, "\n".join(errors) or output[-2000:]


def _workspace(parameters, files):
    """A temporary directory with the parameter file 'parm' and the given extra files."""
    directory = tempfile.TemporaryDirectory(prefix="alps-mcp-")
    for name, content in (files or {}).items():
        if Path(name).name != name or name in ("", ".", ".."):
            directory.cleanup()
            raise ValueError(f"File names must be plain names without directories: {name!r}")
        (Path(directory.name) / name).write_text(content, encoding="utf-8")
    (Path(directory.name) / "parm").write_text(parameters, encoding="utf-8")
    return directory


def _tasks(directory):
    """The parameters of each task that parameter2xml wrote."""
    tasks = []
    for path in sorted(Path(directory).glob("parm.task*.in.xml"), key=lambda p: int(re.findall(r"\d+", p.name)[-1])):
        root = ET.parse(path).getroot()
        tasks.append((path, {p.get("name"): (p.text or "").strip() for p in root.iter("PARAMETER")}))
    return tasks


def _library(directory, parameters, key, default):
    name = parameters.get(key)
    return Path(directory) / name if name else _xml_directory() / default


@lru_cache(maxsize=8)
def _models(path, mtime):
    return Models(path)


@lru_cache(maxsize=8)
def _lattices(path, mtime):
    return Lattices(path)


def _load(kind, path):
    path = Path(path)
    return (_models if kind == "models" else _lattices)(str(path), path.stat().st_mtime if path.exists() else 0)


@lru_cache(maxsize=1)
def _docs():
    return corpus.DocsIndex(corpus.docs_directory())


@lru_cache(maxsize=1)
def _papers():
    release = (corpus.docs_directory() / RELEASE_PAGE).read_text(encoding="utf-8")
    return Papers(*corpus.citation_files(_version()), release)


@tool
def alps_info() -> dict:
    """The installed pyalps version, its programs, and where its libraries and caches are."""
    return {
        "pyalps_version": _version(),
        "programs": list(pyalps_cli.NATIVE_PROGRAMS),
        "models_xml": str(_xml_directory() / "models.xml"),
        "lattices_xml": str(_xml_directory() / "lattices.xml"),
        "cache": str(corpus.cache_directory()),
        "website": corpus.SITE_URL,
    }


@tool
def list_models(model_library: str | None = None) -> list[str]:
    """Names of the models (HAMILTONIAN elements) in the default models.xml or in model_library (a file path)."""
    return _load("models", model_library or _xml_directory() / "models.xml").names()


@tool
def describe_model(name: str, model_library: str | None = None) -> dict:
    """Parameters with defaults, local basis (quantum numbers, operators), constraints and Hamiltonian terms of a model."""
    return _load("models", model_library or _xml_directory() / "models.xml").describe(name)


@tool
def list_lattices(lattice_library: str | None = None) -> dict:
    """Names of the lattices (LATTICEGRAPH and GRAPH elements) in the default lattices.xml or in lattice_library."""
    return _load("lattices", lattice_library or _xml_directory() / "lattices.xml").names()


@tool
def describe_lattice(name: str, lattice_library: str | None = None) -> dict:
    """Parameters, Bravais lattice, extents, boundary conditions and unit cell (vertex and edge types) of a lattice."""
    return _load("lattices", lattice_library or _xml_directory() / "lattices.xml").describe(name)


@tool
def check_input(parameters: str, files: dict[str, str] | None = None) -> dict:
    """Check an ALPS parameter file the way the programs read it.

    parameters: the text of the parameter file. files: other files it refers to, as
    {file name: content}, such as a custom LATTICE_LIBRARY or MODEL_LIBRARY.
    Runs parameter2xml, builds the lattice of every task with printgraph, looks up the
    model, and lists the model parameters each task leaves at their defaults.
    """
    with _workspace(parameters, files) as directory:
        ok, _, message = _run("parameter2xml", ["parm"], directory)
        if not ok:
            return {"ok": False, "stage": "parameter2xml", "error": message}
        report = {"ok": True, "tasks": []}
        for path, task in _tasks(directory):
            entry = {"task": path.name.split(".")[1], "parameters": task}
            if "LATTICE" in task or "GRAPH" in task:
                single = Path(directory) / f"{path.stem}.parm"
                single.write_text("".join(f'{k}="{v}"\n' for k, v in task.items()), encoding="utf-8")
                built, graph, message = _run("printgraph", [single.name], directory)
                if built and "<GRAPH" in graph:
                    root = ET.fromstring(graph[graph.index("<GRAPH"):graph.rindex("</GRAPH>") + 8])
                    entry["lattice"] = {
                        "sites": len(root.findall("VERTEX")), "bonds": len(root.findall("EDGE")),
                        "site_types": sorted({v.get("type", "0") for v in root.findall("VERTEX")}),
                        "bond_types": sorted({e.get("type", "0") for e in root.findall("EDGE")})}
                else:
                    entry["lattice_error"] = message
                    report["ok"] = False
            if "MODEL" in task:
                try:
                    model = _load("models", _library(directory, task, "MODEL_LIBRARY", "models.xml")).describe(task["MODEL"])
                    entry["model_parameters_at_default"] = {
                        p["name"]: p["default"] for p in model["parameters"] if p["name"] not in task}
                except ValueError as error:
                    entry["model_error"] = str(error)
                    report["ok"] = False
            report["tasks"].append(entry)
        return report


def _spectrum(path):
    root = ET.parse(path).getroot()
    sectors = []
    for states in root.iter("EIGENSTATES"):
        numbers = {q.get("name"): q.get("value") for q in states.findall("QUANTUMNUMBER")}
        energies = [float(e.find("SCALAR_AVERAGE[@name='Energy']/MEAN").text)
                    for e in states.findall("EIGENSTATE")
                    if e.find("SCALAR_AVERAGE[@name='Energy']/MEAN") is not None]
        sectors.append({"quantum_numbers": numbers, "energies": energies})
    ground = root.find("AVERAGES/SCALAR_AVERAGE[@name='Ground State Energy']/MEAN")
    return {"ground_state_energy": float(ground.text) if ground is not None else
            min((e for s in sectors for e in s["energies"]), default=None), "sectors": sectors}


@tool
def run_ed(parameters: str, files: dict[str, str] | None = None, program: str = "sparsediag",
           timeout: int = TIMEOUT) -> dict:
    """Exact diagonalization of a small system, to check energies or a model definition.

    parameters and files as for check_input. program: sparsediag (lowest
    NUMBER_EIGENVALUES per sector) or fulldiag (all eigenvalues). Returns the
    energies of every task by symmetry sector. Stops after timeout seconds (at most 600).
    """
    if program not in ("sparsediag", "fulldiag"):
        raise ValueError("program must be sparsediag or fulldiag")
    with _workspace(parameters, files) as directory:
        ok, _, message = _run("parameter2xml", ["parm"], directory)
        if not ok:
            return {"ok": False, "stage": "parameter2xml", "error": message}
        ok, _, message = _run(program, ["--write-xml", "parm.in.xml"], directory, min(timeout, 600))
        if not ok:
            return {"ok": False, "stage": program, "error": message}
        results = []
        for path, task in _tasks(directory):
            output = path.with_name(path.name.replace(".in.xml", ".out.xml"))
            entry = {"task": path.name.split(".")[1],
                     "parameters": {k: v for k, v in task.items() if k not in ("SEED",)}}
            if output.exists():
                entry.update(_spectrum(output))
            results.append(entry)
        return {"ok": True, "program": program, "tasks": results}


@tool
def search_docs(query: str, limit: int = 8) -> list[dict]:
    """Search the ALPS website (tutorials, documentation, installation). Returns page, section, URL and a snippet."""
    return _docs().search(query, max(1, min(limit, 30)))


@tool
def read_doc(page: str, start: int = 1, end: int | None = None) -> str:
    """Read a documentation page found by search_docs (its 'page' value), with line numbers."""
    return corpus.read_file(corpus.docs_directory(), page, start, end)


@tool
def list_papers(application: str | None = None) -> dict:
    """Papers listed on the ALPS website.

    Without application: the citation policy, the paper to cite first, the ALPS
    release papers and the applications that have citation rules. With application
    (e.g. 'looper', 'dmrg', 'sparsediag'): its algorithm and implementation papers,
    the framework paper, and the papers of what it uses (e.g. the scheduler).
    """
    return _papers().application(application) if application else _papers().overview()


@tool
def search_papers(query: str) -> list[dict]:
    """Listed papers whose title, authors, journal, year, key or citing applications contain
    every word of query, with the applications that cite each one."""
    return _papers().search(query)


@tool
def search_source(pattern: str, path_glob: str | None = None, limit: int = 40) -> list[str]:
    """Search the source of the installed ALPS release with a regular expression (case-insensitive).

    path_glob narrows the files, e.g. 'src/apps/diag/**/*.C' or '*.xml'.
    """
    return corpus.search_source(corpus.source_directory(_version()), pattern, path_glob, max(1, min(limit, 200)))


@tool
def read_source(path: str, start: int = 1, end: int | None = None) -> str:
    """Read a file of the installed ALPS release (a path from search_source), with line numbers."""
    return corpus.read_file(corpus.source_directory(_version()), path, start, end)
