# Copyright (C) 2026 by the ALPS collaboration
# SPDX-License-Identifier: MIT

"""Read the ALPS model and lattice libraries (models.xml, lattices.xml)."""

from pathlib import Path
import xml.etree.ElementTree as ET


def _parse(path):
    try:
        return ET.parse(path).getroot()
    except FileNotFoundError:
        raise ValueError(f"No such library file: {path}") from None
    except ET.ParseError as error:
        raise ValueError(f"{path} is not valid XML: {error}") from None


def _parameters(element):
    return [{"name": p.get("name"), "default": p.get("default")}
            for p in element.findall("PARAMETER")]


def _text(element):
    return " ".join((element.text or "").split())


class Models:
    def __init__(self, path):
        self.path = Path(path)
        root = _parse(self.path)
        self.site_bases = {e.get("name"): e for e in root.iter("SITEBASIS")}
        # A HAMILTONIAN may define its BASIS inline instead of referring to one.
        self.bases = {e.get("name"): e for e in root.findall("BASIS")}
        self.hamiltonians = {e.get("name"): e for e in root.iter("HAMILTONIAN")}

    def names(self):
        return list(self.hamiltonians)

    def _basis(self, hamiltonian):
        basis = hamiltonian.find("BASIS")
        if basis is not None and basis.get("ref"):
            return self.bases.get(basis.get("ref"), basis)
        return basis

    def _site_basis(self, element):
        if element.get("ref"):
            element = self.site_bases.get(element.get("ref"), element)
        return {
            "name": element.get("name") or element.get("ref"),
            "parameters": _parameters(element),
            "quantum_numbers": [dict(q.attrib) for q in element.findall("QUANTUMNUMBER")],
            "operators": [
                {"name": o.get("name"), "matrixelement": o.get("matrixelement"),
                 "changes": [dict(c.attrib) for c in o.findall("CHANGE")]}
                for o in element.findall("OPERATOR")],
        }

    def describe(self, name):
        if name not in self.hamiltonians:
            raise ValueError(f"No model {name!r} in {self.path}; known models: {', '.join(self.names())}")
        hamiltonian = self.hamiltonians[name]
        basis = self._basis(hamiltonian)
        site_bases = []
        constraints = []
        if basis is not None:
            for site in basis.findall("SITEBASIS"):
                entry = self._site_basis(site)
                entry["site_type"] = site.get("type", "all")
                site_bases.append(entry)
            constraints = [dict(c.attrib) for c in basis.findall("CONSTRAINT")]
        terms = []
        for tag in ("SITETERM", "BONDTERM"):
            for term in hamiltonian.findall(tag):
                terms.append({"kind": tag, "type": term.get("type", "all"),
                              "parameters": _parameters(term), "expression": _text(term)})
        return {
            "name": name,
            "library": str(self.path),
            "parameters": _parameters(hamiltonian),
            "basis": basis.get("name") if basis is not None else None,
            "site_bases": site_bases,
            "constraints": constraints,
            "terms": terms,
            "note": "'#' in a parameter name is replaced by the site or bond type, "
                    "e.g. J# becomes J0 for bonds of type 0.",
        }


class Lattices:
    def __init__(self, path):
        self.path = Path(path)
        root = _parse(self.path)
        self.lattices = {e.get("name"): e for e in root.findall("LATTICE")}
        self.unit_cells = {e.get("name"): e for e in root.findall("UNITCELL")}
        self.graphs = {e.get("name"): e for e in root.findall("LATTICEGRAPH")}
        self.fixed_graphs = {e.get("name"): e for e in root.findall("GRAPH")}

    def names(self):
        return {"lattice_graphs": list(self.graphs), "graphs": list(self.fixed_graphs)}

    def _lattice(self, element):
        while element is not None and element.get("ref"):
            element = self.lattices.get(element.get("ref"))
        if element is None:
            return None
        return {
            "name": element.get("name"),
            "dimension": element.get("dimension"),
            "parameters": _parameters(element),
            "basis_vectors": [_text(v) for v in element.findall("BASIS/VECTOR")],
        }

    def _unit_cell(self, element):
        if element.get("ref"):
            element = self.unit_cells.get(element.get("ref"), element)
        return {
            "name": element.get("name"),
            "vertices": [{"id": v.get("id", str(number)), "type": v.get("type", "0"),
                          "coordinate": _text(v.find("COORDINATE")) if v.find("COORDINATE") is not None else None}
                         for number, v in enumerate(element.findall("VERTEX"), 1)],
            "edges": [{"type": e.get("type", "0"),
                       "source": e.find("SOURCE").get("vertex"),
                       "target": e.find("TARGET").get("vertex"),
                       "offset": e.find("TARGET").get("offset")}
                      for e in element.findall("EDGE")],
        }

    def describe(self, name):
        if name in self.fixed_graphs:
            graph = self.fixed_graphs[name]
            return {"name": name, "library": str(self.path), "kind": "GRAPH",
                    "vertices": graph.get("vertices"), "edges": graph.get("edges")}
        if name not in self.graphs:
            known = self.names()
            raise ValueError(f"No lattice {name!r} in {self.path}; known lattices: "
                             f"{', '.join(known['lattice_graphs'] + known['graphs'])}")
        graph = self.graphs[name]
        finite = graph.find("FINITELATTICE")
        description = {"name": name, "library": str(self.path), "kind": "LATTICEGRAPH"}
        if finite is not None:
            description.update({
                "parameters": _parameters(finite),
                "lattice": self._lattice(finite.find("LATTICE")),
                "extents": [dict(e.attrib) for e in finite.findall("EXTENT")],
                "boundaries": [dict(b.attrib) for b in finite.findall("BOUNDARY")],
            })
        cell = graph.find("UNITCELL")
        if cell is not None:
            description["unit_cell"] = self._unit_cell(cell)
        description["inhomogeneous"] = graph.find("INHOMOGENEOUS") is not None
        description["depleted"] = graph.find("DEPLETION") is not None
        return description
