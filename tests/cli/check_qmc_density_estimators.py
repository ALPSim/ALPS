#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""The density estimators of dirloop_sse and worm agree with "Local Density".

Hard-core bosons on a periodic chain of 8 sites whose site types alternate,
with chemical potential mu0 = 1 on type 0 and mu1 = -1 on type 1. The chain is
bipartite with the sublattices equal to the site types, so the densities of
the two types differ and the checkerboard order is not zero.

Every estimator below is a linear function of the same configurations as
"Local Density" n_i, so their averages must agree with it to the digits of the output file:

- "Site Type Density"[t] is the mean of n_i over the sites of type t. It was
  divided by the number of all sites instead (half the value here).
- "Checkerboard Charge Order" is sum_i p_i n_i / N, with p_i = +1 or -1 on the
  two sublattices. It was divided by N^2.

Usage: check_qmc_density_estimators.py <application> <path to application> <path to parameter2xml> <directory with lattices.xml>
"""
import os
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

LATTICES = """<LATTICES>
<LATTICE name="chain lattice" dimension="1"><BASIS><VECTOR>1</VECTOR></BASIS></LATTICE>
<UNITCELL name="alternating" dimension="1">
  <VERTEX type="0"/><VERTEX type="1"/>
  <EDGE type="0"><SOURCE vertex="1" offset="0"/><TARGET vertex="2" offset="0"/></EDGE>
  <EDGE type="0"><SOURCE vertex="2" offset="0"/><TARGET vertex="1" offset="1"/></EDGE>
</UNITCELL>
<LATTICEGRAPH name="alternating chain lattice">
  <FINITELATTICE><LATTICE ref="chain lattice"/><EXTENT dimension="1" size="L"/>
  <BOUNDARY type="periodic"/></FINITELATTICE>
  <UNITCELL ref="alternating"/>
</LATTICEGRAPH>
</LATTICES>
"""

PARAMETERS = {
    "LATTICE": '"alternating chain lattice"', "L": 4, "MODEL": '"hardcore boson"', "t": 1, "mu0": 1, "mu1": -1,
    "T": 0.5, "THERMALIZATION": 1000, "SWEEPS": 20000, "SEED": 4741,
    "MEASURE[Local Density]": 1, "MEASURE[Site Type Density]": 1,
}


def averages(path):
    """Return {name: [means]} of the task's scalar and vector averages."""
    result = {}
    task = ET.parse(path).getroot().find("AVERAGES")
    for average in task.findall("SCALAR_AVERAGE"):
        result[average.get("name")] = [float(average.findtext("MEAN"))]
    for average in task.findall("VECTOR_AVERAGE"):
        result[average.get("name")] = [float(scalar.findtext("MEAN")) for scalar in average.findall("SCALAR_AVERAGE")]
    return result


def main():
    application, binary, parameter2xml, xml_path = sys.argv[1:]
    os.environ.update(ALPS_XML_PATH=xml_path, ALPS_NO_CITATIONS="1")
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / "lattices.xml").write_text(LATTICES)
        parameters = dict(PARAMETERS, LATTICE_LIBRARY='"lattices.xml"')
        (work / "parm").write_text("".join(f"{name}={value}\n" for name, value in parameters.items()))
        for command in ([parameter2xml, "parm"], [binary, "--Tmin", "1", "--Tmax", "1", "--write-xml", "parm.in.xml"]):
            done = subprocess.run(command, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if done.returncode != 0:
                sys.exit(f"{' '.join(map(str, command))} failed with status {done.returncode}:\n{done.stdout}")
        result = averages(work / "parm.task1.out.xml")

    local = result["Local Density"]
    if len(local) != 8:
        sys.exit(f"expected 8 sites, got Local Density {local}")
    # sites alternate between type 0 (even index) and type 1 (odd index)
    expected = {
        "Site Type Density": [sum(local[0::2]) / 4, sum(local[1::2]) / 4],
        "Checkerboard Charge Order": [abs(sum(local[0::2]) - sum(local[1::2])) / 8],
    }
    failures = []
    for name, values in expected.items():
        got = result.get(name)
        print(f"{application}: {name} = {got}, from Local Density {values}")
        # which sublattice has parity +1 is the lattice's choice
        if name == "Checkerboard Charge Order" and got is not None:
            got = [abs(value) for value in got]
        # the output file rounds the means; a wrong normalisation is off by a factor 2 or more
        if got is None or len(got) != len(values) or any(abs(a - b) > 1e-4 * abs(b) for a, b in zip(got, values)):
            failures.append(f"{application}: {name} = {got}, expected {values}")
    # the densities must differ, or the test would not see a wrong normalisation
    if abs(expected["Checkerboard Charge Order"][0]) < 0.1:
        failures.append(f"{application}: the two site types have nearly equal densities: {local}")
    if failures:
        sys.exit("\n".join(failures))


if __name__ == "__main__":
    main()
