#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Estimators of dirloop_sse and worm agree with other estimators of the same run.

Checks 1-3 compare averages from one run; check 4 uses exact diagonalization:

1. Hard-core bosons on a periodic chain of 8 sites whose site types alternate,
   with mu0 = 1 on type 0 and mu1 = -1 on type 1. The chain is bipartite with
   the sublattices equal to the site types. Both estimators below are linear in
   "Local Density" n_i of the same configurations, so their averages agree with
   it to the digits of the output file:
   - "Site Type Density"[t], the mean of n_i over the sites of type t. It was
     divided by the number of all sites (half the value here).
   - "Checkerboard Charge Order", sum_i p_i n_i / N with p_i = +1 or -1 on the
     two sublattices. It was divided by N^2.
2. The antiferromagnetic spin-1/2 ring of 3 sites, which has a sign problem
   (<Sign> about 0.7 at T = 0.5). "Spin Correlations" (MEASURE[Correlations])
   must agree with the custom correlation Sz:Sz of the same run. It was not
   weighted with the sign, so it came out divided by <Sign>.
3. worm only, hard-core bosons:
   - USE_1D_STIFFNESS on a ring of 6 sites: the winding number histogram has
     weight at -1 and +1. The winding number was truncated with (int), so a
     computed 0.999... counted as 0 and the histogram was (0, 1, 0).
   - CHAIN_KAPPA on an open 3x2 lattice: "Chain density^2" is at least the
     square of "Chain density". It squared a vector of zeros and was 0. The
     finished run can be loaded again (worm parm.out.xml).
   - CHAIN_KAPPA on the triangular lattice, filled completely: 4 chains, the
     rows of unit cells, each of density 1. The chains were the rows of equal
     integer part of y, which merged two rows into one and gave 3 chains with
     densities 1.6, 0.8 and 0.8.
   - CHAIN_KAPPA on a chain, which has no rows, stops with an error. It read
     past the end of an empty vector.
4. MEASURE[CBS Order] for spins 1/2 on a square plaquette with one diagonal,
   all couplings antiferromagnetic, which has a sign problem. With
   c = |sum_i (-1)^(x_i+y_i) Sz_i|^2 / N, "CBS Order", "^2" and "^4" must agree
   with <c>, <c^2> and <c^4> from exact diagonalization. The powers were taken
   of c times the sign, which lost the sign.

Usage: check_qmc_estimators.py <application> <path to application> <path to parameter2xml> <directory with lattices.xml>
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
<LATTICE name="square lattice" dimension="2"><BASIS><VECTOR>1 0</VECTOR><VECTOR>0 1</VECTOR></BASIS></LATTICE>
<UNITCELL name="diagonal" dimension="2">
  <VERTEX/>
  <EDGE><SOURCE vertex="1" offset="0 0"/><TARGET vertex="1" offset="1 0"/></EDGE>
  <EDGE><SOURCE vertex="1" offset="0 0"/><TARGET vertex="1" offset="0 1"/></EDGE>
  <EDGE><SOURCE vertex="1" offset="0 0"/><TARGET vertex="1" offset="1 1"/></EDGE>
</UNITCELL>
<LATTICEGRAPH name="plaquette with diagonal">
  <FINITELATTICE><LATTICE ref="square lattice"/><EXTENT dimension="1" size="2"/><EXTENT dimension="2" size="2"/>
  <BOUNDARY type="open"/></FINITELATTICE>
  <UNITCELL ref="diagonal"/>
</LATTICEGRAPH>
<LATTICEGRAPH name="alternating chain lattice">
  <FINITELATTICE><LATTICE ref="chain lattice"/><EXTENT dimension="1" size="L"/>
  <BOUNDARY type="periodic"/></FINITELATTICE>
  <UNITCELL ref="alternating"/>
</LATTICEGRAPH>
</LATTICES>
"""

COMMON = {"THERMALIZATION": 1000, "SWEEPS": 20000}
DENSITIES = {
    "LATTICE": '"alternating chain lattice"', "LATTICE_LIBRARY": '"alternating.xml"', "L": 4,
    "MODEL": '"hardcore boson"', "t": 1, "mu0": 1, "mu1": -1, "T": 0.5, "SEED": 4741,
    "MEASURE[Local Density]": 1, "MEASURE[Site Type Density]": 1,
}
SIGNED_RING = {
    "LATTICE": '"chain lattice"', "L": 3, "MODEL": '"spin"', "J": 1, "T": 0.5, "SWEEPS": 100000, "SEED": 4742,
    "MEASURE[Correlations]": 1, "MEASURE_CORRELATIONS[Custom SzSz]": '"Sz:Sz"',
}
WINDING = {
    "LATTICE": '"chain lattice"', "L": 6, "MODEL": '"hardcore boson"', "t": 1, "mu": 0, "T": 0.25,
    "SWEEPS": 100000, "SEED": 4743, "USE_1D_STIFFNESS": 1,
}
CHAINS = {
    "LATTICE": '"open square lattice"', "L": 3, "W": 2, "MODEL": '"hardcore boson"', "t": 1, "mu": 0.3, "V": 1,
    "T": 0.5, "SEED": 4744, "CHAIN_KAPPA": 1,
}
FULL_TRIANGULAR = {
    "LATTICE": '"triangular lattice"', "L": 4, "W": 4, "MODEL": '"hardcore boson"', "t": 1, "mu": 30,
    "T": 0.5, "SWEEPS": 2000, "SEED": 4746, "CHAIN_KAPPA": 1,
}
NO_ROWS = {"LATTICE": '"chain lattice"', "L": 4, "MODEL": '"hardcore boson"', "t": 1, "T": 0.5, "CHAIN_KAPPA": 1}
PLAQUETTE = {
    "LATTICE": '"plaquette with diagonal"', "LATTICE_LIBRARY": '"alternating.xml"', "MODEL": '"spin"', "J": 1,
    "T": 0.5, "SWEEPS": 200000, "SEED": 4745, "MEASURE[CBS Order]": 1,
}
PLAQUETTE_BONDS = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
PLAQUETTE_PARITY = [1, -1, 1, -1]


def exact_cbs_moments(beta):
    """<c>, <c^2>, <c^4> for the plaquette, from the 16x16 Heisenberg matrix (pure Python)."""
    n = 4
    states = range(1 << n)
    h = [[0.0] * 16 for _ in states]
    for s in states:
        for i, j in PLAQUETTE_BONDS:
            si, sj = (s >> i) & 1, (s >> j) & 1
            h[s][s] += 0.25 if si == sj else -0.25
            if si != sj:
                h[s ^ (1 << i) ^ (1 << j)][s] += 0.5
    # exp(-beta h) by scaling and squaring of a Taylor series
    steps = 10
    a = [[-beta * x / (1 << steps) for x in row] for row in h]
    mul = lambda x, y: [[sum(x[i][k] * y[k][j] for k in states) for j in states] for i in states]
    w = [[float(i == j) for j in states] for i in states]
    term = [row[:] for row in w]
    for order in range(1, 20):
        term = [[x / order for x in row] for row in mul(term, a)]
        w = [[w[i][j] + term[i][j] for j in states] for i in states]
    for _ in range(steps):
        w = mul(w, w)
    z = sum(w[s][s] for s in states)
    c = [sum(p * (0.5 if (s >> i) & 1 else -0.5) for i, p in enumerate(PLAQUETTE_PARITY)) ** 2 / n for s in states]
    return [sum(w[s][s] * c[s] ** k for s in states) / z for k in (1, 2, 4)]


def averages(path):
    """Return {name: ([means], [errors])} of the task's scalar and vector averages."""
    result = {}
    task = ET.parse(path).getroot().find("AVERAGES")
    for average in task.findall("SCALAR_AVERAGE"):
        result[average.get("name")] = ([float(average.findtext("MEAN"))], [float(average.findtext("ERROR"))])
    for average in task.findall("VECTOR_AVERAGE"):
        scalars = average.findall("SCALAR_AVERAGE")
        result[average.get("name")] = ([float(s.findtext("MEAN")) for s in scalars],
                                       [float(s.findtext("ERROR")) for s in scalars])
    return result


def run(binary, parameter2xml, parameters, expect_error=None, reload=False):
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        # not lattices.xml, which would hide the default library from the other runs
        (work / "alternating.xml").write_text(LATTICES)
        text = "".join(f"{name}={value}\n" for name, value in {**COMMON, **parameters}.items())
        (work / "parm").write_text(text)
        for command in ([parameter2xml, "parm"], [binary, "--Tmin", "1", "--Tmax", "1", "--write-xml", "parm.in.xml"]):
            done = subprocess.run(command, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if expect_error and command[0] == binary:
                return done.returncode != 0 and expect_error in done.stdout, done.stdout
            if done.returncode != 0:
                sys.exit(f"{' '.join(map(str, command))} failed with status {done.returncode}:\n{done.stdout}")
        if reload:
            done = subprocess.run([binary, "--Tmin", "1", "--Tmax", "1", "parm.out.xml"], cwd=work,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if done.returncode != 0:
                sys.exit(f"{binary} could not load the finished run parm.out.xml:\n{done.stdout}")
        return averages(work / "parm.task1.out.xml")


def agree(label, got, expected, failures):
    """The output file rounds the means; a wrong normalisation is off by a factor 1.4 or more."""
    print(f"{label}: {got}, expected {expected}")
    if got is None or len(got) != len(expected) or any(abs(a - b) > 1e-4 * abs(b) + 1e-9
                                                        for a, b in zip(got, expected)):
        failures.append(f"{label} = {got}, expected {expected}")


def main():
    application, binary, parameter2xml, xml_path = sys.argv[1:]
    os.environ.update(ALPS_XML_PATH=xml_path, ALPS_NO_CITATIONS="1")
    failures = []

    result = run(binary, parameter2xml, DENSITIES)
    local = result["Local Density"][0]
    if len(local) != 8:
        sys.exit(f"expected 8 sites, got Local Density {local}")
    # sites alternate between type 0 (even index) and type 1 (odd index)
    agree(f"{application}: Site Type Density", result.get("Site Type Density", (None,))[0],
          [sum(local[0::2]) / 4, sum(local[1::2]) / 4], failures)
    # which sublattice has parity +1 is the lattice's choice
    order = result.get("Checkerboard Charge Order", (None,))[0]
    agree(f"{application}: |Checkerboard Charge Order|", order and [abs(order[0])],
          [abs(sum(local[0::2]) - sum(local[1::2])) / 8], failures)
    if abs(sum(local[0::2]) - sum(local[1::2])) / 8 < 0.1:
        failures.append(f"{application}: the two site types have nearly equal densities: {local}")

    result = run(binary, parameter2xml, SIGNED_RING)
    sign = result["Sign"][0][0]
    print(f"{application}: Sign = {sign}")
    if sign > 0.9:
        failures.append(f"{application}: the ring has no sign problem (Sign = {sign}); the check would not see one")
    agree(f"{application}: Spin Correlations", result.get("Spin Correlations", (None,))[0],
          result["Custom SzSz"][0], failures)

    result = run(binary, parameter2xml, PLAQUETTE)
    exact = exact_cbs_moments(1 / PLAQUETTE["T"])
    print(f"{application}: Sign = {result['Sign'][0][0]}, exact CBS Order moments {exact}")
    for k, name in enumerate(("CBS Order", "CBS Order^2", "CBS Order^4")):
        (mean,), (error,) = result[name]
        print(f"{application}: {name} = {mean} +- {error}")
        if abs(mean - exact[k]) > 4 * error + 1e-3 * exact[k]:
            failures.append(f"{application}: {name} = {mean} +- {error}, exact {exact[k]}")

    if application == "worm":
        result = run(binary, parameter2xml, WINDING)
        histogram = result["Winding number histogram"][0]
        print(f"worm: Winding number histogram = {histogram}")
        if min(histogram[0], histogram[2]) < 0.05:
            failures.append(f"worm: winding numbers -1 and +1 missing from the histogram {histogram}")

        result = run(binary, parameter2xml, CHAINS, reload=True)
        (density, density_error), (square, square_error) = result["Chain density"], result["Chain density^2"]
        print(f"worm: Chain density = {density}, Chain density^2 = {square}")
        for n, n_error, n2, n2_error in zip(density, density_error, square, square_error):
            # <n^2> >= <n>^2, within the error bars
            if n2 + 3 * n2_error < n * n - 6 * abs(n) * n_error:
                failures.append(f"worm: Chain density^2 = {n2} +- {n2_error} below Chain density^2 {n * n}")

        result = run(binary, parameter2xml, FULL_TRIANGULAR)
        agree("worm: Chain density, full triangular lattice", result.get("Chain density", (None,))[0],
              [1.0] * 4, failures)

        refused, output = run(binary, parameter2xml, NO_ROWS, expect_error="CHAIN_KAPPA needs a LATTICE")
        if not refused:
            failures.append(f"worm: CHAIN_KAPPA on a chain should stop with an error:\n{output}")

    if failures:
        sys.exit("\n".join(failures))


if __name__ == "__main__":
    main()
