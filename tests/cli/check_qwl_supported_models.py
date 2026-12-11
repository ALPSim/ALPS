#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""qwl stops on models it cannot simulate, and qwl_evaluate warns below the cutoff.

qwl reads only one matrix element of each bond and builds a Heisenberg
coupling from it, has no site terms, and samples |weights|. It used to give
the plain Heisenberg result for an XXZ coupling, ignore a field, and be about
20 error bars off on a frustrated ring, all with exit status 0 (#387). With
J = 0 it never finished, and on a single site it crashed. These inputs now
stop with an error that names the reason.

Models qwl does simulate, a ferromagnet and a ladder with couplings of both
signs, must still run.

The coefficients stop at the expansion order CUTOFF. With CUTOFF=16 the
4-site Heisenberg ring at T = 0.5 still has weight at the highest order, and
qwl_evaluate must say so; with CUTOFF=60 it must not.

Usage: check_qwl_supported_models.py <qwl> <qwl_evaluate> <parameter2xml> <directory with lattices.xml>
"""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

RING = 'LATTICE="chain lattice"\nMODEL="spin"\nL=4\nJ=1\nSEED=1234\n'
REFUSED = {
    "XXZ coupling": (RING + "Jz=1\nJxy=0.3\nCUTOFF=60\n", "only the Heisenberg model J S_i.S_j"),
    "field": (RING + "h=1\nCUTOFF=60\n", "without site terms"),
    "frustrated ring": (RING.replace("L=4", "L=3") + "CUTOFF=60\n", "frustrated model"),
    "J=0": (RING.replace("J=1", "J=0") + "CUTOFF=60\n", "nonzero coupling"),
    "single site": (RING.replace("L=4", "L=1") + "CUTOFF=60\n", "nonzero coupling"),
}
ACCEPTED = {
    "ferromagnetic triangle": RING.replace("L=4", "L=3").replace("J=1", "J=-1") + "CUTOFF=60\n",
    "ladder, J0=1, J1=-0.5": 'LATTICE="ladder"\nMODEL="spin"\nL=4\nJ0=1\nJ1=-0.5\nSEED=1234\nCUTOFF=60\n',
}
CUTOFF_WARNING = {16: True, 60: False}


def run(command, work):
    try:
        return subprocess.run(command, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                              timeout=30)
    except subprocess.TimeoutExpired as expired:
        # qwl with J=0 used to run forever
        output = expired.stdout or b""
        if isinstance(output, bytes):
            output = output.decode(errors="replace")
        return subprocess.CompletedProcess(command, 124, f"timed out after 30 s\n{output}")


def main():
    qwl, qwl_evaluate, parameter2xml, xml_path = sys.argv[1:]
    os.environ.update(ALPS_XML_PATH=xml_path, ALPS_NO_CITATIONS="1")
    failures = []
    for label, (parameters, message) in REFUSED.items():
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            (work / "parm").write_text(parameters)
            run([parameter2xml, "parm"], work)
            done = run([qwl, "--Tmin", "1", "--Tmax", "1", "parm.in.xml"], work)
            if done.returncode == 0 or message not in done.stdout:
                failures.append(f"{label}: expected a failure with an error containing '{message}', "
                                f"got status {done.returncode}:\n{done.stdout}")
    for label, parameters in ACCEPTED.items():
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            (work / "parm").write_text(parameters)
            run([parameter2xml, "parm"], work)
            done = run([qwl, "--Tmin", "1", "--Tmax", "1", "parm.in.xml"], work)
            if done.returncode != 0:
                failures.append(f"{label}: expected qwl to run, got status {done.returncode}:\n{done.stdout}")
    for cutoff, warns in CUTOFF_WARNING.items():
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            (work / "parm").write_text(RING + f"CUTOFF={cutoff}\n")
            run([parameter2xml, "parm"], work)
            done = run([qwl, "--Tmin", "1", "--Tmax", "1", "parm.in.xml"], work)
            if done.returncode != 0:
                sys.exit(f"qwl failed with CUTOFF={cutoff}:\n{done.stdout}")
            done = run([qwl_evaluate, "--T_MIN", "0.5", "--T_MAX", "1", "--DELTA_T", "0.5", "parm.task1.out.xml"], work)
            print(f"CUTOFF={cutoff}: {done.stdout.strip()}")
            if done.returncode != 0 or ("expansion order reaches" in done.stdout) != warns:
                failures.append(f"CUTOFF={cutoff}: expected {'a' if warns else 'no'} warning, got status "
                                f"{done.returncode}:\n{done.stdout}")
    if failures:
        sys.exit("\n".join(failures))


if __name__ == "__main__":
    main()
