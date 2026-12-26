# Copyright (C) 2026 by the ALPS collaboration
# SPDX-License-Identifier: MIT
"""Exercise installed commands and Python application helpers."""

import importlib.metadata
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
import xml.etree.ElementTree as ET

import numpy as np
import pytest
import pyalps


@pytest.mark.parametrize("sdk_override", [None, "/explicit/sdk/bin"])
def test_import_preserves_binary_selection_environment(tmp_path, sdk_override):
    env = os.environ.copy()
    for key in ("ALPS_BIN_PATH", "PYTHONPATH", "PYTHONHOME"):
        env.pop(key, None)
    if sdk_override is not None:
        env["ALPS_BIN_PATH"] = sdk_override
    result = subprocess.run(
        [sys.executable, "-c", "import os, pyalps; "
         f"assert os.environ.get('ALPS_BIN_PATH') == {sdk_override!r}"],
        cwd=tmp_path, env=env, text=True, capture_output=True, timeout=60,
    )
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.fixture
def wheel_cli(tmp_path):
    from pyalps._resources import runtime_directory
    package = runtime_directory()
    if not (package / "bin").is_dir():
        pytest.skip("this installation does not bundle ALPS programs")
    scripts = Path(sysconfig.get_path("scripts"))
    env = os.environ.copy()
    for key in ("ALPS_XML_PATH", "ALPS_BIN_PATH", "ALPS_ROOT", "PYTHONPATH", "PYTHONHOME"):
        env.pop(key, None)
    # Exclude system xsltproc: exporters must work with pip dependencies alone.
    # MPI-enabled SDK executables still need Open MPI's launcher discovery to
    # find ssh, even for singleton runs. Expose only that host runtime helper.
    runtime_tools = tmp_path / "runtime-tools"
    runtime_tools.mkdir()
    ssh = shutil.which("ssh")
    if ssh is not None:
        (runtime_tools / "ssh").symlink_to(ssh)
    env["PATH"] = os.pathsep.join((str(scripts), str(runtime_tools)))

    def run(command, *args, **kwargs):
        assert (scripts / command).is_file(), f"pip did not install {command}"
        result = subprocess.run(
            [command, *args], cwd=tmp_path, env=env,
            text=True, capture_output=True, timeout=60, **kwargs,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        return result

    return run, package, scripts


@pytest.fixture
def sdk(tmp_path, monkeypatch):
    sdk = tmp_path / "SDK $(not-a-shell) with spaces"
    sdk.mkdir()
    for name in ("spinmc", "dmft", "loop", "spinmc_evaluate", "fulldiag"):
        program = sdk / name
        program.write_text('#!/bin/sh\nprintf "%s\\n" "$0" "$ALPS_BIN_PATH" "$@"\n')
        program.chmod(0o755)
    monkeypatch.delenv("ALPS_BIN_PATH", raising=False)
    monkeypatch.setenv("PATH", "")
    return sdk


@pytest.mark.parametrize("helper, args, command, flags", [
    (pyalps.runApplication, ("spinmc", "job.in.xml"), "spinmc", []),
    (pyalps.runDMFT, (["job.in.xml"],), "dmft", []),
    (pyalps.evaluateLoop, (["job.in.xml"],), "loop", ["--evaluate"]),
    (pyalps.evaluateSpinMC, (["job.in.xml"],), "spinmc_evaluate", []),
])
def test_python_helpers_use_resolved_executable(sdk, monkeypatch, capfd, helper, args, command, flags):
    # Selection is covered by launcher tests; here check how helpers use it.
    monkeypatch.setattr(pyalps.tools, "_resolve_executable", lambda name: str(sdk / name))
    helper(*args)
    expected = [str(sdk / command), str(sdk), *flags, "job.in.xml"]
    assert "\n".join(expected) + "\n" in capfd.readouterr().out
    assert "ALPS_BIN_PATH" not in os.environ


def test_run_application_passes_the_check_intervals(sdk, monkeypatch, capfd):
    # --Tmin and --Tmax are the names the scheduler reads (alps/scheduler/src/scheduler/options.C)
    monkeypatch.setattr(pyalps.tools, "_resolve_executable", lambda name: str(sdk / name))
    pyalps.runApplication("spinmc", "job.in.xml", Tmin=1, Tmax=5)
    assert "job.in.xml\n--Tmin\n1\n--Tmax\n5\n" in capfd.readouterr().out


@pytest.mark.parametrize("relative", [False, True])
def test_explicit_path_and_literal_arguments(sdk, tmp_path, monkeypatch, capfd, relative):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("ALPS_BIN_PATH", "/conflicting/sdk")
    executable = sdk / "spinmc"
    argument = "input $(not-a-shell); with spaces.in.xml"
    selected = executable.relative_to(tmp_path) if relative else executable
    status, _ = pyalps.runApplication(str(selected), argument)
    assert status == 0
    assert f"{executable}\n{sdk}\n{argument}\n" in capfd.readouterr().out
    assert os.environ["ALPS_BIN_PATH"] == "/conflicting/sdk"


def test_explicit_mpi_application_keeps_sdk_and_diagonalization_flags(sdk, tmp_path, monkeypatch, capfd):
    monkeypatch.setenv("ALPS_BIN_PATH", "/conflicting/sdk")
    mpirun = tmp_path / "MPI launcher"
    mpirun.write_text('#!/bin/sh\nprintf "%s\\n" "$ALPS_BIN_PATH" "$@"\n')
    mpirun.chmod(0o755)
    status, _ = pyalps.runApplication(str(sdk / "fulldiag"), "job.in.xml", MPI=2, mpirun=str(mpirun))
    assert status == 0
    expected = [str(sdk), "-np", "2", str(sdk / "fulldiag"), "--mpi", "--Nmax", "1", "job.in.xml"]
    assert "\n".join(expected) + "\n" in capfd.readouterr().out
    assert os.environ["ALPS_BIN_PATH"] == "/conflicting/sdk"


def test_entry_points_cover_bundled_programs(wheel_cli):
    _, package, scripts = wheel_cli
    entries = {
        entry.name: entry for entry in importlib.metadata.distribution("pyalps").entry_points
        if entry.group == "console_scripts"
    }
    programs = {p.name for p in (package / "bin").iterdir() if p.is_file()}
    assert set(entries) == programs | {"alps-xml", "convert2text", "plot2text", "plot2gp", "plot2xmgr"}
    for name, entry in entries.items():
        assert (scripts / name).is_file()
        assert callable(entry.load())


def test_parameter2xml_then_spinmc(wheel_cli, tmp_path):
    run, _, _ = wheel_cli
    parameters = tmp_path / "simulation input"
    parameters.write_text('''LATTICE="square lattice"
MODEL="Ising"
L=4
J=1
T=2
UPDATE="cluster"
THERMALIZATION=8
SWEEPS=32
SEED=42
{}
''')
    run("parameter2xml", parameters.name)
    job = parameters.name + ".in.xml"
    assert ET.parse(tmp_path / job).getroot().tag == "JOB"
    run("spinmc", "--Tmin", "1", "--write-xml", job)
    output = tmp_path / (parameters.name + ".task1.out.xml")
    root = ET.parse(output).getroot()
    means = root.findall(".//SCALAR_AVERAGE[@name='Energy']/MEAN")
    assert means
    assert all(math.isfinite(float(mean.text)) for mean in means)
    # convert2xml takes the legacy run file, not its HDF5 companion.
    checkpoints = sorted(tmp_path.glob("*.run[0-9]"))
    assert checkpoints
    run("convert2xml", *[str(path) for path in checkpoints])
    converted = list(tmp_path.glob("*.run*.xml"))
    assert converted
    assert "Energy" in run("alps-xml", "convert", "text", str(converted[0])).stdout


def test_printgraph_uses_bundled_lattice_library(wheel_cli):
    run, _, _ = wheel_cli
    result = run("printgraph", input='LATTICE="chain lattice"\nL=4\n')
    graph = ET.fromstring(result.stdout)
    assert graph.tag == "GRAPH"
    assert len(graph.findall("VERTEX")) == 4


def test_fulldiag_plot_exporters(wheel_cli, tmp_path):
    run, _, _ = wheel_cli
    parameters = tmp_path / "diagonalization"
    parameters.write_text('''LATTICE="chain lattice"
MODEL="spin"
local_S=0.5
J=1
{L=2}
''')
    run("parameter2xml", parameters.name)
    # Cover Python dispatch here; spinmc above covers the shell launcher.
    run("python", "-c", "import pyalps, sys; "
        "sys.exit(pyalps.runApplication('fulldiag', sys.argv[1])[0])",
        parameters.name + ".in.xml")
    run("fulldiag_evaluate", "--T_MIN", "0.5", "--T_MAX", "2", "--DELTA_T", "0.5",
        parameters.name + ".task1.out.xml")
    plots = sorted(tmp_path.glob("*.plot.xml"))
    assert plots
    source = str(plots[0])
    rows = run("alps-xml", "plot", "text", source).stdout.splitlines()
    # The stylesheet also emits a legend label before each data series.
    values = [[float(value) for value in row.split()] for row in rows if "\t" in row]
    assert len(values) == 4
    assert all(math.isfinite(value) for row in values for value in row)
    assert "set xlabel" in run("alps-xml", "plot", "gnuplot", source).stdout
    assert "# Grace project file" in run("alps-xml", "plot", "grace", source).stdout
    # The historical names remain aliases of alps-xml.
    for alias, command in (("plot2text", "plot text"), ("plot2gp", "plot gnuplot"),
                           ("plot2xmgr", "plot grace")):
        result = run(alias, source)
        assert result.stdout == run("alps-xml", *command.split(), source).stdout
        assert not result.stderr


def test_fulldiag_saved_eigenvectors(wheel_cli, tmp_path):
    run, _, _ = wheel_cli
    parameters = tmp_path / "eigenvectors"
    parameters.write_text('''LATTICE="open chain lattice"
MODEL="spin"
local_S=1
J=1
CONSERVED_QUANTUMNUMBERS="Sz"
SAVE_EIGENVECTORS=1
{L=3}
''')
    run("parameter2xml", parameters.name)
    run("fulldiag", parameters.name + ".in.xml")
    result = str(tmp_path / (parameters.name + ".task1.out.h5"))
    [sectors] = pyalps.loadEigenvectors([result])
    energies = {d.props["hdf5_path"]: d.y for d in pyalps.loadSpectra([result])[0]}
    assert len(sectors) == 7
    for d in sectors:
        # translation symmetry is on by default, so the run is complex
        assert np.iscomplexobj(d.y)
        basis = d.props["basis"]
        assert d.y.shape == (len(basis), len(basis))
        assert basis.shape[1] == 3
        sz = d.props["site_basis"][0]["Sz"]
        np.testing.assert_allclose(sz[basis].sum(axis=1), d.props["Sz"])
        np.testing.assert_allclose(d.y.conj() @ d.y.T, np.eye(len(basis)), atol=1e-12)
        np.testing.assert_allclose(d.x, energies[d.props["hdf5_path"]])
    # fulldiag_evaluate reads the file through a real-valued task
    run("fulldiag_evaluate", "--T_MIN", "0.5", "--T_MAX", "2", "--DELTA_T", "0.5",
        parameters.name + ".task1.out.xml")



def test_saved_basis_is_compressed(wheel_cli, tmp_path):
    h5py = pytest.importorskip("h5py")
    run, _, _ = wheel_cli
    parameters = tmp_path / "chain"
    parameters.write_text('''LATTICE="open chain lattice"
MODEL="spin"
local_S=0.5
J=1
CONSERVED_QUANTUMNUMBERS="Sz"
SAVE_EIGENVECTORS=1
{L=12}
''')
    run("parameter2xml", parameters.name)
    run("sparsediag", parameters.name + ".in.xml")
    with h5py.File(tmp_path / (parameters.name + ".task1.out.h5"), "r") as f:
        # the largest sector, Sz = 0, is big enough for the filter to apply
        sizes = {n: s["basis/values"].size for n, s in f["spectrum/sectors"].items()}
        sector = f["spectrum/sectors"][max(sizes, key=sizes.get)]
        assert sector["basis/values"].compression == "gzip"
        assert sector["eigenvectors/values"].compression is None


@pytest.mark.parametrize("application", ["fulldiag", "sparsediag"])
def test_saved_eigenvectors_solve_the_model(wheel_cli, tmp_path, application):
    run, _, _ = wheel_cli
    parameters = tmp_path / "heisenberg"
    parameters.write_text('''LATTICE="open chain lattice"
MODEL="spin"
local_S=0.5
J=1
CONSERVED_QUANTUMNUMBERS="Sz"
NUMBER_EIGENVALUES=2
SAVE_EIGENVECTORS=1
{L=4}
''')
    run("parameter2xml", parameters.name)
    run(application, parameters.name + ".in.xml")
    result = tmp_path / (parameters.name + ".task1.out.h5")
    [sectors] = pyalps.loadEigenvectors([str(result)])
    # the Heisenberg chain on the full Hilbert space, site 0 the most significant digit
    sz = np.diag([-0.5, 0.5])
    sp = np.array([[0.0, 0.0], [1.0, 0.0]])
    def on(op, site):
        return np.kron(np.kron(np.eye(2 ** site), op), np.eye(2 ** (3 - site)))
    hamiltonian = sum(on(sz, i) @ on(sz, i + 1)
                      + 0.5 * (on(sp, i) @ on(sp.T, i + 1) + on(sp.T, i) @ on(sp, i + 1))
                      for i in range(3))
    assert len(sectors) == 5
    for d in sectors:
        basis = d.props["basis"]
        assert d.props["site_basis"][0]["Sz"].tolist() == [-0.5, 0.5]
        assert d.y.shape == (min(2, len(basis)), len(basis))
        index = basis @ (2 ** np.arange(3, -1, -1))
        for energy, vector in zip(d.x, d.y):
            state = np.zeros(16, dtype=vector.dtype)
            state[index] = vector
            np.testing.assert_allclose(hamiltonian @ state, energy * state, atol=1e-8)
    # the sector loop's last Sz_total is not stored as a parameter of the run
    [props] = pyalps.loadProperties([str(result)])
    assert "Sz_total" not in props
    [[zero]] = pyalps.loadEigenvectors([str(result)], sectors={"Sz": 0})
    assert zero.props["sector"] == {"Sz": 0.0}
    assert len(zero.props["basis"]) == 6
    # a sector fixed by a parameter is labelled too
    fixed = tmp_path / "fixed"
    fixed.write_text(parameters.read_text().replace("{L=4}", "Sz_total=1\n{L=4}"))
    run("parameter2xml", fixed.name)
    run(application, fixed.name + ".in.xml")
    [[one]] = pyalps.loadEigenvectors([str(tmp_path / (fixed.name + ".task1.out.h5"))])
    assert one.props["sector"] == {"Sz": 1.0}
    assert len(one.props["basis"]) == 4
    # a newer major layout version is refused
    with pyalps.hdf5.archive(str(result), "w") as ar:
        ar["/spectrum/version/major"] = 2
    for load in [pyalps.loadEigenvectors, pyalps.loadSpectra]:
        with pytest.raises(pyalps.load.LayoutError, match="newer layout"):
            load([str(result)])


def test_eigenvectors_in_one_file_per_sector(wheel_cli, tmp_path):
    run, _, _ = wheel_cli
    text = '''LATTICE="open chain lattice"
MODEL="spin"
local_S=0.5
J=1
CONSERVED_QUANTUMNUMBERS="Sz"
SAVE_EIGENVECTORS=1
EIGENVECTOR_FILES="{}"
{{L=4}}
'''
    for name in ["single", "sector"]:
        (tmp_path / name).write_text(text.format(name))
        run("parameter2xml", name)
        run("fulldiag", name + ".in.xml")
    assert len(list(tmp_path.glob("sector.task1.sector*.h5"))) == 5
    assert not list(tmp_path.glob("*.part"))
    [single] = pyalps.loadEigenvectors([str(tmp_path / "single.task1.out.h5")])
    [split] = pyalps.loadEigenvectors([str(tmp_path / "sector.task1.out.h5")])
    assert len(single) == len(split) == 5
    for a, b in zip(single, split):
        assert a.props["sector"] == b.props["sector"]
        np.testing.assert_array_equal(a.props["basis"], b.props["basis"])
        np.testing.assert_array_equal(a.y, b.y)
    # a result file without its sector files is an error, not fewer sectors
    (tmp_path / "sector.task1.sector2.h5").rename(tmp_path / "elsewhere.h5")
    with pytest.raises(pyalps.load.LayoutError, match="sector2"):
        pyalps.loadEigenvectors([str(tmp_path / "sector.task1.out.h5")])
    # the other sectors can still be loaded on their own
    [[one]] = pyalps.loadEigenvectors([str(tmp_path / "sector.task1.out.h5")], sectors={"Sz": 1})
    assert len(one.props["basis"]) == 4
    # the energies are still there for the thermodynamics
    run("fulldiag_evaluate", "--T_MIN", "0.5", "--T_MAX", "2", "--DELTA_T", "0.5", "sector.task1.out.xml")

def test_simplemc_snapshot_to_vtk(wheel_cli, tmp_path):
    run, _, _ = wheel_cli
    parameters = tmp_path / "snapshot"
    parameters.write_text('''LATTICE="square lattice"
ALGORITHM="ising"
L=4
J=1
T=2
THERMALIZATION=0
SWEEPS=8
SNAPSHOT_INTERVAL=8
SEED=42
{}
''')
    run("parameter2xml", parameters.name)
    run("simplemc", "--Tmin", "1", parameters.name + ".in.xml")
    snapshots = sorted(tmp_path.glob("*.snap"))
    assert snapshots
    run("snap2vtk", str(snapshots[0]))
    vtk = snapshots[0].with_suffix(".vtk").read_text()
    assert "POINTS 16 float" in vtk
    assert "POINT_DATA 16" in vtk


def test_maxent_from_hdf5_parameters(wheel_cli, tmp_path):
    import numpy as np

    run, _, _ = wheel_cli
    parameters = {
        "BETA": 2.0, "NDAT": 6, "NFREQ": 20, "N_ALPHA": 2,
        "ALPHA_MIN": 0.1, "ALPHA_MAX": 1.0, "MAX_IT": 2,
        "OMEGA_MAX": 4.0, "FREQUENCY_GRID": "linear", "KERNEL": "fermionic",
        "DATASPACE": "time", "TEXT_OUTPUT": 0, "VERBOSE": 0,
        "PARTICLE_HOLE_SYMMETRY": 1, "NORM": 1.0, "MAX_TIME": 1,
        "BASENAME": str(tmp_path / "spectrum"),
    }
    for index in range(6):
        parameters[f"X_{index}"] = -0.5
        parameters[f"SIGMA_{index}"] = 0.01
    inputs = pyalps.writeInputH5Files(str(tmp_path / "maxent input"), [parameters])
    run("maxent", inputs[0])
    with pyalps.hdf5.archive(str(tmp_path / "spectrum.out.h5"), "r") as result:
        spectrum = result["/spectrum/maximum"]
        assert len(spectrum) == 20
        assert np.isfinite(spectrum).all()
