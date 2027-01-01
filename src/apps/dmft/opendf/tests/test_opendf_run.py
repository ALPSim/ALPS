# Copyright (C) 2027 by the ALPS collaboration
# SPDX-License-Identifier: MIT
"""opendf_run with stand-ins for dca, ctaux, opendf and mpirun, which take no time.

The stand-ins know the parameters, files and messages of the real programs that
opendf_run relies on. They compute numbers that depend on all their input, so a
wrong or old input file changes the result.
"""
import fcntl
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "opendf_run"

STAND_IN = '''#!%s
import hashlib, os, sys, time
name = os.path.basename(sys.argv[0])
HELP = {
    "dca": "BETA (double): |U (double): |MU (double): |t (double): |N (int): |NMATSUBARA (int): |sc.MAX_IT (int): |"
           "sc.ADJUST_MU (bool): |dca.LATTICE_LIBRARY (std::string): ",
    "ctaux": "SEED (int): |ctaux.FOURPOINT_BINNING (bool): |ctaux.N_MEAS (int): |ctaux.SWEEPS (unsigned long int): |ctaux.THERMALIZATION (int): ",
    "opendf": "lattice (std::string): |mu (double): |df_sc_iter (int): |nbosonic (int): "}
if name == "mpirun":
    os.environ["RANKS"] = sys.argv[sys.argv.index("-n") + 1]
    os.execv(sys.argv[3], sys.argv[3:])
if "--help" in sys.argv:
    sys.exit(print("Available options:\\nhelp (bool): \\n" + HELP[name].replace("|", "\\n")))
with open(os.environ["CALLS"], "a") as f:
    f.write(name + " " + os.path.relpath(os.getcwd(), os.environ["WORK"]) + "\\n")
p = {k: v.strip(chr(34)) for k, v in (line.rstrip("\\n").split(" = ", 1) for line in open(sys.argv[1]))}
def read(path):
    return open(path).read()
def write(path, text):
    with open(path, "w") as f:
        f.write(text)
trouble = os.environ.get("TROUBLE", "") if os.environ.get("WHERE", "") in os.getcwd() else ""
ranks = os.environ.get("RANKS", "1")
if name == "ctaux":
    if trouble == "crash":
        sys.exit("ctaux: error on rank 0: something specific")
    if trouble == "hang":
        write(os.environ["CALLS"] + ".pid", str(os.getpid()))
        time.sleep(60)
    print("running on", ranks, "MPI ranks")
    print("rank 0 stopped after 10 sweeps" + (" (signal received)" if trouble == "signal" else ""))
    run = [p[k] for k in sorted(p) if k not in ("solver.SOLVER", "dca.LATTICE_LIBRARY")]
    write("sim.h5", hashlib.sha256((read("solver_in.h5") + str(run)).encode()).hexdigest())
elif name == "dca":
    source = p["dca.G0_OMEGA_INPUT"]
    if not os.path.exists(source):
        print("WARNING: Input file could not be found, computing initial solution.")
        write(source, "2.0")
    bath = float(read(source))
    write("solver_in.h5", repr(bath))
    if os.system(p["solver.SOLVER"] + " '" + sys.argv[1] + "'"):
        sys.exit("System error code")
    new = bath + 1 if trouble == "drift" else 1 + (bath - 1) / 100
    write("G0_next.h5", repr(new))
    write("Greens_0.h5", "greens of " + repr(bath))
    write("G0_omega_0", "# mesh\\n\\n" + "1 0 %%r 0 %%r\\n" %% (-1 / bath, -1 / bath) * 12)
    write("selfenergy_0", "# mesh\\n\\n" + "1 0 -0.25 0 -0.75\\n" * 12)
    print("dca stopped after sc.MAX_IT=1 iterations")
else:
    if ranks != "1":
        print("Running on", ranks, "MPI processes")
    print("Warning: a warning of opendf\\n=======\\nsummary\\n=======\\nDual fermion iterations: converged")
    write(p["output"], hashlib.sha256((read(p["input"]) + read(p["ctaux_greens"]) + str(p)).encode()).hexdigest())
    if trouble == "diverge":
        sys.exit(2)
''' % sys.executable

PARAMETERS = {"lattice": "square", "U": "2", "BETA": "3", "dmft_iterations": "4"}


class Alps:
    """An installed ALPS with the stand-ins, and a working directory."""

    def __init__(self, root, mpi=("ctaux", "opendf")):
        self.bin, self.work, self.calls_file = root / "a prefix" / "bin", root / "work", root / "calls"
        self.bin.mkdir(parents=True)
        self.work.mkdir()
        library = root / "a prefix" / "share" / "alps" / "dca"
        library.mkdir(parents=True)
        (library / "cluster.xml").write_text("")
        shutil.copy(SCRIPT, self.bin)
        for name in ("dca", "ctaux", "opendf", "mpirun"):
            (self.bin / name).write_text(STAND_IN + ("# MPI_Init\n" if name in mpi else ""))
            (self.bin / name).chmod(0o755)
        self.write()

    def write(self, **changes):
        parameters = dict(PARAMETERS, **changes)
        (self.work / "params.ini").write_text("# comment\n\n" + "".join(
            "%s = %s  # comment\n" % item for item in parameters.items()))

    def command(self, arguments, environment):
        variables = dict(os.environ, CALLS=str(self.calls_file), WORK=str(self.work), **environment)
        variables["PATH"] = str(self.bin) + os.pathsep + os.defpath  # no installed ALPS
        return dict(args=[sys.executable, str(self.bin / "opendf_run"), "params.ini"] + list(arguments),
                    cwd=str(self.work), env=variables, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                    universal_newlines=True)

    def run(self, *arguments, **environment):
        return subprocess.run(**self.command(arguments, environment))

    def ok(self, *arguments, **environment):
        result = self.run(*arguments, **environment)
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout

    def fails(self, *arguments, **environment):
        """The error message, which must be one line."""
        before = self.calls()
        result = self.run(*arguments, **environment)
        assert result.returncode == 1, result.stdout + result.stderr
        assert result.stderr.count("\n") == 1 and result.stderr.startswith("opendf_run: "), result.stderr
        if not environment:
            assert self.calls() == before, "a program was started"
        return result.stderr

    def calls(self):
        return self.calls_file.read_text().splitlines() if self.calls_file.exists() else []

    def ini(self, path):
        lines = (self.work / path).read_text().splitlines()
        return {name: value.strip('"') for name, value in (line.split(" = ", 1) for line in lines if line[0] != "#")}

    def result(self):
        return (self.work / "df" / "df.h5").read_text()


@pytest.fixture
def alps(tmp_path):
    return Alps(tmp_path)


def test_all_stages_and_where_the_parameters_go(alps):
    alps.write(**{"ctaux.N_MEAS": "7", "df_sc_iter": "5", "dmft_time": "11", "vertex_time": "22", "SEED": "5"})
    output = alps.ok("--U=2.5")
    assert alps.calls() == [program + " dmft/iteration_%d.partial" % i for i in (1, 2, 3, 4)
                            for program in ("dca", "ctaux")] + [
        "dca vertex.partial", "ctaux vertex.partial", "opendf df.partial"]
    for name in ("dmft/iteration_1", "dmft/iteration_4", "vertex"):
        dca = alps.ini(name + "/dca.ini")
        assert (dca["U"], dca["ctaux.N_MEAS"], dca["dca.L"], dca["sc.MAX_IT"]) == ("2.5", "7", "32", "1")
        assert "df_sc_iter" not in dca and "ctaux.SWEEPS" not in dca
        assert dca["MAX_TIME"] == ("22" if name == "vertex" else "11")
        assert dca["SEED"] == ("6" if name == "vertex" else "5")
        assert dca.get("ctaux.FOURPOINT_CHANNELS") == ("PH" if name == "vertex" else None)
        assert dca.get("ctaux.NOMEGA4") == ("64" if name == "vertex" else None)
        assert dca.get("ctaux.FOURPOINT_BINNING") == ("false" if name == "vertex" else None)
    assert alps.ini("vertex/dca.ini")["dca.G0_OMEGA_INPUT"] == "../dmft/iteration_4/G0_next.h5"
    opendf = alps.ini("df/opendf.ini")
    assert opendf["df_sc_iter"] == "5" and opendf["kpts"] == "32" and "ctaux.N_MEAS" not in opendf
    assert "-0.50000" in output and "Settled" in output
    assert "a warning of opendf" in output and "Dual fermion iterations: converged" in output
    assert str(alps.work / "df" / "df.h5") in output


def test_stage_by_stage_is_the_same_and_nothing_is_repeated(tmp_path):
    (tmp_path / "1").mkdir(), (tmp_path / "2").mkdir()
    once, staged = Alps(tmp_path / "1"), Alps(tmp_path / "2")
    once.ok()
    assert "0 of 4 iterations" in staged.fails("--stage=vertex")
    staged.ok("--stage=dmft")
    assert "no vertex/" in staged.fails("--stage=df")
    staged.ok("--stage=vertex")
    staged.ok("--stage=df")
    assert staged.calls() == once.calls()
    assert staged.result() == once.result()
    assert staged.ok().count("finished already") == 3
    assert staged.calls() == once.calls()


@pytest.mark.parametrize("change, message", [
    ({"Beta": "3"}, "Did you mean BETA?"),
    ({"N_MEAS": "3"}, "Did you mean ctaux.N_MEAS?"),
    ({"df_sc_itr": "3"}, "Did you mean df_sc_iter?"),
    ({"xyz": "3"}, "unknown parameter xyz"),
    ({"ctaux.SWEEPS": "3"}, "use dmft_sweeps and vertex_factor"),
    ({"mu": "1"}, "use MU"),
    ({"dca.H": "1"}, "paramagnetic phase only"),
    ({"processes": "2", "launcher": "no_such_launcher -x"}, "no such program"),
    ({"input": "x.h5"}, "chooses the files itself"),
    ({"dmft_time": "3", "dmft_sweeps": "3"}, "not both"),
    ({"vertex_factor": "3", "vertex_time": "3"}, "either vertex_factor or vertex_time, not both"),
    ({"vertex_factor": "3", "vertex_sweeps": "3"}, "either vertex_factor or vertex_sweeps, not both"),
    ({"vertex_factor": "0"}, "must be positive"),
    ({"tp": "0.3"}, "only for lattice = square_nnn"),
    ({"lattice": "square_nnn"}, "needs tp"),
    ({"lattice": "triangular"}, "not possible with dca and ctaux"),
    ({"kpts": "31"}, "must be even"),
    ({"BETA": "three"}, "must be a number"),
    ({"df_sc_iter": "1.5"}, "must be an integer"),
    ({"sc.ADJUST_MU": "maybe"}, "must be true or false"),
    ({"nbosonic": "10"}, "NOMEGA4_BOSE + 1 = 9"),
    ({"NMATSUBARA": "71"}, "at least NOMEGA4 + NOMEGA4_BOSE = 72"),
    ({"U": "2\nU = 3"}, "given twice"),
])
def test_wrong_parameters(alps, change, message):
    alps.write(**change)
    assert message in alps.fails()
    assert [path.name for path in alps.work.iterdir()] == ["params.ini"]


def test_dry_run_writes_nothing(alps):
    alps.write(dmft_time="77")
    output = alps.ok("--dry-run", "--dmft_sweeps=88")  # which replaces the time in the file
    assert "ctaux.SWEEPS = 88\n" in output and "MAX_TIME = 77" not in output
    assert "dmft/iteration_1/dca.ini" in output and "vertex/dca.ini" in output and "df/opendf.ini" in output
    assert [path.name for path in alps.work.iterdir()] == ["params.ini"] and not alps.calls()


def test_length_of_the_four_point_run(alps):
    def vertex(*arguments):
        output = alps.ok("--dry-run", *arguments)
        return output[output.index("--- Four-point"):]

    assert "3600 s (12 x dmft_time)" in vertex() and "MAX_TIME = 3600\n" in vertex()
    assert "MAX_TIME = 15\n" in vertex("--dmft_time=10", "--vertex_factor=1.5")
    assert "ctaux.SWEEPS = 1200\n" in vertex("--dmft_sweeps=100")
    alps.write(dmft_sweeps="100", vertex_factor="3")
    assert "300 sweeps (3 x dmft_sweeps)" in vertex() and "ctaux.SWEEPS = 300\n" in vertex()
    assert "MAX_TIME = 50\n" in vertex("--vertex_time=50")  # replaces the factor in the file
    # DMFT stays valid with another factor, the four-point run does not; the same length is the same
    alps.ok("--stage=dmft")
    alps.ok("--stage=vertex", "--vertex_factor=5")
    assert "vertex/ was computed with vertex_sweeps = 500, now it is 300" in alps.fails()
    calls = len(alps.calls())
    alps.ok("--vertex_sweeps=500")
    assert alps.calls()[calls:] == ["opendf df.partial"]


def test_binning_of_the_four_point_run_can_be_switched_on(alps):
    alps.ok("--stage=dmft")
    alps.ok("--stage=vertex", "--ctaux.FOURPOINT_BINNING=true")  # the DMFT stage does not depend on it
    assert alps.ini("vertex/dca.ini")["ctaux.FOURPOINT_BINNING"] == "true"
    assert "vertex/ was computed with ctaux.FOURPOINT_BINNING = true, now it is false" in alps.fails()


def test_changed_parameters_never_mix(alps):
    alps.ok()
    for change, stage in [("--U=3", "dmft"), ("--tp=0.1 --lattice=square_nnn", "dmft"), ("--ctaux.N_MEAS=3", "dmft"),
                          ("--vertex_time=9", "vertex"), ("--dmft_iterations=5", "vertex"), ("--df_sc_iter=3", "df")]:
        assert stage + "/ was computed with" in alps.fails(*change.split())
    assert "was computed with U = 2, now it is 3" in alps.fails("--stage=df", "--U=3")
    alps.ok("--U=2.0", "--processes=2")  # the same physics
    # DMFT again with the same parameters: the old vertex belongs to another bath
    (alps.work / "dmft").rename(alps.work / "old")
    assert "vertex/ has results, but dmft/ before it is not complete" in alps.fails()
    alps.ok("--stage=dmft")
    (alps.work / "dmft/iteration_4/G0_next.h5").write_text("1.5")
    assert "vertex/ was not computed from the present dmft/iteration_4/G0_next.h5" in alps.fails()
    # a longer loop, after the old results are out of the way
    (alps.work / "vertex").rename(alps.work / "old_vertex")
    (alps.work / "df").rename(alps.work / "old_df")
    before = len(alps.calls())
    alps.ok("--dmft_iterations=5")
    assert alps.calls()[before:][:3] == ["dca dmft/iteration_5.partial", "ctaux dmft/iteration_5.partial", "dca vertex.partial"]


@pytest.mark.parametrize("where, stage", [("iteration_3", "dmft"), ("vertex", "vertex")])
@pytest.mark.parametrize("trouble", ["crash", "signal"])
def test_failed_stage_is_reported_and_done_again(tmp_path, where, stage, trouble):
    (tmp_path / "1").mkdir(), (tmp_path / "2").mkdir()
    alps, reference = Alps(tmp_path / "1"), Alps(tmp_path / "2")
    result = alps.run(TROUBLE=trouble, WHERE=where)
    log = {"dmft": "dmft/iteration_3.partial", "vertex": "vertex.partial"}[stage] + "/dca.log"
    assert result.returncode == 1 and log in result.stderr
    if trouble == "crash":
        assert "error on rank 0: something specific" in result.stdout
    else:
        assert "ctaux was interrupted" in result.stderr
    assert alps.calls()[-1].startswith("ctaux " + os.path.dirname(log))  # no later stage started
    done = len(alps.calls())
    alps.ok()
    reference.ok()
    assert alps.calls()[done:] == reference.calls()[done - 2:]  # from the failed call of dca on
    assert alps.result() == reference.result()
    assert (alps.work / log.replace(".partial", ".interrupted-1")).is_file()


def test_diverging_ladder_has_the_exit_code_of_opendf(alps):
    result = alps.run(TROUBLE="diverge", WHERE="df.partial")
    assert result.returncode == 2 and "/df/status in df.partial/df.h5" in result.stderr
    assert not (alps.work / "df").exists()


def test_stopping_opendf_run_stops_the_programs(alps):
    process = subprocess.Popen(**alps.command([], dict(TROUBLE="hang", WHERE="iteration_2")))
    pid_file = Path(str(alps.calls_file) + ".pid")
    deadline = time.time() + 30
    while not (pid_file.exists() and pid_file.read_text()) and time.time() < deadline:
        time.sleep(0.05)
    assert "still running in this directory" in alps.fails()
    process.send_signal(signal.SIGTERM)
    _, error = process.communicate(timeout=30)
    assert process.returncode == 1 and "Start the same command again" in error
    # The programs inherit the lock. Their process numbers say less: in a container without an
    # init process a stopped program keeps its number.
    with open(alps.work / ".opendf_run.lock") as lock:
        deadline = time.time() + 10  # the signal may take a moment
        while True:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                assert time.time() < deadline, "a program is still running"
                time.sleep(0.05)
    assert not (alps.work / "dmft/iteration_2").exists()
    alps.ok()


def test_missing_bath_is_not_replaced_by_the_noninteracting_one(alps):
    alps.ok("--stage=dmft")
    (alps.work / "dmft/iteration_4/G0_next.h5").unlink()
    alps.fails("--stage=vertex")
    assert not (alps.work / "vertex").exists()


def test_warning_if_dmft_has_not_settled(alps):
    output = alps.ok(TROUBLE="drift", WHERE="dmft")
    assert "HAS NOT SETTLED" in output and "converged" in output  # and goes on
    assert "HAS NOT SETTLED" in Alps(alps.work / "short").ok("--dmft_iterations=2")


@pytest.mark.parametrize("mpi", [("ctaux", "opendf"), ("ctaux",)])
def test_mpi(tmp_path, mpi):
    alps = Alps(tmp_path, mpi)
    alps.ok("--processes=3", "--dmft_sweeps=10")
    dca = alps.ini("dmft/iteration_1/dca.ini")
    assert dca["solver.SOLVER"].startswith("mpirun -n 3 ")
    assert dca["ctaux.SWEEPS"] == "4"  # of each process
    for name in ("dmft/iteration_1", "vertex"):
        assert "mpirun" not in (alps.work / name / "command.sh").read_text()  # never dca
    assert ("mpirun -n 3" in (alps.work / "df/command.sh").read_text()) == ("opendf" in mpi)


def test_mpi_that_does_not_work(tmp_path):
    (tmp_path / "1").mkdir()
    assert "built without MPI" in Alps(tmp_path / "1", mpi=()).fails("--processes=3")
    alps = Alps(tmp_path)
    # a launcher that starts separate copies, as that of another MPI library does
    wrong = alps.bin / "wrong"
    wrong.write_text("#!/bin/sh\nshift 2\nexec \"$@\"\n")
    wrong.chmod(0o755)
    assert "did not run on 3 MPI processes" in alps.fails("--processes=3", "--launcher=wrong", TROUBLE="")


def test_missing_program(alps):
    (alps.bin / "ctaux").unlink()
    assert "-DALPS_ENABLE_NFFT=ON" in alps.fails()
