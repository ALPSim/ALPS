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
           "sc.ADJUST_MU (bool): |dca.L (int): |dca.LATTICE_LIBRARY (std::string): ",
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
    done = int(p["ctaux.THERMALIZATION"]) + int(p.get("ctaux.SWEEPS", 500))
    print("rank 0 stopped after", done, "sweeps" + (" (signal received)" if trouble == "signal" else
                                                    "" if "ctaux.SWEEPS" in p else " (MAX_TIME reached)"))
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
    scale = 1.06 ** int(os.getcwd().split("_")[-1].split(".")[0]) if trouble == "sigma" else 1
    write("selfenergy_0", "# mesh\\n\\n" + "1 0 %%r 0 %%r\\n" %% (-0.25 * scale, -0.75 * scale) * 12)
    print("dca stopped after sc.MAX_IT=1 iterations")
else:
    if ranks != "1":
        print("Running on", ranks, "MPI processes")
    print("Warning: a warning of opendf\\n=======\\nsummary\\n=======\\nDual fermion iterations: converged")
    write(p["output"], hashlib.sha256((read(p["input"]) + read(p["ctaux_greens"]) + str(p)).encode()).hexdigest())
    if trouble == "diverge":
        sys.exit(2)
''' % sys.executable

PARAMETERS = {"lattice": "square", "U": "2", "BETA": "3", "MAX_IT": "4"}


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
    alps.write(**{"lattice": "square_nnn", "U": "3", "BETA": "20", "MU": "-0.5", "t": "0.5", "tprime": "0.1", "kpts": "50",
                  "SEED": "5", "NOMEGA4": "90", "NOMEGA4_BOSE": "70", "ctaux.N_MEAS": "7", "df_sc_iter": "5",
                  "MAX_TIME": "11", "vertex_time": "22"})
    path = alps.work / "params.ini"
    path.write_text(path.read_text(), encoding="utf-8-sig")  # as editors on Windows do
    output = alps.ok("--U=2.5")
    assert alps.calls() == [program + " dmft/iteration_%d.partial" % i for i in (1, 2, 3, 4)
                            for program in ("dca", "ctaux")] + [
        "dca vertex.partial", "ctaux vertex.partial", "opendf df.partial"]
    dca = {"BETA": "20", "MU": "-0.5", "U": "2.5", "t": "0.5", "tprime": "0.1", "dca.L": "50",
           "dca.LATTICE": "Betts2D-1A", "dca.SITES": "1", "sc.MAX_IT": "1",
           "dca.LATTICE_LIBRARY": str(alps.bin.parent / "share/alps/dca/cluster.xml"),
           "dca.G0_OMEGA_OUTPUT": "G0_next.h5", "solver.SOLVER": "'%s'" % (alps.bin / "ctaux"),
           "solver.INFILE_H5GF": "solver_in.h5", "solver.OUTFILE_H5GF": "solver_out.h5",
           "N": "1000", "NMATSUBARA": "160", "ctaux.N_MEAS": "7", "ctaux.THERMALIZATION": "1000"}
    for number, bath in enumerate(["G0_start.h5"] + ["../iteration_%d/G0_next.h5" % i for i in (1, 2, 3)], 1):
        assert alps.ini("dmft/iteration_%d/dca.ini" % number) == dict(
            dca, MAX_TIME="11", SEED="5", **{"dca.G0_OMEGA_INPUT": bath})
    assert alps.ini("vertex/dca.ini") == dict(dca, MAX_TIME="22", SEED="6", **{
        "dca.G0_OMEGA_INPUT": "../dmft/iteration_4/G0_next.h5", "ctaux.NOMEGA4": "90", "ctaux.NOMEGA4_BOSE": "70",
        "ctaux.FOURPOINT_MEAS_TYPE": "MEAS_SPIN_CHANNEL_VERTEX", "ctaux.FOURPOINT_CHANNELS": "PH",
        "ctaux.FOURPOINT_BINNING": "false"})
    assert alps.ini("df/opendf.ini") == {
        "lattice": "square_nnn", "kpts": "50", "input": "../vertex/sim.h5", "ctaux_greens": "../vertex/Greens_0.h5",
        "output": "df.h5", "df_sc_mix": "0.5", "update_df_mixing": "true", "df_sc_iter": "5"}
    assert "-0.50000" in output
    assert "a warning of opendf" in output and "Dual fermion iterations: converged" in output
    assert str(alps.work / "df" / "df.h5") in output


def test_chain_has_its_own_cluster(alps):
    (alps.bin.parent / "share/alps/dca/cluster1d.xml").write_text("")
    output = alps.ok("--dry-run", "--lattice=cubic1d")
    assert "dca.LATTICE = Chain1D_1\n" in output and "share/alps/dca/cluster1d.xml\n" in output


def test_hint_if_the_k_mesh_is_too_coarse_for_the_temperature(alps):
    assert "Note" not in alps.ok("--dry-run", "--BETA=6")
    assert "kpts = 64 avoids this" in alps.ok("--dry-run", "--BETA=10")
    assert "Note" not in alps.ok("--dry-run", "--BETA=10", "--kpts=64")
    assert "kpts = 128 avoids this" in alps.ok("--dry-run", "--BETA=10", "--t=2")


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
    ({"ctaux.SWEEPS": "3", "SWEEPS": "3"}, "SWEEPS and ctaux.SWEEPS are the same parameter"),
    ({"mu": "1"}, "use MU"),
    ({"dca.H": "1"}, "opendf has no use for it"),
    ({"processes": "2", "launcher": "no_such_launcher -x"}, "no such program"),
    ({"input": "x.h5"}, "sets this itself"),
    ({"tp": "0.3"}, "use tprime"),
    ({"dmft_time": "3"}, "unknown parameter dmft_time"),
    ({"vertex_factor": "3", "vertex_time": "3"}, "give either vertex_factor, or"),
    ({"vertex_factor": "3", "vertex_sweeps": "3"}, "give either vertex_factor, or"),
    ({"vertex_factor": "0"}, "must be positive"),
    ({"tprime": "0.3"}, "only for lattice = square_nnn"),
    ({"lattice": "square_nnn"}, "needs tprime"),
    ({"lattice": "triangular"}, "not possible with dca and ctaux"),
    ({"kpts": "31"}, "must be even"),
    ({"kpts": "4"}, "at least 6"),
    ({"BETA": "three"}, "must be a number"),
    ({"df_sc_iter": "1.5"}, "must be an integer"),
    ({"df_sc_mx": "0.5"}, "Did you mean df_sc_mix?"),
    ({"df_sc_mix": "0,5"}, "df_sc_mix = 0,5 is not valid: it must be a number"),
    ({"df_sc_mix": "0"}, "must be larger than 0 and at most 1"),
    ({"df_sc_mix": "1.1"}, "must be larger than 0 and at most 1"),
    ({"update_df_mixing": "fals"}, "must be true or false"),
    ({"sc.ADJUST_MU": "maybe"}, "must be true or false"),
    ({"nbosonic": "10"}, "NOMEGA4_BOSE + 1 = 9"),
    ({"nbosonic": "0"}, "must be from 1"),
    ({"NMATSUBARA": "71"}, "at least NOMEGA4 + NOMEGA4_BOSE = 72"),
    ({"U": "2\nU = 3"}, "given twice"),
])
def test_wrong_parameters(alps, change, message):
    alps.write(**change)
    assert message in alps.fails()
    assert [path.name for path in alps.work.iterdir()] == ["params.ini"]


def test_dry_run_writes_nothing(alps):
    output = alps.ok("--dry-run")
    assert "dmft/iteration_1/dca.ini" in output and "vertex/dca.ini" in output and "df/opendf.ini" in output
    assert [path.name for path in alps.work.iterdir()] == ["params.ini"] and not alps.calls()


def test_names_of_dca_and_ctaux(alps):
    short = alps.ok("--dry-run", "--MAX_IT=3", "--SWEEPS=70", "--NOMEGA4=5", "--NOMEGA4_BOSE=2", "--kpts=48")
    assert "ctaux.NOMEGA4_BOSE = 2\n" in short and "dca.L = 48\n" in short
    long = ["--dry-run", "--ctaux.SWEEPS=70", "--ctaux.NOMEGA4=5", "--ctaux.NOMEGA4_BOSE=2", "--dca.L=48"]
    assert alps.ok(*(long + ["--sc.MAX_IT=3"])) == short  # replaces the MAX_IT of the file
    alps.write(**{"SWEEPS": "60", "NOMEGA4": "9"})
    assert alps.ok(*(long + ["--sc.MAX_IT=3"])) == short


def test_length_of_the_runs(alps):
    def lengths(*arguments):
        """(MAX_TIME, ctaux.SWEEPS) of the DMFT iterations and of the four-point run."""
        output = alps.ok("--dry-run", *arguments)
        found = []
        for part in output.split("/dca.ini\n")[1:]:
            lines = dict(line.split(" = ", 1) for line in part.split("\n\n")[0].splitlines())
            found.append((int(lines["MAX_TIME"]), int(lines.get("ctaux.SWEEPS", 0))))
        return found

    forever = 10**9
    assert lengths() == [(300, 0), (3600, 0)]
    assert lengths("--MAX_TIME=10", "--vertex_factor=1.5") == [(10, 0), (15, 0)]
    assert lengths("--SWEEPS=100") == [(forever, 100), (forever, 1200)]
    assert lengths("--SWEEPS=100", "--MAX_TIME=7") == [(7, 100), (84, 1200)]  # whichever comes first
    assert lengths("--SWEEPS=100", "--vertex_time=50") == [(forever, 100), (50, 0)]
    alps.write(SWEEPS="100", vertex_factor="3")
    assert "300 sweeps (3 x SWEEPS)" in alps.ok("--dry-run")
    assert lengths("--vertex_time=50", "--vertex_sweeps=60") == [(forever, 100), (50, 60)]  # instead of the factor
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


def test_mixing_of_the_dual_fermion_iterations(alps):
    def mixing():
        ini = alps.ini("df/opendf.ini")
        return ini["df_sc_mix"], ini["update_df_mixing"]

    def again(*arguments):  # the df stage alone: dmft/ and vertex/ stay as they are
        shutil.rmtree(str(alps.work / "df"))
        before = len(alps.calls())
        alps.ok(*arguments)
        assert alps.calls()[before:] == ["opendf df.partial"]
        return mixing()

    alps.ok()
    assert mixing() == ("0.5", "true")  # without a word about it
    assert "df/ was computed with df_sc_mix = 0.5, now it is 0.2" in alps.fails("--df_sc_mix=0.2")
    assert again("--stage=df", "--df_sc_mix=0.2", "--update_df_mixing=0") == ("0.2", "false")
    alps.write(df_sc_mix="0.3", update_df_mixing="no")
    assert again("--stage=df") == ("0.3", "false")
    alps.ok("--update_df_mixing=off")  # the same in another spelling
    assert again("--df_sc_mix=1", "--update_df_mixing=true") == ("1", "true")  # the command line has priority
    # and for the whole chain, from the file
    for stage in ("dmft", "vertex", "df"):
        shutil.rmtree(str(alps.work / stage))
    alps.ok()
    assert mixing() == ("0.3", "false")


def test_changed_parameters_never_mix(alps):
    alps.ok()
    for change, stage in [("--U=3", "dmft"), ("--tprime=0.1 --lattice=square_nnn", "dmft"), ("--ctaux.N_MEAS=3", "dmft"),
                          ("--vertex_time=9", "vertex"), ("--MAX_IT=5", "vertex"), ("--df_sc_iter=3", "df")]:
        assert stage + "/ was computed with" in alps.fails(*change.split())
    assert "was computed with U = 2, now it is 3" in alps.fails("--stage=df", "--U=3")
    assert "NMATSUBARA = 128, now it is 158 (from BETA, U, t and NOMEGA4" in alps.fails("--NOMEGA4=150")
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
    alps.ok("--MAX_IT=5")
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
    process = subprocess.Popen(**alps.command([], dict(TROUBLE="hang", WHERE="iteration_2")),
                               preexec_fn=lambda: signal.signal(signal.SIGHUP, signal.SIG_IGN))  # like nohup
    pid_file = Path(str(alps.calls_file) + ".pid")
    deadline = time.time() + 30
    while not (pid_file.exists() and pid_file.read_text()) and time.time() < deadline:
        time.sleep(0.05)
    assert "still running in this directory" in alps.fails()
    process.send_signal(signal.SIGHUP)  # the end of the login
    with pytest.raises(subprocess.TimeoutExpired):
        process.wait(timeout=0.5)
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


def test_directories_in_the_way_are_found_before_anything_runs(alps):
    (alps.work / "vertex").write_text("a file of the user")
    assert "there is a file vertex" in alps.fails()
    (alps.work / "vertex").unlink()
    alps.ok("--stage=dmft")
    (alps.work / "dmft/iteration_2").rename(alps.work / "old")  # 3 and 4 would not belong to a new 2
    assert "dmft/iteration_4, but no dmft/iteration_2" in alps.fails()


def test_incomplete_file_of_dca(alps):
    alps.ok("--stage=dmft")
    (alps.work / "dmft/iteration_4/G0_omega_0").write_text("")
    assert "iteration_4/G0_omega_0 is empty or incomplete" in alps.fails()


def test_missing_bath_is_not_replaced_by_the_noninteracting_one(alps):
    alps.ok("--stage=dmft")
    (alps.work / "dmft/iteration_4/G0_next.h5").unlink()
    alps.fails("--stage=vertex")
    assert not (alps.work / "vertex").exists()


def test_warning_if_dmft_has_not_settled(alps):
    output = alps.ok(TROUBLE="drift", WHERE="dmft")
    assert "HAS NOT SETTLED" in output and "converged" in output  # and goes on
    for name, parameters, settled in [  # the bath changes by 0.99, 0.0099 and 0.0001
            ("2", ["--MAX_IT=2"], False), ("3", ["--MAX_IT=3"], False), ("4", [], True),
            ("small t", ["--t=0.1"], False)]:
        output = Alps(alps.work / name).ok("--stage=dmft", *parameters)
        assert ("Settled" in output, "HAS NOT SETTLED" in output) == (settled, not settled), name
    # the same bath, but Sigma changes by 6 % each time
    assert "HAS NOT SETTLED" in Alps(alps.work / "sigma").ok("--stage=dmft", TROUBLE="sigma")
    # unless this is less than 0.005 t
    assert "Settled" in Alps(alps.work / "large t").ok("--stage=dmft", "--t=10", TROUBLE="sigma")


@pytest.mark.parametrize("mpi", [("ctaux", "opendf"), ("ctaux",)])
def test_mpi(tmp_path, mpi):
    alps = Alps(tmp_path, mpi)
    output = alps.ok("--processes=3", "--SWEEPS=10")
    dca = alps.ini("dmft/iteration_1/dca.ini")
    assert dca["solver.SOLVER"].startswith("mpirun -n 3 ")
    assert dca["ctaux.SWEEPS"] == "10"  # of each process, as for ctaux itself
    table = [line.split()[-1] for line in output.splitlines() if "-0.50000" in line]
    assert table == ["30"] * 4 and ", 360 sweeps\n" in output  # of all processes, without the thermalization
    for name in ("dmft/iteration_1", "vertex"):
        assert "mpirun" not in (alps.work / name / "command.sh").read_text()  # never dca
    assert ("mpirun -n 3" in (alps.work / "df/command.sh").read_text()) == ("opendf" in mpi)


def test_sweeps_in_a_fixed_time(alps):
    output = alps.ok()
    assert [line.split()[-1] for line in output.splitlines() if "-0.50000" in line] == ["500"] * 4
    # only rank 0 reports its sweeps
    assert "s, ~1500 sweeps\n" in Alps(alps.work / "mpi").ok("--processes=3")


def test_mpi_that_does_not_work(tmp_path):
    (tmp_path / "1").mkdir()
    assert "built without MPI" in Alps(tmp_path / "1", mpi=()).fails("--processes=3")
    alps = Alps(tmp_path)
    # a launcher that starts separate copies, as that of another MPI library does
    wrong = alps.bin / "wrong"
    wrong.write_text("#!/bin/sh\nshift 2\nexec \"$@\"\n")
    wrong.chmod(0o755)
    assert "ctaux did not run on 3 MPI processes" in alps.fails("--processes=3", "--launcher=wrong", TROUBLE="")


def test_missing_program(alps):
    (alps.bin / "ctaux").unlink()
    assert "-DALPS_ENABLE_NFFT=ON" in alps.fails()
