"""Check built-in solver selection notices, and the parameters dmft refuses,
before reading numerical input."""
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("generate_citations", root / ".github/scripts/generate_citations.py")
generator = importlib.util.module_from_spec(spec)
spec.loader.exec_module(generator)
_, policy, references, framework = generator.load_catalog(root)
# A missing initial Green function ends each path deterministically after solver
# selection. This keeps the regression independent of Monte Carlo convergence.
for solver, component, omega, own in (("Hirsch-Fye", "hirschfye", 1, "TOLERANCE=0.0001"),
                                       ("Interaction Expansion", "interaction", 1, "ALPHA=-0.01")):
    for disabled in (False, True):
        env = os.environ.copy()
        env.pop("ALPS_NO_CITATIONS", None)
        if disabled:
            env["ALPS_NO_CITATIONS"] = "1"
        with tempfile.TemporaryDirectory(prefix="alps-dmft-citations-") as cwd:
            Path(cwd, "parameters").write_text(f'''SOLVER="{solver}"
OMEGA_LOOP={omega}
N=8
NMATSUBARA=8
BETA=1
U=1
MU=0
H=0
FLAVORS=2
SITES=1
CONVERGED=0.01
SYMMETRIZATION=true
t=0.5
SWEEPS=1
THERMALIZATION=0
{own}
G0TAU_INPUT="missing-green-function"
G0OMEGA_INPUT="missing-green-function"
''')
            result = subprocess.run([sys.argv[1], "parameters"], cwd=cwd, env=env,
                                    text=True, capture_output=True, timeout=45)
        assert result.returncode != 0, result.stdout
        assert "could not open inital G0 file" in result.stderr, result.stdout + result.stderr
        for key in ("dmft", component):
            expected = generator.notice(policy, references, framework, key)
            assert result.stdout.count(expected) == (0 if disabled else 1), result.stdout
        assert result.stdout.count("Recommended citations for ") == (0 if disabled else 2), result.stdout

# Both built-in solvers read G0 in Matsubara frequencies only; the
# imaginary-time loop rejects them before any notice or computation.
for solver in ("Hirsch-Fye", "Interaction Expansion", "hirschfye", "interaction"):
    with tempfile.TemporaryDirectory(prefix="alps-dmft-itime-") as cwd:
        Path(cwd, "parameters").write_text(
            f'SOLVER="{solver}"\nOMEGA_LOOP=0\nN=8\nNMATSUBARA=8\nBETA=1\nMU=0\n'
            'CONVERGED=0.01\nSYMMETRIZATION=true\nt=0.5\n')
        result = subprocess.run([sys.argv[1], "parameters"], cwd=cwd, text=True,
                                capture_output=True, timeout=45)
    assert result.returncode != 0, result.stdout
    assert "needs the Matsubara loop; set OMEGA_LOOP = 1" in result.stderr, result.stdout + result.stderr

# dmft refuses ATOMIC in both loops, for any solver, before any computation (#347).
# The missing G0 file stops a run that accepted ATOMIC before any QMC. The ATOMIC
# message must be all dmft reports: a warning followed by a later error is not a
# refusal.
for solver, omega in (("Interaction Expansion", 1), ("hybridization", 0)):
    for value in (0, 1):
        with tempfile.TemporaryDirectory(prefix="alps-dmft-atomic-") as cwd:
            Path(cwd, "parameters").write_text(
                f'SOLVER="{solver}"\nOMEGA_LOOP={omega}\nN=8\nBETA=1\nATOMIC={value}\n'
                'G0OMEGA_INPUT="missing-green-function"\nG0TAU_INPUT="missing-green-function"\n')
            result = subprocess.run([sys.argv[1], "parameters"], cwd=cwd, text=True,
                                    capture_output=True, timeout=45)
        assert result.returncode != 0, result.stdout
        error = result.stderr.strip()
        assert error.startswith("dmft no longer supports ATOMIC") and "\n" not in error, \
            result.stdout + result.stderr
