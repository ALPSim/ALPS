import xml.etree.ElementTree as ET, glob


def energies(prefix, *names):
    # With periodic BC, sparsediag diagonalizes each total-momentum sector
    # separately and writes one <EIGENVALUES> block per sector.
    # Collect all energies of each task, keyed by the given parameters.
    results = {}
    for fname in sorted(glob.glob(prefix + '.task*.out.xml')):
        root = ET.parse(fname).getroot()
        params = {p.get('name'): p.text.strip() for p in root.findall('.//PARAMETER')}
        means = [float(m.text)
                 for m in root.findall('.//SCALAR_AVERAGE[@name="Energy"]/MEAN')]
        if means:
            results[tuple(float(params[n]) for n in names)] = sorted(means)
    return results


# Example 1: the spin gap E0(Sz=1) - E0(Sz=0)
spin1 = energies('parm_spin1', 'D', 'Sz_total')
print(f"{'D/J':>5}  {'E(Sz=0)':>12}  {'E(Sz=1)':>12}  {'gap Δ/J':>9}  phase")
print('─' * 60)
for D in sorted({D for D, Sz in spin1}):
    E0 = spin1[D, 0][0]
    E1 = spin1[D, 1][0]
    phase = 'Haldane' if D < 0.97 else 'large-D'
    print(f"{D:5.1f}  {E0:12.5f}  {E1:12.5f}  {E1 - E0:9.5f}  {phase}")
print()

# Example 2: the lowest two energies of the half-filled fermion chain
fermion = energies('parm_fermion', 'V')
print(f"{'V/t':>5}  {'E₀':>10}  {'E₁':>10}  {'E₁−E₀':>8}")
print('─' * 42)
for (V,), Es in sorted(fermion.items()):
    print(f"{V:5.1f}  {Es[0]:10.5f}  {Es[1]:10.5f}  {Es[1] - Es[0]:8.5f}")
print()

# Example 3: the lowest two energies of the unit-filled boson chain
boson = energies('parm_boson', 'U')
print(f"{'U/t':>5}  {'E₀(N=6)':>12}  {'E₁(N=6)':>12}  {'E₁−E₀':>8}")
print('─' * 48)
for (U,), Es in sorted(boson.items()):
    print(f"{U:5.1f}  {Es[0]:12.5f}  {Es[1]:12.5f}  {Es[1] - Es[0]:8.5f}")
