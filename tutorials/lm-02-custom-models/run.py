import pyalps

common = dict(MODEL_LIBRARY='my_models.xml')
spin1 = dict(common, LATTICE='chain lattice', MODEL='anisotropic spin chain', L=8, J=1,
             NUMBER_EIGENVALUES=1, CONSERVED_QUANTUMNUMBERS='Sz')
fermion = dict(common, LATTICE='open chain lattice', MODEL='spinless fermion chain', L=10,
               t=1, mu=0, NUMBER_EIGENVALUES=4, CONSERVED_QUANTUMNUMBERS='N')
boson = dict(common, LATTICE='open chain lattice', MODEL='Bose-Hubbard chain', Nmax=3, L=6,
             t=1, NUMBER_EIGENVALUES=2, CONSERVED_QUANTUMNUMBERS='N')

runs = {
    # Example 1: spin-1 chain with single-ion anisotropy
    'parm_spin1': [dict(spin1, D=D, Sz_total=Sz) for D in (0.0, 1.0, 2.0) for Sz in (0, 1)],
    # Example 2: spinless fermion chain at half filling
    'parm_fermion': [dict(fermion, V=V, N_total=5) for V in (0.0, 1.0, 2.0, 3.0)],
    # Example 3: soft-core Bose-Hubbard chain at unit filling
    'parm_boson': [dict(boson, U=U, mu=0, N_total=6) for U in (0.0, 2.0, 5.0, 10.0)],
}
# writexml=True: results.py reads the energies from the .task*.out.xml files
for prefix, parms in runs.items():
    pyalps.runApplication('sparsediag', pyalps.writeInputFiles(prefix, parms), writexml=True)
