import pyalps

square = dict(MODEL='spin', local_S=0.5, J=1, L=4,
              CONSERVED_QUANTUMNUMBERS='Sz', Sz_total=0, NUMBER_EIGENVALUES=2)
cubic = dict(MODEL='spin', local_S=0.5, J=1, L=2, W=2, H=3,
             CONSERVED_QUANTUMNUMBERS='Sz', Sz_total=0, NUMBER_EIGENVALUES=1)
ssh = dict(LATTICE_LIBRARY='ssh_chain.xml', LATTICE='ssh chain', MODEL='spinless fermions', L=10,
           CONSERVED_QUANTUMNUMBERS='N')

runs = {
    'parm_square': ('sparsediag', [
        dict(square, LATTICE_LIBRARY='simple_lattices.xml', LATTICE='my square lattice'),
        dict(square, LATTICE='square lattice')]),
    'parm_cubic': ('sparsediag', [
        dict(cubic, LATTICE_LIBRARY='simple_lattices.xml', LATTICE='my cubic lattice'),
        dict(cubic, LATTICE='simple cubic lattice')]),
    'parm_ssh_spectrum': ('fulldiag', [
        dict(ssh, N_total=1, t0=v, t1=w) for v, w in ((1.0, 0.5), (0.5, 1.0))]),
    'parm_ssh_edge': ('sparsediag', [
        dict(ssh, N_total=n, t0=v, t1=w, NUMBER_EIGENVALUES=1, **{'MEASURE_LOCAL[Density]': 'n'})
        for v, w in ((1.0, 0.5), (0.5, 1.0)) for n in (10, 11)]),
}
for prefix, (program, parms) in runs.items():
    pyalps.runApplication(program, pyalps.writeInputFiles(prefix, parms))
