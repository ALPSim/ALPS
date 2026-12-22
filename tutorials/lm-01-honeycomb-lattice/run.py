import pyalps

common = dict(MODEL='Heisenberg', J=-1, L=4, W=4, UPDATE='cluster',
              THERMALIZATION=5000, SWEEPS=50000)

runs = {
    # Steps 2-3: the custom lattice from my_honeycomb.xml
    'parm_honeycomb': [
        dict(common, LATTICE_LIBRARY='my_honeycomb.xml', LATTICE='honeycomb L x W', T=T)
        for T in (0.1, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0)],
    # Step 5: the built-in honeycomb lattice, for comparison
    'parm_honeycomb_builtin': [
        dict(common, LATTICE='honeycomb lattice', T=T) for T in (0.5, 1.0, 2.0)],
}
for prefix, parms in runs.items():
    pyalps.runApplication('spinmc', pyalps.writeInputFiles(prefix, parms), Tmin=5)
