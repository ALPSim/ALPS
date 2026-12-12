import matplotlib.pyplot as plt
import pyalps
import pyalps.plot

# Steps 4 and 5: susceptibility and energy per site on the custom and the built-in lattice
for prefix in ('parm_honeycomb', 'parm_honeycomb_builtin'):
    data = pyalps.loadMeasurements(pyalps.getResultFiles(prefix=prefix),
                                   ['Susceptibility', 'Energy Density'])
    chi = pyalps.collectXY(data, x='T', y='Susceptibility')
    energy = pyalps.collectXY(data, x='T', y='Energy Density')
    print(prefix)
    print('%5s | %20s | %20s' % ('T', 'chi', 'E/site'))
    for T, c, e in zip(chi[0].x, chi[0].y, energy[0].y):
        print('%5.1f | %9.6f +- %8.6f | %9.6f +- %8.6f' % (T, c.mean, c.error, e.mean, e.error))
    print()

plt.figure()
pyalps.plot.plot(chi)
plt.xlabel('Temperature $T/|J|$')
plt.ylabel('Susceptibility $\\chi$')
plt.title('Classical Heisenberg on honeycomb (L=4)')
plt.show()
