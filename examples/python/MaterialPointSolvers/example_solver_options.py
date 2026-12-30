import marmot

print("Running example for the solver options of both material point solvers")

# The characteristic element length, which the solvers assign to their material for softening laws regularized with
# the element length: 1 by default, and settable like the tolerances.
for solverClass in (marmot.solvers.HypoElasticSolver, marmot.solvers.FiniteStrainSolver):
    options = solverClass.SolverOptions()
    assert options.characteristicElementLength == 1.0, f"{solverClass.__name__}: the default length must be 1"
    options.characteristicElementLength = 2.5
    assert options.characteristicElementLength == 2.5, f"{solverClass.__name__}: the length is not stored"
    assert "characteristicElementLength=2.5" in repr(options), f"{solverClass.__name__}: repr omits the length"
    print(repr(options))
