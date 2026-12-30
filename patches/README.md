# Patches for cobra 0.5.4

cobra 0.5.4 is required (later versions change the solver interface the tINIT, LAD and
MOMA code is written against), but two of its files need fixing before it runs here.

    pip install cobra==0.5.4
    patch -p1 -d "$(python -c 'import cobra, os; print(os.path.dirname(os.path.dirname(cobra.__file__)))')" < patches/cobra-0.5.4.patch

`solvers/gurobi_solver.py`
: `lp.addConstr(expr, sense, rhs, name)` was removed in Gurobi 10. The constraint is
  built with a comparison operator instead.

`manipulation/delete.py`
: `prune_unused_metabolites` calls `remove_from_model()` without the model argument,
  which this version of `Metabolite.remove_from_model` requires.
