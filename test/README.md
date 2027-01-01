# test

A tester for `BranchAndXSolver` that needs nothing but the core SMS++ library.

It builds in memory an `AbstractBlock` with a few `ColVariable`, a
`BoxConstraint` on each of them and a separable quadratic `DQuadFunction` as
`Objective`, to be minimized (convex) or maximized (concave) over the integer
points of the box. The integer optimum is known in closed form (in each
coordinate, the integer of the box nearest to the unconstrained optimum), and
the closed form is checked against the enumeration of all the integer points.

## Running the tests

With testing enabled in the CMake build, run these commands from the module
or SMS++ umbrella root, using the path to its build directory:

```sh
cmake --build build --target BranchAndXSolver_unit_test
ctest --test-dir build -R '^BranchAndXSolver_unit_test$' --output-on-failure
```

CTest runs the executable with this source directory as its working
directory, so the `InnerBSCfg*.txt` files are found. When running the executable
directly, use this directory as the working directory as well.

The exit code is 0 when every check passes, printing `All tests passed!!`, and
1 otherwise. The `makefile` also builds the executable with the
`BranchAndXSolver` module and the core SMS++ library.

## Test solvers

The core has no `RelaxationSolver`, so the tester defines the inner `Solver`
that `BranchAndXSolver` drives, all based on `BoxSolver`: `BoxRelaxation`
solves the continuous relaxation (the `ColVariable` are continuous in the
`Block`, their integrality is the knowledge of this `Solver`) and branches on
its most fractional coordinate by tightening the `BoxConstraint`, while
`BoxRounding` is a heuristic `ChangeSolver` rounding the solution of the
relaxation inside the box. `BoxEstimate` is the `BoxRelaxation` that is also a
`BranchEstimator` (`BranchingRule.h` of the core), estimating the best value
under each child of a branching as the value of the rounding in the box of
the child, and `BoxWrongEstimate` swaps those estimates and at times gives
none. `BoxUnresolved` models an advanced partial inner computation at every
third `compute()` and reports `kOK` with its usable bound and branching
information. They are given to `BranchAndXSolver` by the `BlockSolverConfig`
in `InnerBSCfg.txt` (the relaxation alone), `InnerBSCfg-rounding.txt` (the
relaxation and the heuristic), `InnerBSCfg-estimate.txt` and
`InnerBSCfg-wrong-estimate.txt` (the relaxations with the estimates) and
`InnerBSCfg-unresolved.txt` (the advanced partial-result wrapper), which the
tester reads from this directory. The `State` of `BoxRelaxation` is the box of
the node, so that the tester sees whether a `State` is given back at the node
it was taken at.

Additional test solvers provide controlled return codes, missing bounds or
solutions, inconsistent certificates, failures at the root or a child, and
an exception thrown by `compute()` at a given call.
They let the regressions check the behavior of `BranchAndXSolver` independently
of a particular external optimization library.

## Coverage

The cases are:

- every exploration strategy (`intSolveMethod`) under both bounding protocols
  (`intBoundingProtocol`), minimizing, and every strategy maximizing, each run
  having to find the optimum, with both bounds equal to it and the optimal
  integer solution written back in the `Block`;
- the best-estimate search (`BestEstimate`) with the estimates of the
  relaxation, right or misleading, under both bounding protocols and in both
  senses: the estimates have to be asked for, the optimum has to be the
  same, and the order of the branchings has to depend on the estimates;
- advanced partial inner computations, with every strategy under both
  bounding protocols, in both senses and with a retained tree: usable
  results must let the exploration reach the optimum, and an unchanged
  repeat solve must reuse the completed result;
- the same strategies and protocols, in both senses, with the tree explored
  by the branch-and-bound of the schemes (`intTreeExplorer`), and a node
  budget stopping it;
- the scheme `sequential` with one worker against the own
  best-first search, in both senses, under both bounding protocols, with and
  without the heuristic: both have to evaluate the same number of nodes;
  and the selection by locality (`intBnXLocality`) by the
  schemes `sequential`, `shared` and `affinity`, the queues under a lock
  included (`intBnXLocalityLockedScan`), with the ties of the open nodes
  by the depth or by the push alone, which has to give the optimum;
- the dives of `BestFSDive` cut by `dblPlungeQuot` (0, 0.25, 1 and the
  default, down to a leaf), by the own exploration and by the scheme
  `sequential`, in both senses and under both bounding protocols, which
  have to give the optimum;
- the rounding heuristic, whose incumbent is the solution written back;
- an empty box and a box with no integer point (whose relaxation is not
  empty), both infeasible, with both bounds at the infinity of the sense;
- a root whose relaxation is already integer, solved within a budget of one
  node;
- a `BlockSolverConfig` of a heuristic alone, with no `RelaxationSolver` to
  branch, which `compute()` refuses with `std::logic_error`;
- a relaxation whose bound is a little worse than its value at every node,
  under both bounding protocols: the bound of the leaves, below the
  incumbent within the tolerances, has to be the bound of the solve;
- the `State` of the `RelaxationSolver` saved at the nodes and given back
  before their children (`intNodeState`), with every strategy under both
  bounding protocols and with the parallel depth-first exploration: the
  nodes and the optimum are those without it, and each `State` is given back
  at the box it was taken at;
- a node budget (`intMaxNodes`) and a time budget (`dblMaxTime`) stopping the
  enumeration, with the status telling which one and no bound claimed on the
  side of the nodes not explored;
- a solve stopped by a budget and resumed by the next `compute()` from its
  frontier, serial to serial, serial to parallel with 4 workers, parallel
  with 4 workers to 2 workers and to serial, with the `State` of the nodes
  and with a relaxation whose evaluations the time budget interrupts: the
  resumed solve finds the optimum, the nodes of the two add up to about
  those of a solve from scratch (exactly, serial to serial), and a change in
  between discards the frontier;
- the frontier of a stopped solve written to a file (`strCheckpointFile`)
  and read back by a new `BranchAndXSolver` on another `Block` with the same
  data (`strRestartFile`), with another exploration or another number of
  workers, in both senses: the optimum is found, a file of the other sense is
  refused, and a `Change` that cannot be serialized (a `GroupChange`) makes
  `compute()` throw `std::logic_error`, the frontier staying in memory;
- the pool of solutions (`intMaxSol`, `test_solution_pool`) of the serial,
  parallel depth-first and scheme explorations, in both senses, also after a
  `compute()` with nothing changed and through the file of the frontier;
  the same explorations with a `BlockConfig` whose `Solution` keeps no
  `ColVariable` (`BlockCfg-rows.txt`, `test_solution_configuration`), whose
  pool has to hold such solutions; and, with the tree kept by the own
  serial exploration and by the scheme (`BXCfg-pool-reopt*.txt`), a bound
  moved so as to cut the incumbent off but not the best solution of the
  pool, which has to be the incumbent of the re-solve
  (`test_pool_promotion`); the incumbent and the pool carried by every
  exploration, the parallel depth-first one and the stealing scheme on 4
  workers, which keep no tree, included (`BXCfg-pool-reopt-dfs4.txt`,
  `BXCfg-pool-reopt-scheme4.txt`): after a bound moved off the incumbent,
  a constant added to the `Objective` and a bound that cuts the incumbent
  off but not the best solution of the pool, the re-solve finds the
  optimum and starts from a solution of the last one
  (`test_carried_solutions`);
- the parameters: names, defaults, a `ComputeConfig` setting them by name, the
  factory reset, invalid values, a `BlockSolverConfig` replaced on an attached
  `Solver`;
- the `Solver` detached from a `Block`, attached to another one and back;
- a change of the `Objective` between two `compute()`, solving from scratch
  and reoptimizing the retained tree (`intReoptimize`), and a `compute()` with
  nothing changed;
- a change of the `Objective` while the `Modification` of the `Solver` are
  inhibited (`inhibit_Modification()`), which reaches no inner `Solver`;
- a change of variable integrality, retaining the tree when valid and
  rebuilding it when necessary, with the result compared against a solve
  from scratch;
- sequences of `Modification` of the bounds (tightened, relaxed, or either
  way) and of the `Objective` (no better, or either way), alone and mixed,
  re-solved out of the tree kept by the own serial exploration and by the
  branch-and-bound of the schemes (`intBnXIncremental`, `test_incremental`),
  each value compared with that of a solve from scratch, and the nodes of
  either printed; with `intBnXIncremental` at 0, the scheme keeps no tree.
- a relaxation whose branching issues `Modification` of the data of the
  `Variable` of the `Block` (`BoxFixing`, `test_own_branching_Modification`):
  they are not changes of the problem, so the own serial exploration and
  the sequential scheme evaluate at each re-solve the nodes of the same
  `BranchAndXSolver` with a branching that issues none, a `compute()` with
  nothing changed evaluates none, also by the stealing scheme on 4 workers,
  and a `Variable` fixed and freed between two `compute()` still discards
  the kept tree;
- the kinds of `Modification` read (`concerned_by()`), with `BoxColumns`
  and `BoxPhysical`, the `BoxRelaxation` that read only some kinds
  (`InnerBSCfg-columns.txt` and `InnerBSCfg-columns-mixed.txt`):
  `Modification::eVariableOp` is read only if each relaxation that reads the
  deletion of `Variable` reads it.

### Partial results and branching

`test_partial_status_range` checks the interval `[kOK, kError)` directly:

| Returned status | Expected behavior |
| --- | --- |
| `kOK` | Continue the search with the relaxation result. |
| `kStopTime`, `kStopIter`, `kCutOff`, and `kError - 1` | Continue branching when the node has a finite bound and the relaxation has a solution. |
| `kLowPrecision` | Preserve valid bounds and incumbent, without authorizing branching solely from that status. |
| `kError`, `kBlockLocked` | Propagate the error without branching or publishing a new incumbent from that result. |

The cases run in both optimization senses, under eager and lazy bounding,
with and without tree retention. Other regressions check that:

- an early stop without a finite bound retains the available incumbent and
  leaves the node unresolved, rather than claiming a finite certificate;
- a child without a relaxation solution cannot reuse the branching information
  of its parent, and the solve can resume when a solution becomes available;
- bound-only results preserve their bounds and the first unresolved status,
  without a priority among statuses; a cutoff without usable branching
  information or a pruning certificate becomes `kLowPrecision`;
- mixed usable and bound-only relaxations allow the search to reach the
  optimum in either solver order, with serial or parallel evaluation and
  eager or lazy bounding; the cases include raw recoverable statuses,
  `kError - 1`, and results normalized to `kOK` by the wrapper;
- raw `kLowPrecision` remains unresolved in the mixed-result cases, without
  losing its finite values or overriding the first recorded status;
- sufficiently advanced inner results that the concrete relaxation reports
  as `kOK` remain usable, including on an unchanged repeat solve.

`test_cutoff_without_incumbent` checks that a cutoff with neither an incumbent nor
usable branching information leaves the node unresolved with its bound, under
both bounding protocols and with serial or parallel relaxation evaluation.

`test_inner_time_budget` checks that each inner solve receives the smaller of
its own time limit and the time left to the outer solve, and that its original
limit is restored afterwards. With no time left, the inner solver is not run
and its previous bounds and solutions are not read; a later solve can resume.

### Certificates, logging and cleanup

Invalid certificates (`NaN`, an infinite bound contradicting a finite true
solution, or inconsistent primal and relaxation bounds) must return `kError`
without publishing an incumbent. Separate cases exercise large finite
objective values and closure within numerical tolerance, retaining the
computed bounds on repeated solves.

The CSV checks require one row per evaluated serial node, including an eager
root, infeasibility and failed evaluations. Lazy nodes pruned without evaluation
must not add evaluation rows. Root and child failures also exercise the cleanup
of nodes and their branching and undo Changes.

`test_compute_unlock` probes the recursive Solver mutex from a separate thread
after a successful solve, an early `kError`, and an exception during worker
configuration. It also checks the `kError` state after the exception and a
successful subsequent solve.

## Additional configurations

The additional configurations, read from this directory, are:

| Configuration | Regression |
| --- | --- |
| [InnerBSCfg-bad-certificate.txt](InnerBSCfg-bad-certificate.txt) | Invalid certificates must not publish an incumbent. |
| [InnerBSCfg-group.txt](InnerBSCfg-group.txt) | A relaxation whose branching Changes are `GroupChange`, which cannot be read back: the frontier cannot be written to a file. |
| [InnerBSCfg-log-failure.txt](InnerBSCfg-log-failure.txt) | Root and child failures must be logged without leaking the failed child. |
| [InnerBSCfg-mixed-partial.txt](InnerBSCfg-mixed-partial.txt) | Usable and bound-only results are combined in either solver order, serially and in parallel. |
| [InnerBSCfg-near-bound.txt](InnerBSCfg-near-bound.txt) | Closing within tolerance must retain the computed bound. |
| [InnerBSCfg-infinite-bound.txt](InnerBSCfg-infinite-bound.txt) | A bound of +Inf (-Inf when maximizing) makes the root infeasible, even with no incumbent. |
| [InnerBSCfg-overlap.txt](InnerBSCfg-overlap.txt) | Two relaxations that record how many are computed at once: with an identity lent, those of a node evaluated in parallel are computed one at a time. |
| [InnerBSCfg-parallel-partial.txt](InnerBSCfg-parallel-partial.txt) | Bound-only results retain their bounds and the first unresolved status. |
| [InnerBSCfg-partial.txt](InnerBSCfg-partial.txt) | Return-code boundaries, missing bounds or solutions, sufficiently advanced results, and resumption. |
| [InnerBSCfg-exclusions.txt](InnerBSCfg-exclusions.txt) | The sets given to `set_excluded_blocks()` and `set_excluded_objectives()` of the `BranchAndXSolver`, before and after it is registered, reach its inner Solver. |
| [InnerBSCfg-ignoring.txt](InnerBSCfg-ignoring.txt) | A relaxation that ignores the `OneVarConstraint` of the excluded sub-`Block`: the re-solves of a kept tree whose excluded sub-`Block` bounds a `ColVariable` more tightly than the `Block` give the optimum after a restriction of the box of the `Block`, and an excluded set given after a solve, or cleared, makes the next `compute()` solve the new problem. |
| [InnerBSCfg-rounding-locked.txt](InnerBSCfg-rounding-locked.txt) | A heuristic whose `Block` another entity of the same thread has locked when its solution improves the incumbent: `compute()` throws `std::runtime_error`, the `Block` stays with its owner, and the next solve finds the optimum. |
| [InnerBSCfg-throw.txt](InnerBSCfg-throw.txt) | An inner Solver that throws, at the root or deeper, serially, in the re-seeding of a retained tree and in the schemes, must leave none of the Changes of the nodes on the `Block`, and the next solve must find the optimum. |
| [InnerBSCfg-slow.txt](InnerBSCfg-slow.txt) | A relaxation of 2 milliseconds a node, stopped by its own time limit, whose evaluation the time budget of a solve interrupts: the node stays in the frontier that the next solve resumes. |
| [InnerBSCfg-time-probe.txt](InnerBSCfg-time-probe.txt) | Propagated time limits, restoration of the original limit, and no stale result extraction after an expired budget. |
| [BXCfg.txt](BXCfg.txt) | The `ComputeConfig` of the solves from scratch of `test_incremental`. |
| [InnerBSCfg-fixing.txt](InnerBSCfg-fixing.txt), [BXCfg-reopt-fixing.txt](BXCfg-reopt-fixing.txt), [BXCfg-reopt-scheme-fixing.txt](BXCfg-reopt-scheme-fixing.txt), [BXCfg-reopt-scheme-steal-fixing.txt](BXCfg-reopt-scheme-steal-fixing.txt) | The `BoxFixing` of `test_own_branching_Modification`, by the own serial exploration and by the schemes sequential and stealing on 4 workers, all keeping their tree. |
| [BXCfg-reopt.txt](BXCfg-reopt.txt), [BXCfg-reopt-scheme.txt](BXCfg-reopt-scheme.txt), [BXCfg-reopt-scheme-sequential.txt](BXCfg-reopt-scheme-sequential.txt), [BXCfg-reopt-scheme-shared.txt](BXCfg-reopt-scheme-shared.txt), [BXCfg-reopt-scheme-lazy.txt](BXCfg-reopt-scheme-lazy.txt) | The kept trees of `test_incremental`: the own serial exploration, and the schemes stealing, sequential and shared, and lazily. |

## Parallelism covered

The mixed-result tests exercise parallel evaluation of multiple relaxations
at a node (`intThreadForDifferentSolvers`). The bound providers' `compute()`
methods are read-only, alongside a single solver that changes the `Block`.
During serial result extraction, each provider writes its own feasible
zero-cost integer solution before capturing it, so a fractional point left
by another solver cannot be published as that incumbent.

`test_changed_vars` gives the `Block` a `Constraint` with a `ColVariable`
that is not of the `Block`: a `compute()` after a change of its value solves
from scratch with `changedvars` true, and gives the last answer with
`changedvars` false or with nothing changed, also with the tree kept;
`test_changed_vars_new_function` gives the `ColVariable` by a new `Function`
of the `Constraint`, also while the `Modification`s of the
`BranchAndXSolver` are inhibited.
`test_lent_sub_Block` gives a sub-`Block` another father, as
`LagrangianDualSolver` does with the components it holds: its `ColVariable`
stay of the problem, and its exclusion reaches the inner Solver of the copies
of a parallel exploration.

The instances of `make()` have a plain `AbstractBlock`, which gives no copy of
itself: `test_parallel_no_copy` checks that the parallel depth-first
exploration (`intMaxThread` > 1) explores its mirror
(`AbstractBlock::mirror()`) in that case, and `test_parallel_composite_no_copy` that it does so also when
the `Block` has a sub-`Block`, whose `get_R3_Block()` throws, and that it is
refused, saying why, when the mirror misses something.
Those of `make_copyable()` have a `BoxBlock`, which gives one
(`get_R3_Block()`), and the `BoundChange` name the `BoxConstraint` by its
index, so that each worker explores on its own copy; `test_node_state` and
`test_resume` use them. The lock-release regression also checks a setup
exception before exploration.


## Authors

- **Donato Meoli**  
  Dipartimento di Informatica  
  Università di Pisa


## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html),
see the [LICENSE](../LICENSE) file for details.
