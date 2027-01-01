# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- a pool of solutions: with `intMaxSol` k > 1, `BranchAndXSolver` keeps
  besides the incumbent up to k - 1 other feasible solutions, sorted by
  value, different from each other and within `dblRAccSol` and
  `dblAAccSol` of the incumbent (of the global bound at the end), which
  `new_var_solution()` goes through after the first `get_var_solution()`,
  `get_var_value()` and the bound on the side of the solutions giving the
  value of the current one; the pool collects the incumbents replaced by
  better ones, the true solutions of the relaxations and the solutions of
  the heuristics that do not improve the incumbent (read only if the pool
  would keep them), and their further solutions (`new_true_var_solution()`,
  `new_var_solution()`), it is shared by all the explorations, and it is
  kept across `compute()` with `intReoptimize` as the incumbent is; with
  the default `intMaxSol` 1 there is no pool; the unit test checks it
  (`test_solution_pool`)
- across two `compute()` with `intReoptimize` > 0, the best solution of
  the pool that survives the changes becomes the incumbent if it is
  better than the incumbent kept, which goes to the pool, or if the
  incumbent is lost, whatever the exploration; an incumbent lost is now
  also told to the tree kept by the schemes (`intBnXIncremental`); the
  unit test checks it (`test_pool_promotion`)
- what a solution of the pool keeps, as the incumbent, is the `Solution`
  that the `Block` gives with no `Configuration`, i.e., the one that
  `f_solution_Configuration` in its `BlockConfig` chooses; the unit test
  checks it with a `BlockConfig` whose `Solution` keeps no `ColVariable`
  (`BlockCfg-rows.txt`)

- `BranchAndXSolver::get_incumbent_sources()`, the true solutions that the
  `RelaxationSolver` have given in the last `compute()` and those of them
  that have become the incumbent, by source (the solution of the
  relaxation, its rounding, a heuristic such as the feasibility pump of
  `MILPRelaxationSolver`) [see
  `RelaxationSolver::get_true_solution_source()`]
- the unit test re-solves the kept tree also after a change of the sense
  of the `Objective` and after a new `Function` of it, both with
  `intReoptimize` 1 and with 2 (`BXCfg-reopt2.txt`), against a solve from
  scratch
- `BranchAndXSolver::KeptTreeRepair`, which `get_kept_tree_repair()` gives,
  has all the counters of the repair of the incremental branch-and-bound of
  the scheme explorer (the events told and merged, the leaves closed, the
  bounds corrected and lost, the infeasible leaves reopened, the feasible
  values dropped, whether the incumbent survived and whether the first one is
  the value of a leaf), and also the events told by class (restrictions,
  enlargements, changes of the objective, changes making the bounds unknown),
  those with no test of the leaves or no correction of the bounds, the
  `Modification` that no rule refined, the evaluations of the seeds apart
  from those of the new nodes, the nodes of the last search from the root and
  the time of the repair alone; `test` checks on every re-solve of the kept
  tree that each leaf is a seed or closed and that the bounds lost are at
  most the leaves

- `BranchAndXSolver::set_log()` gives the log stream also to the inner
  `Solver` it creates on its `Block` out of the `BlockSolverConfig`, so
  that what a relaxation writes (say, the `PPHSTAT` lines of
  `LagrangianDualRelaxationSolver` with the time of each part of a node)
  comes out with the line of the node; those of the copies of the `Block`
  of a parallel exploration are not given it

- the parameter `dblPlungeQuot`, by which a dive of `BestFSDive` goes on to
  a child only if its bound is within that share of the gap from the best
  bound of the open nodes to the incumbent, as the plunging of SCIP, the
  default going down to a leaf as before; it is also the `plunge_gap` of
  the plunging of the schemes

- with `intLogVerb` >= 1, which `BranchAndXSolver` now stores, the log of
  `compute()` ends with what the exploration has done
  (`BranchAndXSolver::ExploreStats`): one line for the serial one, or one
  for the serial ramp-up of the parallel depth-first one, one for each
  worker and one with their totals, each with the nodes evaluated, the
  iterations of their `RelaxationSolver`
  (`get_elapsed_iterations()`), the time of the evaluations, the first
  one apart, the jumps (nodes whose `RelaxationSolver` last evaluated a
  node that is neither their father nor a brother), the moves of the
  Solver between nodes with their Changes and time, and, for a worker,
  the time to create its copy of the Block and its Solver and the time it
  has lived; the log is as before with `intLogVerb` 0

- the parameters `intBnXLocality`, `dblBnXLocalityGap`, `intBnXLocalityScan`
  and `intBnXLocalityLockedScan`, the selection by locality, by which a
  worker of the schemes `sequential`, `shared` and `affinity` extracts, among
  the open nodes whose bound is within a window of the best one, the one
  whose path from its last node has the fewest Changes (off by default; when
  on, the window is a quarter of the gap, 16 nodes are looked at in the queue
  of `sequential` and, as in the library of the schemes, none in the queues
  under a lock, i.e., that of `shared` and the pool of `affinity`, unless
  `intBnXLocalityLockedScan` is above 1), and `intBnXTiesByDepth` [1], by
  which the ties of the open nodes of the schemes go to the deeper node, as
  in the own best-first search; the scheme `affinity` can be named by
  `strBnXScheme`

- the parameters `strCheckpointFile` and `strRestartFile` of
  `BranchAndXSolver`: a solve stopped by a budget writes its frontier to the
  first, a netCDF file with each open node as the `Change` of its path from
  the root (`Change::serialize()`) and its bound, the incumbent with its
  `Solution` and the bound of the closed region, and the next `compute()`
  rebuilds the frontier out of the second and goes on from it, by the
  exploration and with the workers set then; a `Change` that cannot be
  serialized makes `compute()` throw `std::logic_error`

- a solve of the explorations of `BranchAndXSolver` stopped by a budget
  (`intMaxNodes`, `dblMaxTime`) keeps its frontier (the open nodes and, for
  the parallel depth-first exploration, the pool, what each worker has left
  of its subtree and the nodes whose evaluation the time budget has
  interrupted, all hanging off the tree), the incumbent, the bound of the
  closed region and the nodes set aside unresolved, and the next `compute()`
  with no `Modification` in between goes on from there, by the exploration
  and with the workers set then; the bound of a stopped parallel solve is
  that of its frontier rather than that of the root

- the parameter `intNodeState` of `BranchAndXSolver`: when not 0, the
  `State` of each inner `RelaxationSolver` after the evaluation of a node
  kept to be branched is saved in the node and given back by `put_State()`
  before a child of the node is evaluated, at the node itself, whenever the
  `RelaxationSolver` have evaluated another node since; a `State` is
  released once no child needs it, and a node of the pool of the parallel
  depth-first exploration carries it to the worker that claims it

- the new event `eEveryNode` of `BranchAndXSolver` is called by the serial
  exploration at each node evaluated, branched, or closed when extracted, and
  `get_node_step()` gives its id, father, depth, relaxation bound, the
  incumbent, the `Change` that makes it from its father and its status
  (open, branched, pruned by the bound, fathomed by an empty relaxation,
  closed by an incumbent of its own, set aside), so that the tree can be
  followed node by node; nothing is done when no handler is set

- the per-node CSV log of the serial explorations ends with the columns
  `moves`, `moveChanges` and `moveTime`: the moves of the inner Solver
  between two nodes since the previous line, the arcs of their paths and
  their time, so that the log tells the time of the moves from that of the
  evaluations; `moveBetweenNodes()` returns the length of the path

- the parameters `intBnXSpawnDepth` and `intBnXBudget`, the spawn depth of
  the schemes `depthbounded` and `ordered` and the backtracks after which the
  scheme `budget` spawns tasks, whose defaults (those of the library of the
  schemes) leave most of the workers idle on more than 4 of them

- the parameter `intBnXSplitShared`, by which the workers of the scheme
  `selfsplit` share their incumbent

- `dblUpCutOff` (`dblLwCutOff` when maximizing) is the incumbent that the
  exploration starts from, so that the nodes are pruned against it, and a
  solve with no solution better than it ends in `kCutOff`

- the race of strategies before the scheme, by `vintBnXRace` (the strategy of
  each racer) and `intBnXRaceNodes`, and
  `vstrWorkerBlockSolverConfigurationFile`, the BlockSolverConfig of each
  worker of the parallel explorations but the first, so that the racers
  (and the workers) may have differently configured inner Solver

- `intBnXIncremental` [0]: when not 0, the branch-and-bound of the schemes
  keeps its tree across the calls of `compute()`, by the
  `IncrementalBranchAndBound` of the library of the schemes, where it
  searches from the root at each of them otherwise: a re-solve tells it, for
  each `Modification` that the tree survives, whether the region may only
  shrink, only grow or both, and whether the objective may only get worse,
  and the scheme searches again only the leaves that these changes reopen;
  the incumbent stays, with its value computed again after a change of the
  `Objective`, when its solution satisfies the changed `RowConstraint`
  (bounds included) and the `Variable` made integer, and when the `Objective`
  of every `Block` is linear or quadratic separable; each node keeps the
  bounds of the `ColVariable` of the `OneVarConstraint` as they were when it
  was evaluated, as a difference from those of its parent, so that a
  restriction of the bounds of a `ColVariable` concerns only the nodes whose
  bounds of it are not within the new ones, and a change of the coefficients
  of a `LinearFunction` in the `Objective` moves the bound of a node by its
  least value over the bounds of the node (by the constant, for a change of
  the constant); `get_kept_tree_repair()` tells how many leaves the last
  re-solve kept, searched again and found not concerned; with a cutoff it
  still searches from the root; it is off by default since, on sequences of
  `Modification` of a knapsack, the re-solves evaluate 1.2 to 6.6 times the
  nodes of a solve from scratch

- `intReoptimize` 2: a re-solve bounds each node of the frontier of the
  retained tree again by shifting its bound to the new data
  (`RelaxationSolver::shifted_bound()`, with the certificates the nodes
  keep), fences at once the nodes whose new bound cannot improve the
  incumbent or that are proven empty, and evaluates the others at once or,
  with the lazy protocol, when they are extracted; the nodes no
  RelaxationSolver can bound are evaluated as with 1;
  `get_frontier_counts()` and the summary line of the log tell how many
  nodes of the frontier were evaluated, shifted and fenced unevaluated

- `concerned_by()` reads `Modification::eVariableOp` only if all the
  RelaxationSolver that read the deletion of `Variable` read it, since the
  bit is a promise of each of them rather than a kind

### Changed

- the file of `strCheckpointFile` has also the solutions of the pool, in
  the groups `Pool_<k>` with the attribute `value`, which `strRestartFile`
  reads back; a file without them is read with an empty pool
- `intMaxSol`, `dblRAccSol` and `dblAAccSol` are stored by
  `BranchAndXSolver`, and `get_int_par()` / `get_dbl_par()` give them back
- the re-solves of a kept tree, by the own serial exploration
  (`intReoptimize`) and by the scheme explorer (`intBnXIncremental`), keep
  the incumbent of the last `compute()` when the changes since leave it
  feasible, with its value computed again if they have changed the
  `Objective`: when none may shrink the region, or when it is still
  feasible after each one that may, a change of a `RowConstraint` or one
  making a `Variable` integer being checked by the values of the `Variable`
  and any other by the `is_feasible()` of its `Block`. Before, the own
  exploration dropped it at every re-solve, and the scheme explorer after
  any restriction but those of a `RowConstraint` or of the integrality;
  `FrontierCounts::incumbent` says whether the own exploration has kept it,
  and `test_kept_incumbent` checks both after a restriction that leaves the
  optimum in the region (with no bound lost) and after an enlargement
- the incumbent and the pool are carried across `compute()` in the same
  way by every exploration (`carry_solutions()`), as they are external to
  the tree: the parallel depth-first exploration and the schemes that keep
  no tree, which started with no incumbent and promoted no solution of the
  pool, now keep the incumbent that survives the changes, with its value
  computed again, promote the best solution of the pool as the serial
  exploration does, and start from the incumbent so carried, the schemes
  as from a cutoff; the tree kept by the schemes is told the incumbent
  that `compute()` carries, and one that has no incumbent to be given it
  searches without it. Only the trees are kept as before. With
  `intReoptimize` 0 nothing is carried, unless the schemes keep their tree
  (`intBnXIncremental`), which now carries the pool too;
  `FrontierCounts::incumbent` says for every exploration whether it has
  started from a solution of the last `compute()`, and
  `test_carried_solutions` checks it for the four of them
  (`BXCfg-pool-reopt-dfs4.txt`, `BXCfg-pool-reopt-scheme4.txt`)

- the restart of a re-solve of the tree kept by the scheme explorer
  compares the seeds with all the nodes evaluated by the last search from
  the root, those that the eager protocol evaluates as it generates them
  included, which `KeptTreeRepair::root` gives; it counted only the nodes
  branched or extracted, about half of them on a binary tree, hence it
  restarted whenever every leaf was a seed; it also restarts when the
  repair has lost the bound of every leaf, as evaluating each leaf again
  costs more than the search from the root, which keeps the incumbent

- the active lock on the queue of the `Modification` is taken by the
  `FlagLock` of SMS++, which does the same, rather than by a private copy of
  it (`ModLock`)

- PBeFS at the commit `0485428` (`BXS_PBEFS_COMMIT`), with ADS at `f58eda3`

- breaking: the parameters of the parallel branch-and-bound schemes are
  named after the Solver: `strBnXScheme`, `intBnXSpawnDepth`,
  `intBnXBudget`, `intBnXSplitShared`, `intBnXRaceNodes`, `vintBnXRace`,
  `intBnXIncremental`, `intBnXLocality`, `intBnXLocalityScan`,
  `intBnXLocalityLockedScan`, `dblBnXLocalityGap` and `intBnXTiesByDepth`,
  with no alias for the old names (`strPBeFSScheme`, `intPBeFS*`,
  `vintPBeFSRace`, `dblPBeFSLocalityGap`), which neither the enums nor
  `*_par_str2idx()` know any more; the value 1 of `intTreeExplorer` is `SchemeExplorer`, and the
  configurations of the tests are `BXCfg-reopt-scheme*.txt`

- breaking: the weight of the Variable of a `Block` is renamed its
  constraints weight, with no alias for the old names: the copy of the
  `Block` of a node takes it by `Block::set_constraints_weight()`

- the Doxygen of `dblBnXLocalityGap` gives the window of the selection by
  locality as a formula

- the class Doxygen of `BranchAndXSolver` states the covering of the
  children that the code requires of a branching (the part of the node
  better than the incumbent, not a partition), the bound inherited from the
  father and the rule choosing the relaxation that branches the node

- the parallel exploration copies a `Block` that gives no R3 copy of itself
  (e.g., an `AbstractBlock` with no sub-`Block`) as an `AbstractBlock`
  mirroring its abstract representation [see `AbstractBlock::mirror()`],
  and throws only if the mirror misses something, which would make it a
  relaxation of the `Block`

- `intMaxThread` follows the convention of `ThinComputeInterface`: 1, the
  default, is the serial exploration, k > 1 the parallel one with k workers,
  as before, and 0 the parallel one with a worker per core, where it was
  serial

- the library of the schemes is at the commit ba9ec30 of its main, whose ties
  of the open nodes go to the deeper node and then to the last pushed, where
  they went to the last pushed alone (`intBnXTiesByDepth` = 0), and which
  pushes the children of a node in the reverse of the order of the branches,
  so that the first branch is extracted first among siblings of equal key in
  every scheme and strategy: the branches are given to the scheme in their
  order, where they were reversed for depth-first and `BestFSDive`

- the default of `strBnXScheme` is `stealing`, where it was `shared`: on
  the knapsacks, whose nodes are cheap and whose moves along the tree
  dominate, each worker keeping to its own subtree was about three times as
  fast on 16 workers; a problem with costly nodes, as the generalized
  assignment, may still name `shared`

- with the lazy bounding protocol, a node extracted from the open set whose
  inherited bound cannot improve the incumbent is fenced, or pruned, without
  the solvers descending into it and climbing back

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

- inner relaxation statuses in `[kOK, kError)` can drive branching, including
  time, iteration and cutoff stops and custom recoverable statuses; an early
  stop also requires a finite node bound and an available relaxation solution

- `kLowPrecision`, which lies outside that interval, contributes valid bounds
  and incumbents without authorizing branching; unpruned nodes without usable
  branching information remain unresolved, and their first recorded status
  is reported without assigning priorities (an unresolved cutoff becomes
  `kLowPrecision`)

### Fixed

- `BranchAndXSolver::add_Modification()` passes on to the inner Solver, but
  does not keep, the `Modification` that come while `compute()` runs, which
  are those of the inner Solver themselves: a relaxation whose branching
  acts on the `Block` by its `Modification` (say, the fixings of
  `LagrangianDualRelaxationSolver` with `intApplyStrategy` 1) made the next
  `compute()` read a change of the data of the `Variable`, which discarded
  the tree kept by `intReoptimize` and by `intBnXIncremental` at every
  re-solve and solved again a problem that had not changed. A
  `Modification` that comes between two `compute()` is kept as before. The
  unit test checks it with `InnerBSCfg-fixing.txt`
- `set_Block()`, and the change of the `BlockSolverConfig` of the inner
  `Solver`, delete the `Solver` of the `BlockSolverConfig` just made when
  its `ComputeConfig` or its `set_Block()` throws, which was leaked

- the sense of the `Objective` of the `Block` is read once, under a read
  lock unless the identity of the `BranchAndXSolver` owns the `Block`
  already, by `set_Block()` and at the start of `compute()`
  (`read_sense()`), and the rest of the solve, `get_lb()`, `get_ub()` and
  `has_var_solution()` read it from there, where `compute()` read it from
  the `Block` with no lock

- the `ColVariable` out of the `Block` that `compute( changedvars )`
  compares (`outside_changed()`) are read also out of a new `Function`
  of an `FRowConstraint` or of an `FRealObjective`, whose `Modification`
  says only that the coefficients have changed, and again
  after the `Modification` have been inhibited
  (`inhibit_Modification()`), which may have lost some; the list is kept
  up to date by the `Modification` that add `Variable` (`note_outside()`),
  in a time linear in what they add, the `Block` being read again only
  after a removal or a change of everything, under a read lock unless the
  identity of the `BranchAndXSolver` owns it
  (`test_changed_vars_new_function`)

- the branch-and-bound of the schemes with `intBnXIncremental` reads the
  bounds of the nodes of the kept tree out of the `OneVarConstraint` of the
  `Block` and of its sub-`Block` that are not excluded
  (`set_excluded_blocks()`): those of an excluded sub-`Block`, which the
  relaxations ignore, made the box of a node narrower than the region its
  bound is of, so that a restriction of the bounds of a `ColVariable` could
  leave the incumbent of a node whose solution it cuts off, and a change of
  the coefficients of a `LinearFunction` of the `Objective` could move the
  bound of a node beyond its optimal value. The unit test checks it with
  `InnerBSCfg-ignoring.txt` (`test_excluded_bounds`)

- a set given to `set_excluded_blocks()` or `set_excluded_objectives()`
  other than the one `BranchAndXSolver` has counts as a change of
  everything: the next `compute()` solves from scratch, dropping the tree
  kept, the certificates of its nodes and the frontier of a solve stopped
  by a budget, while with no `Modification` since the last solve it gave
  the answer of the problem with the old set (`test_exclusions_after_solve`)

- `compute( changedvars )` reads the `ColVariable` that the `Constraint`
  and the `Objective` of the `Block` have but that are not of the `Block`,
  which the relaxations take as constants, and with `changedvars == true`
  solves from scratch if the value of one of them has changed since the
  last `compute()` (`outside_changed()`): `changedvars` was ignored, and
  with no `Modification` since the last solve the old answer was given, or
  the frontier of a solve stopped by a budget resumed, or the tree kept
  re-solved with the old bounds. With no such `ColVariable`, the common
  case, nothing changes, the reoptimization included
  (`test_changed_vars`)

- the excluded `Block` given to the inner Solver of a copy of the `Block`
  of a parallel exploration are found by descending the sub-`Block` of the
  `Block` (`excluded_in()`), and so are the `Block` of the problem whose
  `ColVariable` are not relevant `Variable` of `compute()`: climbing the
  fathers, a sub-`Block` that a `Solver` holds for a time under a `Block`
  of its own, as `LagrangianDualSolver` does with its components, was taken
  as out of the tree, its exclusion lost in the copies
  (`test_lent_sub_Block`)

- `BranchAndXSolver` passes the sets of `set_excluded_blocks()` and
  `set_excluded_objectives()` on to its inner Solver, those created later
  and those of the copies of the `Block` of a parallel exploration
  included, each `Block` of a set being there the one in the same position
  of the tree (`pass_exclusions()`): the base `Solver` kept them, and the
  relaxations solved the excluded parts too. The unit test checks it with
  `InnerBSCfg-exclusions.txt`

- `BranchAndXSolver` drops the certificate of the bound of a node of the
  retained tree when the node is evaluated with `intReoptimize` < 2 and at
  each change under which it is not shifted (all of them with
  `intReoptimize` < 2, and those of an infeasible node that stays fenced):
  a certificate given under older data was kept, and once `intReoptimize`
  went back to 2 (or the infeasible node went back to the frontier)
  `shifted_bound()` shifted it as if it referred to the data of the last
  solve, which could fence a node with a wrong bound; `batch-reopt-switch`
  of the suite `BinaryKnapsackBlock` checks it

- `BranchAndXSolver::set_id()` lends the identity of the
  `BranchAndXSolver` to the relaxation and heuristic `Solver` that it drives
  on its `Block` (by `Solver::lend_id()`), and those created later get it at
  their creation and give it back when detached: with an identity lent, a
  `Block` owned by its entity was found locked by someone else by those
  `Solver` that lock it, e.g., `BoxSolver`; the case "parallel solve,
  identity lent" of the unit test checks it. With an identity lent, the
  relaxation and heuristic `Solver` of a node are computed one at a time
  also with `intThreadForDifferentSolvers` > 1, since their `lock()` of the
  `Block`, owned by the lender, changes nothing and concurrently they would
  write it at once; the case "parallel relaxations, identity lent" checks
  that no two of them are in `compute()` together

- `add_Modification()` forwards nothing to the inner `Solver` while the
  `Modification` of the `BranchAndXSolver` are inhibited
  (`inhibit_Modification()`), as `Solver::add_Modification()` then
  discards it: a `Solver` that drives it, say `LagrangianDualSolver` with
  its `UpdateSolver`, does not count those changes, while the inner
  `Solver` saw them

- The checkpoint file is written and read under the `NcLock` of SMS++,
  since other threads (say, those of the `Solver` of the nodes) may read
  or write netCDF at the same time

- `copy_of_Block()` gives the copy of the `Block` of a parallel
  exploration the weights of its sub-`Block` once its abstract `Variable`
  are generated, and not before: some sub-`Block` may only appear then, and
  the copy of a `Block` with weights on them was refused;
  `test_parallel_generated_weighted_copy` checks it with a `Block` whose
  sub-`Block` are made by `generate_abstract_variables()`

- `copy_of_Block()` makes the copies of the `Block` of a parallel
  exploration with the `Block` `read_lock()`-ed with the identity of the
  `BranchAndXSolver` (unless it owns it already), and throws
  `std::runtime_error` if it cannot: `get_R3_Block()`, or the mirror, read
  the `Block` with no lock, while another `Solver` could write it;
  `test_parallel_copy_locked_Block` checks a `Block` owned by the entity
  whose identity is lent and one owned by another entity

- The workers of the parallel exploration of the tree read the solution of
  a relaxation or of a heuristic that improves the incumbent
  (`get_true_solution()`, or `get_var_solution()` and `get_Solution()` of
  the `Block`) before they take the mutex of the incumbent, under which they
  only swap it, while they read it under the mutex, taking the lock of the
  `Block` of the Solver while holding it and making every other worker that
  had found a better solution wait for the whole read; the incumbent is
  also left as it was when reading the solution of a heuristic throws,
  while its bound was already changed and the old solution deleted, which
  left a dangling pointer

- with `intBnXIncremental`, the bounds of the leaves of the kept tree move,
  after a change of the `Objective` of a sub-`Block` by a constant or of the
  coefficients of its `LinearFunction`, by the change times the weight of
  that `Objective` within the `Block` (`Block::get_objective_weight()`), and
  not by the change alone: with a weight above 1 a change that made the
  objective better left bounds that were no longer valid, and with a weight
  of 0 one that made it worse raised them; an `Objective` that every
  `RelaxationSolver` ignores (`Solver::set_excluded_objectives()` or
  `set_excluded_blocks()`) changes nothing, one that only some of them
  ignore forgets the bounds unless the change cannot make the objective
  better, and the value of the incumbent computed again out of the
  `Objective` counts each of them the same way;
  `test_incremental_weighted_objective` checks it with weights 2, 0.5 and 0

- the copy of the `Block` that a worker of the parallel exploration gets
  from `get_R3_Block()` is given the weights of the `Objective` and the
  constraints weights of all the sub-`Block`, at any depth, as the mirror
  of a `Block` that gives no copy has them, and not only those of the
  root: `get_R3_Block()` does not carry them, and the workers solved a
  problem in which every sub-`Block` counted once; a copy whose sub-`Block`
  are not those of the `Block` where a weight is not 1 is refused, and
  `test_parallel_weighted_copy` checks that a parallel solve gives the
  value of the sequential one

- The `Solution` of an inner `Solver` gives the lock of its `Block` back
  also when writing the solution throws, no longer gives back the lock of
  an owner that owns the `Block` already, and throws `std::runtime_error`
  when it cannot be locked (by the `BlockLock` of SMS++); the `Block` is
  locked with the identity of the `Solver` [see `Solver::id()`], i.e., the
  one lent to it, if any, and `test_heuristic_locked_Block` checks a
  heuristic whose `Block` another entity of the same thread owns

- the `:Solver`s of a node run concurrently by
  `intThreadForDifferentSolvers`, and the workers of the parallel
  depth-first search, run on the threads that the process can create, the
  calling one included, when it cannot create all of those asked for
  (`std::system_error`); before, the process ended in `std::terminate()`

- the active lock on the queue of the `Modification` that
  `process_outstanding_Modification()` takes is given back also when the
  copy of the queue under it throws (say, the `std::bad_alloc` of a
  `push_back()`), by a scoped lock, while it was left held and every later
  `add_Modification()` spun forever

- the parallel exploration copies as a mirror [see `AbstractBlock::mirror()`]
  also a `Block` whose `get_R3_Block()` throws `std::invalid_argument`, as
  the default `Block::get_R3_Block()` does for a `Block` with sub-`Block`
  and no base (e.g., a `StochasticBlock`, or an `AbstractBlock` with
  sub-`Block`), where before it threw without trying the mirror; any other
  exception of `get_R3_Block()` is still thrown; when the mirror misses
  something the message says both why there is no R3 copy and all that
  the mirror misses

- `BranchAndXSolver` keeps in view the `get_*_par()` by name, which those by
  index it redefines hid when it is the static type of the call

- a `RelaxationSolver` that returns `kInfeasible` with no bound (-Inf
  from `get_lb()` when minimizing, +Inf from `get_ub()` when maximizing)
  and no solution has failed, and the evaluation of the node is an error:
  before, the node was fenced as infeasible, or as beyond the cutoff when
  there was an incumbent, which is what a `LagrangianDualRelaxationSolver`
  whose inner `BundleSolver` declares its first master unbounded when
  given a finite cutoff (`MP unbounded` at the first iteration, with no
  evaluation) made of every node that a worker of a parallel exploration
  took after the root, all of them closed in 1 iteration, and the solve
  ended with `kOK` and the incumbent of the root as optimal (1.18084e10
  against an optimum of 1.03146e10 on a unit commitment with 8 workers of
  a scheme), or, serially with `dblUpCutOff` set above the optimum, with
  `kCutOff` and a lower bound beyond the optimum
- an evaluation that fails in the branch-and-bound of a scheme is reported
  to it as an error (`PB::BasicEvaluation::error`), which stops the search,
  and `compute()` returns the status of the failure with the incumbent
  found so far and no bound: before, the node was given to the scheme as
  infeasible, the search went on, and only the status of the solve said
  that something had failed; a child of the eager protocol whose
  evaluation fails is given to the search with the bound of its parent,
  rather than dropped
- the copies of the `Block` that the workers of a parallel exploration
  evaluate their nodes on (`get_R3_Block()` with no `Configuration`) are
  given the `BlockConfig` of the `Block` and of its sub-`Block` at any
  depth (`OCRBlockConfig::get_right_BlockConfig()`), before their
  abstract representation is generated: before, they had the default
  formulation, e.g., the `ThermalUnitBlock` of a `UCBlock` configured to
  have the reserve terms in their `Objective` had none in the copies, and
  their `Variable` and `Objective` could differ from those that the
  `Change` of the nodes are about
- a solve whose nodes set aside unresolved include one whose evaluation has
  run out of time returns `kStopTime`, also when the search ends before
  the deadline, and an inner `Solver` given the time left, smaller than
  its own `dblMaxTime`, that returns `kLowPrecision` after at least half
  of it has run out of time (a `Solver` keeping up to half of its time for
  a last step returns before the deadline): before, the same kind of run
  ended with `kStopTime` or `kLowPrecision` depending on whether the last
  nodes were set aside after the deadline or a few seconds before it
- a `RelaxationSolver` that returns a bound of +Inf (-Inf when maximizing)
  and no solution makes the node infeasible whatever its status (with a
  solution the certificate is contradictory, and still an error): before, with no
  incumbent yet, no cutoff pruned it and the node was branched, and a
  tree whose relaxations all proved their nodes empty only by the bound
  ran out of time instead of ending infeasible
- the serial runs of the tests of the checkpoint and of the resume give
  `intMaxThread` 1, which is the serial exploration since 0 means a worker
  per core: with 0 they ran in parallel, and the count of the nodes of a
  resumed DFS, which the test checks to be the one from scratch, was off
  by one on a machine with more cores
- when maximizing, a re-solve out of the tree retained by the serial
  explorations takes the bounds of the nodes of the frontier as still
  valid only when the region may not grow and the objective may not
  increase, where it took them so when the region might not shrink and the
  objective might not increase, which, after a bound relaxed, left the
  frontier with its old bounds and gave the optimum before the change

- the value of a feasible solution that the eager evaluation of a child finds
  is given with the child to the branch-and-bound of the schemes, which
  offers it to its incumbent at once: before, the incumbent of the scheme
  waited for the child to be extracted, and the best-first search evaluated
  every open node of a smaller bound first (2991 nodes rather than 1763 on a
  generalized assignment); the scheme `sequential` with one worker now
  evaluates the nodes of the own best-first search

- the tree retained by the serial explorations no longer grows with each
  re-solve: after a solve a subtree whose leaves are all infeasible is
  collapsed into its root, a re-solve whose changes keep the bounds of the
  nodes valid (a region that may only shrink, an Objective that may only
  get worse) evaluates a node of the frontier only when it is extracted and
  can still improve the incumbent, and a frontier to be re-evaluated whole
  with more nodes than the last solve from scratch is discarded for a new
  one; with a Block whose data are all replaced at each re-solve the
  retained tree evaluated hundreds of times the nodes of a solve from
  scratch

- a re-solve out of the tree retained by the serial explorations makes
  again the undo Changes of its nodes, where it applied those made under
  the data of the previous solve, which brought back what a Modification
  had changed since (say, a bound of a Variable that a branching also
  changes), so that the Block kept the old data

- an inner Solver that throws during the exploration leaves none of the
  Changes of the nodes on the Block: the inner Solver are taken back to the
  root and the tree is deleted before the exception goes on, in the serial
  explorations (the re-seeding of a retained frontier included) and in the
  ramp-up of the parallel depth-first one, where the Block was left at the
  node and a Solver computed on it afterwards saw a restricted problem,
  e.g., a lower bound above the optimum; in the workers of the parallel
  depth-first exploration and in the parallel evaluation of the Solver of a
  node, the exception of one stops the others and is thrown by `compute()`
  once they are all back, where it ended the program; in the branch-and-bound
  of the schemes, the node being evaluated gives back the undo Change that it
  borrows from the worker, where it deleted it and the worker, going back
  to the root, applied and deleted it again

- a leaf of the exploration, of which the brancher gives no Change, bounds
  the region it closes: its bound joins those of the fenced nodes, in the
  serial exploration, in the ramp-up and in the workers of the parallel
  depth-first one, where it was dropped, so that a bound below the incumbent
  within the tolerances did not reach `get_lb()` (`get_ub()`)

- a `BlockSolverConfig` of heuristics only, with no `RelaxationSolver` to
  branch, is refused with `std::logic_error`, as the documentation asks,
  where `compute()` went on and dereferenced the missing brancher

- the exploration of the schemes gives its incumbent to the GlobalInformation
  [see `GlobalInformation::str_Incumbent`] as it improves, where it stayed at
  the cutoff, so that the inner Solver that read it (e.g., to fix by reduced
  costs) see it as in the own tree, and it counts its evaluations in
  `get_evaluated_nodes()`, which gave 0

- reject `NaN` relaxation bounds, non-finite true solution values and
  contradictory certificates before updating the incumbent; construct a
  replacement `Solution` before deleting the previous one, using the same
  validation in serial and parallel evaluation

- preserve computed bounds when pruning within tolerance and when repeating
  an unchanged completed solve, and retain the bounds and feasible solutions
  supplied by interrupted relaxations

- a cutoff prunes a node only when its bound proves that it cannot improve
  the incumbent, rather than treating every `kCutOff` as a pruning certificate;
  an unpruned node without usable branching information keeps its bound and
  is set aside, including when there is no incumbent

- release the Solver with RAII on normal returns, early errors and exceptions;
  failed explorations leave its state at `kError` while propagating the
  exception

- restore the parent state before a recursive worker returns an error or a
  deeper resource-limit stop, and delete the branching Changes left unexplored

- write one CSV row per evaluated serial node, including an eager root and
  failed evaluations, without counting lazy nodes pruned before evaluation

- delete an eagerly evaluated child that fails before it is linked into the
  tree, releasing its undo Change without double-deleting its branching Change

- the workers of the parallel exploration no longer share the Block: their
  inner Solver were all attached to it, and a relaxation that applies the
  branching to the Block (say, `LagrangianDualRelaxationSolver` fixing the
  variables of its sub-Blocks) made each worker see the fixings of the
  others; the first worker now drives the inner Solver of the Block, each of
  the others an identical copy of the Block (`get_R3_Block()`) with its own
  inner Solver, a Block that gives no copy is refused with an exception, and
  a worker that stops leaves its Solver at the root of its subtree

- `dblMaxTime` bounds the whole solve: it was only checked between the nodes,
  and a long `compute()` of an inner Solver ran past it; each one now has the
  `dblMaxTime` of its own or the time left, whichever is smaller, a node that
  it leaves unsolved is set aside with the bound the Solver gives, and the
  solve ends with `kStopTime`

## [0.4.0] - 2026-11-16

### Changed

- `BranchAndXSolver::concerned_by()` is what any of its inner Solver
  reads (all the kinds before they are created), and `add_Modification()`
  passes a Modification only to the inner Solver that read its kind, as the
  Block does with the Solver registered to it

### Fixed

- the installed module `smspp.branchandxsolver` could not be imported, since
  its package gave the interface of the module the target of the library by
  its name in the build tree, which an installed package does not have

- `BranchAndXSolver.h` compiles without warnings under `-Wall`: the
  constructor initializes the members in the order they are declared

- `reseedFrontier()` marks as evaluated the nodes of the frontier it
  evaluates, which `explore()` evaluated a second time when extracting them

- the lazy bounding protocol fences, without evaluating it, a node extracted
  with a bound that can no longer improve the incumbent, as its
  documentation says, rather than evaluating it first

- `explore()` compiles without the `-Wenum-compare` warning of its return

## [0.3.0] - 2026-11-03

### Added

- the makefiles build the C++20 module `smspp.branchandxsolver` when
  `SMSppMOD` is not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or
  later [see `lib/makefile-mod` of SMS++]

- the best-estimate search (`intSolveMethod` `BestEstimate`): the open node
  of best estimate of the value under it is extracted first, the estimate
  being given by the RelaxationSolver that branched, if it is also a
  `BranchEstimator` (`BranchingRule.h` of SMS++), and the bound of the
  parent otherwise, and never better than the bound of the node, which
  still prunes it

- the parameter `intTreeExplorer`, by which the tree is explored by the
  branch-and-bound of PBeFS instead of the explorations of the
  BranchAndXSolver, on `intMaxThread` workers and by the scheme of PBeFS
  that `strBnXScheme` names (`"shared"` by default), which is given to
  PBeFS as it is, with the same strategies (`BestEstimate` included),
  bounding protocols, tolerances and budgets; each worker moves its own
  inner Solver along the Changes of the path of a node and evaluates it
  against the incumbent that PBeFS gives it, so that the outcome is that of
  the scheme, also when the scheme makes it the same at every run; only the
  headers of PBeFS and of ADS, on which its parallel searches run, are
  used, so the library links neither and whoever finds it needs neither:
  `cmake/PBeFS.cmake` downloads, and does not build, the sources of the
  commit of PBeFS and of the commit of ADS that it pins, unless
  `FETCHCONTENT_SOURCE_DIR_PBEFS` and `FETCHCONTENT_SOURCE_DIR_ADS` give
  them, and in the makefiles they come from `extlib/makefile-libPBeFS` and
  `extlib/makefile-libADS`

- the C++20 module `smspp.branchandxsolver` (`src/BranchAndXSolver.cppm`),
  which exports every name that the headers declare at namespace scope and
  re-exports `smspp`, so that a source file can write `import
  smspp.branchandxsolver;` in place of the `#include` of the headers; it is
  built with the CMake option `SMSpp_BUILD_MODULE`, as the target
  `SMS++::BranchAndXSolver_module`

- the documentation of the class gives the formulation of the search: the
  tree and the algebra of the undo Changes, the move along the common
  ancestor, the pruning test with its tolerances, the bound and the
  incumbent of the Solver of a node, the exploration strategies, the two
  kinds of parallelism and the tightening, with the references

### Changed

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- a node whose relaxation returns `kStopTime`, `kStopIter` or
  `kLowPrecision` (e.g., a Lagrangian Dual not solved to the required
  accuracy whose solution gives nothing to branch upon) no longer stops the
  whole exploration: it is set aside, neither branched upon nor fenced, the
  other nodes are explored, and its relaxation bound enters the bound of the
  solve as that of an open node; `compute()` returns `kLowPrecision` if some
  node so set aside can still improve the incumbent, while a relaxation
  returning `kError` still stops the solve

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

- the exploration allocates less, with the same nodes in the same order: a
  move between two nodes collects the path in a buffer of the thread rather
  than in a list built each time, the children of a node are a vector, the
  surviving children of the nodes share one buffer, the nodes of a
  depth-first worker live in its stack frames, the best-first open lists
  compare with a function object rather than through a std::function, and
  an idle worker of the parallel depth-first search waits on a condition
  variable rather than polling the pool every 100 microseconds

- the outstanding Modification are read through `Modification::changes()`
  rather than classified by the RelaxationSolver, each one by itself rather
  than by the bits of all of them or-ed together: the retained tree survives
  those that relax or restrict the problem without touching what its
  branching Changes act upon (added Variable or Constraint, Variable
  becoming integer, changed sides or Objective), and it is discarded when
  the data of some Variable change, when Variable or Constraint are
  removed, when some Variable becomes continuous or when a physical
  Modification does not say what it changes; the infeasible part of its
  frontier stays fenced whenever the feasible region cannot grow (not only
  when the Objective alone changes)

### Fixed

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- the makefiles of the tests and of the tools build also with g++: they
  take the option that stops at the first error and the one of the
  debugging information, which clang++ and g++ spell differently
  (`-ferror-limit=1` and `-glldb` against `-fmax-errors=1` and `-ggdb`),
  from `SMSppSWERR` and `SMSppSWDBG` of `lib/makefile-OS` of SMS++

- the root is fenced with `dblRelAcc` and `dblAbsAcc`, as any other node,
  rather than with no tolerance at all: a root whose relaxation bound was
  the value of the true solution it gave up to the accuracy of the
  relaxation (e.g., a Lagrangian dual solved to 1e-5 whose convexified
  solution is integral, on the ORLib instances of the single-source CFL)
  was branched, and the RelaxationSolver had nothing left to branch upon

## [0.2.0] - 2026-10-09

### Added

- a unit test of the module that needs nothing but the core: an integer box
  problem with a separable quadratic objective, whose optimum is known in
  closed form, solved with a continuous relaxation and a rounding heuristic
  built on BoxSolver, under every exploration strategy and bounding protocol,
  minimizing and maximizing, with infeasible boxes, an integer root, node and
  time budgets, the parameters, a detach and reattach and a change of the
  objective; `ctest -L BranchAndXSolver` runs it, and the CI of the module
  runs only it

### Changed

- the pruning tests and the checks of an improved incumbent read the shared
  incumbent (the atomic of the GlobalInformation) rather than the plain
  double kept by the Solver, so that the workers of the parallel
  exploration never read a value being written

- the incumbent is given to the relaxations of each node as their cutoff
  (`dblUpCutOff` when minimizing, `dblLwCutOff` when maximizing), so that a
  relaxation proven beyond it stops there and the node is fenced as
  infeasible; a root fenced this way, with an incumbent already there, proves
  that incumbent optimal instead of the problem infeasible; a relaxation that
  returns `kCutOff` fences the node by bound, with the bound it reports

- the bound a node gets from the RelaxationSolver is called the relaxation
  bound, which says where it comes from and nothing about how it is
  computed: `Node::get_dual_bound()` / `set_dual_bound()` are now
  `get_bound()` / `set_bound()`; the column of the per-node log keeps its
  name `dualBound`

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

### Fixed

- in the parallel depth-first exploration a worker that hands a child over
  to the pool asks it for its branches before moving its Solver back to the
  father, as everywhere else: the branches came out of the relaxation of the
  father, and a Solver that keeps a state across the Changes (say, the
  incremental greedy of BinaryKnapsackBlock) gave a child a wrong state, and
  a value beyond the optimum

- an exploration stopped by a budget (`intMaxNodes`, `dblMaxTime`) returns as
  the bound on the side of the open nodes (`get_lb()` when minimizing,
  `get_ub()` when maximizing) the best among their relaxation bounds and the
  incumbent, rather than an infinite one, also when it is a node whose
  relaxation is not solved (e.g., stopped by its own budget) that stops it,
  the bound of that node counting among them; the parallel depth-first search
  still claims none

- a child starts from the relaxation bound of its parent, which is valid for
  it, and its evaluation can only improve it: with the eager bounding protocol
  and with the parallel depth-first search it started from an infinite one, so
  that a child whose relaxation stopped early carried a bound weaker than that
  of its parent

- a node whose evaluation does not end with `kOK` (e.g., a relaxation stopped
  by its time limit) no longer leaves the Changes of its path applied: the
  solvers go back to the root before the tree is discarded, so that the best
  solution is then written into a `Block` without the fixings of that node

- an exploration stopped by the node budget reported kOK, i.e., optimality,
  and kInfeasible when no incumbent had been found yet: the status is now
  kStopIter or kStopTime whenever open nodes that can improve the incumbent
  are left, and kOK otherwise, whichever budget is left

- dblMaxTime, dblRelAcc and dblAbsAcc were never stored, the base Solver
  classes not doing it, so the time budget and the tolerances of the pruning
  were always the default ones

- a compute() after a stop, nothing having changed, returned the old status
  instead of going on

- a Solver detached from a Block could not be attached again (the
  GlobalInformation was declared twice), and one attached to another Block
  kept the inner Solver of the old one: the inner Solver, the retained tree
  and the best solution are now dropped when the Block changes

- the name of the BlockSolverConfig file given as a temporary was ignored,
  the string parameter being taken by the wrong overload; the factory reset
  (its empty default) threw, and a second BlockSolverConfig added its inner
  Solver to those of the first instead of replacing them

- the incumbent found by a heuristic ChangeSolver was saved as an empty
  Solution, which could not be written back

- the bounds of a proven infeasible problem were not both the infinity of
  the sense, and invalid intSolveMethod / intBoundingProtocol were accepted,
  to throw inside compute() with the Solver locked

- the branching Changes of a node evaluated again, as in a reoptimization,
  were leaked

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

## [0.1.0] - 2026-09-12

### Added

- the working Branch-and-Bound core merged from the original
  prototype repository: DFS / BFS / BestFS exploration driven by the ChangeSolver /
  RelaxationSolver concepts, inner Solver provided via BlockSolverConfig,
  private to the BranchAndXSolver (Modification forwarded to them)

- tolerance-based pruning on the inherited dblRelAcc / dblAbsAcc; node and
  time budgets on the inherited intMaxIter / dblMaxTime

- SMS++-style CMake build system and module makefiles

### Changed

- the ChangeSolver / RelaxationSolver concepts and GroupChange moved to the
  SMS++ core (BnXSolver branch), where they belong

- the R3-Block-per-node prototype of the original BranchAndXSolver is
  superseded

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

[Unreleased]: https://gitlab.com/smspp/branchandxsolver/-/compare/0.4.0...develop
[0.4.0]: https://gitlab.com/smspp/branchandxsolver/-/compare/0.3.0...0.4.0
[0.3.0]: https://gitlab.com/smspp/branchandxsolver/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/branchandxsolver/-/compare/0.1.0...0.2.0
[0.1.0]: https://gitlab.com/smspp/branchandxsolver/-/tags/0.1.0
