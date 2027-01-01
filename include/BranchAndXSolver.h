/*--------------------------------------------------------------------------*/
/*---------------------- File BranchAndXSolver.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the *concrete* class BranchAndXSolver, which implements the
 * Solver concept [see Solver.h] for a Relaxation-Agnostic Branch-and-X (RABaX)
 * Solver: the problem encoded by the Block is solved with an enumerative
 * algorithm built on top of the ChangeSolver / RelaxationSolver concepts [see
 * ChangeSolver.h]. The nodes of the enumeration tree are identified by the
 * Change that generates them from their parent, the attached
 * RelaxationSolver(s) provide relaxation bounds, true (primal) solutions and
 * the branching Changes, and the attached heuristic ChangeSolver(s), if any,
 * provide further primal bounds. The tree can be explored depth-first,
 * breadth-first, best-first or by the estimates that the RelaxationSolver
 * gives of its children (see intSolveMethod); nodes are pruned by the
 * standard inherited tolerances (dblRelAcc / dblAbsAcc), and intMaxNodes / the
 * inherited dblMaxTime bound the number of explored nodes and the total time.
 *
 * The solver is generic ("X" is for Bound / Cut / Price): nothing in here
 * depends on the specific :Block being solved, all the problem-specific
 * knowledge lives in the attached :ChangeSolver, which provides the relaxation
 * bounds and the branching Changes (any tightening it does --- preprocessing,
 * reduced-cost fixing, cuts --- it does on its own terms, reading the search-
 * global data through a GlobalInformation [see ChangeSolver.h]). The tree is
 * explored serially or in parallel, both at the tree level (see
 * ParallelDFSSolve()) and across the solvers of a single node (see
 * intThreadForDifferentSolvers), and can be retained across re-solves for
 * reoptimization (see intReoptimize).
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Filippo Magi \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Filippo Magi, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __BranchAndXSolver
 #define __BranchAndXSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <functional>
#include <limits>
#include <list>
#include <memory>
#include <mutex>
#include <queue>
#include <typeinfo>
#include <unordered_set>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "BranchingRule.h"

#include "ChangeSolver.h"

#include "RBlockConfig.h"

#include "Solution.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

 class Node;            // forward declaration of Node
 class DFSNode;         // forward declaration of DFSNode
 class ExploringNode;   // forward declaration of ExploringNode
 class OpenList;        // forward declaration of OpenList

 /// the States of the inner RelaxationSolver at a node, by position, a
 /// nullptr for one that gives none [see BranchAndXSolver::intNodeState]
 using NodeStates = std::vector< std::unique_ptr< State > >;

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS BranchAndXSolver ----------------------------*/
/*--------------------------------------------------------------------------*/
/// a generic Branch-and-Bound Solver driven by ChangeSolver
/** The BranchAndXSolver solves the problem
 *  \f[
 *    z^* = \max \{ f(x) : x \in X \}
 *  \f]
 * encoded by its Block (minimization being the mirror image, handled by the
 * sense of the Objective) by recursively partitioning \f$ X \f$ and bounding
 * each part through a relaxation \f$ \hat{X} \supseteq X \f$ over which
 * maximizing \f$ f \f$ is "easy", the relaxation being solved by the
 * attached :RelaxationSolver [see ChangeSolver.h]. In the following
 * \f$ \bar{z} \f$ is the value of the best feasible solution found so far
 * (the incumbent), and, for a node \f$ \nu \f$ of the enumeration tree,
 * \f$ X_\nu \subseteq X \f$ is the subproblem it represents and
 * \f$ D( \nu ) \geq \max \{ f(x) : x \in X_\nu \} \f$ the (dual) bound
 * given by its relaxation.
 *
 * \par The enumeration tree.
 * A node \f$ \nu \f$ is identified by the Change \f$ c_\nu \f$ that
 * generates it from its father \f$ p( \nu ) \f$, and it owns \f$ c_\nu \f$,
 * the undo \f$ c_\nu^{-1} \f$ that goes back to the father, and its bound;
 * hence \f$ X_\nu \f$ is the result of applying to \f$ X \f$ the Changes
 * along the path from the root, i.e.,
 *  \f[
 *    X_\nu = ( c_\nu \circ c_{p( \nu )} \circ \dots \circ c_{r'} ) X
 *  \f]
 * where \f$ r' \f$ is the child of the root on that path. A GroupChange
 * \f$ g = \langle c_1 , \dots , c_k \rangle \f$ is applied as the single
 * Change \f$ c_k \circ \dots \circ c_1 \f$, and its undo is the composition
 * of the undos in reverse order,
 *  \f[
 *    g^{-1} = c_1^{-1} \circ \dots \circ c_k^{-1} \;,
 *  \f]
 * which is what makes a branching decision touching several things at once
 * a Change like any other, and the round trip down and up a subtree exact.
 * The RelaxationSolver must ensure that the children it returns by
 * branch() when the incumbent is \f$ \bar{z} \f$ cover the part of the
 * node that may improve on it, i.e.,
 *  \f[
 *    \{ x \in X_\nu : f(x) > \bar{z} \} \subseteq \bigcup_i X_{\nu c_i} \;,
 *  \f]
 * which holds in particular when they partition \f$ X_\nu \f$, and which
 * allows a branching to fold in the local fixings that depend on the
 * incumbent [see GlobalInformation::str_LocalFixingAllowed]; hence, the
 * leaves of any cut through the tree cover the solutions better than the
 * incumbent, and no such solution is lost.
 *
 * \par Moving along the tree.
 * One :ChangeSolver visits many nodes without being rebuilt: it is moved
 * from a node \f$ s \f$ to a node \f$ t \f$ along the unique path through
 * their lowest common ancestor \f$ a \f$, applying the undos from
 * \f$ s \f$ up to \f$ a \f$ and then the Changes from \f$ a \f$ down to
 * \f$ t \f$. A :ChangeSolver may intercept the Changes it understands and
 * apply them to its own internal state rather than to the Block, which is
 * where the efficiency of the enumeration (possibly) comes from, since
 * moving along the tree then never locks nor reads the Block. The workers
 * of the parallel depth-first exploration need no explicit links (the
 * recursion is the path to the root), while the serial explorations, the
 * depth-first one included, keep the father of each node, so as to jump
 * between any two open nodes.
 *
 * \par Bounding and pruning.
 * Since \f$ X_\nu \subseteq \hat{X}_\nu \f$, no solution in \f$ X_\nu \f$
 * is better than \f$ D( \nu ) \f$; hence, \f$ \nu \f$ is pruned when its
 * bound cannot improve the incumbent within the inherited tolerances
 * \f$ \varepsilon_a \f$ = dblAbsAcc and \f$ \varepsilon_r \f$ = dblRelAcc,
 * i.e., when
 *  \f[
 *    D( \nu ) \leq \bar{z} + \max \{ \varepsilon_a \,,\, \varepsilon_r
 *                                    \max \{ | \bar{z} | , 1 \} \}
 *  \f]
 * (the inequality reversed for minimization), as well as when its
 * relaxation is empty. Note that the default dblAbsAcc = +INF is taken as
 * "not active", i.e., as \f$ \varepsilon_a = 0 \f$: plugged in literally it
 * would prune every node as soon as there is an incumbent.
 *
 * A relaxation returning a status in [kOK, kError) is eligible for branching.
 * After an early stop it must also provide a finite bound and a solution.
 * kLowPrecision lies outside that interval: its valid bounds and true feasible
 * solutions can still be used, but do not authorize branching by themselves.
 * Only a node without usable branching information that cannot
 * be fenced by its bound is set aside: the exploration goes on
 * with the other nodes, and its bound enters that of the whole solve as the
 * bound of an open node does. If, at the end, some node so set aside can
 * still improve the incumbent, compute() reports kStopTime if one of them
 * has been set aside as its evaluation ran out of time, which is also the
 * case of an inner Solver given the time left, smaller than its own
 * dblMaxTime, that returns kLowPrecision after at least half of it (more
 * time could resolve the node), and the status of the first one
 * otherwise; a relaxation returning kError still stops the whole solve, as
 * does one returning kInfeasible with no bound (\f$ -\infty \f$ for a
 * minimization, \f$ +\infty \f$ for a maximization), which proves
 * nothing: the node is not fenced, and compute() returns kError, with the
 * incumbent found so far and no bound [see Solver::get_lb()].
 *
 * \par The Solver of a node.
 * A node is evaluated by a set of inner Solver, all described by the
 * BlockSolverConfig [see strNameOfBlockSolverConfigurationFile]: one or more
 * :RelaxationSolver \f$ \mathcal{R} \f$, each giving a bound
 * \f$ D_R( \nu ) \f$ and possibly a solution feasible for the true problem
 * of value \f$ \underline{z}_R \f$, and zero or more plain :ChangeSolver
 * \f$ \mathcal{H} \f$, the primal heuristics, each giving only a feasible
 * solution \f$ x_H \f$ and never a bound. The bound of the node is the
 * tightest among that of its father, valid for the child as well, and
 * those of the relaxations,
 *  \f[
 *    D( \nu ) = \min \{ D( p( \nu ) ) \,,\,
 *                     \min \{ D_R( \nu ) : R \in \mathcal{R} \} \}
 *  \f]
 * (the max for minimization). Among the relaxations that may branch the
 * node, taken in the order of the BlockSolverConfig, the one that branches
 * it is the last whose bound has strictly improved \f$ D( \nu ) \f$, or
 * the first if none has. The incumbent is updated with the best solution
 * found by any Solver of the node,
 *  \f[
 *    \bar{z} \leftarrow \max \{ \bar{z} \,,\,
 *                     \max \{ \underline{z}_R : R \in \mathcal{R} \} \,,\,
 *                     \max \{ f( x_H ) : H \in \mathcal{H} \} \} \;.
 *  \f]
 * A heuristic therefore changes neither the partition nor the bounds, only
 * \f$ \bar{z} \f$; yet, a good incumbent found early is what makes the
 * pruning test effective, and it is often decisive in practice.
 *
 * \par Exploration strategies.
 * If \f$ \mathcal{O} \f$ is the set of the open nodes (generated but not
 * yet branched), a strategy [see intSolveMethod] is only the rule choosing
 * the next node in \f$ \mathcal{O} \f$: the deepest one for depth-first, the
 * shallowest one for breadth-first, the one with the best \f$ D( \nu ) \f$
 * for best-first (diving to a leaf below it in BestFSDive), and the one with
 * the best estimate of the value under it for best-estimate. Best-first
 * explores the fewest nodes for a given relaxation, since no node with
 * \f$ D( \nu ) \leq z^* \f$ is ever branched, but it stores the whole of
 * \f$ \mathcal{O} \f$; depth-first only stores the current path, hence its
 * memory is linear in the depth, which makes it the safer choice on deep
 * trees and the one run by the workers of the parallel exploration.
 *
 * \par Parallel exploration.
 * Two orthogonal kinds of parallelism are available. Across the tree [see
 * intMaxThread and ParallelDFSSolve()], after an ordered ramp-up \f$ K \f$
 * workers, each driving its own copy of the inner Solver attached to its own
 * copy of the Block (so that applying the Changes needs no synchronization,
 * which requires the Block to give an identical copy of itself, see
 * Block::get_R3_Block()), repeatedly claim the oldest open subtree and
 * explore it depth-first, sharing only the incumbent and the pool of open
 * subtrees, and a worker donates a branch of its subtree when the pool runs
 * low; claiming in the order of discovery is what keeps the
 * runs replicable, since a random distribution of the work is known to make
 * them erratic on knapsack-like problems. A node of the pool may also carry
 * the State that the RelaxationSolver had after its evaluation [see
 * intNodeState], so that the worker claiming it starts each child from
 * there rather than from wherever its own RelaxationSolver were left (the
 * Solver of all the workers are of the same classes, hence the State of
 * one is given to another). Across the Solver of a node [see
 * intThreadForDifferentSolvers], the compute() of the several relaxations
 * and heuristics are run concurrently (one at a time if they have an
 * identity lent [see set_id()]) while the reduction of their results
 * (incumbent, tightest bound, pruning) stays serial, and therefore the
 * outcome is that of the serial code, but for a node found empty by one
 * relaxation, which is fenced without using the true solutions of the
 * others. Of course, the first kind
 * is subject to the usual anomalies of parallel Branch-and-Bound: a worker
 * finding a good incumbent early may let the others prune subtrees that the
 * sequential search would enter (and vice versa), hence speedups may be
 * superlinear as well as below one.
 *
 * \par Stopping and resuming.
 * A solve of the explorations of this class stopped by a budget
 * (intMaxNodes, dblMaxTime) keeps its frontier: the open nodes and, for the
 * parallel depth-first exploration, the nodes of the pool, what is left of
 * the subtree that each worker was exploring (the branches not explored
 * yet along its depth-first path, hung off the tree as nodes, so that their
 * path of Changes from the root is known) and the nodes whose evaluation
 * the time budget has interrupted, which are kept as they were; besides,
 * the incumbent and its Solution, the bound of the closed region and the
 * nodes set aside unresolved are kept. Each region not explored yet is in
 * the frontier once, hence the bound of get_lb() / get_ub() is the best
 * among those of the closed region, of the frontier and of the incumbent.
 * The next compute() with no Modification in between goes on from that
 * frontier rather than from the root, by the exploration and with the
 * workers [see intMaxThread] that are set then, and with the whole budgets
 * again; a Modification, or anything else that makes compute() start
 * anew (say, a new cutoff), discards the frontier, while a tree retained
 * for reoptimization stays [see intReoptimize]. The frontier can also be
 * written to a file [see strCheckpointFile], out of which another
 * BranchAndXSolver on the same Block goes on [see strRestartFile]. The
 * scheme explorer keeps no frontier [see intTreeExplorer].
 *
 * \par Several solutions.
 * Besides the incumbent, up to intMaxSol - 1 other feasible solutions may
 * be kept, the best ones found within dblRAccSol and dblAAccSol of the best
 * value, which are read by new_var_solution() and get_var_solution() in
 * the order of their values, as Solver asks; these are the incumbents
 * replaced by better ones and the solutions of the inner Solver that do
 * not improve the incumbent, among which the points of a primal heuristic
 * of the relaxation (say, a rounding or a feasibility pump), and they are
 * shared by all the explorations [see new_var_solution()]. The incumbent
 * and the pool are external to the tree, and they are carried across
 * compute() in the same way whatever the exploration [see
 * carry_solutions()].
 *
 * \par Tightening.
 * Any tightening of the relaxation (preprocessing, reduced-cost fixing,
 * cuts) is done by the RelaxationSolver on its own terms, which reads what
 * is global to the search (the incumbent, the pool of the globally valid
 * cuts) in a GlobalInformation [see str_GlobalCuts]; a tightening is valid
 * if it does not remove any solution of \f$ X_\nu \f$ better than the
 * incumbent, and one that is only locally valid is undone when the subtree
 * is left. Reoptimization across compute() calls is described in
 * intReoptimize.
 *
 * \par References.
 * E. L. Lawler, D. E. Wood, "Branch-and-bound methods: a survey",
 * Operations Research 14(4):699-719, 1966. \n
 * D. R. Morrison, S. H. Jacobson, J. J. Sauppe, E. C. Sewell,
 * "Branch-and-bound algorithms: a survey of recent advances in searching,
 * branching, and pruning", Discrete Optimization 19:79-102, 2016. \n
 * M. Fischetti, A. Lodi, "Heuristics in mixed integer programming", in
 * Wiley Encyclopedia of Operations Research and Management Science, 2011. \n
 * T. Berthold, "Primal heuristics for mixed integer programs", Diploma
 * thesis, Technische Universitaet Berlin, 2006. \n
 * B. Gendron, T. G. Crainic, "Parallel branch-and-bound algorithms: survey
 * and synthesis", Operations Research 42(6):1042-1066, 1994. \n
 * D. A. Bader, W. E. Hart, C. A. Phillips, "Parallel algorithm design for
 * branch and bound", in H. J. Greenberg (ed.), Tutorials on Emerging
 * Methodologies and Applications in Operations Research, Springer, 2005. \n
 * B. Archibald, P. Maier, C. McCreesh, R. Stewart, P. Trinder, "Replicable
 * parallel branch and bound search", Journal of Parallel and Distributed
 * Computing 113:92-114, 2018. */

class BranchAndXSolver : public Solver {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types
 @{ */

 using Index = Block::Index;

 /// public enum for the int algorithmic parameters

 enum int_par_type_BXS {
  intSolveMethod = intLastAlgPar ,  ///< how to explore the tree
  intThreadForDifferentSolvers ,    ///< max threads for solvers at each node
  intBoundingProtocol ,             /**< when a node is evaluated:
   * with the eager protocol (the default) a node is evaluated as soon as it is
   * created, i.e., inside the branching of its parent, so that it is only put
   * in the open set if its relaxation bound can improve the incumbent; with
   * the lazy one it is put there unevaluated, carrying the relaxation bound of
   * its parent, and it is evaluated when it is extracted. Evaluating late can
   * save the whole evaluation of the nodes that a better incumbent, found in
   * the meantime, prunes without ever looking at them; evaluating early gives
   * the open set the true bound of each node, which is what a best-first
   * discipline orders by [see intSolveMethod]. Either way a node is evaluated
   * at most once [see Node::is_evaluated()]. */
  intReoptimize ,                   /**< retain the tree to reoptimize:
   * with a value > 0 any serial exploration keeps the tree and its fenced
   * frontier alive across compute() calls, and a re-solve under changes
   * that leave the tree valid [see keeps_tree()] re-seeds the search from
   * the frontier instead of re-deriving the whole tree [see
   * reseedFrontier()]; the strategy only decides the order in which the
   * frontier is re-explored, which is that of its own open set. After
   * each solve a subtree whose leaves are all infeasible is collapsed into
   * its root, and a frontier to be re-evaluated whole that has more nodes
   * than the last solve from scratch has evaluated is discarded for a new
   * solve from scratch. The solutions, which are external to the tree,
   * are carried in the same way by every exploration, whether it keeps a
   * tree or not [see carry_solutions()]: the incumbent of the last solve
   * is kept, with its value computed again if the Objective has changed,
   * when it survives the changes [see SchemeSolve()] and is better than
   * the cutoff, and so is each solution of the pool [see intMaxSol], those
   * that do not survive being dropped; the best solution of the pool that
   * survives takes the place of the incumbent if it is better than it, or
   * than the cutoff if the incumbent is lost, and the incumbent, if not
   * lost, goes to the pool; the exploration starts from the incumbent so
   * carried [see get_frontier_counts()] (since SMS++ 0.9.0; before, the
   * parallel depth-first exploration and the schemes that keep no tree
   * started with no incumbent). With intReoptimize = 0 nothing is carried,
   * unless the schemes keep their tree [see intBnXIncremental], which is
   * a reoptimization too, and the pool is emptied at each new exploration,
   * as it is after any change by eModAll. With the tree retained, the
   * inner Solver are told that local fixings are not sound [see
   * GlobalInformation::str_LocalFixingAllowed], which may make the tree of
   * the first solve larger. The parallel depth-first exploration [see
   * ParallelDFSSolve()] retains no tree for reoptimization, and explores
   * from the root after any change, from the solutions carried; the
   * frontier of a solve stopped by a budget is another matter (see
   * "Stopping and resuming" in the class description). The scheme
   * explorer [see intTreeExplorer] keeps a tree of its own only with
   * intBnXIncremental.
   *
   * With 1 every node of the frontier is evaluated again under the new
   * data, unless the bounds of the nodes stay valid under it, when they
   * all wait unevaluated in the open set [see reseedFrontier()]. With 2 a
   * node is first bounded again without being evaluated, by the
   * RelaxationSolver that can do it [see
   * RelaxationSolver::shifted_bound()]: the new bound of \f$ \nu \f$ is
   * the tightest of those that they give, each being valid under the new
   * data (by weak duality and by the coordinate-wise minimization of a
   * linear function over the box of the node, see ChangeSolver.h), so that
   * the node is fenced at once if the bound cannot improve the incumbent,
   * fenced as infeasible if it is proven empty, and otherwise evaluated
   * when the bounding protocol says [see intBoundingProtocol]: at once
   * with the eager protocol, when it is extracted from the open set with
   * the lazy one, where it waits carrying the new bound and where a better
   * incumbent found in the meantime may fence it unevaluated. A node that
   * no RelaxationSolver can bound is evaluated as with 1. The fenced nodes
   * stay valid for the next change: at the end of a solve every node of
   * the frontier has a bound, and the certificates kept with it [see
   * ExploringNode::get_certificates()] a value, valid under the data of
   * that solve, either because it has been evaluated under them or because
   * it has been shifted to them. A certificate is dropped at a change
   * under which it is not shifted (each one with 1, and those of an
   * infeasible node that stays fenced) and when its node is evaluated with
   * 1, so that a later solve with 2 never shifts a certificate given under
   * older data. All of them are dropped so, since a RelaxationSolver adds
   * to a certificate only the changes since its last compute() [see
   * RelaxationSolver::shifted_bound()], and the driver cannot tell one
   * that would survive a change it misses, which no RelaxationSolver of
   * the library gives at present. Since each node of the frontier is
   * evaluated at most once, as with 1, and only if its new bound does not
   * fence it, the evaluations of the frontier are never more than with 1;
   * those of the rest of the exploration may differ either way, the
   * incumbent being found in a different order.
   *
   * Note that in a binary enumeration the fenced frontier is about as large
   * as the interior, so 1 pays off when evaluating a node is expensive
   * (say, LP-like relaxations) and/or few nodes re-open, while for very
   * cheap relaxations evaluating the frontier again may cost as much as
   * solving from scratch, which is what 2 avoids for the nodes it fences.
   * It is off by default, also because retaining the tree can use a lot
   * of memory. */
  intMaxNodes ,                     ///< max number of nodes to explore
  intTreeExplorer ,                 ///< who explores the tree
  intBnXSpawnDepth ,                ///< the spawn depth of the schemes
  intBnXBudget ,                    ///< the spawn budget of the schemes
  intBnXSplitShared ,               ///< the scheme selfsplit shares
  intBnXRaceNodes ,                 ///< the nodes of a racer
  intNodeState ,                    ///< warm start each node from the
                                    ///< State of its father
  intBnXLocality ,                  ///< the selection by locality
  intBnXLocalityScan ,              ///< the nodes it looks at
  intBnXLocalityLockedScan ,        ///< ... in a queue under a lock
  intBnXTiesByDepth ,               ///< the ties of the schemes by the depth
  intBnXIncremental ,               ///< the scheme keeps its tree
  intLastBXSPar                     ///< first allowed new int parameter
  };

 /// public enum for the double algorithmic parameters

 enum dbl_par_type_BXS {
  dblBnXLocalityGap = dblLastAlgPar ,    ///< the window of the locality
  dblPlungeQuot ,                        ///< how far the dives go
  dblLastBXSPar                     ///< first allowed new double parameter
  };

 /// public enum for the vector-of-int algorithmic parameters

 enum vint_par_type_BXS {
  vintBnXRace = vintLastAlgPar ,    ///< the racers of the schemes
  vintLastBXSPar                    ///< first allowed new vint parameter
  };

 /// public enum for the string algorithmic parameters

 enum str_par_type_BXS {
  /// name of the BlockSolverConfig file providing the inner Solver
  strNameOfBlockSolverConfigurationFile = strLastAlgPar ,
  strBnXScheme ,                   ///< the scheme that explores the tree
  strCheckpointFile ,              ///< where a stopped solve writes its
                                   ///< frontier
  strRestartFile ,                 ///< the frontier a solve starts from
  strLastBXSPar                    ///< first allowed new string parameter
  };

 /// public enum for the vector-of-string algorithmic parameters

 enum vstr_par_type_BXS {
  /// the BlockSolverConfig files of the workers but the first
  vstrWorkerBlockSolverConfigurationFile = vstrLastAlgPar ,
  vstrLastBXSPar                   ///< first allowed new vstr parameter
  };

 /// public enum for when the inner Solver are run on a node

 enum BoundingProtocol {
  Eager = 0 ,                       ///< when the node is created
  Lazy = 1                          ///< when the node is extracted
  };

/*--------------------------------------------------------------------------*/
 /// public enum for who explores the tree [see intTreeExplorer]

 enum TreeExplorer {
  OwnExplorer = 0 ,                 ///< the explorations of this class
  SchemeExplorer = 1                ///< the parallel branch-and-bound schemes
  };

/*--------------------------------------------------------------------------*/
 /// public enum for the possible tree exploration strategies

 enum SolveMethod {
  DFS = 0 ,                         ///< depth-first search
  BFS = 1 ,                         ///< breadth-first search
  BestFS = 2 ,                      ///< best-first search
  BestFSDive = 3 ,                  ///< best-first search with dives
  BestEstimate = 4                  ///< best-estimate search
  };

/*--------------------------------------------------------------------------*/
 /// GlobalInformation names / keys defined by the BranchAndXSolver
 /** The names and keys, beyond the reserved ones [see GlobalInformation.h],
  * that the BranchAndXSolver defines in the GlobalInformation it hands to
  * its relaxations:
  *
  * - str_GlobalCuts ("GlobalCuts") names a
  *   Collection< std::vector< std::shared_ptr< Change > > > holding, under
  *   the single key str_Cuts ("Cuts"), the pool of the globally valid cuts
  *   (valid in every node of the tree) contributed and consulted by the
  *   relaxations: append-only (entries are only ever push_back()-ed, under
  *   write_with()), with shared ownership of the Change so that the same
  *   cut can be consumed by several solvers at once; a consumer remembers
  *   how many entries it has already seen and only reads the new tail
  *   (under read_with()). In perspective a symmetric pool serves the
  *   globally valid columns.
  *
  * The BranchAndXSolver does not create this Collection: it is a channel
  * between relaxations, which it neither fills nor reads, so it is created
  * (add_to_Universe()) by the first relaxation that contributes a cut. Only
  * the name and the key are fixed here, so that producers and consumers can
  * agree on them. */

 static constexpr const char * str_GlobalCuts = "GlobalCuts";

 /// key (in str_GlobalCuts) of the pool of the globally valid cuts
 static constexpr const char * str_Cuts = "Cuts";

/** @} ---------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 *  @{ */

 /// constructor: the inner Solver are provided later via the configuration

 BranchAndXSolver() : Solver() , f_RelaxationSolvers() ,
                      f_HeuristicSolvers() , f_state( kUnEval ) ,
                      bestBound( 0 ) , f_open_bound( - Inf< double >() ) ,
                      f_maximizing( false ) , bestSolution( nullptr ) ,
                      solveType( BestFS ) , maxThreadForSolvers( 1 ) ,
                      boundingProtocol( Eager ) ,
                      maxThread( 1 ) , logVerb( 0 ) , reoptimize( 0 ) ,
                      maxNodes( INT_MAX ) , treeExplorer( OwnExplorer ) ,
                      f_incumbentCell( nullptr ) , f_lfaCell( nullptr ) ,
                      f_treeRoot( nullptr ) ,
                      nodeBudget( INT_MAX ) , timeBudget( Inf< double >() ) ,
                      relTol( 0 ) , absTol( 0 ) ,
                      configurationRS( nullptr ) ,
                      changes( Modification::eModAll ) ,
                      subOptimalNodes() , infeasibleNodes() {
  v_events.resize( e_last_event_type_BXS );
  }

/*--------------------------------------------------------------------------*/
 /// destructor

 ~BranchAndXSolver() override {
  dropWorkerSolvers();
  discardRetainedTree();
  delete bestSolution;
  delete configurationRS;
  for( auto cfg : v_workerRS )
   delete cfg;
  for( auto slvr : v_created ) {
   slvr->set_Block( nullptr );
   delete slvr;
   }
  }

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 /// set the (pointer to the) Block that the Solver has to solve
 /** Attaching to a Block different from the current one (nullptr, i.e.,
  * detaching, included) drops everything that belongs to the old one: the
  * inner Solver created out of the BlockSolverConfig, the tree retained for
  * reoptimization and the best solution found; the inner Solver are then
  * created anew on the new Block, if a BlockSolverConfig is there, and the
  * next compute() solves from scratch. */

 void set_Block( Block * block ) override {
  if( block == f_Block )
   return;
  if( f_Block )
   dropInnerSolvers();
  Solver::set_Block( block );
  f_state = kUnEval;
  changes = Modification::eModAll;
  if( block ) {
   read_sense();
   initializeGlobalInformation();
   if( configurationRS )
    applyConfigurationToSolvers();
   }
  }

/*--------------------------------------------------------------------------*/
 /// set the log stream, also of the inner Solver of the Block
 /** Sets the log stream of the BranchAndXSolver, and gives it to the inner
  * Solver that it has created out of the BlockSolverConfig on its Block,
  * and to those it will create there, so that what each of them writes
  * (say, the time that a relaxation spends in each part of a node) comes
  * out together with the line of the node. The inner Solver of the copies
  * of the Block of a parallel exploration [see createWorkerSolvers()] are
  * not given it; those of the Block, which the first worker drives, write
  * in it while the others write their own lines. */

 void set_log( std::ostream * log_stream = nullptr ) override {
  Solver::set_log( log_stream );
  for( auto slvr : v_created )
   slvr->set_log( log_stream );
  }

/*--------------------------------------------------------------------------*/
 /// the sub-Block to ignore, also for the inner Solver
 /** BranchAndXSolver does not read the Block itself, its RelaxationSolver
  * do, and it branches as they say: the set [see
  * Solver::set_excluded_blocks()] is passed on to the inner Solver created
  * out of the BlockSolverConfig, and to those that are created later, also
  * on the copies of the Block of a parallel exploration, where each Block
  * of the set is the one in the same position of the tree of the copy [see
  * createWorkerSolvers()]. As for any Solver, the set has to be given
  * before set_Block(): an inner Solver that has already loaded its problem
  * takes it as Solver::set_excluded_blocks() says. A Modification of an
  * excluded sub-Block still counts as a change of the data for the tree
  * kept for reoptimization [see keeps_tree()]. A set other than the one
  * the BranchAndXSolver has counts as a change of everything: the tree
  * kept, the certificates of its nodes and the frontier of a solve stopped
  * by a budget are dropped, and the next compute() solves from scratch,
  * since the bounds of the nodes are those of the problem without the
  * Block of the old set. */

 void set_excluded_blocks( const std::unordered_set< Block * > * ignored
                                                     = nullptr ) override {
  if( ignored ? ( *ignored != get_excluded_blocks() )
              : ( ! get_excluded_blocks().empty() ) )
   changes = Modification::eModAll;
  Solver::set_excluded_blocks( ignored );
  for( auto slvr : v_created )
   slvr->set_excluded_blocks( ignored );
  }

/*--------------------------------------------------------------------------*/
 /// the Block whose Objective to ignore, also for the inner Solver
 /** As set_excluded_blocks(), for Solver::set_excluded_objectives(). */

 void set_excluded_objectives( const std::unordered_set< Block * > * ignored
                                                     = nullptr ) override {
  if( ignored ? ( *ignored != get_excluded_objectives() )
              : ( ! get_excluded_objectives().empty() ) )
   changes = Modification::eModAll;
  Solver::set_excluded_objectives( ignored );
  for( auto slvr : v_created )
   slvr->set_excluded_objectives( ignored );
  }

/*--------------------------------------------------------------------------*/

 using Solver::set_par;  // restore the hidden overloaded methods
 using Solver::get_int_par;
 using Solver::get_dbl_par;
 using Solver::get_str_par;
 using Solver::get_vint_par;
 using Solver::get_vstr_par;

/*--------------------------------------------------------------------------*/
 /// set the int parameters of BranchAndXSolver
 /** Set the int parameters specific of BranchAndXSolver:
  *
  * - intSolveMethod [BestFS]: how to explore the tree (see SolveMethod);
  *   BestEstimate extracts first the node whose estimate of the best value
  *   under it is the best, the estimate being the one that the
  *   RelaxationSolver that branched gives of the child, if it derives from
  *   BranchEstimator [see BranchingRule.h], and the bound of the parent
  *   otherwise, and never better than the bound of the node; the nodes are
  *   still pruned by their bounds, so that the estimates only change the
  *   order of the exploration.
  *
  * - intBoundingProtocol [Eager]: when a node is evaluated (see
  *   BoundingProtocol); it changes nothing of what is explored, only when
  *   the inner Solver are run on a node.
  *
  * - intThreadForDifferentSolvers [1]: maximum number of threads used to
  *   evaluate the (multiple) inner Solver at each node in parallel; 1 =
  *   serial. It only pays when several (expensive) relaxations / heuristics
  *   are attached: their compute() is run concurrently and the results
  *   reduced in the order of the serial path, which gives its outcome but
  *   for a node found empty by one relaxation, fenced without using the
  *   true solutions of the others. Active in all the (serial-tree)
  *   explorations but for an eager root, which is evaluated serially, and
  *   but for inner Solver with an identity lent [see set_id()], which are
  *   computed one at a time.
  *
  * - intMaxNodes [no limit]: the budget of tree nodes a solve may explore;
  *   <= 0 means no limit. It is the enumerative counterpart of the inherited
  *   intMaxIter (a node is not an iteration: a node may take several inner
  *   iterations), which is left to the inner Solvers. A solve stopped by it,
  *   or by dblMaxTime, is resumed by the next compute() if nothing changes
  *   in between (see "Stopping and resuming" in the class description).
  *
  * - intTreeExplorer [OwnExplorer]: who explores the tree (see
  *   TreeExplorer): the explorations of this class, or the branch-and-bound
  *   [see SchemeSolve()] of the scheme that strBnXScheme names,
  *   on max_thread( intMaxThread ) workers; the strategy, the bounding
  *   protocol, the tolerances and the budgets are the same, and the tree
  *   is kept across compute() calls only with intBnXIncremental.
  *
  * - intBnXSpawnDepth [0]: the spawn depth of the schemes that make tasks
  *   of the nodes above a depth (depthbounded) or at a depth (ordered); a
  *   binary tree has at most \f$ 2^d \f$ nodes of depth \f$ d \f$, so
  *   that it has to grow with the workers; <= 0 means the default of the
  *   scheme.
  *
  * - intBnXBudget [0]: the backtracks of a worker of the scheme budget
  *   after which the children left on its stack become tasks; <= 0 means
  *   the default of the scheme.
  *
  * - intBnXSplitShared [0]: if not 0, the workers of the scheme selfsplit
  *   share their incumbent, which prunes more but makes the nodes evaluated
  *   depend on the timing; with 0 each worker prunes only by its own
  *   incumbent, and the nodes evaluated depend only on the workers.
  *
  * - intBnXRaceNodes [0]: the nodes that each racer evaluates at most
  *   [see vintBnXRace]; <= 0 means the default of the schemes.
  *
  * - intNodeState [0]: if not 0, after the evaluation of a node \f$ \nu \f$
  *   that is kept to be branched the State of each inner RelaxationSolver
  *   [see Solver::get_State()] is saved in \f$ \nu \f$, shared by its
  *   children, and it is given back [see Solver::put_State()] to the
  *   RelaxationSolver in the same position before a child of \f$ \nu \f$ is
  *   evaluated, unless the last node they have evaluated is \f$ \nu \f$
  *   itself; this happens whenever the exploration jumps (best-first,
  *   breadth-first, the lazy bounding protocol, the restart of a dive). The
  *   State is taken with the data of \f$ \nu \f$, so the RelaxationSolver
  *   are first moved to \f$ \nu \f$, then given the State, then moved to
  *   the child: the Modification issued by the Changes of the child come
  *   after the State, as they would after the evaluation of \f$ \nu \f$
  *   (BundleSolver, say, leaves those it has queued to its next compute(),
  *   and its put_State() does not touch them). A State is released as soon
  *   as no child needs it any longer: with the eager protocol once the
  *   children of \f$ \nu \f$ are evaluated, with the lazy one once the last
  *   of them is; hence, at most one State per RelaxationSolver for each
  *   node of the open set is kept, which is \f$ O( | \mathcal{O} | ) \f$
  *   States in memory, each as large as the RelaxationSolver makes it
  *   (the bundle and the multipliers for BundleSolver). In the parallel
  *   depth-first exploration a node of the pool carries the State saved
  *   when it was evaluated (in the ramp-up, or by the worker donating it),
  *   which the worker claiming it gives to its own RelaxationSolver before
  *   each child of the node; within the depth-first recursion of a worker
  *   the RelaxationSolver always come from the father, and nothing is
  *   saved. The States are not used by the scheme explorer [see
  *   intTreeExplorer], and those of a tree retained for reoptimization are
  *   dropped when the data change. A RelaxationSolver that gives no State
  *   (nullptr) is given none, and a State that it refuses (by throwing) is
  *   ignored: whatever the RelaxationSolver does with it, a State changes
  *   only the speed of the evaluation, never the validity of the bounds.
  *
  * - intBnXLocality [0]: if 1, the selection by locality of the schemes, in
  *   the best-first searches and in the extractions of BestFSDive of the
  *   schemes sequential, shared and affinity: a worker extracts, among the
  *   open nodes whose bound is within a window of the best one [see
  *   dblBnXLocalityGap], the one whose path from the node it evaluated
  *   last has the fewest Changes; with 0 the selection is by the bound
  *   alone. Any other value throws std::invalid_argument.
  *
  * - intBnXLocalityScan [16]: the most open nodes, taken in the order of
  *   the selection, that the selection by locality looks at in the queue
  *   of the scheme sequential (a local queue of the scheme affinity is
  *   looked at whole within the window); <= 0 means 1.
  *
  * - intBnXLocalityLockedScan [1]: the same in a queue under a lock (that
  *   of the scheme shared, the pool of the scheme affinity), where only a
  *   worker that finds the lock free looks at more than one node; with 1,
  *   the default of the schemes, the selection by locality does not look
  *   in these queues, whose nodes go by the bound alone; <= 0 means 1.
  *
  * - intBnXTiesByDepth [1]: if not 0, the ties of the order of the open
  *   nodes of the schemes go to the deeper node and then to the last
  *   pushed, so that the scheme sequential with one worker evaluates the
  *   nodes of the best-first search of this class; with 0 they go to the
  *   last pushed alone. Breadth-first takes the first pushed whatever
  *   this value.
  *
  * - intBnXIncremental [0]: if not 0, the scheme explorer keeps its tree
  *   across the calls of compute(), by an incremental branch-and-bound,
  *   and a re-solve searches again only the leaves that the Modification
  *   since the last solve reopen [see SchemeSolve() and
  *   get_kept_tree_repair()]; with a cutoff [see dblUpCutOff] every solve
  *   is from the root all the same. It is off by default since, on
  *   sequences of small Modification of a knapsack, the re-solves evaluate
  *   more nodes than solves from scratch.
  *
  * The inherited intMaxThread [1] sets the number of workers of the
  * parallel tree exploration [see ParallelDFSSolve(); 1 = serial, 0 = one
  * per core, see ThinComputeInterface::max_thread(); the base Solver
  * classes do not store it, so it is stored here]. The inherited
  * dblMaxTime / dblRelAcc / dblAbsAcc respectively bound the total solve time
  * and set the optimality tolerances of the pruning.
  *
  * The inherited intLogVerb [0], stored here too, adds to the log [see
  * set_log()], which has the line of each evaluated node and the summary of
  * each compute() whatever it is: with >= 1, at the end of each compute()
  * one line for the serial exploration, or, for a parallel one, a line for
  * its serial ramp-up (if any), one for each worker and one with their
  * totals [see ExploreStats], so that what a node costs to a worker can be
  * compared with what it costs to the serial exploration.
  *
  * The inherited intMaxSol [1], stored here too since SMS++ 0.9.0, is the
  * number of solutions kept, the incumbent included [see
  * new_var_solution()]: with k > 1 the k - 1 best other feasible solutions
  * found are kept as well, each one a Solution of the whole Block as the
  * incumbent is, hence k is also how much memory they may take; 0 is taken
  * as 1, the incumbent being needed by the reoptimization and by the
  * checkpoint file. Whatever the exploration, the pool is carried across
  * compute() with the incumbent, its best solution taking the place of an
  * incumbent lost or worse [see intReoptimize and carry_solutions()]. */

 void set_par( idx_type par , int value ) override {
  switch( par ) {
   case( intSolveMethod ):
    if( ( value < DFS ) || ( value > BestEstimate ) )
     throw( std::invalid_argument( "BranchAndXSolver::set_par: "
            "invalid intSolveMethod" ) );
    solveType = static_cast< SolveMethod >( value );
    break;
   case( intMaxThread ):
    maxThread = std::max( 0 , value );
    break;
   case( intThreadForDifferentSolvers ):
    if( value <= 0 )
     throw( std::invalid_argument( "BranchAndXSolver::set_par: "
            "intThreadForDifferentSolvers must be positive" ) );
    maxThreadForSolvers = value;
    break;
   case( intBoundingProtocol ):
    if( ( value < Eager ) || ( value > Lazy ) )
     throw( std::invalid_argument( "BranchAndXSolver::set_par: "
            "invalid intBoundingProtocol" ) );
    boundingProtocol = static_cast< BoundingProtocol >( value );
    break;
   case( intReoptimize ):
    reoptimize = value;
    break;
   case( intMaxNodes ):
    maxNodes = ( value <= 0 ) ? INT_MAX : value;
    break;
   case( intTreeExplorer ):
    if( ( value < OwnExplorer ) || ( value > SchemeExplorer ) )
     throw( std::invalid_argument( "BranchAndXSolver::set_par: "
            "invalid intTreeExplorer" ) );
    treeExplorer = static_cast< TreeExplorer >( value );
    break;
   case( intBnXSpawnDepth ):
    bnxSpawnDepth = std::max( 0 , value );
    break;
   case( intBnXBudget ):
    bnxBudget = std::max( 0 , value );
    break;
   case( intBnXSplitShared ):
    bnxSplitShared = ( value != 0 );
    break;
   case( intBnXRaceNodes ):
    bnxRaceNodes = std::max( 0 , value );
    break;
   case( intNodeState ):
    nodeState = value;
    break;
   case( intBnXLocality ):
    if( ( value < 0 ) || ( value > 1 ) )
     throw( std::invalid_argument( "BranchAndXSolver::set_par: "
            "invalid intBnXLocality" ) );
    bnxLocality = ( value != 0 );
    break;
   case( intBnXLocalityScan ):
    bnxLocalityScan = std::max( 1 , value );
    break;
   case( intBnXLocalityLockedScan ):
    bnxLocalityLockedScan = std::max( 1 , value );
    break;
   case( intBnXTiesByDepth ):
    bnxTiesByDepth = ( value != 0 );
    break;
   case( intBnXIncremental ):
    bnxIncremental = ( value != 0 );
    if( ! bnxIncremental )
     f_schemeTree.reset();
    break;
   case( intLogVerb ):
    logVerb = value;
    break;
   case( intMaxSol ):
    maxSol = value;
    break;
   default:
    Solver::set_par( par , value );
   }
  }

/*--------------------------------------------------------------------------*/
 /// set the double parameters of BranchAndXSolver
 /** The base Solver classes do not store the double parameters, so the
  * inherited ones that BranchAndXSolver uses are stored here:
  *
  * - dblMaxTime [+INF]: the time budget of a solve, in seconds; each
  *   compute() of an inner Solver has the dblMaxTime of its own or the time
  *   left, whichever is smaller, and a node that it leaves unsolved is set
  *   aside with the bound it has [see v_unresolved];
  *
  * - dblRelAcc [1e-6] / dblAbsAcc [+INF, i.e., not active]: the relative and
  *   absolute tolerances of the pruning, a node being pruned when its
  *   relaxation bound cannot improve the incumbent by more than the largest
  *   of the two (the relative one taken w.r.t. max( | incumbent | , 1 )).
  *
  * - dblUpCutOff [+INF] when minimizing, dblLwCutOff [-INF] when
  *   maximizing: a value that no solution of interest is worse than, which
  *   the exploration starts from as the incumbent, so that a node is pruned
  *   against it until a better solution is found; if none is, compute()
  *   returns kCutOff with no solution, and get_lb() (get_ub() when
  *   maximizing) gives the cutoff. A change of it discards the tree retained
  *   for reoptimization, which may have been pruned against the old one.
  *
  * - dblBnXLocalityGap [0.25]: the width of the window of the selection
  *   by locality [see intBnXLocality], as a fraction of the gap between
  *   the incumbent and the best bound of the open nodes: with the
  *   notation of the class (maximization), the width \f$ g \f$ and
  *   \f$ D^{\max} = \max_{\nu \in \mathcal{O}} D( \nu ) \f$, the window
  *   is that of the open nodes with
  *   \f[
  *    D( \nu ) \geq D^{\max} - g \, ( D^{\max} - \bar{z} )
  *   \f]
  *   (reversed for minimization); 0, and
  *   any value while there is no incumbent, leaves only the nodes of the
  *   best bound, whose ties go by the Changes. A negative value throws
  *   std::invalid_argument.
  *
  * - dblPlungeQuot [+INF]: \f$ \gamma \geq 0 \f$, how far a dive of
  *   BestFSDive goes, as the plunging of SCIP: the dive goes on to the
  *   child it would follow, of bound \f$ D \f$, only if \f$ D \leq
  *   \underline{D} + \gamma ( \bar{z} - \underline{D} ) \f$ (\f$ D
  *   \geq \overline{D} - \gamma ( \overline{D} - \bar{z} ) \f$ when
  *   maximizing), for the incumbent \f$ \bar{z} \f$ and the best bound
  *   \f$ \underline{D} \f$ of the open nodes, the children included, and
  *   otherwise the children go to the queue and the next node is the one of
  *   best bound; while there is no incumbent the dive always goes on, and
  *   so it does with the default, down to a leaf. It is also the plunge_gap
  *   of the plunging of the schemes [see intTreeExplorer], which follows
  *   the child of best bound. A negative value throws
  *   std::invalid_argument.
  *
  * - dblRAccSol [+INF] / dblAAccSol [+INF], since SMS++ 0.9.0: the
  *   relative and absolute distance from the best value within which a
  *   solution is kept in the pool [see intMaxSol and new_var_solution()],
  *   i.e., for a minimization, a solution of value \f$ v \f$ is kept if
  *   \f$ v - \underline{z} \leq \f$ dblAAccSol and \f$ v - \underline{z}
  *   \leq \f$ dblRAccSol \f$ \max \{ |v| , |\underline{z}| , 1 \} \f$
  *   (reversed for a maximization), \f$ \underline{z} \f$ being the
  *   incumbent while the search runs and the global bound at its end. */

 void set_par( idx_type par , double value ) override {
  switch( par ) {
   case( dblMaxTime ):
    maxTime = value;
    break;
   case( dblRelAcc ):
    relAcc = value;
    break;
   case( dblAbsAcc ):
    absAcc = value;
    break;
   case( dblUpCutOff ):
    if( value != upCutOff )
     changes = Modification::eModAll;
    upCutOff = value;
    break;
   case( dblLwCutOff ):
    if( value != lwCutOff )
     changes = Modification::eModAll;
    lwCutOff = value;
    break;
   case( dblBnXLocalityGap ):
    if( ! ( value >= 0 ) )
     throw( std::invalid_argument( "BranchAndXSolver::set_par: "
            "invalid dblBnXLocalityGap" ) );
    bnxLocalityGap = value;
    break;
   case( dblPlungeQuot ):
    if( ! ( value >= 0 ) )
     throw( std::invalid_argument( "BranchAndXSolver::set_par: "
            "dblPlungeQuot must be nonnegative" ) );
    plungeQuot = value;
    break;
   case( dblRAccSol ):
    rAccSol = value;
    break;
   case( dblAAccSol ):
    aAccSol = value;
    break;
   default:
    Solver::set_par( par , value );
   }
  }

/*--------------------------------------------------------------------------*/
 /// set the string parameters of BranchAndXSolver
 /** Set the string parameters specific of BranchAndXSolver:
  *
  * - strNameOfBlockSolverConfigurationFile [""]: name of the file out of
  *   which the BlockSolverConfig providing the inner Solver (the
  *   RelaxationSolver(s) and heuristic ChangeSolver(s)) is deserialized;
  *   it is applied to the Block as soon as both are available, the inner
  *   Solver it describes replacing those of any previous one. The empty
  *   name (the default) means no BlockSolverConfig: the inner Solver
  *   already there, if any, are kept.
  *
  * - strBnXScheme ["stealing"]: the name of the scheme of the parallel
  *   branch-and-bound that explores the tree when intTreeExplorer is
  *   SchemeExplorer, which is taken as it is, so that every scheme can be
  *   named; an unknown name throws std::invalid_argument.
  *
  * - strCheckpointFile [""]: the netCDF file to which a solve of the
  *   explorations of this class stopped by a budget writes its frontier
  *   (see "Stopping and resuming" in the class description), replacing
  *   what the file had: each open node as the sequence of the Changes of
  *   its path from the root [see Change::serialize()], top-down, with its
  *   relaxation bound, and then the incumbent with its Solution, the bound
  *   of the closed region and the bounds of the nodes set aside unresolved,
  *   and, since SMS++ 0.9.0, the solutions of the pool [see intMaxSol],
  *   the k-th one in the group "Pool_k" with its value in the attribute
  *   "value", from the best to the worst; a file without them is read
  *   with an empty pool, and those beyond the intMaxSol of the reader are
  *   dropped. A Change that cannot be serialized, i.e., one whose
  *   serialize() throws or whose class cannot read back [see
  *   Change::deserialize()] what it has written, makes compute() throw
  *   std::logic_error, the frontier
  *   staying in memory. The States of the nodes [see intNodeState] are not
  *   written. The empty name (the default) writes nothing.
  *
  * - strRestartFile [""]: the netCDF file, written as strCheckpointFile
  *   says, out of which the next compute() of the explorations of this
  *   class rebuilds the frontier, by deserializing the Changes of each
  *   node, together with the incumbent, its Solution and the bounds, and
  *   goes on from it as from the frontier of a solve of its own stopped by
  *   a budget, by the exploration and with the workers set then; the file
  *   is read once, by that compute(), which discards whatever else it had.
  *   The Block must be the one the file was written from, which cannot be
  *   checked but for the sense of the Objective; a node is rebuilt as a
  *   path of its own from the root, not evaluated, so that the open nodes
  *   are evaluated again. A file that cannot be read makes compute() throw
  *   std::invalid_argument, a Change that cannot be read back
  *   std::logic_error. The empty name (the default) reads nothing.
  *
  * The string parameters are taken by the rvalue version, which the one
  * taking a const reference forwards to [see ThinComputeInterface]. */

 void set_par( idx_type par , std::string && value ) override {
  if( par == strBnXScheme ) {
   checkScheme( value );
   bnxScheme = std::move( value );
   return;
   }
  if( par == strCheckpointFile ) {
   checkpointFile = std::move( value );
   return;
   }
  if( par == strRestartFile ) {
   restartFile = std::move( value );
   f_restartPending = ! restartFile.empty();
   return;
   }
  if( par != strNameOfBlockSolverConfigurationFile ) {
   Solver::set_par( par , std::move( value ) );
   return;
   }
  BlockSolverConfig * cfg = nullptr;
  if( ! value.empty() ) {
   auto c = Configuration::deserialize( value );
   cfg = dynamic_cast< BlockSolverConfig * >( c );
   if( ! cfg ) {
    delete c;
    throw( std::invalid_argument( "BranchAndXSolver::set_par: unable to "
           "create a BlockSolverConfig out of " + value ) );
    }
   }
  nameRS = value;
  delete configurationRS;
  configurationRS = cfg;
  if( f_Block && configurationRS ) {
   dropInnerSolvers();
   changes = Modification::eModAll;
   applyConfigurationToSolvers();
   }
  }

/*--------------------------------------------------------------------------*/
 /// set the vector-of-int parameters of BranchAndXSolver
 /** - vintBnXRace [empty]: the strategies [see intSolveMethod] of the
  *   racers that the scheme explorer [see intTreeExplorer] starts
  *   with: the racer k explores the tree from the root by the k-th of them
  *   with the inner Solver of the worker k [see
  *   vstrWorkerBlockSolverConfigurationFile], all of them at once and
  *   pruning by the best incumbent of all, for at most intBnXRaceNodes
  *   nodes, and the scheme of strBnXScheme goes on from the open nodes of
  *   the racer with the best bound; the racers beyond the workers are left
  *   out, and the empty vector (the default) means no race. A strategy out
  *   of SolveMethod throws std::invalid_argument. */

 void set_par( idx_type par , std::vector< int > && value ) override {
  if( par != vintBnXRace ) {
   Solver::set_par( par , std::move( value ) );
   return;
   }
  for( const auto m : value )
   if( ( m < DFS ) || ( m > BestEstimate ) )
    throw( std::invalid_argument( "BranchAndXSolver::set_par: invalid "
                                  "strategy in vintBnXRace" ) );
  bnxRace = std::move( value );
  }

/*--------------------------------------------------------------------------*/
 /// set the vector-of-string parameters of BranchAndXSolver
 /** - vstrWorkerBlockSolverConfigurationFile [empty]: the names of the
  *   files of the BlockSolverConfig of the workers of the parallel
  *   explorations but the first, the i-th entry for the worker i + 1, whose
  *   inner Solver are created out of it rather than out of the one of
  *   strNameOfBlockSolverConfigurationFile, which is that of the first
  *   worker, of the empty entries and of the workers beyond the vector;
  *   every BlockSolverConfig must describe the same kinds of inner Solver
  *   (:RelaxationSolver and heuristic :ChangeSolver), possibly differently
  *   configured, since each Change of the tree is applied to the inner
  *   Solver of whichever worker explores the node. A file out of which no
  *   BlockSolverConfig can be created throws std::invalid_argument. */

 void set_par( idx_type par , std::vector< std::string > && value )
  override {
  if( par != vstrWorkerBlockSolverConfigurationFile ) {
   Solver::set_par( par , std::move( value ) );
   return;
   }
  std::vector< BlockSolverConfig * > cfgs;
  for( const auto & name : value ) {
   BlockSolverConfig * cfg = nullptr;
   if( ! name.empty() ) {
    auto c = Configuration::deserialize( name );
    cfg = dynamic_cast< BlockSolverConfig * >( c );
    if( ! cfg ) {
     delete c;
     for( auto d : cfgs )
      delete d;
     throw( std::invalid_argument( "BranchAndXSolver::set_par: unable to "
            "create a BlockSolverConfig out of " + name ) );
     }
    }
   cfgs.push_back( cfg );
   }
  for( auto cfg : v_workerRS )
   delete cfg;
  v_workerRS = std::move( cfgs );
  v_nameWorkerRS = std::move( value );
  }

/*--------------------------------------------------------------------------*/
 /// the kinds of Modification the BranchAndXSolver reads
 /** The inner Solver are not registered to the Block: they have the
  * Modification from the BranchAndXSolver [see add_Modification()], which
  * therefore reads what any of them reads [see Solver::concerned_by()], and
  * all the kinds before they are created. What the tree needs to know of a
  * change [see keeps_tree()] is what its RelaxationSolver read of it: a
  * change that none of them reads does not change the bounds of the
  * nodes. Modification::eVariableOp is the exception, being a promise rather
  * than a kind: it is read only if all of them that read the deletion of
  * Variable (Modification::eModVarSet) read it. */

 [[nodiscard]] Modification::ModConcern concerned_by( void ) const override {
  if( v_created.empty() )
   return( Modification::eModAnything );
  Modification::ModConcern c = 0;
  bool whole = true;
  for( auto slvr : v_created ) {
   const auto r = slvr->concerned_by();
   c |= r;
   if( ( r & Modification::eModVarSet ) &&
       ( ! ( r & Modification::eVariableOp ) ) )
    whole = false;
   }
  if( ! whole )
   c = Modification::ModConcern( c & ~Modification::eVariableOp );
  return( c );
  }

/*--------------------------------------------------------------------------*/
 /// receive a Modification and forward it to the (private) inner Solver
 /** The Modification is passed to each of the inner Solver that reads its
  * kind [see Modification::is_of_concern_to()], as the Block would do if they
  * were registered to it, unless the Modification of this Solver are
  * inhibited [see Solver::inhibit_Modification()], in which case neither
  * this Solver nor its inner ones see it. One that comes while compute()
  * runs is passed on but not kept: nobody else changes the Block then, so
  * it is a change made by the inner Solver themselves, such as a branching
  * Change that acts on the Block by its Modification [see
  * ChangeSolver::apply()] and is undone before compute() returns; kept, it
  * would read as a change of the problem and discard the kept tree [see
  * keeps_tree()]. */

 void add_Modification( sp_Mod & mod ) override {
  if( f_no_Mod )
   return;
  if( ! f_computing.load( std::memory_order_acquire ) )
   Solver::add_Modification( mod );
  for( auto slvr : v_created )
   if( mod->is_of_concern_to( slvr->concerned_by() ) )
    slvr->add_Modification( mod );
  }

/*--------------------------------------------------------------------------*/
 /// inhibit the Modification, or stop inhibiting them
 /** As Solver::inhibit_Modification(); when the inhibition ends, the
  * relevant Variable [see compute()] are read again out of the Block at
  * the next compute() [see outside_changed()], as a Modification lost in
  * the meantime may have given a Constraint or the Objective others. */

 void inhibit_Modification( bool do_it = true ) override {
  if( f_no_Mod && ( ! do_it ) )
   f_outRead = false;
  Solver::inhibit_Modification( do_it );
  }

/*--------------------------------------------------------------------------*/
 /// set the "identity" of the BranchAndXSolver and of its inner Solver
 /** Sets the identity of the BranchAndXSolver [see Solver::set_id()] and
  * lends it to the relaxation and heuristic Solver that it drives on its
  * Block [see Solver::lend_id()], which with \p id == nullptr take their
  * own back: a Block owned by the entity whose identity is lent to the
  * BranchAndXSolver is then found owned by them as well, rather than
  * locked by someone else. The inner Solver created afterwards get the
  * identity at their creation, and give it back when they are detached
  * from the Block; those of the workers of the parallel exploration work
  * on copies of the Block, which nobody else owns, and keep their own.
  * With an identity lent, the relaxation and heuristic Solver of a node
  * are computed one at a time [see intThreadForDifferentSolvers], since
  * their lock() of the Block, owned by the lender, changes nothing, and
  * concurrently they would write it at once. */

 void set_id( void * id = nullptr ) override {
  Solver::set_id( id );
  Solver::lend_id( v_created , id );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

 /// solve the problem encoded in the Block with Branch-and-Bound
 /** A solve stopped by a budget, with nothing changed since, is resumed
  * from its frontier rather than started anew (see "Stopping and resuming"
  * in the class description).
  *
  * The relevant Variable [see ThinComputeInterface::compute()] are the
  * ColVariable that the Constraint and the Objective of the Block (and of
  * its sub-Block that are not excluded [see set_excluded_blocks()]) have
  * but that are not of the Block, nor of a sub-Block of it that is not
  * excluded: the relaxations take each of them as a constant at its value.
  * The BranchAndXSolver finds them by a pass over the Constraint and the
  * Objective of the Block, keeps the list up to date by the Modification
  * that may add some, read in a time linear in what they add, and with
  * changedvars == true compares their values with those of the last
  * compute() [see outside_changed()]: if one of them differs the
  * BranchAndXSolver solves from scratch, as after a change of everything:
  * the answer of the last solve, the frontier of a solve stopped by a
  * budget and the tree kept for reoptimization [see intReoptimize and
  * intBnXIncremental] are dropped, as their bounds hold for the old values.
  * With no such ColVariable, the common case, changedvars changes nothing,
  * and so it does with changedvars == false, which guarantees that their
  * values have not changed. The inner Solver are always given
  * changedvars == true, since the BranchAndXSolver writes in the Block the
  * solutions of the nodes [see RelaxationSolver::get_true_solution()]
  * between their compute(), which a heuristic reads. */

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

 /// whether an incumbent solution is actually available
 /** A solve stopped before finding an incumbent has no solution to write.
  * bestSolution alone can still belong to an earlier solve, whose bound
  * has been reset to no_incumbent() at the start of a new exploration. */

 [[nodiscard]] bool has_var_solution( void ) override {
  return( bestSolution && ( bestBound != no_incumbent() ) );
  }

/*--------------------------------------------------------------------------*/
 /// write the current solution into the Variable of the Block
 /** Writes the best solution found, or, after new_var_solution() has
  * returned true, the solution of the pool that it has moved to. */

 void get_var_solution( Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// move to the next solution of the pool, if there is one
 /** With intMaxSol = k > 1, the BranchAndXSolver keeps, besides the best
  * solution found (the incumbent), up to k - 1 other feasible solutions of
  * the true problem, sorted by value from the best to the worst and
  * different from each other (since SMS++ 0.9.0); the first
  * get_var_solution() after compute() writes the incumbent, and each
  * new_var_solution() returning true moves to the next solution of the
  * pool, which the next get_var_solution() writes and whose value
  * get_var_value() gives, as does get_ub() for a minimization (get_lb() for
  * a maximization), the bound on the other side staying the global one.
  * False is returned when there is no other solution, i.e., always with
  * the default intMaxSol = 1, and then the current solution stays the
  * last one.
  *
  * The pool collects (i) the incumbents that a better solution has
  * replaced, (ii) the true solutions of the RelaxationSolver [see
  * RelaxationSolver::get_true_solution()] and the solutions of the
  * heuristics that do not improve the incumbent, read only if the pool
  * would keep them, and (iii) the further true solutions of a relaxation
  * [see RelaxationSolver::new_true_var_solution()] and further solutions of
  * a heuristic [see Solver::new_var_solution()]. A solution enters the pool
  * only if it is within dblRAccSol and dblAAccSol of the incumbent [see
  * set_par( double )], and, at the end of compute(), those that are not
  * within them of the global bound (of the incumbent if there is no finite
  * bound), those worse than the cutoff [see dblUpCutOff] and the one equal
  * to the incumbent are dropped; two solutions of the same value are
  * compared by writing them in turn in the Block and reading the values of
  * its ColVariable, which are then written back as they were. All the
  * solutions are feasible ones, as dblFAccSol = 0 asks, which is the only
  * value considered. Since the parallel explorations offer their solutions
  * in an order that is not deterministic, which solutions of equal value
  * are kept when the pool is full may change from one run to another.
  *
  * A compute() that finds nothing changed since a solve that has ended
  * gives back the same answer, starting again from the incumbent; the pool
  * also survives the changes as the incumbent does, its best solution
  * taking the place of an incumbent lost, whatever the exploration [see
  * intReoptimize and carry_solutions()].
  *
  * What each solution keeps, the incumbent included, is the Solution that
  * the Block (or its copy, in a parallel exploration) gives when no
  * Configuration is passed [see Block::get_Solution()], since every inner
  * Solver is asked for one with none [see
  * RelaxationSolver::get_true_solution()]: hence the one that
  * f_solution_Configuration in the BlockConfig of the Block chooses (since
  * SMS++ 0.9.0), e.g., a Solution with only some of the Variable, which
  * also bounds the memory that the pool takes. The copies of the Block are
  * given its BlockConfig [see copy_of_Block()], but its AbstractBlock
  * mirror, used when the Block gives no copy, is not, and the solutions
  * found by the workers are then ColVariableSolution. */

 [[nodiscard]] bool new_var_solution( void ) override;

/*--------------------------------------------------------------------------*/
 /// return the value of the current solution [see new_var_solution()]

 OFValue get_var_value( void ) override;

/*--------------------------------------------------------------------------*/
 /// return a lower bound on the optimal objective function value
 /** For a maximization problem the incumbent is a valid lower bound (the
  * value of the current solution of the pool, if new_var_solution() has
  * moved to one); for a minimization one it is the global relaxation bound
  * of the exploration,
  * i.e., the smallest among the relaxation bounds of the nodes left open and
  * the incumbent, which is the incumbent itself once the enumeration has been
  * completed; a node not evaluated yet has the relaxation bound of its father,
  * hence the bound is finite as soon as the root has been; after a stop by
  * a budget, the nodes left open are those of the frontier that the next
  * compute() goes on from (see "Stopping and resuming" in the class
  * description). */

 OFValue get_lb( void ) override;

/*--------------------------------------------------------------------------*/
 /// return an upper bound on the optimal objective function value
 /** The symmetric of get_lb(): the incumbent for a minimization problem (or
  * the value of the current solution of the pool), the global relaxation
  * bound (the largest among the relaxation bounds of the nodes left open
  * and the incumbent) for a maximization one. */

 OFValue get_ub( void ) override;

/*--------------------------------------------------------------------------*/
 /// number of node evaluations started by the last compute(), root included
 /** Counts each node once per evaluation, independently of the number of
  * inner solvers; reoptimization counts the frontier evaluations of this
  * solve. Nodes fenced without evaluation are excluded. Zero before the
  * first compute(), or when an unchanged problem reuses its answer. */

 [[nodiscard]] long get_evaluated_nodes( void ) const {
  return( f_evaluated_nodes.load( std::memory_order_relaxed ) );
  }

/*--------------------------------------------------------------------------*/
 /// what the last compute() has done of the frontier of the retained tree
 /** The nodes of the frontier of the retained tree that the last compute()
  * has re-seeded the search from [see intReoptimize]: how many were
  * looked at, how many of them evaluated during the re-seeding, how many
  * bounded again without being evaluated, how many of the latter fenced
  * there, and how many nodes, of the frontier or not, the lazy protocol
  * has fenced unevaluated when extracting them [see intBoundingProtocol].
  * All zero when the last compute() has not re-seeded anything. Whatever
  * the exploration, the incumbent of the previous compute() is kept when
  * the changes since leave it feasible, with its value computed again if
  * they have changed the Objective, or a solution of the pool takes its
  * place [see carry_solutions()]; incumbent says whether the exploration
  * has started from one of them. */

 struct FrontierCounts {
  /// a solution of the previous one is the incumbent, the incumbent kept or
  /// one of the pool [see carry_solutions()]
  bool incumbent = false;
  long frontier = 0;      ///< nodes of the frontier looked at
  long evaluated = 0;     ///< of them, evaluated during the re-seeding
  long shifted = 0;       ///< of them, bounded again without evaluation
  long shift_fenced = 0;  ///< of the latter, fenced without evaluation
  long lazy_fenced = 0;   ///< extracted unevaluated and fenced as such
  };

 [[nodiscard]] const FrontierCounts & get_frontier_counts( void ) const {
  return( f_frontier_counts );
  }

/*--------------------------------------------------------------------------*/
 /// where the true solutions of the last compute() come from
 /** The true solutions that the RelaxationSolver have given in the last
  * compute(), counted by their source [see
  * RelaxationSolver::get_true_solution_source()]: found[ s ] those of
  * source s whose value has been read (the solution of the relaxation, its
  * rounding or a heuristic, eNoTrueSolution never), and taken[ s ] those of
  * them that have become the incumbent, i.e., that have bettered the one
  * there was (that of a worker in the schemes, see intTreeExplorer). Their
  * sum over s is thus the number of times that the incumbent has been
  * replaced by a RelaxationSolver, the :ChangeSolver heuristics apart. In
  * the parallel explorations the counts depend on the order in which the
  * workers meet the solutions. All zero before the first compute(), or
  * when an unchanged problem reuses its answer. */

 struct IncumbentSources {
  /// the true solutions read, by source
  std::array< long , RelaxationSolver::eNumTrueSolutionSources > found{};
  /// of them, those that have become the incumbent, by source
  std::array< long , RelaxationSolver::eNumTrueSolutionSources > taken{};
  };

 [[nodiscard]] IncumbentSources get_incumbent_sources( void ) const {
  IncumbentSources is;
  for( int k = 0 ; k < RelaxationSolver::eNumTrueSolutionSources ; ++k ) {
   is.found[ k ] = f_sources[ k ].load( std::memory_order_relaxed );
   is.taken[ k ] = f_sources[ RelaxationSolver::eNumTrueSolutionSources + k ]
                    .load( std::memory_order_relaxed );
   }
  return( is );
  }

/*--------------------------------------------------------------------------*/
 /// what an exploration, or one of its workers, has done, for the log
 /** Gathered only when the log is set and intLogVerb >= 1, and written at
  * the end of compute(). A node is counted at each of its evaluations,
  * with the iterations of the RelaxationSolver computed for it [see
  * ThinComputeInterface::get_elapsed_iterations()], so that a Solver that
  * counts none adds 0; it is a jump when the node evaluated last by the
  * same Solver set is neither its father nor a brother, i.e., when the
  * RelaxationSolver start from the state of a node far from it. A move is
  * a repositioning of the Solver along a path of the tree, of which the
  * Changes are counted: in the schemes one before each evaluation, in the
  * other explorations the claim of a subtree by a worker, its release and
  * the moves of the serial exploration to the node extracted from the open
  * set, the step from a father to the child evaluated right after it and
  * back being part of the evaluation. setup is the time to create the copy
  * of the Block of the worker and its Solver [see createWorkerSolvers()],
  * wall the time the worker has lived; the time neither in evaluations
  * nor in moves is spent waiting for work or by the explorer. The first
  * evaluation is also given apart, since the inner Solver of a worker may
  * treat their first compute() as that of a root. */

 struct ExploreStats {
  double setup = 0;       ///< the time to create the Solver set
  long nodes = 0;         ///< the evaluations of nodes
  long iters = 0;         ///< the iterations of their RelaxationSolver
  long jumps = 0;         ///< the nodes evaluated after a far one
  double eval = 0;        ///< the time of the evaluations
  long moves = 0;         ///< the moves of the Solver
  long changes = 0;       ///< the Changes applied by them
  double move = 0;        ///< the time of the moves
  double wall = 0;        ///< the time the worker has lived
  double firstEval = 0;   ///< the time of the first evaluation
  long firstIters = 0;    ///< ... and its iterations
  const void * last = nullptr;        ///< the node evaluated last
  const void * lastFather = nullptr;  ///< ... and its father

  /// an evaluation of \p node, son of \p father (nullptr at the root),
  /// which took \p time with \p it iterations
  void evaluated( const void * node , const void * father , double time ,
                  long it ) {
   if( ! nodes++ ) {
    firstEval = time;
    firstIters = it;
    }
   iters += it;
   eval += time;
   if( father && ( last != father ) && ( lastFather != father ) )
    ++jumps;
   last = node;
   lastFather = father;
   }

  /// a move applying \p ch Changes, which took \p time
  void moved( std::size_t ch , double time ) {
   ++moves;
   changes += long( ch );
   move += time;
   }
  };

/*--------------------------------------------------------------------------*/
 /// what the last compute() did of the tree kept by the scheme explorer
 /** The counters from events to restarted are those of the repair of the
  * incremental branch-and-bound of the scheme explorer: the
  * leaves are either seeds or closed, and the bounds lost are at most the
  * leaves. The events by class are those that the Modification received
  * since the last compute() have told the tree [see SchemeSolve()]: a
  * restriction of the feasible region, an enlargement, a change of the
  * objective, or a change that may do both, which makes the bounds and the
  * incumbent unknown; an event is unlocalized when it is a restriction
  * with no test of the leaves it concerns (one not on the bounds of a
  * ColVariable) or a change of the objective with no correction of the
  * bounds, and a Modification is unclassified when it has told some event
  * but none of the rules on the bounds of a ColVariable, on the shift of a
  * Function or on the coefficients of a LinearFunction has refined it.
  * reevaluated counts the evaluations of the nodes evaluated in an earlier
  * compute(), i.e., of the seeds, apart from those of the nodes new to the
  * tree; root is the number of the nodes evaluated by the last search from
  * the root before this compute(), those evaluated when generated by the
  * eager protocol included, with which the restart compares the seeds;
  * time is that of the repair alone: the events told, the incumbent
  * checked and the repair itself, i.e., the time of compute() spent on
  * the tree out of its search. */

 struct KeptTreeRepair {
  std::size_t events = 0;       ///< the events told
  std::size_t merged = 0;       ///< ... dropped or merged by coalescing
  std::size_t leaves = 0;       ///< the leaves of the tree kept
  std::size_t seeds = 0;        ///< ... searched again
  std::size_t closed = 0;       ///< ... kept closed
  std::size_t corrected = 0;    ///< the bounds moved by a correction
  std::size_t lost = 0;         ///< the bounds made unknown
  std::size_t reopened = 0;     ///< the infeasible leaves reopened
  std::size_t dropped = 0;      ///< the feasible values dropped
  bool kept = false;            ///< the incumbent survived the changes
  bool from_leaf = false;       ///< the first incumbent is a leaf's value
  bool restarted = false;       ///< the search was from the root
  /// the times the test of an event on the bounds of a ColVariable found
  /// that a leaf is not concerned
  std::size_t excluded = 0;
  std::size_t restricted = 0;   ///< the restrictions told
  std::size_t enlarged = 0;     ///< the enlargements told
  std::size_t objective = 0;    ///< the changes of the objective told
  std::size_t invalidated = 0;  ///< the changes making bounds unknown
  std::size_t unlocalized = 0;  ///< the events with no test or correction
  std::size_t unclassified = 0; ///< the Modification no rule refined
  std::size_t reevaluated = 0;  ///< the evaluations of the seeds
  std::size_t root = 0;         ///< the nodes of the last root search
  double time = 0;              ///< the time of the repair alone
  };

 /// what the last compute() did of the tree kept by the scheme explorer,
 /// all zero if it kept none or searched from the root the first time

 [[nodiscard]] const KeptTreeRepair & get_kept_tree_repair( void ) const {
  return( f_keptRepair );
  }

/*--------------------------------------------------------------------------*/
 /// the events of BranchAndXSolver, on top of those of ThinComputeInterface

 enum event_type_BXS {
  eEveryNode = e_last_event_type ,  ///< a node is evaluated or closed
                                    /**< Called by the serial exploration
   * each time a node has been evaluated, each time one is branched upon,
   * and each time one is closed when extracted without being evaluated, so
   * that a node may be given more than once, get_node_step() describing the
   * node while the handler runs; the parallel depth-first exploration
   * calls no handler. What the handler returns is not read. */
  e_last_event_type_BXS             ///< first new event of derived classes
  };

/*--------------------------------------------------------------------------*/
 /// the events supported: those of ThinComputeInterface and eEveryNode

 [[nodiscard]] EventID max_event_number( void ) const override {
  return( e_last_event_type_BXS );
  }

/*--------------------------------------------------------------------------*/
 /// a node of the tree, as given to the handlers of eEveryNode

 struct NodeStep {
  /// what is of the node after its evaluation
  enum node_status {
   eOpen = 0 ,    ///< it can improve the incumbent: it waits to be branched
   eBranched ,    ///< it is extracted and branched upon, its children next
   ePruned ,      ///< its bound cannot improve the incumbent
   eFathomed ,    ///< its relaxation is empty
   eInteger ,     ///< closed by the incumbent its own evaluation found
   eUnresolved    ///< its evaluation is inconclusive: it is set aside
   };
  int id = 0;                    ///< the node, 0 for the root
  int parent = -1;               ///< its father, -1 for the root
  int depth = 0;                 ///< its depth, 0 for the root
  double bound = 0;              ///< its relaxation bound
  double incumbent = 0;          ///< the incumbent after its evaluation
  int status = eOpen;            ///< see node_status
  const Change * change = nullptr;  ///< what makes it from its father,
                                    ///< nullptr for the root
  };

/*--------------------------------------------------------------------------*/
 /// the node being given to the handlers of eEveryNode

 [[nodiscard]] const NodeStep & get_node_step( void ) const {
  return( f_node_step );
  }

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters of the BranchAndXSolver
 *  @{ */

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastBXSPar ) );
  }

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastBXSPar ) );
  }

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( idx_type( strLastBXSPar ) );
  }

 [[nodiscard]] idx_type get_num_vint_par( void ) const override {
  return( idx_type( vintLastBXSPar ) );
  }

 [[nodiscard]] idx_type get_num_vstr_par( void ) const override {
  return( idx_type( vstrLastBXSPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  switch( par ) {
   case( intSolveMethod ):               return( int( BestFS ) );
   case( intThreadForDifferentSolvers ): return( 1 );
   case( intBoundingProtocol ):          return( int( Eager ) );
   case( intReoptimize ):                return( 0 );
   case( intMaxNodes ):                  return( INT_MAX );
   case( intTreeExplorer ):              return( int( OwnExplorer ) );
   case( intBnXSpawnDepth ):           return( 0 );
   case( intBnXBudget ):               return( 0 );
   case( intBnXSplitShared ):          return( 0 );
   case( intBnXRaceNodes ):            return( 0 );
   case( intNodeState ):                 return( 0 );
   case( intBnXLocality ):             return( 0 );
   case( intBnXLocalityScan ):         return( 16 );
   case( intBnXLocalityLockedScan ):   return( 1 );
   case( intBnXTiesByDepth ):          return( 1 );
   case( intBnXIncremental ):          return( 0 );
   }
  return( Solver::get_dflt_int_par( par ) );
  }

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  if( par == dblBnXLocalityGap )
   return( 0.25 );
  if( par == dblPlungeQuot )
   return( Inf< double >() );
  return( Solver::get_dflt_dbl_par( par ) );
  }

 [[nodiscard]] const std::vector< int > & get_dflt_vint_par( idx_type par )
  const override {
  static const std::vector< int > none;
  if( par == vintBnXRace )
   return( none );
  return( Solver::get_dflt_vint_par( par ) );
  }

 [[nodiscard]] const std::vector< std::string > & get_dflt_vstr_par(
                                         idx_type par ) const override {
  static const std::vector< std::string > none;
  if( par == vstrWorkerBlockSolverConfigurationFile )
   return( none );
  return( Solver::get_dflt_vstr_par( par ) );
  }

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override {
  if( par == strNameOfBlockSolverConfigurationFile ) {
   static const std::string dfltRS;
   return( dfltRS );
   }
  if( par == strBnXScheme ) {
   static const std::string dfltScheme = "stealing";
   return( dfltScheme );
   }
  if( ( par == strCheckpointFile ) || ( par == strRestartFile ) ) {
   static const std::string none;
   return( none );
   }
  return( Solver::get_dflt_str_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  switch( par ) {
   case( intSolveMethod ):               return( int( solveType ) );
   case( intMaxThread ):                 return( maxThread );
   case( intThreadForDifferentSolvers ): return( maxThreadForSolvers );
   case( intBoundingProtocol ):          return( int( boundingProtocol ) );
   case( intReoptimize ):                return( reoptimize );
   case( intMaxNodes ):                  return( maxNodes );
   case( intTreeExplorer ):              return( int( treeExplorer ) );
   case( intBnXSpawnDepth ):           return( bnxSpawnDepth );
   case( intBnXBudget ):               return( bnxBudget );
   case( intBnXSplitShared ):          return( bnxSplitShared ? 1 : 0 );
   case( intBnXRaceNodes ):            return( bnxRaceNodes );
   case( intNodeState ):                 return( nodeState );
   case( intBnXLocality ):             return( bnxLocality ? 1 : 0 );
   case( intBnXLocalityScan ):         return( bnxLocalityScan );
   case( intBnXLocalityLockedScan ):   return( bnxLocalityLockedScan );
   case( intBnXTiesByDepth ):          return( bnxTiesByDepth ? 1 : 0 );
   case( intBnXIncremental ):          return( bnxIncremental ? 1 : 0 );
   case( intLogVerb ):                   return( logVerb );
   case( intMaxSol ):                    return( maxSol );
   }
  return( Solver::get_int_par( par ) );
  }

 [[nodiscard]] const std::vector< int > & get_vint_par( idx_type par )
  const override {
  if( par == vintBnXRace )
   return( bnxRace );
  return( Solver::get_vint_par( par ) );
  }

 [[nodiscard]] const std::vector< std::string > & get_vstr_par(
                                         idx_type par ) const override {
  if( par == vstrWorkerBlockSolverConfigurationFile )
   return( v_nameWorkerRS );
  return( Solver::get_vstr_par( par ) );
  }

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  switch( par ) {
   case( dblMaxTime ): return( maxTime );
   case( dblRelAcc ):  return( relAcc );
   case( dblAbsAcc ):  return( absAcc );
   case( dblUpCutOff ): return( upCutOff );
   case( dblLwCutOff ): return( lwCutOff );
   case( dblBnXLocalityGap ): return( bnxLocalityGap );
   case( dblPlungeQuot ): return( plungeQuot );
   case( dblRAccSol ): return( rAccSol );
   case( dblAAccSol ): return( aAccSol );
   }
  return( Solver::get_dbl_par( par ) );
  }

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override {
  if( par == strNameOfBlockSolverConfigurationFile )
   return( nameRS );
  if( par == strBnXScheme )
   return( bnxScheme );
  if( par == strCheckpointFile )
   return( checkpointFile );
  if( par == strRestartFile )
   return( restartFile );
  return( Solver::get_str_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intSolveMethod" )
   return( intSolveMethod );
  if( name == "intThreadForDifferentSolvers" )
   return( intThreadForDifferentSolvers );
  if( name == "intBoundingProtocol" )
   return( intBoundingProtocol );
  if( name == "intReoptimize" )
   return( intReoptimize );
  if( name == "intMaxNodes" )
   return( intMaxNodes );
  if( name == "intTreeExplorer" )
   return( intTreeExplorer );
  if( name == "intBnXSpawnDepth" )
   return( intBnXSpawnDepth );
  if( name == "intBnXBudget" )
   return( intBnXBudget );
  if( name == "intBnXSplitShared" )
   return( intBnXSplitShared );
  if( name == "intBnXRaceNodes" )
   return( intBnXRaceNodes );
  if( name == "intNodeState" )
   return( intNodeState );
  if( name == "intBnXLocality" )
   return( intBnXLocality );
  if( name == "intBnXLocalityScan" )
   return( intBnXLocalityScan );
  if( name == "intBnXLocalityLockedScan" )
   return( intBnXLocalityLockedScan );
  if( name == "intBnXTiesByDepth" )
   return( intBnXTiesByDepth );
  if( name == "intBnXIncremental" )
   return( intBnXIncremental );
  return( Solver::int_par_str2idx( name ) );
  }

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dblBnXLocalityGap" )
   return( dblBnXLocalityGap );
  if( name == "dblPlungeQuot" )
   return( dblPlungeQuot );
  return( Solver::dbl_par_str2idx( name ) );
  }

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override {
  if( name == "strNameOfBlockSolverConfigurationFile" )
   return( strNameOfBlockSolverConfigurationFile );
  if( name == "strBnXScheme" )
   return( strBnXScheme );
  if( name == "strCheckpointFile" )
   return( strCheckpointFile );
  if( name == "strRestartFile" )
   return( strRestartFile );
  return( Solver::str_par_str2idx( name ) );
  }

 [[nodiscard]] idx_type vint_par_str2idx( const std::string & name )
  const override {
  if( name == "vintBnXRace" )
   return( vintBnXRace );
  return( Solver::vint_par_str2idx( name ) );
  }

 [[nodiscard]] idx_type vstr_par_str2idx( const std::string & name )
  const override {
  if( name == "vstrWorkerBlockSolverConfigurationFile" )
   return( vstrWorkerBlockSolverConfigurationFile );
  return( Solver::vstr_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::string pars[] = { "intSolveMethod" ,
                                      "intThreadForDifferentSolvers" ,
                                      "intBoundingProtocol" ,
                                      "intReoptimize" , "intMaxNodes" ,
                                      "intTreeExplorer" ,
                                      "intBnXSpawnDepth" ,
                                      "intBnXBudget" ,
                                      "intBnXSplitShared" ,
                                      "intBnXRaceNodes" ,
                                      "intNodeState" ,
                                      "intBnXLocality" ,
                                      "intBnXLocalityScan" ,
                                      "intBnXLocalityLockedScan" ,
                                      "intBnXTiesByDepth" ,
                                      "intBnXIncremental" };
  if( ( idx >= intSolveMethod ) && ( idx < intLastBXSPar ) )
   return( pars[ idx - intSolveMethod ] );
  return( Solver::int_par_idx2str( idx ) );
  }

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  if( idx == dblBnXLocalityGap ) {
   static const std::string par = "dblBnXLocalityGap";
   return( par );
   }
  if( idx == dblPlungeQuot ) {
   static const std::string par = "dblPlungeQuot";
   return( par );
   }
  return( Solver::dbl_par_idx2str( idx ) );
  }

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override {
  if( idx == strNameOfBlockSolverConfigurationFile ) {
   static const std::string par = "strNameOfBlockSolverConfigurationFile";
   return( par );
   }
  if( idx == strBnXScheme ) {
   static const std::string par = "strBnXScheme";
   return( par );
   }
  if( idx == strCheckpointFile ) {
   static const std::string par = "strCheckpointFile";
   return( par );
   }
  if( idx == strRestartFile ) {
   static const std::string par = "strRestartFile";
   return( par );
   }
  return( Solver::str_par_idx2str( idx ) );
  }

 [[nodiscard]] const std::string & vint_par_idx2str( idx_type idx )
  const override {
  if( idx == vintBnXRace ) {
   static const std::string par = "vintBnXRace";
   return( par );
   }
  return( Solver::vint_par_idx2str( idx ) );
  }

 [[nodiscard]] const std::string & vstr_par_idx2str( idx_type idx )
  const override {
  if( idx == vstrWorkerBlockSolverConfigurationFile ) {
   static const std::string par = "vstrWorkerBlockSolverConfigurationFile";
   return( par );
   }
  return( Solver::vstr_par_idx2str( idx ) );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

 /// setter for the tree exploration strategy

 void setSolveType( SolveMethod st ) { solveType = st; }

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS ----------------------------*/
/*--------------------------------------------------------------------------*/

 /// the inner solvers of the relaxations: ( trait , Solver personality )
 /** Each inner solver is one object with two personalities [see
  * ChangeSolver.h]: the RelaxationSolver trait (branch(), apply(),
  * get_true_*()) and the Solver proper (compute(), get_lb() / get_ub()).
  * Since neither derives from the other, both pointers to the same object
  * are kept, obtained by cross-cast at creation. */
 std::vector< std::pair< RelaxationSolver * , Solver * > >
  f_RelaxationSolvers;

 /// the inner heuristic solvers: ( trait , Solver personality )
 std::vector< std::pair< ChangeSolver * , Solver * > > f_HeuristicSolvers;

 int f_state;             ///< the (current) state of the compute() process

 double bestBound;        ///< the best primal (hence feasible) bound found
 double f_open_bound;     ///< global relaxation bound of the last compute()

 /// whether the Objective of the Block is maximized [see read_sense()]
 bool f_maximizing;

 Solution * bestSolution; ///< the best solution found, valued bestBound

 /// whether bestBound is the value of bestSolution in the Objective of the
 /// Block, so that a change of the latter can value it again [see
 /// carry_solutions()]
 bool f_incEvaluable = false;

 NodeStep f_node_step;    ///< the node given to eEveryNode

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// gives the node to the handlers of eEveryNode, if there are any
 /** \p status is NodeStep::node_status, but eFathomed when the node is
  * infeasible whatever is given. */

 void node_step( ExploringNode * node , int status );

/*--------------------------------------------------------------------------*/

 /// create the inner Solver out of configurationRS
 /** Creates and ComputeConfig-ures the Solver described by the
  * BlockSolverConfig and attaches them to the Block, WITHOUT registering
  * them: the inner Solver are private to the BranchAndXSolver, which
  * owns them, drives them, and forwards them the Modification it receives
  * [see add_Modification()]; this way they never appear in the Block's
  * registered-Solver list (whose order and content belong to the user). */

 /// declare in the GlobalInformation what this search shares
 /** Declares in the GlobalInformation the Collection that the search shares
  * with its inner Solver: the reserved "hot" scalars and flags of the whole
  * cooperation [see GlobalInformation.h], i.e., the incumbent and the
  * local-fixing-allowed flag. The references to the two individual atomics
  * are cached once here, and used lock-free ever after; the incumbent starts
  * at "no incumbent", which is why this needs the Block: which infinity that
  * is depends on the sense of the Objective. Called by set_Block(), i.e.,
  * before any inner Solver is handed the GlobalInformation. */

 void initializeGlobalInformation( void ) {
  if( ! f_incumbentCell ) {   // the first Block: declare the Collection
   f_globalInfo.add_to_Universe< std::atomic< double > >(
				GlobalInformation::str_AtomicScalars );
   f_incumbentCell = &( ( * f_globalInfo.get_from_Universe<
			  std::atomic< double > >(
			   GlobalInformation::str_AtomicScalars ) )[
			    GlobalInformation::str_Incumbent ] );

   f_globalInfo.add_to_Universe< std::atomic< bool > >(
				GlobalInformation::str_AtomicFlags );
   f_lfaCell = &( ( * f_globalInfo.get_from_Universe< std::atomic< bool > >(
		     GlobalInformation::str_AtomicFlags ) )[
		      GlobalInformation::str_LocalFixingAllowed ] );
   }
  f_incumbentCell->store( no_incumbent() );
  f_lfaCell->store( true );
  }

/*--------------------------------------------------------------------------*/
 /// drop what belongs to the current Block, before attaching to another
 /** Deletes the inner Solver, the tree retained for reoptimization and the
  * best Solution, all of which refer to the current Block, and the pool of
  * the globally valid cuts that the relaxations may have created in the
  * GlobalInformation [see str_GlobalCuts]. */

 void dropInnerSolvers( void ) {
  dropWorkerSolvers();
  discardRetainedTree();
  delete bestSolution;
  bestSolution = nullptr;
  bestBound = 0;
  f_pool.reset();
  f_solCursor = -1;
  for( auto slvr : v_created ) {
   slvr->set_id();  // the identity lent [see set_id()] is taken back
   slvr->set_Block( nullptr );
   delete slvr;
   }
  v_created.clear();
  f_RelaxationSolvers.clear();
  f_HeuristicSolvers.clear();
  f_globalInfo.remove_from_Universe( str_GlobalCuts );
  }

/*--------------------------------------------------------------------------*/
 /// read the sense of the Objective of the Block into f_maximizing
 /** Called by set_Block() and at the start of compute(), so that the rest
  * reads f_maximizing, and not the Block. The Block is read under a read
  * lock, unless the identity of the Solver owns it already; the read lock
  * fails only if another entity of this thread has the Block locked, and
  * reading it in the same thread is safe all the same. */

 void read_sense( void );

/*--------------------------------------------------------------------------*/
 /// the value of the incumbent meaning that there is none
 /** The value that the incumbent has while no feasible solution has been
  * found yet: the infinity that no solution can improve upon, i.e., +INF
  * for a minimization problem and -INF for a maximization one. Any bound is
  * therefore "better" than it without any special case, and a consumer that
  * rather wants to check whether there is an incumbent at all just tests it
  * for finiteness. */

 [[nodiscard]] double no_incumbent( void ) const;

/*--------------------------------------------------------------------------*/
 /// the value that the exploration starts from as the incumbent
 /** dblUpCutOff for a minimization problem, dblLwCutOff for a maximization
  * one [see set_par( double )]: no_incumbent() when it is left at its
  * default. */

 [[nodiscard]] double start_incumbent( void ) const;

/*--------------------------------------------------------------------------*/
 /// create the per-worker private Solver sets for the parallel exploration
 /** Creates the \p K Solver sets of the workers of the parallel exploration
  * (see v_workerSolvers), so that each worker applies the branching Changes
  * to nothing but its own Solver and its own Block, and the incumbent and
  * the pool of open subtrees are the only shared state. The first worker
  * drives the inner Solver of f_Block; each of the others gets an identical
  * copy of f_Block [see copy_of_Block()] and a set of inner Solver created
  * out of configurationRS and registered to it, so that they have the
  * Modification of the copy as those of f_Block have the ones of f_Block
  * [see add_Modification()]. The Changes are applied to any of them, since
  * they identify what they change by its AbstractPath relative to the
  * Block. The copies and their Solver are owned, and they live until
  * dropWorkerSolvers(), as they do not receive the Modification of
  * f_Block. With f_stats the time to create each set is its
  * ExploreStats::setup. */

 void createWorkerSolvers( Index K ) {
  if( ! ( configurationRS && f_Block ) )
   throw( std::logic_error( "BranchAndXSolver::createWorkerSolvers: "
          "configurationRS or f_Block not set" ) );
  dropWorkerSolvers();
  v_workerSolvers.resize( K );
  if( ! K )
   return;
  v_workerSolvers[ 0 ].relaxation = f_RelaxationSolvers;
  v_workerSolvers[ 0 ].heuristic = f_HeuristicSolvers;
  for( Index w = 1 ; w < K ; ++w ) {
   auto & ws = v_workerSolvers[ w ];
   const auto born = std::chrono::steady_clock::now();
   ws.block = copy_of_Block();
   // the BlockSolverConfig of the worker, if it has one of its own [see
   // vstrWorkerBlockSolverConfigurationFile]
   const auto rs = ( w - 1 < v_workerRS.size() ) && v_workerRS[ w - 1 ] ?
                   v_workerRS[ w - 1 ] : configurationRS;
   for( Index i = 0 ; i < rs->num_ComputeConfig() ; ++i ) {
    const auto name = rs->get_SolverName( i );
    std::unique_ptr< Solver > s( Solver::new_Solver( name ) );
    if( auto cfg = rs->get_SolverConfig( i ) )
     s->set_ComputeConfig( cfg );
    pass_exclusions( s.get() , ws.block );
    auto slvr = s.release();
    ws.block->register_Solver( slvr );
    // the traits are discovered on the Solver by cross-cast [see
    // ChangeSolver.h] and kept alongside the Solver personality
    if( auto rs = dynamic_cast< RelaxationSolver * >( slvr ) ) {
     rs->set_global_information( &f_globalInfo );
     ws.relaxation.push_back( { rs , slvr } );
     }
    else if( auto hs = dynamic_cast< ChangeSolver * >( slvr ) )
     ws.heuristic.push_back( { hs , slvr } );
    else
     throw( std::invalid_argument( "BranchAndXSolver::"
            "createWorkerSolvers: the BlockSolverConfig must only "
            "describe :ChangeSolver" ) );
    }
   if( f_stats )
    ws.stats.setup = std::chrono::duration< double >(
                    std::chrono::steady_clock::now() - born ).count();
   }
  }

/*--------------------------------------------------------------------------*/
 /// give an inner Solver of \p block the sets of excluded Block
 /** Gives \p slvr, before it is attached to \p block (f_Block or a copy of
  * it), the sets of set_excluded_blocks() and set_excluded_objectives(),
  * each Block of them being, in a copy, the one in the same position of the
  * tree (the same index among the sub-Block of the same father, at every
  * level) [see excluded_in()]. */

 void pass_exclusions( Solver * slvr , Block * block ) const {
  if( ! get_excluded_blocks().empty() ) {
   const auto m = excluded_in( get_excluded_blocks() , block );
   slvr->set_excluded_blocks( & m );
   }
  if( ! get_excluded_objectives().empty() ) {
   const auto m = excluded_in( get_excluded_objectives() , block );
   slvr->set_excluded_objectives( & m );
   }
  }

/*--------------------------------------------------------------------------*/
 /// the Block of \p block in the positions of those of \p s in f_Block
 /** Returns \p s itself if \p block is f_Block; otherwise, for \p block a
  * copy of f_Block, the Block of \p block in the same position of the tree
  * as each Block of \p s in f_Block (the same index among the sub-Block of
  * the same father, at every level). The positions are found by descending
  * the sub-Block of f_Block [see Block::get_nested_Blocks()], not by
  * climbing the fathers of the Block of \p s, since a sub-Block that a
  * Solver holds for a time under a Block of its own (as LagrangianDualSolver
  * does with its components) has that Block as father while it is still a
  * sub-Block of its own father. A Block out of the tree of f_Block is left
  * out, and a copy that has no Block in that position throws
  * std::invalid_argument. */

 std::unordered_set< Block * > excluded_in(
                                     const std::unordered_set< Block * > & s ,
                                     Block * block ) const {
  if( ( block == f_Block ) || s.empty() )
   return( s );
  std::unordered_set< Block * > m;
  std::vector< Index > path;
  std::function< void( Block * ) > descend = [ & ]( Block * b ) {
   if( s.count( b ) ) {
    auto t = block;
    for( auto i : path ) {
     if( i >= t->get_number_nested_Blocks() )
      throw( std::invalid_argument( "BranchAndXSolver::excluded_in: the "
             "copy of the Block has no sub-Block where an excluded one is"
             ) );
     t = t->get_nested_Block( i );
     }
    m.insert( t );
    return;              // its sub-Block are excluded with it
    }
   for( Index i = 0 ; i < b->get_number_nested_Blocks() ; ++i )
    if( auto n = b->get_nested_Block( i ) ) {
     path.push_back( i );
     descend( n );
     path.pop_back();
     }
   };
  descend( f_Block );
  return( m );
  }

/*--------------------------------------------------------------------------*/
 /// delete the per-worker Solver sets, and the copies of the Block
 /** The Solver of the first worker are those of f_Block, and they stay;
  * what the workers have done stays in v_workerStats. */

 void dropWorkerSolvers( void ) {
  if( ! v_workerSolvers.empty() ) {
   v_workerStats.clear();
   for( const auto & ws : v_workerSolvers )
    v_workerStats.push_back( ws.stats );
   }
  for( auto & ws : v_workerSolvers )
   if( ws.block ) {
    ws.block->unregister_Solvers( true );
    delete ws.block;
    }
  v_workerSolvers.clear();
  }

/*--------------------------------------------------------------------------*/
 /// an identical copy of f_Block, for a worker of the parallel exploration
 /** The copy is the R3 Block that f_Block gives with no Configuration [see
  * Block::get_R3_Block()] or, if it gives none or throws
  * std::invalid_argument (as the default Block::get_R3_Block() does for a
  * Block with sub-Block and no base, e.g., a StochasticBlock), an
  * AbstractBlock mirroring its abstract representation [see
  * AbstractBlock::mirror()], with the weights of its Objective and of its
  * Variable, while any other exception of get_R3_Block() is thrown; a
  * Block that gives no copy and whose mirror misses something (and is
  * therefore only a relaxation of it) cannot be explored in parallel, and
  * this throws, saying why there is no R3 Block and what the mirror misses.
  * The R3 Block is built out of the data of f_Block, with no BlockConfig:
  * it is given those of f_Block and of its sub-Block, at any depth [see
  * OCRBlockConfig::get_right_BlockConfig()], before anything generates its
  * abstract representation, so that its formulation is that of f_Block
  * (e.g., the same Variable, which the Changes identify by their
  * AbstractPath, and the same Objective); the mirror already has it. The R3
  * Block is also given the weights of f_Block and of its sub-Block [see
  * Block::set_objective_weight() and Block::set_constraints_weight()],
  * which get_R3_Block() does not carry and which the mirror has, after
  * its abstract Variable are generated (since some sub-Block may only
  * appear then) and before any Solver is registered to it [see
  * copy_weights()]. The Block is read_lock()-ed with the identity of the
  * BranchAndXSolver [see Solver::id()] while the copy is made, unless it
  * owns it already, and std::runtime_error is thrown if it cannot (say, if
  * another entity of the same thread owns it). */

 [[nodiscard]] Block * copy_of_Block( void ) const {
  static const std::string _prfx = "BranchAndXSolver::copy_of_Block: ";
  static const std::string why = ", and every worker of the parallel "
   "exploration but the first needs one";
  // f_Block is read with its identity, which nobody can write meanwhile
  BlockLock lck( f_Block , f_id , true );
  if( ! lck )
   throw( std::runtime_error( _prfx + "unable to lock the Block" ) );
  Block * copy = nullptr;
  std::string no_r3 = "it gives none";
  try {
   copy = f_Block->get_R3_Block( nullptr );
   }
  catch( const std::invalid_argument & e ) {  // e.g., "with no base"
   copy = nullptr;
   no_r3 = std::string( "it throws: " ) + e.what();
   }
  if( ! copy ) {
   const std::string head = _prfx + "the Block gives no copy of itself "
    "[see Block::get_R3_Block()] (" + no_r3 + "), and its mirror ";
   auto mirror = new AbstractBlock();
   try {
    mirror->mirror( f_Block );
    }
   catch( const std::exception & e ) {
    delete mirror;
    throw( std::invalid_argument( head + "cannot be made (" + e.what()
                                  + ")" + why ) );
    }
   const auto & issues = mirror->get_mirror_issues();
   if( ! issues.empty() ) {
    std::string all = issues.front();
    for( std::size_t i = 1 ; i < issues.size() ; ++i )
     all += ", " + issues[ i ];
    delete mirror;
    throw( std::invalid_argument( head + "misses " + all + why ) );
    }
   copy = mirror;
   }
  else {        // the data of f_Block, but not yet its BlockConfig
   std::unique_ptr< BlockConfig > bc(
                          OCRBlockConfig::get_right_BlockConfig( f_Block ) );
   if( bc )
    bc->apply( copy );
   try {
    // some sub-Block may only appear when the abstract Variable are
    // generated, and their weights are given after them
    copy->generate_abstract_variables();
    copy_weights( f_Block , copy );
    }
   catch( ... ) {
    delete copy;
    throw;
    }
   }
  copy->set_objective_weight( f_Block->get_objective_weight() , eNoMod );
  copy->set_constraints_weight( f_Block->get_constraints_weight() ,
                                eNoMod );
  return( copy );
  }

/*--------------------------------------------------------------------------*/
 /// the weights of the sub-Block of \p from given to those of \p copy
 /** Gives each sub-Block of \p copy, at any depth, the weight of the
  * Objective and the constraints weight of the sub-Block of \p from in the
  * same position [see Block::set_objective_weight() and
  * Block::set_constraints_weight()], as AbstractBlock::mirror() does; the
  * two weights, when equal, are set together [see Block::set_weight()], as
  * a sub-Block that is k copies of itself has had them (say, a UnitBlock
  * replicated k times, which tells its UCBlock). It is called once the
  * abstract Variable of \p copy are generated, since some sub-Block may
  * only appear then. No Modification is issued, since no Solver is
  * registered to \p copy yet. If \p copy has not as many sub-Block as \p
  * from somewhere in the tree, std::invalid_argument is thrown when a
  * sub-Block of \p from there, or below, has a weight other than 1, which
  * \p copy could not carry. */

 static void copy_weights( const Block * from , Block * copy ) {
  const auto n = from->get_number_nested_Blocks();
  if( copy->get_number_nested_Blocks() != n ) {
   if( has_weights( from ) )
    throw( std::invalid_argument( "BranchAndXSolver::copy_weights: the "
     "copy of the Block [see Block::get_R3_Block()] has not its sub-Block, "
     "some of which have a weight other than 1, and every worker of the "
     "parallel exploration but the first needs one" ) );
   return;
   }
  for( Index i = 0 ; i < n ; ++i ) {
   const auto f = from->get_nested_Block( i );
   const auto c = copy->get_nested_Block( i );
   const double wo = f->get_objective_weight();
   const double wc = f->get_constraints_weight();
   if( wo == wc )
    c->set_weight( wo , eNoMod );
   else {
    c->set_objective_weight( wo , eNoMod );
    c->set_constraints_weight( wc , eNoMod );
    }
   copy_weights( f , c );
   }
  }

/*--------------------------------------------------------------------------*/
 /// whether a sub-Block of \p b, at any depth, has a weight other than 1

 static bool has_weights( const Block * b ) {
  for( Index i = 0 ; i < b->get_number_nested_Blocks() ; ++i ) {
   const auto f = b->get_nested_Block( i );
   if( ( f->get_objective_weight() != 1 ) ||
       ( f->get_constraints_weight() != 1 ) || has_weights( f ) )
    return( true );
   }
  return( false );
  }

/*--------------------------------------------------------------------------*/

 void applyConfigurationToSolvers( void ) {
  if( ! ( configurationRS && f_Block ) )
   throw( std::logic_error( "BranchAndXSolver::"
          "applyConfigurationToSolvers: configurationRS or f_Block not set"
          ) );
  for( Index i = 0 ; i < configurationRS->num_ComputeConfig() ; ++i ) {
   // deleted if anything throws before it is in v_created
   std::unique_ptr< Solver > made(
			 Solver::new_Solver( configurationRS->get_SolverName( i ) ) );
   auto slvr = made.get();
   if( auto cfg = configurationRS->get_SolverConfig( i ) )
    slvr->set_ComputeConfig( cfg );
   pass_exclusions( slvr , f_Block );
   slvr->set_Block( f_Block );
   if( f_log )
    slvr->set_log( f_log );
   if( f_id != this )  // the identity lent to the BranchAndXSolver
    slvr->set_id( f_id );
   v_created.push_back( slvr );
   made.release();
   // the traits are discovered on the Solver by cross-cast [see
   // ChangeSolver.h] and kept alongside the Solver personality
   if( auto rs = dynamic_cast< RelaxationSolver * >( slvr ) ) {
    rs->set_global_information( &f_globalInfo );
    f_RelaxationSolvers.push_back( { rs , slvr } );
    }
   else if( auto hs = dynamic_cast< ChangeSolver * >( slvr ) )
    f_HeuristicSolvers.push_back( { hs , slvr } );
   else
    throw( std::invalid_argument( "BranchAndXSolver::"
           "applyConfigurationToSolvers: the BlockSolverConfig must only "
           "describe :ChangeSolver" ) );
   }
  }

/*--------------------------------------------------------------------------*/
 /// parallel depth-first exploration with \p K workers
 /** Parallel depth-first exploration, used when intSolveMethod is DFS and
  * the inherited intMaxThread parameter allows more than one thread: a
  * serial ramp-up expands the tree breadth-first, the open nodes being
  * taken in the order of their discovery (FIFO), until enough open subtrees
  * exist, then \p K workers,
  * each driving its own private set of inner Solver
  * [see createWorkerSolvers()], repeatedly claim the OLDEST open subtree
  * (preserving the sequential search order, which is what keeps parallel
  * performance replicable) and explore it depth-first, sharing only the
  * incumbent (under mutex) and the pool of open subtrees.
  *
  * The distribution of work is dynamic: when the pool runs low a worker
  * DONATES one of the (eagerly evaluated, hence claimable) top-level
  * branches of its current subtree instead of exploring it, so that
  * deep-and-narrow trees keep all the workers busy; donated children hang
  * off the claimed node, which always outlives them, keeping their path
  * replayable and the final cleanup single-owner. Plain std::thread is
  * used on purpose: at this granularity (one whole subtree per claim) a
  * task framework would add nothing.
  *
  * A worker claiming a node moves its Solver there by the Changes of the
  * path from the root, with undo Changes of its own, so that any node
  * hanging off the tree can be claimed; a node not evaluated yet (left by
  * a stop) is evaluated first, from the States of its father [see
  * intNodeState]. When a budget stops the workers, what they leave (the
  * nodes of the pool, the fragments of the subtrees they were exploring
  * [see workerDFS()], the branches of the claimed nodes not explored yet
  * and the nodes whose evaluation has been interrupted) hangs off the tree,
  * which is kept with them as the frontier [see f_resumeOpen]; with
  * \p resume true there is no ramp-up, and the pool starts from the
  * frontier of the previous solve. */

 int ParallelDFSSolve( std::mutex & globalMutex , int K , bool resume );

/*--------------------------------------------------------------------------*/
 /// the exploration of the tree by the parallel branch-and-bound schemes
 /** The tree explored by the parallel branch-and-bound, by the scheme that
  * strBnXScheme names [see intTreeExplorer], with \p K workers, each
  * driving its own set of inner Solver [see createWorkerSolvers()]. A node
  * is the Change that generates it from its parent, linked to the node of
  * the parent, so that any worker can reach it: the worker moves its Solver
  * from its current node to the target one by undoing the Changes up to
  * their deepest common ancestor (with undo Changes of its own) and
  * applying those down from it. The evaluation of a node is that of the
  * other explorations [see evaluateNode()], against the incumbent that
  * the scheme gives the worker before each evaluation (by cutoff()), which
  * the worker keeps on its own together with the Solution it finds; hence,
  * the outcome is that of the scheme, also when the scheme makes it the
  * same at every run. The Solution stays in the node, and that of the
  * incumbent node is the one of the solve. With the eager bounding
  * protocol the children are evaluated when they are generated, with the
  * lazy one when they are extracted; with the eager one, a child whose
  * evaluation has found a feasible solution is given to the search even
  * when it cannot improve on that solution, and the solution is lost only
  * if the incumbent is within the tolerances of it when the child is
  * extracted.
  *
  * With intBnXIncremental, the tree is kept across compute() calls by the
  * incremental branch-and-bound of the scheme, with every child given to the
  * search (the eager protocol included) and the nodes fenced by the bound or
  * by a cutoff given to the search with their bound rather than as infeasible,
  * so that the leaves cover the region. A re-solve tells it what each
  * Modification changes [see v_changes]: one that may only shrink the region
  * is a restriction, one that may only make it grow is an enlargement, one
  * that may do both forgets the bounds and the incumbent; a change of the
  * Objective forgets the bounds, unless it cannot make the objective better
  * (lower when minimizing), it is a constant, by which the bounds move, or it
  * changes the coefficients of a LinearFunction, when the bounds move by its
  * least value over the bounds of the ColVariable at the node; both are
  * multiplied by the weight of the Objective within the Block [see
  * Block::get_objective_weight( const Block * )], which is not negative, and
  * an Objective that every RelaxationSolver ignores [see
  * Solver::is_objective_excluded() and Solver::is_excluded()] changes nothing,
  * while one that only some of them ignore forgets the bounds unless the
  * change cannot make the objective better. For a change of the coefficients,
  * and for a restriction of the bounds of a ColVariable (by a
  * OneVarConstraint), which concerns only the nodes whose bounds of it are not
  * within the new ones, each node keeps the bounds of the ColVariable of the
  * OneVarConstraint, read in the Block when it is evaluated, as a difference
  * from those of its parent [see BXBoxes in the source]; they hold until a
  * change may widen them. Any other change concerns every node. The incumbent
  * stays when the region may only grow; otherwise, its solution is checked
  * again, and it stays with its value, computed again if the Objective
  * changes, when it is still feasible after each change that may shrink the
  * region: one of a RowConstraint (a bound included) or making a Variable
  * integer by the values of the Variable, any other by the is_feasible() of
  * its Block, on the physical representation for a physical Modification,
  * which the Block has to implement; the value has to be computed out of
  * Objective that are a LinearFunction or a DQuadFunction (or none) in
  * every Block, each times its weight and the same exclusions, as checked
  * on the incumbent of the previous search. The evaluation of a node is
  * done again under the new data when the search reaches it; the scheme
  * searches again the leaves that the changes reopen, and from the root
  * when they are more than the nodes evaluated by its last search from the
  * root, those that the eager protocol evaluates as it generates them
  * included [see get_kept_tree_repair()], or when the bound of every leaf
  * is lost: then each leaf is evaluated again, about half of the nodes,
  * while the search from the root keeps the incumbent and prunes with it.
  * A Modification that the tree does not survive [see keeps_tree()], a
  * change of the sense, of the parameters of the search or of the number
  * of workers, an error and an exception discard the tree, and the search
  * starts from the root.
  *
  * The incumbent that the search starts from is the one carried by
  * compute() [see carry_solutions()], whose check and promotion are the
  * same for every exploration: a search that keeps no tree starts from it
  * as from a cutoff, and the tree kept is told it, the solution of the node
  * of its incumbent becoming a copy of it, or that its incumbent is lost. A
  * tree that has no incumbent to be given it (a new one, say) searches
  * without it, the incumbent of the GlobalInformation being the cutoff,
  * since what the inner Solver fence against the incumbent carried would be
  * taken as infeasible by a search with none, and the solution of the
  * search takes its place only if it is not worse. */

 int SchemeSolve( std::mutex & globalMutex , int K );

/*--------------------------------------------------------------------------*/
 /// throws std::invalid_argument if there is no scheme of the given name
 /// [see strBnXScheme]

 static void checkScheme( const std::string & name );

/*--------------------------------------------------------------------------*/
 /// carry the solutions of the last solve across the changes since
 /** Called by compute() before a new exploration, with no incumbent yet
  * but the cutoff [see start_incumbent()], \p old being the value of the
  * incumbent of the last solve. The incumbent and the pool [see intMaxSol]
  * are external to the tree, and they are carried in the same way whatever
  * the exploration (serial, parallel depth-first, or by the schemes,
  * keeping their tree or not), when \p carry says that it reoptimizes [see
  * intReoptimize]: each solution stays if it survives the Modification
  * since (v_changes), with its value computed again [see f_incEvaluable],
  * the incumbent only if it is better than the cutoff, and the best
  * solution of the pool takes the place of the incumbent if it is better,
  * or of the cutoff if the incumbent is lost, the incumbent, if not lost,
  * going to the pool. The incumbent so carried is bestSolution, with
  * bestBound its value, which the incumbent of the GlobalInformation is
  * set to, and FrontierCounts::incumbent says it. A change by eModAll, or
  * no \p carry, empties the pool and carries nothing. All this is done
  * before any worker exists, hence they all read the incumbent so carried
  * when they start. */

 void carry_solutions( double old , bool carry );

/*--------------------------------------------------------------------------*/
 /// delete the tree retained for reoptimization (if any) and its frontier,
 /// the frontier of a solve stopped by a budget [see f_resumeOpen], and the
 /// tree kept by the scheme explorer unless \p keepScheme [see
 /// SchemeSolve()]

 void discardRetainedTree( bool keepScheme = false );

/*--------------------------------------------------------------------------*/
 /// whether a relevant Variable has changed since the last compute()
 /** Reads the values of the relevant Variable [see compute()] kept in
  * v_outVars, and returns true if \p changedvars and one of them has
  * another value than at the last compute(). The list is kept up to date
  * by the Modification noted by note_outside(): those that add Variable to
  * a Constraint or to the Objective, an FRowConstraint added, or a new
  * Function of an FRowConstraint or of an FRealObjective (whose
  * Modification says only eModCnsCoef or eModObj), each read in a time
  * linear in what it adds. The Block is read again, by a pass over the
  * Constraint and the Objective of the Block and of its sub-Block that are
  * not excluded, linear in their nonzeros, only at the first compute()
  * after set_Block(), after a change of everything (a physical change,
  * another set of excluded Block), after a Variable or a Constraint is
  * removed or a kind of Constraint other than FRowConstraint is added, and
  * after the Modification have been inhibited, which may have lost some
  * [see inhibit_Modification()]; the Block of the problem is found by
  * descending the sub-Block [see excluded_in()]. A Variable removed from a
  * Constraint may stay in the list until then, which costs only a
  * comparison. All this is done in compute(), under the lock of the
  * Solver and a read lock of the Block (unless the identity of the
  * BranchAndXSolver owns it), never in add_Modification(), which runs in
  * the thread of who changes the Block. */

 bool outside_changed( bool changedvars );

/*--------------------------------------------------------------------------*/
 /// note an outstanding Modification for v_outVars [see outside_changed()]
 /** Called by process_outstanding_Modification() on each Modification,
  * once the GroupModification have been unpacked: it keeps those that may
  * add relevant Variable, in O( 1 ), and marks the Block to be read again
  * on a removal, as it may leave dangling a pointer of a kept one. */

 void note_outside( const sp_Mod & mod );

/*--------------------------------------------------------------------------*/
 /// forget the frontier of a solve stopped by a budget, which a change has
 /// made useless [see f_resumeOpen]
 /** The tree goes with it if it was kept only for that frontier; one that
  * is retained for reoptimization stays [see intReoptimize], without the
  * States of its nodes [see intNodeState]. */

 void dropResume( void );

/*--------------------------------------------------------------------------*/
 /// write the frontier of a solve stopped by a budget to strCheckpointFile

 void writeCheckpoint( void );

/*--------------------------------------------------------------------------*/
 /// rebuild the frontier out of strRestartFile [see f_resumeOpen]
 /** Everything is read before anything is changed: if the file cannot be
  * read, this throws and the BranchAndXSolver is as it was. */

 void readRestart( void );

/*--------------------------------------------------------------------------*/
 /// whether the time budget of the current solve is over

 [[nodiscard]] bool out_of_time( void ) const {
  return( std::chrono::steady_clock::now() >= f_deadline );
  }

/*--------------------------------------------------------------------------*/
 /// account for the nodes set aside unresolved in the global bound
 /** Improves f_open_bound with the relaxation bounds of the nodes set aside
  * unresolved in this solve [see v_unresolved], and returns true if some of
  * them can still improve the incumbent, i.e., if the solve, all the rest
  * being explored, is still not conclusive. */

 bool add_unresolved_bounds( bool minimizing );

/*--------------------------------------------------------------------------*/
 /// the depth-first subtree exploration of one worker
 /** The recursive core of one worker of ParallelDFSSolve(): a depth-first
  * exploration on the worker's own Solver set, with the shared
  * incumbent updated under \p incumbentMutex, a shared atomic node budget
  * and a wall-clock deadline. When a budget stops it, \p frag is what is
  * left of the subtree of \p currentNode, a tree of ExploringNode with no
  * father whose root owns the Change of \p currentNode: \p currentNode
  * itself, not evaluated, if the stop comes before or during its
  * evaluation, otherwise \p currentNode, evaluated, with what is left of
  * the child being explored and the branches not explored yet, not
  * evaluated; nullptr if nothing is left. \p st, if any, gets the
  * evaluations of the worker, \p father being that of \p currentNode
  * [see ExploreStats]. */

 int workerDFS( Node * currentNode , std::list< ChangeSolver * > & solvers ,
                std::vector< std::pair< RelaxationSolver * ,
                             Solver * > > & relaxation ,
                std::vector< std::pair< ChangeSolver * ,
                             Solver * > > & heuristic ,
                bool minimizing , std::mutex & incumbentMutex ,
                std::atomic< int > & nodeBdg ,
                std::chrono::steady_clock::time_point deadline ,
                int & nameCounter , ExploringNode * & frag ,
                ExploreStats * st = nullptr , const Node * father = nullptr );

/*--------------------------------------------------------------------------*/
 /// solve the tree with the exploration strategy that is set
 /** The one serial exploration: it builds the OpenList that the chosen
  * strategy asks for [see intSolveMethod and OpenList] - a LIFO stack for
  * depth-first, a FIFO queue for breadth-first, a relaxation-bound priority
  * queue for best-first, its diving variant for BestFSDive - seeds it with the
  * root (or with the frontier of the retained tree, see reseedFrontier()) and
  * hands it to the shared loop [see explore()]. The strategies differ in
  * nothing else.
  *  @param globalMutex mutex protecting the shared state of this class
  *  @param resume true to seed it with the frontier of the previous solve,
  *         stopped by a budget [see f_resumeOpen], whatever the
  *         exploration that has left it
  *  @return the sol_type [see Solver.h] of the computation */

 int treeSolve( std::mutex & globalMutex , bool resume );

/*--------------------------------------------------------------------------*/
 /// the single serial tree exploration, driven by the open-list discipline
 /** The one exploration loop shared by every (serial) strategy: it
  * repeatedly takes the next node from \p open [see OpenList], moves the
  * :ChangeSolver to it, evaluates and branches it, and pushes the surviving
  * children back into \p open; the discipline of \p open (stack / queue /
  * priority) is what makes it a depth- / breadth- / best-first search.
  * \p currentNode is where the :ChangeSolver currently sits (the root, or
  * the last re-seeded node in a reoptimization), \p retain keeps the tree
  * and its fenced frontier alive for a later reoptimization [see
  * intReoptimize]. */

 int explore( OpenList & open , std::mutex & globalMutex ,
              std::list< ChangeSolver * > * solvers , bool minimizing ,
              int & counter , ExploringNode * rootNode ,
              ExploringNode * currentNode , bool retain ,
              std::chrono::high_resolution_clock::time_point start );

/*--------------------------------------------------------------------------*/
 /// re-seed the exploration from the frontier of the retained tree
 /** Reoptimization [see intReoptimize]: instead of building a new tree, the
  * one retained by the previous solve is taken back (\p rootNode is set to
  * it) and its fenced frontier is bounded again under the new data, each
  * node being either re-fenced or re-opened into \p open; the interior of
  * the tree is NOT re-derived. When the changes cannot make the feasible
  * region grow [see Modification::may_grow_region()], e.g., when only the
  * Objective changes, no infeasible node can be un-fenced, and that part of
  * the frontier is left untouched. When the relaxation bounds of the nodes
  * stay valid [see Modification::lower_bound_stays_valid()], i.e., the
  * region may only shrink and the Objective only get worse, no node is
  * re-evaluated here: all go to \p open unevaluated with their bound, so
  * that explore() evaluates only those that can still improve the
  * incumbent when extracted, and fences the others as they are. Otherwise a
  * node is bounded again by evaluating it or, with intReoptimize == 2, by
  * shifting its bound [see RelaxationSolver::shifted_bound()], in which case
  * it is evaluated only if the new bound does not fence it, at once or when
  * it is extracted according to the bounding protocol [see
  * intBoundingProtocol]; with intReoptimize == 2 the bounds are shifted
  * first in either case, so that the nodes waiting in \p open carry the
  * tighter bound.
  *
  * The re-opened nodes are handed to \p open respecting its discipline (a
  * LIFO stack receives them in reverse), exactly as explore() does with the
  * children of a node: the frontier is sorted by the relaxation bound of the
  * previous solve (by the shifted one, for the nodes that have it), so that
  * whatever the strategy the most promising nodes are looked at first and
  * the incumbent warms up immediately. This is why the mechanism is
  * independent of the exploration strategy: the order in which the frontier
  * is re-explored is entirely a matter of \p open.
  *
  * \p currentNode is left where the :ChangeSolver actually sit, which on
  * success is the last re-evaluated node and on failure is \p rootNode.
  *  @return the sol_type [see Solver.h] of the re-evaluation */

 int reseedFrontier( OpenList & open , std::list< ChangeSolver * > * solvers ,
                     bool minimizing , ExploringNode * & rootNode ,
                     ExploringNode * & currentNode );

/*--------------------------------------------------------------------------*/
 /// tear down a retained / in-progress tree and its open set and frontier
 /** Besides, the global relaxation bound is set to the best among those of the
  * nodes left in the open set and of \p current, the node whose evaluation
  * (or that of a child of which) has stopped the exploration, if any: this
  * is what get_lb() / get_ub() return when the stop is due to a budget. */

 void discardTree( ExploringNode * root , OpenList & open ,
                   std::list< ChangeSolver * > * solvers ,
                   const ExploringNode * current = nullptr );

/*--------------------------------------------------------------------------*/
 /// process the outstanding Modification
 /** Processes the queued Modification and accumulates what they change
  * [see Modification::changes()] in the changes field, which tells a
  * re-solve whether the retained tree can be reused [see keeps_tree()] and
  * which part of its frontier is to be re-evaluated [see
  * reseedFrontier()]. */

 void process_outstanding_Modification( void );

/*--------------------------------------------------------------------------*/
 /// true if the retained tree is still valid under the given changes
 /** True if a tree retained across compute() calls can be reused under the
  * changes \p c, which are those of a single Modification [see
  * process_outstanding_Modification()]. It cannot when the data of some
  * Variable change, when Variable or Constraint are removed or when some
  * Variable becomes continuous, since the branching Changes of the tree,
  * which act on the Variable and on the Constraint, may then undo the
  * change, act on something that is no longer there or no longer cover the
  * region (x <= 0 and x >= 1 leave out ( 0 , 1 )). It can under anything
  * else, which is a relaxation (added Variable, enlarged sides) or a
  * restriction (added Constraint, Variable becoming integer, shrunk sides)
  * of the problem that the re-evaluation of the fenced frontier takes care
  * of [see reseedFrontier()]: the infeasible nodes are re-evaluated only
  * when the region may grow. A physical Modification that does not say
  * what it changes of the model counts as changing anything. */

 static bool keeps_tree( Modification::ModConcern c );

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE FIELDS ------------------------------*/
/*--------------------------------------------------------------------------*/

 SolveMethod solveType;       ///< chosen method to explore the tree

 int maxThreadForSolvers;     ///< max threads for solvers at each node

 BoundingProtocol boundingProtocol;  ///< when a node is evaluated (see
                                     ///< intBoundingProtocol)

 int maxThread;               ///< workers of the parallel tree exploration

 int logVerb;                 ///< the verbosity of the log (see intLogVerb)

 int reoptimize;              ///< retain the tree to reoptimize (see
                              ///< intReoptimize / treeSolve())

 int maxNodes;                ///< node budget of a solve (see intMaxNodes)

 TreeExplorer treeExplorer;   ///< who explores the tree (see
                              ///< intTreeExplorer)

 /// the inherited dblMaxTime [see set_par( double )]
 double maxTime = Inf< double >();

 /// the inherited dblRelAcc [see set_par( double )]
 double relAcc = 1e-6;

 /// the inherited dblAbsAcc [see set_par( double )]
 double absAcc = Inf< double >();

 /// the inherited dblUpCutOff [see set_par( double )]
 double upCutOff = Inf< double >();

 /// the inherited dblLwCutOff [see set_par( double )]
 double lwCutOff = - Inf< double >();

 /// the inherited intMaxSol [see set_par( int )]
 int maxSol = 1;

 /// the inherited dblRAccSol [see set_par( double )]
 double rAccSol = Inf< double >();

 /// the inherited dblAAccSol [see set_par( double )]
 double aAccSol = Inf< double >();

 /// the solutions kept besides the incumbent [see intMaxSol], whose type
 /// only the source knows, nullptr if intMaxSol <= 1
 std::shared_ptr< void > f_pool;

 /// the solution that get_var_solution() writes: -1 for the incumbent, k
 /// for the k-th one of the pool [see new_var_solution()]
 long f_solCursor = -1;

 /// the global information shared with the relaxations
 /** The GlobalInformation handed to every relaxation: the reserved hot
  * scalars / flags (incumbent, local-fixing-allowed), declared by
  * initializeGlobalInformation(), plus whatever the relaxations put there
  * themselves (say, the pool of the globally valid cuts, see
  * str_GlobalCuts). The individual atomics are reached through the
  * references cached below. */
 GlobalInformation f_globalInfo;

 /// the cached reference to the atomic incumbent cell
 /** Mirrors bestBound: every improvement of the incumbent is store()-d
  * here too, which is how the relaxations see it lock-free [see
  * GlobalInformation::str_Incumbent]; not finite when no feasible solution
  * has been found yet [see no_incumbent()]. nullptr until set_Block(). */
 std::atomic< double > * f_incumbentCell;

 /// the cached reference to the atomic local-fixing-allowed flag
 /** Set by each compute(), which is where it is known whether the tree is
  * being retained across re-solves [see intReoptimize]. nullptr until
  * set_Block(). */
 std::atomic< bool > * f_lfaCell;

 /// the root of the tree retained for reoptimization, or kept for the
 /// frontier of a solve stopped by a budget [see f_resumeOpen], nullptr if
 /// none
 ExploringNode * f_treeRoot;

 /// the open nodes of a solve stopped by a budget, leaves of the tree of
 /// f_treeRoot, in the order in which they are to be explored, empty if
 /// there is none: the frontier that the next compute() goes on from if
 /// nothing has changed in between [see compute()]
 std::vector< ExploringNode * > f_resumeOpen;

 /// whether the tree of f_treeRoot is kept only for f_resumeOpen, rather
 /// than retained for reoptimization [see intReoptimize]
 bool f_resumeOnly = false;

 /// what the last re-solve of the tree kept by the scheme explorer has
 /// done [see get_kept_tree_repair()]
 KeptTreeRepair f_keptRepair;

 /// the tree kept by the scheme explorer for reoptimization
 /// [see intBnXIncremental and SchemeSolve()], whose type only the source
 /// knows, nullptr if none
 std::shared_ptr< void > f_schemeTree;

 /// the outstanding Modification that the tree survives [see keeps_tree()],
 /// those in a GroupModification one by one, in the order in which they
 /// came, which SchemeSolve() tells the tree it keeps
 std::vector< sp_Mod > v_changes;

 /// node evaluations in the current compute(), also shared by DFS workers
 std::atomic< long > f_evaluated_nodes{ 0 };

 /// whether compute() is running, when the Modification come from the
 /// inner Solver, also from the threads of the workers [see
 /// add_Modification()]
 std::atomic< bool > f_computing{ false };

 /// what the current compute() does of the frontier [see
 /// get_frontier_counts()]
 FrontierCounts f_frontier_counts;

 /// the true solutions of the current compute() by source, those read and
 /// then those taken as the incumbent, which the workers share [see
 /// get_incumbent_sources()]
 std::array< std::atomic< long > ,
             2 * RelaxationSolver::eNumTrueSolutionSources > f_sources{};

 /// whether the current compute() gathers ExploreStats [see intLogVerb]
 bool f_stats = false;

 /// what the serial exploration, or the ramp-up of the parallel
 /// depth-first one, of the current compute() has done
 ExploreStats f_serialStats;

 /// the time of the ramp-up of the parallel depth-first exploration, < 0
 /// if the current compute() has none
 double f_rampTime = -1;

 /// what the workers of the current compute() have done, kept when their
 /// Solver sets go [see dropWorkerSolvers()]
 std::vector< ExploreStats > v_workerStats;

 /// the node evaluations of the last serial solve from scratch, against
 /// which a retained frontier to re-evaluate is weighed [see treeSolve()]
 long f_scratchNodes = 0;

 /// residual node budget of the current solve (from intMaxNodes), consumed
 /// by the exploration
 int nodeBudget;

 /// residual time budget of the current solve (from the inherited
 /// dblMaxTime), consumed by the exploration
 double timeBudget;

 /// the time by which the current solve has to end, max() if none
 std::chrono::steady_clock::time_point f_deadline =
  std::chrono::steady_clock::time_point::max();

 double relTol;   ///< the inherited dblRelAcc, cached at compute() start

 double absTol;   ///< the inherited dblAbsAcc, cached at compute() start

 std::string nameRS;          ///< name of the BlockSolverConfig file

 std::string bnxScheme = "stealing";  ///< the scheme (see
                                      ///< strBnXScheme)

 int bnxSpawnDepth = 0;  ///< see intBnXSpawnDepth

 int bnxBudget = 0;      ///< see intBnXBudget

 bool bnxSplitShared = false;  ///< see intBnXSplitShared

 int bnxRaceNodes = 0;   ///< see intBnXRaceNodes

 int nodeState = 0;        ///< see intNodeState

 std::string checkpointFile;  ///< see strCheckpointFile

 std::string restartFile;     ///< see strRestartFile

 /// whether the next compute() reads restartFile [see strRestartFile]
 bool f_restartPending = false;

 bool bnxLocality = false;    ///< see intBnXLocality

 int bnxLocalityScan = 16;    ///< see intBnXLocalityScan

 int bnxLocalityLockedScan = 1;  ///< see intBnXLocalityLockedScan

 bool bnxTiesByDepth = true;  ///< see intBnXTiesByDepth

 bool bnxIncremental = false;  ///< see intBnXIncremental

 double bnxLocalityGap = 0.25;  ///< see dblBnXLocalityGap

 std::vector< int > bnxRace;  ///< see vintBnXRace

 double plungeQuot = Inf< double >(); ///< see dblPlungeQuot

 BlockSolverConfig * configurationRS;  ///< the inner BlockSolverConfig

 /// the names of vstrWorkerBlockSolverConfigurationFile
 std::vector< std::string > v_nameWorkerRS;

 /// the BlockSolverConfig of vstrWorkerBlockSolverConfigurationFile, owned,
 /// nullptr for an empty name
 std::vector< BlockSolverConfig * > v_workerRS;

 /// the (private) inner Solver created out of configurationRS, owned
 std::vector< Solver * > v_created;

 /// the private Solver set of one worker of the parallel exploration
 /** The Block the Solver are registered to, a copy of f_Block, is owned
  * together with them; none for the first worker, which drives the inner
  * Solver of f_Block [see createWorkerSolvers()]. */
 struct WorkerSolvers {
  std::vector< std::pair< RelaxationSolver * , Solver * > > relaxation;
  std::vector< std::pair< ChangeSolver * , Solver * > > heuristic;
  Block * block = nullptr;           ///< the copy of f_Block, owned
  ExploreStats stats;                ///< what the worker has done
  };

 /// the per-worker Solver sets [see createWorkerSolvers()]
 std::vector< WorkerSolvers > v_workerSolvers;

 /// what the outstanding Modification change [see Modification::changes()],
 /// 0 if there are none
 Modification::ModConcern changes;

 /// the relevant Variable [see compute()], each with its value at the last
 /// compute(), once per term [see outside_changed()]
 std::vector< std::pair< const ColVariable * , double > > v_outVars;

 /// whether v_outVars has been read since the last change of the Block
 /// that may change it [see outside_changed()]
 bool f_outRead = false;

 /// the Block of the problem at the last reading of v_outVars: f_Block and
 /// its sub-Block that are not excluded [see outside_changed()]
 std::unordered_set< const Block * > f_outTree;

 /// the Modification, noted by note_outside(), that may give the
 /// Constraint or the Objective new relevant Variable, read at the next
 /// compute() [see outside_changed()]
 std::vector< sp_Mod > v_outMods;

 /// nodes pruned as sub-optimal, to be revisited on an objective change
 std::list< ExploringNode * > subOptimalNodes;

 /// nodes pruned as infeasible, to be revisited on a r.h.s. change
 std::list< ExploringNode * > infeasibleNodes;

 /// the relaxation bounds of the nodes set aside unresolved in this solve
 /** A node whose interrupted relaxation provides no usable branching
  * solution and cannot be fenced is set aside. Its bound (that of its father,
  * if its own evaluation has not improved it) is kept here, so that the
  * bound of the whole solve accounts for the part of the region that it
  * covers [see add_unresolved_bounds()]. Written under the incumbent mutex
  * by the workers of the parallel exploration. */
 std::vector< double > v_unresolved;
 std::atomic< double > f_fenced_bound{ 0 };
 void record_fenced( double bound , bool minimizing ) {
  double previous = f_fenced_bound.load( std::memory_order_relaxed );
  while( ( minimizing ? bound < previous : bound > previous ) &&
	 ! f_fenced_bound.compare_exchange_weak(
	   previous , bound , std::memory_order_relaxed ) ) {
   }
  }
 int f_unresolved_status = Solver::kLowPrecision;
 void record_unresolved( double bound , int status ) {
  // that of the first node, unless a later one has run out of time, which
  // is then why the solve has not resolved them [see compute_by()]
  if( v_unresolved.empty() || ( status == Solver::kStopTime ) )
   f_unresolved_status = status;
  v_unresolved.push_back( bound );
  }

 SMSpp_insert_in_factory_h;   // insert BranchAndXSolver in the factory

/*--------------------------------------------------------------------------*/

 };  // end( class( BranchAndXSolver ) )

/*--------------------------------------------------------------------------*/
/*----------------------- FUNCTIONS OF THE NODES ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the RelaxationSolver as a BranchEstimator, nullptr if it is not one
/** A dynamic_cast that fails, which is the case of most RelaxationSolver,
 * walks the whole hierarchy of the class comparing the names of the types,
 * when their type_info are not merged across shared libraries; asked at
 * every node, it costs as much as the node of a cheap relaxation. The
 * dynamic type found last not to be a BranchEstimator is therefore kept,
 * for each thread, and a RelaxationSolver of that type is answered with no
 * cast. */

inline BranchEstimator * branch_estimator( RelaxationSolver * solver )
{
 thread_local const std::type_info * none = nullptr;
 const std::type_info * type = & typeid( * solver );
 if( type == none )
  return( nullptr );
 auto be = dynamic_cast< BranchEstimator * >( solver );
 if( ! be )
  none = type;
 return( be );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASS Node --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a node of the Branch-and-Bound tree
/** A Node of the enumeration tree is identified by the Change that leads to
 * it from its parent; it also holds the (undo) Change to return to the
 * parent, the Changes generating its children (see obtainBranchList()) and
 * its relaxation bound. The Node owns all these Change. */

class Node {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
 /// constructor
 /** @param change the Change to apply to reach this node from its parent
  *  @param nodeName name of the node (debugging purposes only) */

 Node( Change * change , int nodeName = 0 )
  : bound( - Inf< double >() ) ,
    estimate( std::numeric_limits< double >::quiet_NaN() ) ,
    f_change( change ) , toFather( nullptr ) , branches() ,
    f_infeasible( false ) , f_evaluated( false ) , name( nodeName ) {}

/*--------------------------------------------------------------------------*/
 /// destructor: deletes the owned Changes

 virtual ~Node() {
  delete f_change;
  delete toFather;
  for( auto ch : branches )
   delete ch;
  }

/*--------------------------------------------------------------------------*/

 /// return the value of the relaxation bound
 double get_bound( void ) const { return( bound ); }

 /// set the value of the relaxation bound
 void set_bound( double db ) { bound = db; }

 /// return the estimate of the best value under the node, NaN if none
 /** The estimate that the RelaxationSolver that branched the parent gave of
  * this node [see BranchEstimator]. */
 double get_estimate( void ) const { return( estimate ); }

 /// set the estimate of the best value under the node
 void set_estimate( double e ) { estimate = e; }

 /// the key of the node in a best-estimate search
 /** Its estimate, but never better than its bound (the bound itself if it
  * has no estimate), in the sense \p minimizing. */
 double estimate_key( bool minimizing ) const {
  if( std::isnan( estimate ) )
   return( bound );
  return( minimizing ? std::max( estimate , bound )
                     : std::min( estimate , bound ) );
  }

 /// return the Change that leads to this node
 Change * get_f_change( void ) const { return( f_change ); }

 /// give up the Change that leads to this node, which the caller now owns
 Change * release_f_change( void ) {
  auto c = f_change;
  f_change = nullptr;
  return( c );
  }

 /// the States to give the RelaxationSolver before this node is evaluated,
 /// those of its father, nullptr if none [see
 /// BranchAndXSolver::intNodeState]
 const std::shared_ptr< const NodeStates > & get_warm( void ) const {
  return( f_warm );
  }

 /// set the States to give before this node is evaluated
 void set_warm( std::shared_ptr< const NodeStates > w ) {
  f_warm = std::move( w );
  }

 /// the States saved after the evaluation of this node, for its children
 const std::shared_ptr< const NodeStates > & get_saved( void ) const {
  return( f_saved );
  }

 /// set the States saved after the evaluation of this node
 void set_saved( std::shared_ptr< const NodeStates > s ) {
  f_saved = std::move( s );
  }

 /// take the States saved after the evaluation of this node, which no
 /// longer has them
 std::shared_ptr< const NodeStates > take_saved( void ) {
  return( std::move( f_saved ) );
  }

 /// drop both the States of this node
 void forget_states( void ) {
  f_warm.reset();
  f_saved.reset();
  }

 /// return the Change to undo to return to the parent node
 Change * get_toFather( void ) const { return( toFather ); }

 /// set the Change to undo to return to the parent node
 void set_toFather( Change * tf ) { toFather = tf; }

 /// return the name of the node (debugging purposes only)
 int get_name( void ) const { return( name ); }

 /// initialize the relaxation bound to the appropriate infinity
 void initializeBound( bool minimizing ) {
  bound = minimizing ? - Inf< double >() : Inf< double >();
  f_infeasible = false;
  f_evaluated = false;
  }

 /// whether the node was found infeasible (its relaxation has no solution)
 bool is_infeasible( void ) const { return( f_infeasible ); }

 /// record that the node is infeasible
 void set_infeasible( bool i ) { f_infeasible = i; }

 /// whether the inner Solver have already been run on this node
 /** Tells whether the node has already been evaluated, i.e., whether its
  * relaxation bound and branching Changes are those of the inner Solver rather
  * than the ones it inherited when it was created; this is what makes the
  * lazy bounding protocol [see BranchAndXSolver::intBoundingProtocol] never
  * evaluate a node twice. */

 bool is_evaluated( void ) const { return( f_evaluated ); }

 /// record that the inner Solver have been run on this node
 void set_evaluated( bool e ) { f_evaluated = e; }

 /// have the given RelaxationSolver produce the branching Changes
 /** The Changes produced by a previous evaluation, those not yet handed to
  * a child (whose entries are nullptr), are deleted; the estimates of the
  * children are taken too, if the RelaxationSolver gives them [see
  * BranchEstimator], and kept only if there is one per Change. */
 void obtainBranchList( RelaxationSolver * solver ) {
  for( auto ch : branches )
   delete ch;
  branches = solver->branch();
  estimates.clear();
  if( auto be = branch_estimator( solver ) ) {
   estimates = be->branch_estimates();
   if( estimates.size() != branches.size() )
    estimates.clear();
   }
  }

 /// return the Changes generating the children of this node
 std::vector< Change * > & getBranches( void ) { return( branches ); }

 /// forget the estimates of the children, once they have been handed to
 /// them or when the branching Changes no longer match them
 void clear_estimates( void ) { estimates.clear(); }

 /// the estimate of the child generated by the i-th branching Change, NaN
 /// if none [see obtainBranchList()]
 double child_estimate( std::size_t i ) const {
  return( i < estimates.size() ? estimates[ i ]
                               : std::numeric_limits< double >::quiet_NaN() );
  }

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 double bound;     ///< value of the relaxation bound at this node

 double estimate;  ///< estimate of the best value under it, NaN if none

 Change * f_change;     ///< the Change to reach this node from the parent

 Change * toFather;     ///< the (undo) Change to return to the parent

 /// the Changes to reach each child from this node
 std::vector< Change * > branches;

 /// the estimates of the children, one per Change of branches, or none
 std::vector< double > estimates;

 bool f_infeasible;     ///< whether the node's relaxation has no solution

 bool f_evaluated;      ///< whether the inner Solver have been run here

 /// the States of the father, to give before evaluating this node
 std::shared_ptr< const NodeStates > f_warm;

 /// the States after the evaluation of this node, for its children
 std::shared_ptr< const NodeStates > f_saved;

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 int name;              ///< name of the node, debugging purposes only

/*--------------------------------------------------------------------------*/

 };  // end( class( Node ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS DFSNode ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the Node used by the workers of the parallel depth-first exploration
/** In the recursive depth-first exploration of the workers of
 * ParallelDFSSolve() no explicit tree structure is needed (the recursion
 * stack is the path to the root), so a DFSNode is just a plain Node. */

class DFSNode : public Node {

 public:

 /// constructor, see Node::Node()

 DFSNode( Change * change , int nodeName = 0 ) : Node( change , nodeName ) {}

 ~DFSNode() override = default;   ///< destructor

 };  // end( class( DFSNode ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS ExploringNode ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the Node used in the breadth-first / best-first explorations
/** An ExploringNode also knows its parent and children, so that the
 * :ChangeSolver can be moved between two arbitrary nodes of the tree (see
 * moveBetweenNodes()) by climbing up and down along the joining path. */

class ExploringNode : public Node {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
 /// constructor
 /** @param change the Change to apply to reach this node from its parent
  *  @param parent pointer to the parent node
  *  @param depth depth of the node in the tree
  *  @param nodeName name of the node (debugging purposes only) */

 ExploringNode( Change * change , ExploringNode * parent , int depth ,
                int nodeName = 0 )
  : Node( change , nodeName ) , f_children() , level( depth ) ,
    parent( parent ) {}

 /// destructor: deletes the owned certificates

 ~ExploringNode() override { clear_certificates(); }

/*--------------------------------------------------------------------------*/

 /// getter for the level of the node
 int get_level( void ) const { return( level ); }

 /// setter for the level of the node
 void set_level( int l ) { level = l; }

 /// getter for the parent node
 ExploringNode * get_parent( void ) const { return( parent ); }

 /// setter for the parent node
 void set_parent( ExploringNode * p ) { parent = p; }

 /// getter for the children nodes
 std::vector< ExploringNode * > & get_children( void ) {
  return( f_children );
  }

 /// the certificates of the bound of the node, one per RelaxationSolver
 /** The certificates [see RelaxationSolver::get_bound_certificate()] that
  * the RelaxationSolver have given of the bound of the node, in their
  * order, nullptr for those that have given none; empty if none has been
  * asked. They are owned by the node, and only kept for the nodes of the
  * frontier of a retained tree [see BranchAndXSolver::intReoptimize],
  * each one for as long as it refers to the data of the last solve. */
 std::vector< BoundCertificate * > & get_certificates( void ) {
  return( f_certs );
  }

 /// replace the certificates of the bound of the node
 void set_certificates( std::vector< BoundCertificate * > && certs ) {
  clear_certificates();
  f_certs = std::move( certs );
  }

 /// delete the certificates of the bound of the node
 void clear_certificates( void ) {
  for( auto c : f_certs )
   delete c;
  f_certs.clear();
  }

/*--------------------------------------------------------------------------*/
 /// move the given :ChangeSolver between two nodes of the tree
 /** Moves the given :ChangeSolver from \p sourceNode to \p destNode by
  * applying, along the path joining them, the undo Changes (climbing up
  * from the source to the common ancestor) and then, top-down, the node
  * Changes (descending from the common ancestor to the destination). The
  * nodes to descend are collected bottom-up in a buffer of the thread, which
  * is taken for the call, so that a move costs no allocation.
  *
  * @return the number of the arcs of the path, i.e., of the Changes applied
  *         to each :ChangeSolver */

 static std::size_t moveBetweenNodes( ExploringNode * sourceNode ,
                                      ExploringNode * destNode ,
                                      std::list< ChangeSolver * > * solvers ) {
  thread_local std::vector< ExploringNode * > buffer;
  std::vector< ExploringNode * > toDescend;
  toDescend.swap( buffer );
  toDescend.clear();
  std::size_t up = 0;
  // a single solver, the most frequent case, is called with no walk of the
  // list for each step
  ChangeSolver * const only = ( solvers->size() == 1 ) ? solvers->front()
                                                       : nullptr;
  const auto climb = [ & ]( ExploringNode * node ) {
   if( only )
    only->apply( node->toFather , false );
   else
    for( const auto s : *solvers )
     s->apply( node->toFather , false );
   ++up;
   return( node->parent );
   };
  while( sourceNode->level != destNode->level ) {
   if( sourceNode->level > destNode->level )
    sourceNode = climb( sourceNode );
   else {
    toDescend.push_back( destNode );
    destNode = destNode->parent;
    }
   }
  while( sourceNode != destNode ) {
   sourceNode = climb( sourceNode );
   toDescend.push_back( destNode );
   destNode = destNode->parent;
   }
  // descending, the first solver produces the undo Change of any node that
  // does not have one yet, which is how a node entered for the first time
  // gets it [see BranchAndXSolver::intBoundingProtocol: a node evaluated
  // lazily is created without the solvers ever descending into it]
  for( auto it = toDescend.rbegin() ; it != toDescend.rend() ; ++it ) {
   auto node = *it;
   if( only ) {
    if( node->toFather )
     only->apply( node->f_change , false );
    else
     node->set_toFather( only->apply( node->f_change , true ) );
    continue;
    }
   bool modified = false;
   for( const auto s : *solvers ) {
    if( ( ! modified ) && ( ! node->toFather ) )
     node->set_toFather( s->apply( node->f_change , true ) );
    else
     s->apply( node->f_change , false );
    modified = true;
    }
   }
  const std::size_t steps = up + toDescend.size();
  toDescend.swap( buffer );
  return( steps );
  }

/*--------------------------------------------------------------------------*/
 /// whether prune_away() can prune the node, the :ChangeSolver being on
 /// the node \p at
 /** The pruning of an open node deletes it and the ancestors it leaves
  * childless, the root excepted; it can be done without the :ChangeSolver
  * if none of them is the node they are on. */

 static bool can_prune_away( const ExploringNode * node ,
                             const ExploringNode * at ) {
  if( ( node == at ) || ( ! node->parent ) )
   return( false );
  for( auto p = node->parent ; p->parent && ( p->f_children.size() == 1 ) ;
       p = p->parent )
   if( p == at )
    return( false );
  return( true );
  }

/*--------------------------------------------------------------------------*/
 /// prune an open node that the :ChangeSolver are not on, not moving them
 /** Deletes \p node and, recursively, any ancestor left childless, the root
  * excepted, as prune() does, but applying no undo Change, the :ChangeSolver
  * being elsewhere [see can_prune_away()]. */

 static void prune_away( ExploringNode * node ) {
  for( ; ; ) {
   ExploringNode * parentNode = node->parent;
   auto & children = parentNode->get_children();
   children.erase( std::remove( children.begin() , children.end() , node ) ,
                   children.end() );
   auto & branches = parentNode->getBranches();
   branches.erase( std::remove( branches.begin() , branches.end() ,
                                node->get_f_change() ) , branches.end() );
   delete node;
   if( ( ! parentNode->get_children().empty() ) || ( ! parentNode->parent ) )
    return;
   node = parentNode;
   }
  }

/*--------------------------------------------------------------------------*/
 /// prune the node, recursively pruning any parent left childless
 /** Prunes \p nodeToPrune, moving the :ChangeSolver to its parent; if the
  * parent is left with no children it is recursively pruned as well.
  *  @return the node the :ChangeSolver is left at, i.e., the parent of the
  *          last pruned node */

 static ExploringNode * prune( ExploringNode * nodeToPrune ,
                               std::list< ChangeSolver * > * solvers ) {
  ExploringNode * parentNode = nodeToPrune->get_parent();
  if( nodeToPrune->get_toFather() )
   for( const auto s : *solvers )
    s->apply( nodeToPrune->get_toFather() , false );
  auto & children = parentNode->get_children();
  children.erase( std::remove( children.begin() , children.end() ,
                               nodeToPrune ) , children.end() );
  auto & branches = parentNode->getBranches();
  branches.erase( std::remove( branches.begin() , branches.end() ,
                               nodeToPrune->get_f_change() ) ,
                  branches.end() );
  delete nodeToPrune;
  if( parentNode->get_children().empty() && parentNode->get_parent() )
   return( prune( parentNode , solvers ) );
  return( parentNode );
  }

/*--------------------------------------------------------------------------*/
 /// prune a node the :ChangeSolver have never descended into
 /** Prunes \p nodeToPrune, and recursively any parent left childless, as
  * prune() does, while the :ChangeSolver sit at \p current, another node of
  * the tree: they are moved straight from \p current to the parent of the
  * last pruned node, without descending into \p nodeToPrune.
  *  @return the node the :ChangeSolver is left at */

 static ExploringNode *
 pruneUnvisited( ExploringNode * nodeToPrune , ExploringNode * current ,
		 std::list< ChangeSolver * > * solvers ) {
  // the topmost node that prune() deletes along with nodeToPrune
  auto top = nodeToPrune;
  for( ; ; ) {
   auto parentNode = top->get_parent();
   if( ! parentNode->get_parent() )
    break;
   auto & ch = parentNode->get_children();
   if( ! ( ch.empty() || ( ( ch.size() == 1 ) && ( ch.front() == top ) ) ) )
    break;
   top = parentNode;
   }
  moveBetweenNodes( current , top->get_parent() , solvers );
  std::list< ChangeSolver * > none;  // the solvers are already there
  return( prune( nodeToPrune , &none ) );
  }

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 std::vector< ExploringNode * > f_children;  ///< the children nodes

 /// the certificates of the bound, see get_certificates()
 std::vector< BoundCertificate * > f_certs;

 int level;                                ///< level of the node in the tree

 ExploringNode * parent;                   ///< pointer to the parent node

/*--------------------------------------------------------------------------*/

 };  // end( class( ExploringNode ) )

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASS OpenList ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the set of open nodes of an exploration, abstracted over its discipline
/** The frontier of open nodes that a tree exploration keeps and picks the
 * next node from. Abstracting the discipline (which node comes next) behind
 * this interface lets a single exploration loop [see
 * BranchAndXSolver::explore()] serve every strategy: a LIFO stack gives
 * depth-first, a FIFO queue gives breadth-first, a priority queue ordered by
 * relaxation bound gives best-first. A new strategy is just a new OpenList. */

class OpenList {

 public:

 virtual ~OpenList() = default;

 /// whether there are no open nodes left
 [[nodiscard]] virtual bool empty( void ) const = 0;

 /// add a node to the open set
 virtual void push( ExploringNode * node ) = 0;

 /// remove and return the next node to explore
 virtual ExploringNode * pop( void ) = 0;

 /// whether the discipline is last-in first-out (a stack)
 /** Tells the exploration how to order a node's freshly generated children
  * in the open set so that the most promising one [the first returned by
  * RelaxationSolver::branch()] is explored first: a LIFO stack must receive
  * them in reverse, the other disciplines in branching order. */

 [[nodiscard]] virtual bool isLIFO( void ) const { return( false ); }

 /// the relaxation bound of the next node, if the nodes come by their bound
 /** Writes in \p bound that of the node that pop() gives next and returns
  * true if no open node has a better relaxation bound, i.e., if the list
  * gives the nodes best bound first; returns false otherwise, and for an
  * empty list. */

 [[nodiscard]] virtual bool next_bound( double & bound ) const {
  return( false );
  }

 };  // end( class( OpenList ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* BranchAndXSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------- End File BranchAndXSolver.h --------------------------*/
/*--------------------------------------------------------------------------*/
