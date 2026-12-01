/*--------------------------------------------------------------------------*/
/*--------------------- File BranchAndXSolver.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the *concrete* class BranchAndXSolver, a generic
 * Branch-and-Bound Solver built on top of the ChangeSolver / RelaxationSolver
 * concepts [see ChangeSolver.h]: the attached RelaxationSolver(s) provide
 * relaxation bounds, true solutions and the branching Changes, the attached
 * heuristic ChangeSolver(s) further primal bounds, and the enumeration tree is
 * navigated by applying (undo) Changes to the Solver. See the file-level
 * comment of BranchAndXSolver.h for an overview.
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
 * Copyright &copy by Antonio Frangioni, Filippo Magi, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <chrono>
#include <iostream>
#include <cmath>
#include <deque>
#include <memory>
#include <stack>
#include <thread>
#include <functional>
#include <condition_variable>
#include <cstdint>
#include <unordered_map>
#include <exception>
#include <mutex>

#include "BranchAndXSolver.h"

#include "Change.h"

#include "ColVariable.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "Objective.h"

#include "RowConstraint.h"

#include "PBeFS/bnb/BranchAndBoundScheme.h"

#include "PBeFS/bnb/IncrementalBranchAndBound.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register BranchAndXSolver to the Solver factory

SMSpp_insert_in_factory_cpp_0( BranchAndXSolver );

/*--------------------------------------------------------------------------*/
/*-------------------------- INTERNAL FUNCTIONS ----------------------------*/
/*--------------------------------------------------------------------------*/

/// tells if a relaxation bound cannot improve the incumbent within tolerance
/** True if \p bound cannot improve \p best by more than
 * max( absAcc , relAcc * max( | best | , 1 ) ), i.e., the node can be
 * pruned within the required optimality tolerances. */

static bool cannot_improve( double bound , double best , bool minimizing ,
                            double relAcc , double absAcc )
{
 if( std::isinf( best ) )      // no incumbent yet: everything can improve
  return( false );
 // an absAcc at its default +Inf means "not active" [see Solver::dblAbsAcc]
 const double eps = std::max( absAcc == Inf< double >() ? 0.0 : absAcc ,
                              relAcc * std::max( std::abs( best ) , 1.0 ) );
 return( minimizing ? bound >= best - eps : bound <= best + eps );
 }

/// whether \p value is strictly better than the incumbent \p best
static bool improves( double value , double best , bool minimizing )
{
 return( minimizing ? value < best : value > best );
 }

/// whether the evaluation of a node has ended inconclusively
/** True for the return codes with which a relaxation says that it has
 * neither solved nor failed (stopped by a budget of its own, or unable to
 * reach the required accuracy): the relaxation bound that the node has is
 * still valid. Results in [kOK, kError) may drive branching when the needed
 * values are available; other partial results remain unresolved when their
 * bounds cannot prune the node [see
 * BranchAndXSolver::v_unresolved]. */

static bool inconclusive( int res )
{
 return( ( res > Solver::kOK && res < Solver::kError ) ||
	  res == Solver::kLowPrecision );
 }

/// runs a function when it is destroyed by the unwinding of an exception
/** For the cleanup that only an exception needs, e.g., taking the Solver
 * back to the root when an inner Solver throws in the middle of a node; any
 * exception that the function throws is swallowed, the one unwinding being
 * the one to tell. */

template< class F >
class OnUnwind {
 public:
 explicit OnUnwind( F f ) : f_f( std::move( f ) ) ,
                            f_n( std::uncaught_exceptions() ) {}
 OnUnwind( const OnUnwind & ) = delete;
 OnUnwind & operator=( const OnUnwind & ) = delete;
 ~OnUnwind() {
  if( std::uncaught_exceptions() > f_n )
   try {
    f_f();
    }
   catch( ... ) {}
  }
 private:
 F f_f;
 int f_n;
 };

/// delete the tree of ExploringNode under \p root, \p root included

static void delete_tree( ExploringNode * root )
{
 if( ! root )
  return;
 for( auto child : root->get_children() )
  delete_tree( child );
 root->get_children().clear();
 delete root;
 }

/// delete the undo Changes of the tree under \p root, so that the first
/// descent into each node makes it again out of the data of that time

static void forget_undo( ExploringNode * root )
{
 for( auto child : root->get_children() ) {
  delete child->get_toFather();
  child->set_toFather( nullptr );
  forget_undo( child );
  }
 }

/// the time by which a solve has to end, max() if none
using Deadline = std::chrono::steady_clock::time_point;

/// run the compute() of \p s within the time left before \p deadline
/** The dblMaxTime of \p s is the smallest between its own and the time
 * left, and it gets its own back after; with no time left \p s is not run,
 * \p ran is set to false and the result is kStopTime. */

static int compute_by( Solver * s , const Deadline deadline , bool & ran )
{
 ran = true;
 if( deadline == Deadline::max() )
  return( s->compute() );
 const double left = std::chrono::duration< double >(
			    deadline - std::chrono::steady_clock::now() ).count();
 if( left <= 0 ) {
  ran = false;
  return( Solver::kStopTime );
  }
 const double own = s->get_dbl_par( Solver::dblMaxTime );
 if( own <= left )
  return( s->compute() );
 s->set_par( Solver::dblMaxTime , left );
 int z;
 try {
  z = s->compute();
  }
 catch( ... ) {
  s->set_par( Solver::dblMaxTime , own );
  throw;
  }
 s->set_par( Solver::dblMaxTime , own );
 return( z );
 }

/// the Solution corresponding to the current solution of \p slvr
/** Writes the current solution of \p slvr into its Block (under lock) and
 * returns the corresponding newly minted Solution object, whose ownership
 * is transferred to the caller. This is how a Solution is obtained from a
 * heuristic :ChangeSolver, which unlike a :RelaxationSolver [see
 * RelaxationSolver::get_true_solution()] has no way of its own to produce
 * one. */

static Solution * solution_of( Solver * slvr ,
                               Configuration * solc = nullptr )
{
 auto blck = slvr->get_Block();
 // TODO: check that lock()-ing / unlock()-ing here is appropriate
 blck->lock( slvr );
 slvr->get_var_solution( solc );
 auto sol = blck->get_Solution( solc , false );  // loaded, not empty
 blck->unlock( slvr );
 return( sol );
 }

/*--------------------------------------------------------------------------*/
/// the moves of the :ChangeSolver between two lines of the log [see logNode()]

namespace {
struct MoveStats {
 long moves = 0;            ///< the calls to moveBetweenNodes()
 std::size_t changes = 0;   ///< the arcs of their paths
 double time = 0;           ///< their time
 };
}

/*--------------------------------------------------------------------------*/
/// write on the log one line per explored node, in CSV form
/** When a log stream is set [see Solver::set_log()], each node is described
 * by one line as soon as its fate is decided (right after its evaluation,
 * whenever that happens [see BranchAndXSolver::intBoundingProtocol]), so that
 * the whole exploration can be reconstructed offline: which nodes were
 * generated, in which order they were evaluated, what their relaxation bound
 * was, how the incumbent moved, and why each node was fenced. \p evalTime is
 * the time spent evaluating this very node, \p elapsed the time since the
 * beginning of the solve; \p moves, if any, holds the moves of the
 * :ChangeSolver since the previous line, which are written and reset. */

static void logNode( std::ostream * log , int iter , ExploringNode * node ,
                     double bestBound , double elapsed , double evalTime ,
                     bool boundPruned , MoveStats * moves = nullptr )
{
 if( ! log )
  return;
 auto father = node->get_parent();
 MoveStats none;
 if( ! moves )
  moves = & none;
 ( *log ) << iter << ',' << node->get_name() << ','
	  << ( father ? father->get_name() : -1 ) << ','
	  << node->get_level() << ',' << bestBound << ','
	  << node->get_bound() << ',' << elapsed << ',' << evalTime
	  << ',' << boundPruned << ',' << node->is_infeasible() << ','
	  << moves->moves << ',' << moves->changes << ',' << moves->time
	  << std::endl;
 *moves = MoveStats();
 }

/*--------------------------------------------------------------------------*/
/// the header of the per-node CSV log [see logNode()]

static void logHeader( std::ostream * log )
{
 if( log )
  ( *log ) << "iter,node,father,level,incumbent,dualBound,"
	      "elapsedTime,evaluationTime,boundPruned,infeasible,"
	      "moves,moveChanges,moveTime" << std::endl;
 }

/*--------------------------------------------------------------------------*/
/// the status of a node after its evaluation [see BranchAndXSolver::NodeStep]
/** \p closed if it is not branched upon, \p unresolved if its evaluation is
 * inconclusive, \p found if the incumbent has improved in its evaluation. */

static int node_status( bool closed , bool unresolved , bool found )
{
 using NS = BranchAndXSolver::NodeStep;
 if( unresolved )
  return( NS::eUnresolved );
 if( ! closed )
  return( NS::eOpen );
 return( found ? NS::eInteger : NS::ePruned );
 }

/*--------------------------------------------------------------------------*/
/// initialize the common per-solve variables
/** @param solvers list to be filled with all the :ChangeSolver to drive
 *  @param f_RelaxationSolvers the relaxation solvers to insert in solvers
 *  @param f_HeuristicSolvers the heuristic solvers to insert in solvers
 *  @param minimizing set to true if the problem is a minimization one */

static void initializeVariables(
                  std::list< ChangeSolver * > * solvers ,
                  std::vector< std::pair< RelaxationSolver * ,
                               Solver * > > * f_RelaxationSolvers ,
                  std::vector< std::pair< ChangeSolver * ,
                               Solver * > > * f_HeuristicSolvers ,
                  bool & minimizing )
{
 // the RelaxationSolver branch, and with none of them there would be no
 // tree: a BlockSolverConfig of heuristics only is refused
 if( f_RelaxationSolvers->empty() )
  throw( std::logic_error( "BranchAndXSolver::initializeVariables: "
         "no RelaxationSolver, the BlockSolverConfig must describe one" ) );
 minimizing = f_RelaxationSolvers->front().second->get_Block()
                                ->get_objective_sense() == Objective::eMin;

 // the solver set moved along the tree is made of the traits (the moves
 // only ever apply() Changes)
 for( auto & p : * f_RelaxationSolvers )
  solvers->push_back( p.first );
 for( auto & p : * f_HeuristicSolvers )
  solvers->push_back( p.first );
 }

/*--------------------------------------------------------------------------*/
/// move the given :ChangeSolver down to the son node currentNode
/** The first Solver produces (and stores in the node) the undo Change, the
 * others just apply the node Change. */

static void moveSolverToSon( Node * currentNode ,
                             std::list< ChangeSolver * > * solvers )
{
 if( ! currentNode->get_f_change() )
  return;
 bool modified = false;
 for( const auto s : *solvers ) {
  if( ! modified )
   currentNode->set_toFather( s->apply( currentNode->get_f_change() ,
                                        true ) );
  else
   s->apply( currentNode->get_f_change() , false );
  modified = true;
  }
 }

/*--------------------------------------------------------------------------*/
/// move the given :ChangeSolver back to the father of currentNode

static void moveSolverToFather( Node * currentNode ,
                                std::list< ChangeSolver * > * solvers )
{
 if( currentNode->get_toFather() )
  for( const auto s : *solvers )
   s->apply( currentNode->get_toFather() , false );
 }

/*--------------------------------------------------------------------------*/
// runs every Solver's compute() concurrently [defined below]; used by the
// parallel evaluation path of computeRelaxations() / computeHeuristic()
template< typename SolverPtr >
static bool computeAllParallel( const std::vector< SolverPtr > & slvrs ,
                                std::vector< int > & zs ,
                                std::vector< char > & ran , int maxThreads ,
                                Deadline deadline );

/*--------------------------------------------------------------------------*/
/// compute the relaxations at the current node
/** Computes every RelaxationSolver at the current node, updating the node
 * relaxation bound, the branching solver, and, when a true solution improves
 * it, the incumbent bestBound / bestSol; sets \p toPrune when the node can be
 * discarded. The incumbent is given to every relaxation as its cutoff
 * (dblUpCutOff when minimizing, dblLwCutOff when maximizing), so that one
 * proven beyond it stops there: returning kCutOff, and the node is fenced by
 * bound when its certificate proves the cutoff, or kInfeasible, and the node
 * is fenced as infeasible. With \p nThreads > 1 (and no shared incumbent
 * lock) the several relaxations are computed concurrently, bit-identically to
 * the serial reduction [see computeAllParallel()].
 *  @return the sol_type [see Solver.h] of the computation */

static int computeRelaxations(
                  std::vector< std::pair< RelaxationSolver * ,
                               Solver * > > * f_RelaxationSolvers ,
                  Node * currentNode , const bool minimizing ,
                  double & bestBound , Solution * & bestSol ,
                  std::atomic< double > * incumbentCell ,
                  const Deadline deadline ,
                  bool & toPrune , RelaxationSolver * & branchSolver ,
                  double relAcc = 0 , double absAcc = 0 ,
                  int nThreads = 1 , std::mutex * incumbentMutex = nullptr )
{
 // Branching information belongs to this evaluation, never to its parent
 // or to a previously visited sibling.
 branchSolver = nullptr;
 const double incumbent = incumbentCell->load();
 const bool has_incumbent = std::isfinite( incumbent );
 for( auto & pr : *f_RelaxationSolvers )
  pr.second->set_par( minimizing ? Solver::dblUpCutOff : Solver::dblLwCutOff ,
                      incumbent );

 // Use the same validation and reduction for serial and parallel execution.
 // Never publish a solution until its certificate has been checked and the
 // Solution object has been constructed successfully.
 const auto reduce = [ & ]( RelaxationSolver * rs , Solver * s , int status ,
			    bool ran ) -> int {
  if( ! ran )
   return( status );  // No fresh certificate or solution to inspect.
  if( status == Solver::kInfeasible ) {
   currentNode->set_infeasible( true );
   currentNode->set_bound( minimizing ? Inf< double >() : -Inf< double >() );
   toPrune = true;
   return( ! currentNode->get_toFather() && ! has_incumbent
	      ? Solver::kInfeasible
	      : Solver::kOK );
   }
  if( status != Solver::kOK && ! inconclusive( status ) )
   return( status );

  const double bound = minimizing ? s->get_lb() : s->get_ub();
  if( std::isnan( bound ) )
   return( Solver::kError );
  const bool has_solution = rs->has_true_var_solution();
  const double primal =
    has_solution ? ( minimizing ? rs->get_true_ub() : rs->get_true_lb() ) : 0;
  if( has_solution ) {
   if( ! std::isfinite( primal ) )
    return( Solver::kError );
   const long double tolerance = std::max(
     static_cast< long double >( std::isfinite( absAcc ) ? absAcc : 0.0 ) ,
     static_cast< long double >( relAcc ) *
       std::max( 1.0L , std::abs( static_cast< long double >( primal ) ) ) );
   if( minimizing ? static_cast< long double >( bound ) > primal + tolerance
		  : static_cast< long double >( bound ) < primal - tolerance )
    return( Solver::kError );

   if( improves( primal , incumbentCell->load() , minimizing ) ) {
    std::unique_lock< std::mutex > guard;
    if( incumbentMutex )
     guard = std::unique_lock< std::mutex >( *incumbentMutex );
    if( improves( primal , incumbentCell->load() , minimizing ) ) {
     std::unique_ptr< Solution > candidate( rs->get_true_solution() );
     if( ! candidate )
      return( Solver::kError );
     delete bestSol;
     bestSol = candidate.release();
     bestBound = primal;
     incumbentCell->store( primal );
     }
    }
   }

  const bool better = minimizing ? bound > currentNode->get_bound()
				 : bound < currentNode->get_bound();
  if( better )
   currentNode->set_bound( bound );
  // Accept successful and recoverable statuses. A partial result still needs
  // a finite bound and a solution before it can provide branching information.
  const bool can_branch = status >= Solver::kOK && status < Solver::kError;
  const bool ready_to_branch =
    can_branch &&
    ( status == Solver::kOK ||
      ( std::isfinite( currentNode->get_bound() ) && s->has_var_solution() ) );
  if( ready_to_branch && ( better || ! branchSolver ) )
   branchSolver = rs;
  if( cannot_improve( currentNode->get_bound() , incumbentCell->load() ,
		      minimizing , relAcc , absAcc ) ) {
   toPrune = true;
   return( Solver::kOK );
   }
  if( ready_to_branch )
   return( Solver::kOK );
  // Keep an uncertified result unresolved unless its bound prunes the node.
  return( status == Solver::kCutOff ? int( Solver::kLowPrecision ) : status );
  };

 int partial_status = Solver::kOK;
 bool skipped = false;
 if( nThreads > 1 && f_RelaxationSolvers->size() > 1 && ! incumbentMutex ) {
  const auto n = f_RelaxationSolvers->size();
  std::vector< int > statuses( n , INT_MIN );
  std::vector< char > ran( n , 0 );
  if( computeAllParallel( *f_RelaxationSolvers , statuses , ran , nThreads ,
			  deadline ) )
   return( reduce( nullptr , nullptr , Solver::kInfeasible , true ) );
  for( std::size_t i = 0 ; i < n ; ++i ) {
   auto & [ rs , s ] = ( *f_RelaxationSolvers )[ i ];
   skipped = skipped || ! ran[ i ];
   const int status = reduce( rs , s , statuses[ i ] , ran[ i ] );
   if( toPrune || ( status != Solver::kOK && ! inconclusive( status ) ) )
    return( status );
   if( partial_status == Solver::kOK && status != Solver::kOK )
    partial_status = status;
   }
  }
 else {
  for( auto & [ rs , s ] : *f_RelaxationSolvers ) {
   bool ran;
   const int computed = compute_by( s , deadline , ran );
   const int status = reduce( rs , s , computed , ran );
   if( ! ran )
    return( status );
   if( toPrune || ( status != Solver::kOK && ! inconclusive( status ) ) )
    return( status );
   if( partial_status == Solver::kOK && status != Solver::kOK )
    partial_status = status;
   }
  }
 if( skipped )
  return( Solver::kStopTime );
 // One usable relaxation suffices; bounds from the others remain valid.
 return( branchSolver ? int( Solver::kOK ) : partial_status );
 }

/*--------------------------------------------------------------------------*/
/// compute the heuristics at the current node
/** Computes every heuristic ChangeSolver at the current node, updating the
 * incumbent bestBound / bestSol when improved; sets \p toPrune when the
 * node can be discarded.
 *  @return the sol_type [see Solver.h] of the computation */

static int computeHeuristic(
                  std::vector< std::pair< ChangeSolver * ,
                               Solver * > > * f_HeuristicSolvers ,
                  Node * currentNode , const bool minimizing ,
                  double & bestBound , Solution * & bestSol ,
                  std::atomic< double > * incumbentCell ,
                  const Deadline deadline , bool & toPrune ,
                  int nThreads = 1 , std::mutex * incumbentMutex = nullptr )
{
 // parallel evaluation of the (several) heuristics of this node, bit-identical
 // to the serial path below [see computeRelaxations()]
 if( ( nThreads > 1 ) && ( f_HeuristicSolvers->size() > 1 ) &&
     ( ! incumbentMutex ) ) {
  const std::size_t n = f_HeuristicSolvers->size();
  std::vector< int > zs( n , INT_MIN );   // INT_MIN: not computed (early stop)
  std::vector< char > ran( n , 0 );
  if( computeAllParallel( *f_HeuristicSolvers , zs , ran , nThreads ,
                          deadline ) ) {
   if( ! currentNode->get_toFather() )    // the root is infeasible
    return( Solver::kInfeasible );
   toPrune = true;
   return( Solver::kOK );
   }
  for( std::size_t i = 0 ; i < n ; ++i ) {
   auto & [ hs , s ] = (*f_HeuristicSolvers)[ i ];
   if( zs[ i ] != ThinComputeInterface::kOK )
    return( zs[ i ] );
   double primal_bound = minimizing ? s->get_ub() : s->get_lb();
   if( s->has_var_solution() && s->is_var_feasible() &&
       improves( primal_bound , incumbentCell->load() , minimizing ) ) {
    bestBound = primal_bound;
    incumbentCell->store( bestBound );
    delete bestSol;
    bestSol = solution_of( s );
    }
   }
  return( Solver::kOK );
  }

 // serial evaluation
 for( auto & [ hs , s ] : *f_HeuristicSolvers ) {
  bool ran;
  auto z = compute_by( s , deadline , ran );
  if( z == Solver::kInfeasible ) {
   if( ! currentNode->get_toFather() )    // the root is infeasible
    return( Solver::kInfeasible );
   toPrune = true;
   break;
   }
  if( z != ThinComputeInterface::kOK )
   return( z );

  // see if the primal bound improves
  double primal_bound = minimizing ? s->get_ub() : s->get_lb();
  if( s->has_var_solution() && s->is_var_feasible() &&
      improves( primal_bound , incumbentCell->load() , minimizing ) ) {
   std::unique_lock< std::mutex > guard;
   if( incumbentMutex )
    guard = std::unique_lock< std::mutex >( *incumbentMutex );
   if( improves( primal_bound , incumbentCell->load() , minimizing ) ) {
    bestBound = primal_bound;
    incumbentCell->store( bestBound );
    delete bestSol;
    bestSol = solution_of( s );
    }
   }
  }
 return( Solver::kOK );
 }

/*--------------------------------------------------------------------------*/
/// run the compute() of a set of Solver in parallel over \p maxThreads
/** Runs s->compute() for every Solver \p s in \p slvrs concurrently on (up
 * to) \p maxThreads threads (the calling thread is one of them), within the
 * time left before \p deadline [see compute_by()], storing the return codes
 * in \p zs and in \p ran whether each was run. Only compute() is run here,
 * never any result extraction (get_lb() / get_true_solution() / ...): those
 * touch the shared Block and are left to the serial reduction in the
 * caller. This is safe
 * because the inner Solver of the BranchAndXSolver are independent clones
 * with private state [see createWorkerSolvers() / the per-node Solver sets],
 * so their compute() do not race on the Block.
 *
 * As soon as one Solver returns kInfeasible the node is provably infeasible
 * (a relaxation with an empty feasible region proves the original one empty),
 * so the remaining Solver are not started: the entries of \p zs they would
 * have filled stay untouched. The method returns true in this case, telling
 * the caller to prune the node without reducing \p zs (which is incomplete);
 * when it returns false every Solver was computed and \p zs is complete. */

template< typename SolverPtr >
static bool computeAllParallel( const std::vector< SolverPtr > & slvrs ,
                                std::vector< int > & zs ,
                                std::vector< char > & ran , int maxThreads ,
                                const Deadline deadline )
{
 const int n = int( slvrs.size() );
 const int K = std::max( 1 , std::min( maxThreads , n ) );
 std::atomic< int > next( 0 );
 std::atomic< bool > infeasible( false );
 // the first exception of a Solver, given to the caller once all are done
 std::exception_ptr error;
 std::mutex errorMutex;
 auto work = [ & ]() {
  for( int i ; ( ! infeasible.load( std::memory_order_relaxed ) ) &&
               ( ( i = next.fetch_add( 1 ) ) < n ) ; ) {
   bool r = false;
   try {
    zs[ i ] = compute_by( slvrs[ i ].second , deadline , r );
    }
   catch( ... ) {
    std::lock_guard< std::mutex > guard( errorMutex );
    if( ! error )
     error = std::current_exception();
    next.store( n );
    }
   ran[ i ] = r;
   if( zs[ i ] == Solver::kInfeasible )
    infeasible.store( true , std::memory_order_relaxed );
   }
  };
 std::vector< std::thread > pool;
 pool.reserve( K - 1 );
 for( int t = 0 ; t < K - 1 ; ++t )
  pool.emplace_back( work );
 work();                       // the calling thread is a worker too
 for( auto & th : pool )
  th.join();
 if( error )
  std::rethrow_exception( error );
 return( infeasible.load() );
 }

/*--------------------------------------------------------------------------*/
/// evaluate the root node and produce its branching list
/** The root is fenced with the same tolerances \p relAcc and \p absAcc as
 * any other node [see cannot_improve()]: with none, a root whose bound is
 * the value of its own true solution up to the accuracy of the relaxation
 * would be branched, with nothing left to branch upon. */

static int initializeRoot(
                  std::vector< std::pair< RelaxationSolver * ,
                               Solver * > > * f_RelaxationSolvers ,
                  std::vector< std::pair< ChangeSolver * ,
                               Solver * > > * f_HeuristicSolvers ,
                  Node * rootNode , const bool minimizing ,
                  double & bestBound , Solution * & bestSol ,
                  std::atomic< double > * incumbentCell ,
                  const Deadline deadline ,
                  RelaxationSolver * & branchSolver ,
                  std::mutex & globalMutex ,
                  double relAcc , double absAcc )
{
 rootNode->initializeBound( minimizing );
 rootNode->set_evaluated( true );
 bool toPrune = false;
 int res = computeRelaxations( f_RelaxationSolvers , rootNode , minimizing ,
                               bestBound , bestSol , incumbentCell ,
                               deadline , toPrune , branchSolver , relAcc ,
                               absAcc , 1 , &globalMutex );
 if( toPrune || ( res != ThinComputeInterface::kOK ) )
  return( res );
 res = computeHeuristic( f_HeuristicSolvers , rootNode , minimizing ,
                         bestBound , bestSol , incumbentCell , deadline ,
                         toPrune , 1 , &globalMutex );
 if( toPrune || ( res != ThinComputeInterface::kOK ) )
  return( res );
 rootNode->obtainBranchList( branchSolver );
 return( Solver::kOK );
 }

/*--------------------------------------------------------------------------*/
/// evaluate a freshly generated node: relaxations, heuristics, separation
/** The per-node work every exploration performs the same way, factored out so
 * the serial explore(), the parallel ramp-up and its workers share it instead
 * of each repeating it. It moves the :ChangeSolver onto \p node (storing its
 * undo Change), solves the relaxations and heuristics, and leaves the solvers
 * ON the node (the caller then keeps it and branches it, or prunes it and
 * moves them back). \p nThreads > 1 evaluates the several solvers of the node
 * concurrently (serial-tree explorations only); \p incumbentMutex !=
 * nullptr serializes the incumbent updates (parallel-tree exploration). Sets
 * \p toPrune / \p branchSolver, and marks the node infeasible [see
 * Node::set_infeasible()] when its relaxation has no solution.
 *  @return the sol_type [see Solver.h] of the evaluation */

static int evaluateNode(
                  Node * node , std::list< ChangeSolver * > & solvers ,
                  std::vector< std::pair< RelaxationSolver * ,
                               Solver * > > * relaxation ,
                  std::vector< std::pair< ChangeSolver * ,
                               Solver * > > * heuristic ,
                  bool minimizing , double & bestBound , Solution * & bestSol ,
                  std::atomic< double > * incumbentCell ,
                  const Deadline deadline ,
                  bool & toPrune , RelaxationSolver * & branchSolver ,
                  int nThreads ,
                  double relAcc , double absAcc , std::mutex & globalMutex ,
                  std::mutex * incumbentMutex = nullptr ,
                  bool moveToNode = true )
{
 if( moveToNode )                  // with the lazy protocol the solvers have
  moveSolverToSon( node , &solvers );  // already been moved to the node
 // the relaxation bound the node has inherited from its parent is valid within
 // this solve, the data being the same: the evaluation can only improve it
 // (a re-seeded frontier resets it, the data having changed, see
 // reseedFrontier())
 const double inherited = node->get_bound();
 node->initializeBound( minimizing );
 node->set_bound( inherited );
 node->set_evaluated( true );

 // computeRelaxations() / computeHeuristic() dispatch internally on
 // nThreads: a worker of the parallel tree exploration (incumbentMutex set)
 // evaluates its per-node solvers serially, otherwise nThreads > 1 runs them
 // in parallel
 int res = computeRelaxations( relaxation , node , minimizing , bestBound ,
                               bestSol , incumbentCell , deadline , toPrune ,
                               branchSolver , relAcc ,
                               absAcc , nThreads , incumbentMutex );
 if( ( res != Solver::kOK ) || toPrune )
  return( res );

 return( computeHeuristic( heuristic , node , minimizing , bestBound ,
                           bestSol , incumbentCell , deadline , toPrune ,
                           nThreads , incumbentMutex ) );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- OPEN-LIST DISCIPLINES -------------------------*/
/*--------------------------------------------------------------------------*/
// the three open-list disciplines, as thin adapters that give the standard
// container adapters a common interface [see OpenList]: a LIFO stack (depth-
// first), a FIFO queue (breadth-first), a relaxation-bound priority queue
// (best- first). The storage is entirely std::stack / std::queue /
// std::priority_- queue, there is no hand-rolled data structure here

namespace {

/// LIFO open list: a std::stack, giving depth-first exploration

class StackOpenList final : public OpenList {

 public:

 [[nodiscard]] bool empty( void ) const override { return( c.empty() ); }

 void push( ExploringNode * node ) override { c.push( node ); }

 ExploringNode * pop( void ) override {
  auto node = c.top();
  c.pop();
  return( node );
  }

 [[nodiscard]] bool isLIFO( void ) const override { return( true ); }

 private:

 std::stack< ExploringNode * > c;

 };  // end( class( StackOpenList ) )

/*--------------------------------------------------------------------------*/
/// FIFO open list: a std::queue, giving breadth-first exploration

class QueueOpenList final : public OpenList {

 public:

 [[nodiscard]] bool empty( void ) const override { return( c.empty() ); }

 void push( ExploringNode * node ) override { c.push( node ); }

 ExploringNode * pop( void ) override {
  auto node = c.front();
  c.pop();
  return( node );
  }

 private:

 std::queue< ExploringNode * > c;

 };  // end( class( QueueOpenList ) )

/*--------------------------------------------------------------------------*/
/// relaxation-bound priority open list: a std::priority_queue, best-first

/// the order of a best-first open list: the worse relaxation bound first,
/// or the worse estimate first in a best-estimate search
/** A plain function object rather than a std::function, so that the heap
 * calls it directly. */

struct BoundCmp {
 bool minimizing;
 bool estimate = false;  ///< by Node::estimate_key() rather than the bound
 bool operator()( ExploringNode * a , ExploringNode * b ) const {
  const double ka = estimate ? a->estimate_key( minimizing ) : a->get_bound();
  const double kb = estimate ? b->estimate_key( minimizing ) : b->get_bound();
  return( minimizing ? ka > kb : ka < kb );
  }
 };

class PriorityOpenList final : public OpenList {

 using Cmp = BoundCmp;

 public:

 explicit PriorityOpenList( Cmp cmp )
  : by_bound( ! cmp.estimate ) , c( std::move( cmp ) ) {}

 [[nodiscard]] bool empty( void ) const override { return( c.empty() ); }

 void push( ExploringNode * node ) override { c.push( node ); }

 ExploringNode * pop( void ) override {
  auto node = c.top();
  c.pop();
  return( node );
  }

 [[nodiscard]] bool next_bound( double & bound ) const override {
  if( ( ! by_bound ) || c.empty() )
   return( false );
  bound = c.top()->get_bound();
  return( true );
  }

 private:

 bool by_bound;  ///< ordered by the bounds, not by the estimates

 std::priority_queue< ExploringNode * , std::vector< ExploringNode * > , Cmp >
  c;

 };  // end( class( PriorityOpenList ) )

/*--------------------------------------------------------------------------*/
/// best-first open list with depth-first dives
/** The global frontier is a relaxation-bound priority queue, but once a node
 * is taken the search dives straight into its most promising child down to a
 * leaf, leaving the siblings to the global frontier. The dive reaches a
 * complete (feasible) solution quickly, so the incumbent tightens early and
 * the pruning bites sooner. The children of the just-expanded node arrive
 * through push() before the next pop(): pop() routes the most promising of
 * them onward (continuing the dive) and spills the rest to the priority queue;
 * when no child arrives the dive has bottomed out and the next global best is
 * taken. */

class DiveOpenList final : public OpenList {

 using Cmp = BoundCmp;

 public:

 explicit DiveOpenList( Cmp cmp ) : best( std::move( cmp ) ) {}

 [[nodiscard]] bool empty( void ) const override {
  return( best.empty() && children.empty() );
  }

 void push( ExploringNode * node ) override { children.push_back( node ); }

 ExploringNode * pop( void ) override {
  if( ! children.empty() ) {
   // the loop is isLIFO(), so it pushed the children in reverse branching
   // order: back() is the first (most promising) branch, the dive follows it
   auto node = children.back();
   children.pop_back();
   for( auto sibling : children )
    best.push( sibling );
   children.clear();
   return( node );
   }
  auto node = best.top();
  best.pop();
  return( node );
  }

 [[nodiscard]] bool isLIFO( void ) const override { return( true ); }

 private:

 std::priority_queue< ExploringNode * , std::vector< ExploringNode * > , Cmp >
  best;

 std::vector< ExploringNode * > children;  // pushed since the last pop()

 };  // end( class( DiveOpenList ) )

}  // anonymous namespace

/*--------------------------------------------------------------------------*/
/*------------------- THE TREE AS A PROBLEM OF PBeFS -----------------------*/
/*--------------------------------------------------------------------------*/
// the tree of the BranchAndXSolver as a BranchAndBound problem of
// PBeFS [see PBeFSSolve()]: the classes live here, and not in
// the member function, since the evaluator has a member template

namespace {

namespace PB = PBeFS_di_unipi_it;

/// the bounds of a ColVariable at a node [see BXLink::box]

struct BXBound {
 std::uint32_t j;                               ///< the ColVariable
 double l;                                      ///< its lower bound
 double u;                                      ///< its upper bound
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a node of the tree for the branch-and-bound of PBeFS
/** The Change that generates the node from its parent, the node of the
 * parent and the depth; its evaluation (the relaxation bound, whether it is
 * pruned, i.e., infeasible or fenced, and its branching Changes) is filled
 * once by the worker that evaluates it, before the node is handed to any
 * other worker. The Changes are plain data, applied by the Solver of any
 * worker [see ParallelDFSSolve()]. With the tree kept, the node also keeps
 * the bounds of the ColVariable over its subset as they were when it was
 * evaluated [see BXBoxes]. */

struct BXLink {
 std::shared_ptr< Change > change;              ///< from the parent
 std::shared_ptr< BXLink > parent;              ///< nullptr at the root
 int depth = 0;                                 ///< the depth
 double bound = 0;                              ///< in the sense of the Block
 /// the estimate of the best value under it, in the sense of the Block,
 /// NaN if none [see BranchEstimator]
 double estimate = std::numeric_limits< double >::quiet_NaN();
 bool evaluated = false;                        ///< evaluated already
 bool pruned = false;                           ///< infeasible or fenced
 /// infeasible with no cutoff, hence whatever the incumbent
 bool infeasible = false;
 std::vector< std::shared_ptr< Change > > branches;  ///< to the children
 std::vector< double > estimates;               ///< of the children, if any
 /// the value of the feasible solution its evaluation has found, in the
 /// sense of the Block, NaN if none, and the solution
 double found = std::numeric_limits< double >::quiet_NaN();
 std::unique_ptr< Solution > solution;          ///< that solution
 /// the bounds of the ColVariable [see BXBoxes] that differ from those of
 /// the parent, or all the finite ones if full, as they were when the node
 /// was evaluated, at the solve epoch (-1 if never)
 std::vector< BXBound > box;
 bool full = false;                             ///< box is not a difference
 long epoch = -1;                               ///< when box was read
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a node of the tree as PBeFS handles it: a BXLink whose copy is a node of
/// its own, with the Change, the parent and the solution of the original,
/// so that evaluating and branching a copy (as the dive of the SelfSplit
/// does) leaves the original as it was; moves keep the BXLink

struct BXNode {

 std::shared_ptr< BXLink > p;                   ///< the node

 BXNode( void ) = default;

 BXNode( std::shared_ptr< BXLink > l ) noexcept : p( std::move( l ) ) {}

 BXNode( const BXNode & n ) : p( copy( n.p ) ) {}

 BXNode( BXNode && ) noexcept = default;

 BXNode & operator=( const BXNode & n ) {
  if( this != & n )
   p = copy( n.p );
  return( *this );
  }

 BXNode & operator=( BXNode && ) noexcept = default;

 BXLink * operator->( void ) const noexcept { return( p.get() ); }

 private:

 static std::shared_ptr< BXLink > copy(
                                     const std::shared_ptr< BXLink > & l ) {
  if( ! l )
   return( nullptr );
  auto c = std::make_shared< BXLink >();
  c->change = l->change;
  c->parent = l->parent;
  c->depth = l->depth;
  c->bound = l->bound;
  c->estimate = l->estimate;
  c->evaluated = l->evaluated;
  c->pruned = l->pruned;
  c->infeasible = l->infeasible;
  c->branches = l->branches;
  c->estimates = l->estimates;
  c->found = l->found;
  c->box = l->box;
  c->full = l->full;
  c->epoch = l->epoch;
  if( l->solution )
   c->solution.reset( l->solution->clone() );
  return( c );
  }

 };  // end( struct( BXNode ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the OneVarConstraint of a Block and of the Blocks in it, which bound
/// their ColVariable, numbered in the order in which they first come, the
/// same in a copy of the Block

struct BXBoxes {

 using Box = std::vector< std::pair< double , double > >;

 explicit BXBoxes( Block * b ) { add( b ); }

 /// the number of the ColVariable
 [[nodiscard]] std::uint32_t size( void ) const {
  return( std::uint32_t( index.size() ) );
  }

 /// the bounds of the ColVariable now, by the OneVarConstraint that are
 /// not relaxed
 void read( Box & v ) const {
  v.assign( size() , { - Inf< double >() , Inf< double >() } );
  for( const auto & [ c , j ] : cons )
   if( ! c->is_relaxed() ) {
    v[ j ].first = std::max( v[ j ].first , double( c->get_lhs() ) );
    v[ j ].second = std::min( v[ j ].second , double( c->get_rhs() ) );
    }
  }

 /// the OneVarConstraint and the number of their ColVariable
 std::vector< std::pair< OneVarConstraint * , std::uint32_t > > cons;
 /// the number of each ColVariable
 std::unordered_map< const Variable * , std::uint32_t > index;

 private:

 void add( Block * b ) {
  b->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
   g.for_each_as< OneVarConstraint >( [ & ]( OneVarConstraint & c ) {
    if( auto v = c.get_active_var( 0 ) ) {
     const auto [ it , added ] = index.emplace( v , size() );
     cons.emplace_back( & c , it->second );
     }
    } );
   } );
  for( auto n : b->get_nested_Blocks() )
   add( n );
  }

 };  // end( struct( BXBoxes ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the bounds of the ColVariable j over the subset of the node n, those of
/// the nearest node evaluated among n and its ancestors, if this was
/// evaluated at an epoch not before valid; nothing otherwise

std::optional< std::pair< double , double > > box_of( const BXLink * n ,
                                                      std::uint32_t j ,
                                                      long valid )
{
 while( n && ( n->epoch < 0 ) )
  n = n->parent.get();
 if( ( ! n ) || ( n->epoch < valid ) )
  return( std::nullopt );
 for( ; n ; n = n->parent.get() ) {
  for( const auto & b : n->box )
   if( b.j == j )
    return( std::make_pair( b.l , b.u ) );
  if( n->full )
   return( std::make_pair( - Inf< double >() , Inf< double >() ) );
  }
 return( std::nullopt );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// what the workers share: the data of the BranchAndXSolver

struct BXContext {

 using Relaxations = std::vector< std::pair< RelaxationSolver * ,
                                             Solver * > >;
 using Heuristics = std::vector< std::pair< ChangeSolver * , Solver * > >;

 BXContext( double rt , double at , bool min , bool e , bool l ,
            std::mutex & gm , Deadline d , std::atomic< double > & inc ,
            std::atomic< long > & ev )
  : relTol( rt ) , absTol( at ) , minimizing( min ) , eager( e ) ,
    lifo( l ) , globalMutex( gm ) , deadline( d ) , incumbent( inc ) ,
    evaluated( ev ) {}

 double relTol;                          ///< the relative tolerance
 double absTol;                          ///< the absolute tolerance
 bool minimizing;                        ///< the sense of the Block
 bool eager;                             ///< the eager bounding protocol
 bool lifo;                              ///< the first branch last
 std::mutex & globalMutex;               ///< of the BranchAndXSolver
 Deadline deadline;                      ///< the end of the time budget
 /// the incumbent of the GlobalInformation, which the inner Solver read
 /// [see GlobalInformation::str_Incumbent]
 std::atomic< double > & incumbent;
 /// the evaluations of the search [see get_evaluated_nodes()]
 std::atomic< long > & evaluated;
 /// the bounds of the nodes set aside unresolved, under unresolvedMutex
 std::vector< double > unresolved;
 std::mutex unresolvedMutex;             ///< of unresolved
 std::vector< Relaxations * > relaxation;  ///< of each worker
 std::vector< Heuristics * > heuristic;    ///< of each worker
 std::atomic< int > error{ Solver::kOK };  ///< the first error, if any
 /// the tree is kept [see intReoptimize]: every child is given to the
 /// search, and a node fenced by the bound or by a cutoff is given with
 /// its bound rather than as infeasible
 bool keep = false;
 /// with keep, the OneVarConstraint of the Block of each worker, whose
 /// bounds an evaluated node keeps [see BXLink::box]
 std::vector< const BXBoxes * > boxes;
 long epoch = 0;                         ///< the epoch of this solve
 long valid = 0;                         ///< the first with this numbering

 /// the sign that turns a value of the Block into one to minimize
 [[nodiscard]] double sign( void ) const { return( minimizing ? 1 : -1 ); }

 };  // end( struct( BXContext ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the evaluator of a worker: its Solver, and the path of the node they
/// sit on, with the undo Changes of its own

class BXWorker {

 public:

 BXWorker( BXContext & c , unsigned i )
  : f_c( c ) , f_i( i ) , f_best( c.sign() * Inf< double >() ) ,
    f_cell( f_best ) {
  for( auto & p : * c.relaxation[ i ] )
   f_solvers.push_back( p.first );
  for( auto & p : * c.heuristic[ i ] )
   f_solvers.push_back( p.first );
  }

 BXWorker( BXWorker && w ) noexcept
  : f_c( w.f_c ) , f_i( w.f_i ) , f_solvers( std::move( w.f_solvers ) ) ,
    v_path( std::move( w.v_path ) ) , f_best( w.f_best ) ,
    f_sol( w.f_sol ) , f_cell( w.f_cell.load() ) ,
    f_box( std::move( w.f_box ) ) , f_now( std::move( w.f_now ) ) ,
    f_boxAt( std::move( w.f_boxAt ) ) {
  w.v_path.clear();
  w.f_sol = nullptr;
  }

 /// back to the root, so that the Solver are where they started
 ~BXWorker() {
  move_to( nullptr );
  delete f_sol;
  }

 /// the incumbent z of the search, in the sense of PBeFS, which the
 /// worker evaluates its next node against, and which the incumbent of the
 /// GlobalInformation is lowered to, so that the inner Solver read it as in
 /// the own tree; z is the same for all the workers of a round of the
 /// deterministic search, which stays deterministic
 void cutoff( double z ) {
  f_best = f_c.sign() * z;
  f_cell.store( f_best );
  double g = f_c.incumbent.load();
  while( improves( f_best , g , f_c.minimizing ) &&
         ( ! f_c.incumbent.compare_exchange_weak( g , f_best ) ) ) {}
  }

 /// the evaluation of the node n, done now unless already done, whose
 /// feasible value is the one found by the node
 PB::Evaluation evaluate( BXNode & n ) {
  if( ! n->evaluated )
   evaluate_here( n.p );
  PB::Evaluation e;
  e.bound = f_c.sign() * n->bound;
  e.infeasible = n->pruned && std::isnan( n->found ) &&
                 ( n->infeasible || ( ! f_c.keep ) );
  if( ! std::isnan( n->found ) )
   e.feasible = f_c.sign() * n->found;
  return( e );
  }

 /// the children of the evaluated node n, evaluated now with the eager
 /// protocol (and then given only if they survive), the first branch
 /// given last when the open set is a stack
 template< class F >
 void branch( const BXNode & n , F && f ) {
  std::vector< std::shared_ptr< BXLink > > kids;
  kids.reserve( n->branches.size() );
  for( std::size_t i = 0 ; i < n->branches.size() ; ++i ) {
   auto k = std::make_shared< BXLink >();
   k->change = n->branches[ i ];
   k->parent = n.p;
   k->depth = n->depth + 1;
   k->bound = n->bound;                 // inherited
   if( i < n->estimates.size() )
    k->estimate = n->estimates[ i ];
   if( f_c.eager ) {
    evaluate_here( k );
    if( k->pruned && std::isnan( k->found ) && ( ! f_c.keep ) )
     continue;
    }
   kids.push_back( std::move( k ) );
   }
  n->branches.clear();
  n->estimates.clear();
  if( f_c.lifo )
   std::reverse( kids.begin() , kids.end() );
  for( auto & k : kids ) {
   const double b = f_c.sign() * k->bound;
   f( BXNode( std::move( k ) ) , b );
   }
  }

 private:

 // evaluates the node n [see evaluateNode()], and asks for its branching
 // Changes while the Solver are on it
 void evaluate_here( const std::shared_ptr< BXLink > & n ) {
  move_to( n );
  if( f_c.keep && ( f_i < f_c.boxes.size() ) )
   record( n );
  f_c.evaluated.fetch_add( 1 , std::memory_order_relaxed );
  // a node evaluated again under changed data [see stale()] forgets the
  // solution of its previous evaluation
  n->found = std::numeric_limits< double >::quiet_NaN();
  n->solution.reset();
  // the cutoff that the relaxations are given [see computeRelaxations()]
  const double cut = f_best;
  DFSNode tmp( nullptr );
  tmp.set_bound( n->bound );
  // a node with no undo Change is the root to the evaluation, which tells
  // an infeasible root from any other infeasible node: the node borrows the
  // undo Change of the worker, and gives it back before it dies, also when
  // an inner Solver throws
  if( n->change )
   tmp.set_toFather( v_path.back().second );
  struct GiveBack {
   DFSNode & node;
   ~GiveBack() { node.set_toFather( nullptr ); }
   } giveBack{ tmp };
  bool toPrune = false;
  RelaxationSolver * bs = nullptr;
  // against the incumbent of the worker [see cutoff()]
  const int res = evaluateNode( & tmp , f_solvers , f_c.relaxation[ f_i ] ,
                                f_c.heuristic[ f_i ] , f_c.minimizing ,
                                f_best , f_sol , & f_cell , f_c.deadline ,
                                toPrune , bs , 1 , f_c.relTol , f_c.absTol ,
                                f_c.globalMutex , nullptr , false );
  n->evaluated = true;
  n->bound = tmp.get_bound();
  if( f_sol ) {                         // found by this node
   n->solution.reset( f_sol );
   n->found = f_best;
   f_sol = nullptr;
   }
  if( inconclusive( res ) ) {           // set aside, as if fenced
   {
    std::lock_guard< std::mutex > guard( f_c.unresolvedMutex );
    f_c.unresolved.push_back( n->bound );
    }
   n->pruned = true;
   return;
   }
  if( res != Solver::kOK ) {
   // an infeasible root is no error: the search ends with no incumbent,
   // and compute() tells that the problem is infeasible
   if( ( res != Solver::kInfeasible ) || n->change ) {
    int ok = Solver::kOK;
    f_c.error.compare_exchange_strong( ok , res );
    }
   n->pruned = true;
   n->infeasible = ( res == Solver::kInfeasible ) &&
                   ( ! std::isfinite( cut ) );
   return;
   }
  n->pruned = toPrune || tmp.is_infeasible() ||
              cannot_improve( n->bound , f_cell.load() ,
                              f_c.minimizing , f_c.relTol , f_c.absTol );
  // a relaxation given a cutoff may say infeasible when it has no solution
  // better than it, which then bounds the node
  if( tmp.is_infeasible() ) {
   n->infeasible = ! std::isfinite( cut );
   if( f_c.keep && ( ! n->infeasible ) )
    n->bound = cut;
   }
  if( ( ! n->pruned ) && bs ) {
   for( Change * c : bs->branch() )
    n->branches.emplace_back( c );
   if( auto be = branch_estimator( bs ) ) {
    n->estimates = be->branch_estimates();
    if( n->estimates.size() != n->branches.size() )
     n->estimates.clear();
    }
   }
  }

 // keeps in n the bounds of the ColVariable in the Block, which is in the
 // state of n, that differ from those of its parent (all of them at the
 // root, or when the parent has none of this numbering)
 void record( const std::shared_ptr< BXLink > & n ) {
  const auto & b = * f_c.boxes[ f_i ];
  b.read( f_now );
  const BXLink * p = n->parent.get();
  n->full = ( ! p ) || ( ! base( p ) );
  n->box.clear();
  n->epoch = f_c.epoch;
  const auto none = std::make_pair( - Inf< double >() , Inf< double >() );
  for( std::uint32_t j = 0 ; j < f_now.size() ; ++j )
   if( f_now[ j ] != ( n->full ? none : f_box[ j ] ) )
    n->box.push_back( { j , f_now[ j ].first , f_now[ j ].second } );
  f_box.swap( f_now );
  f_boxAt = n;
  }

 // puts in f_box the bounds at p, from the node of the last record() or
 // along the path from the nearest full node; false if a node of the path
 // is of another numbering
 bool base( const BXLink * p ) {
  if( f_boxAt.get() == p )
   return( true );
  std::vector< const BXLink * > up;
  for( auto x = p ; x ; x = x->parent.get() ) {
   if( x->epoch < f_c.valid )
    return( false );
   up.push_back( x );
   if( x->full )
    break;
   }
  if( up.empty() || ( ! up.back()->full ) )
   return( false );
  f_box.assign( f_c.boxes[ f_i ]->size() ,
                { - Inf< double >() , Inf< double >() } );
  for( auto it = up.rbegin() ; it != up.rend() ; ++it )
   for( const auto & b : ( *it )->box )
    if( b.j < f_box.size() )
     f_box[ b.j ] = { b.l , b.u };
  return( true );
  }

 // moves the Solver from their node to n (nullptr is the root): up to the
 // deepest common ancestor by the undo Changes, then down by the Changes,
 // the first Solver giving the undo Change [see moveBetweenNodes()]; the
 // common ancestor is found climbing from n only until a node sits in the
 // path at the position of its depth, the path being a chain from the root,
 // so that a move costs its own steps rather than the depth of n
 void move_to( const std::shared_ptr< BXLink > & n ) {
  v_down.clear();
  const std::shared_ptr< BXLink > * x = & n;
  for( ; * x && ( * x )->change ; x = & ( * x )->parent ) {
   const auto d = std::size_t( ( * x )->depth );
   if( ( d >= 1 ) && ( d <= v_path.size() ) &&
       ( v_path[ d - 1 ].first.get() == x->get() ) )
    break;
   v_down.push_back( x );
   }
  const std::size_t k = ( * x && ( * x )->change )
                        ? std::size_t( ( * x )->depth ) : 0;
  while( v_path.size() > k ) {
   Change * undo = v_path.back().second;
   for( auto s : f_solvers )
    s->apply( undo , false );
   delete undo;
   v_path.pop_back();
   }
  for( auto it = v_down.rbegin() ; it != v_down.rend() ; ++it ) {
   const std::shared_ptr< BXLink > & y = ** it;
   Change * undo = nullptr;
   bool first = true;
   for( auto s : f_solvers ) {
    if( first )
     undo = s->apply( y->change.get() , true );
    else
     s->apply( y->change.get() , false );
    first = false;
    }
   v_path.emplace_back( y , undo );
   }
  }

 BXContext & f_c;                               ///< the shared data
 unsigned f_i;                                  ///< the index of the worker
 std::list< ChangeSolver * > f_solvers;         ///< its Solver
 /// the nodes from the root to that of the Solver, with the undo Changes
 std::vector< std::pair< std::shared_ptr< BXLink > , Change * > > v_path;
 /// the nodes that a move descends, deepest first, as the pointers that
 /// hold them (n, or the parent of a node of the move) [see move_to()]
 std::vector< const std::shared_ptr< BXLink > * > v_down;
 /// by synchronous rounds, the incumbent of the worker [see cutoff()]: its
 /// value, the solution found by the node being evaluated, if any, and the
 /// value as the cell that evaluateNode() reads
 double f_best;
 Solution * f_sol = nullptr;
 std::atomic< double > f_cell;
 /// the bounds of the ColVariable at the node f_boxAt [see record()], and
 /// those read now
 BXBoxes::Box f_box , f_now;
 std::shared_ptr< BXLink > f_boxAt;

 };  // end( class( BXWorker ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the tree of the BranchAndXSolver as a BranchAndBound problem; the values
/// are those of the Block times BXContext::sign(), so that it minimizes

struct BXTree {

 using node_type = BXNode;
 static constexpr PB::Sense sense = PB::Sense::minimize;

 BXContext * c;                                 ///< the shared data

 [[nodiscard]] node_type root( void ) const {
  auto r = std::make_shared< BXLink >();
  r->bound = c->minimizing ? - Inf< double >() : Inf< double >();
  return( r );
  }

 [[nodiscard]] BXWorker make_worker( unsigned i ) const {
  return( BXWorker( *c , i ) );
  }

 /// the estimate of the best value under n, which orders the nodes of a
 /// best-estimate search: the one given by the RelaxationSolver that
 /// branched, never better than the bound of n, or the bound if none
 [[nodiscard]] double estimate( const node_type & n ) const {
  double e = n->bound;
  if( ! std::isnan( n->estimate ) )
   e = c->minimizing ? std::max( n->estimate , n->bound )
                     : std::min( n->estimate , n->bound );
  return( c->sign() * e );
  }

 };  // end( struct( BXTree ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the parameters of the searches of PBeFS that a kept tree is valid for

struct BXSearch {
 std::string scheme;                   ///< strPBeFSScheme
 int workers;                          ///< the workers
 int method;                           ///< intSolveMethod
 bool eager;                           ///< the eager bounding protocol
 bool minimizing;                      ///< the sense of the Block
 std::vector< int > race;              ///< vintPBeFSRace
 int raceNodes;                        ///< intPBeFSRaceNodes
 double relTol;                        ///< dblRelAcc
 double absTol;                        ///< dblAbsAcc
 int nodes;                            ///< intMaxNodes
 double time;                          ///< dblMaxTime
 int spawnDepth;                       ///< intPBeFSSpawnDepth
 int budget;                           ///< intPBeFSBudget
 bool splitShared;                     ///< intPBeFSSplitShared

 bool operator==( const BXSearch & ) const = default;
 };

/// the tree kept by the branch-and-bound of PBeFS across the solves [see
/// BranchAndXSolver::PBeFSSolve()]: the problem, whose BXContext is that of
/// the solve under way, the IncrementalBranchAndBound that keeps the
/// leaves and the parameters of its searches

struct BXKept {

 BXKept( const PB::ParallelBBOptions & o , PB::BBScheme s , BXSearch p )
  : t{ nullptr } , inc( t , o , s , PB::BBRepair::per_leaf ) ,
    search( std::move( p ) ) {}

 BXTree t;                                       ///< the problem
 PB::IncrementalBranchAndBound< BXTree > inc;    ///< the kept tree
 BXSearch search;                                ///< its parameters
 /// the value of the incumbent, in the sense of the Block, NaN if none
 double value = std::numeric_limits< double >::quiet_NaN();
 /// whether objective_value() gives the value of the incumbent
 bool evaluable = false;
 long epoch = 0;                    ///< the solves after the first one
 long valid = 0;                    ///< the first epoch of the numbering
 std::uint32_t tracked = 0;         ///< ColVariable numbered [see BXBoxes]
 std::size_t bounding = 0;          ///< ... and their OneVarConstraint
 /// for each ColVariable, the epoch from which the bounds read at the
 /// nodes still hold: that of the last re-solve whose changes may have
 /// widened its bounds, which may widen those of the nodes too
 std::vector< long > grown;
 /// the tests of the events of the last re-solve that were false
 std::atomic< std::size_t > excluded{ 0 };

 };  // end( struct( BXKept ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// forgets the evaluation of the node n, made under data that have changed
/// since, so that the search evaluates it again; the solution it found is
/// kept, being that of the incumbent if the changes leave it

void stale( BXLink & n , bool minimizing )
{
 n.evaluated = false;
 n.pruned = false;
 n.infeasible = false;
 n.bound = minimizing ? - Inf< double >() : Inf< double >();
 n.branches.clear();
 n.estimates.clear();
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the value of the objective at the values of the Variable, the sum of
/// those of the Objective of the Block and of the Blocks in it, which are
/// to be RealObjective of a LinearFunction or of a DQuadFunction (or none);
/// NaN if one is not

double objective_value( Block * b )
{
 double v = 0;
 if( auto o = b->get_objective() ) {
  auto f = dynamic_cast< FRealObjective * >( o );
  if( ( ! f ) || ! ( dynamic_cast< LinearFunction * >( f->get_function() ) ||
                     dynamic_cast< DQuadFunction * >( f->get_function() ) ) )
   return( std::numeric_limits< double >::quiet_NaN() );
  f->compute();
  v += f->value();
  }
 for( auto n : b->get_nested_Blocks() )
  v += objective_value( n );
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// whether the values of the Variable satisfy what the Modification mod
/// has made of a RowConstraint (its sides, or the bounds of a Variable) or
/// of a Variable that it has made integer; false for anything else

bool satisfies( const Modification & mod )
{
 static constexpr double eps = 1e-9;
 if( auto cm = dynamic_cast< const ConstraintMod * >( & mod ) ) {
  auto rc = dynamic_cast< RowConstraint * >( cm->constraint() );
  if( ! rc )
   return( false );
  rc->compute();
  return( rc->rel_viol() <= eps );
  }
 if( auto vm = dynamic_cast< const VariableMod * >( & mod ) ) {
  auto v = dynamic_cast< ColVariable * >( vm->variable() );
  if( ( ! v ) || ( ! v->is_integer() ) )
   return( false );
  return( std::abs( v->get_value() - std::round( v->get_value() ) ) <=
          eps );
  }
 return( false );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// tells the tree kept that its incumbent stays, with its value computed
/// again out of the Objective of the Block b if they have changed, when its
/// solution, written in b, satisfies every Modification told that may
/// shrink the region [see satisfies()]; sign turns a value of b into one
/// of the search; otherwise the incumbent is left to the rules of the
/// events told

void revalue( BXKept & kept , const std::vector< sp_Mod > & told ,
              Block * b , double sign )
{
 const auto & n = kept.inc.incumbent_node();
 if( ( ! n ) || ( ! ( *n )->solution ) || std::isnan( kept.value ) )
  return;
 bool shrinks = false;
 bool objective = false;
 for( const auto & m : told ) {
  const auto c = m->changes();
  shrinks |= Modification::may_shrink_region( c );
  objective |= ( c & ( Modification::eObjUp | Modification::eObjDown ) ) !=
               0;
  }
 if( ( ! ( shrinks || objective ) ) || ( objective && ! kept.evaluable ) )
  return;
 ( *n )->solution->write( b );
 for( const auto & m : told )
  if( Modification::may_shrink_region( m->changes() ) && ! satisfies( *m ) )
   return;
 const double v = objective ? objective_value( b ) : kept.value;
 if( ! std::isnan( v ) )
  kept.inc.on( PB::IncrementalBranchAndBound< BXTree >::IncumbentRevalued{
                sign * v } );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// what a re-solve tells the tree kept: the bounds of the ColVariable in
/// the Block now, the epoch of the re-solve, the sense of the Block and the
/// ColVariable whose bounds the Modification told so far may have widened

struct BXBatch {

 BXKept & kept;                       ///< the tree kept
 const BXBoxes & boxes;               ///< of the Block
 BXBoxes::Box now;                    ///< the bounds now
 long epoch;                          ///< of the re-solve
 bool minimizing;                     ///< the sense of the Block
 std::vector< bool > grown;           ///< those widened in this batch
 bool all = false;                    ///< any may have widened

 /// the first epoch at which the bounds of j read at a node still hold
 [[nodiscard]] long valid( std::uint32_t j ) const {
  return( std::max( kept.valid , ( all || grown[ j ] ) ? epoch
                                                       : kept.grown[ j ] ) );
  }

 };  // end( struct( BXBatch ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// tells the tree kept what the Modification m, which it survives [see
/// BranchAndXSolver::keeps_tree()], changes: by its ModConcern, the
/// region and the objective; a restriction of the bounds of a ColVariable
/// concerns only the nodes whose bounds of it are not within the new
/// ones, a change of the Objective by a constant moves the bounds of all
/// the nodes by it, and one of the coefficients of a LinearFunction by
/// \f$ \sum_j \min\{ d_j l_j , d_j u_j \} \f$ over the bounds of the
/// node; the bounds of a node are those read when it was evaluated, as
/// long as no change since may have widened them [see BXBatch::valid()];
/// any other test is empty, i.e., true on every node

void tell( BXBatch & b , const Modification & m )
{
 using Inc = PB::IncrementalBranchAndBound< BXTree >;
 auto & inc = b.kept.inc;
 const auto c = m.changes();
 const bool shrink = Modification::may_shrink_region( c );
 const bool grow = Modification::may_grow_region( c );

 // the ColVariable whose bounds m changes, if it is of a OneVarConstraint
 std::optional< std::uint32_t > j;
 const auto cm = dynamic_cast< const ConstraintMod * >( & m );
 const auto oc = cm ? dynamic_cast< OneVarConstraint * >( cm->constraint() )
                    : nullptr;
 if( oc )
  if( auto it = b.boxes.index.find( oc->get_active_var( 0 ) ) ;
      it != b.boxes.index.end() )
   j = it->second;

 if( shrink && grow ) {
  inc.on( Inc::BoundsInvalidated{} );
  inc.on( Inc::IncumbentInvalidated{} );
  }
 else
  if( shrink ) {
   Inc::RegionRestricted r;
   if( j ) {
    const auto J = *j;
    const auto now = b.now[ J ];
    const long v = b.valid( J );
    BXKept * k = & b.kept;
    r.affects = [ J , now , v , k ]( const BXNode & n ) {
     const auto x = box_of( n.p.get() , J , v );
     if( x && ( x->first >= now.first ) && ( x->second <= now.second ) ) {
      k->excluded.fetch_add( 1 , std::memory_order_relaxed );
      return( false );
      }
     return( true );
     };
    }
   inc.on( std::move( r ) );
   }
  else
   if( grow )
    inc.on( Inc::RegionEnlarged{} );

 // the bounds that may have widened: those of j, none for a Constraint
 // that is no OneVarConstraint or for a Variable, any otherwise
 if( grow ) {
  if( j )
   b.grown[ *j ] = true;
  else
   if( ! ( ( cm && ! oc ) ||
           dynamic_cast< const VariableMod * >( & m ) ) )
    b.all = true;
  }

 const bool up = c & Modification::eObjUp;
 const bool down = c & Modification::eObjDown;
 if( ! ( up || down ) )
  return;
 // the objective of the search, the Block's times sg, cannot decrease:
 // the bounds stay valid
 const bool fair = b.minimizing ? ( ! down ) : ( ! up );
 const double sg = b.minimizing ? 1 : -1;
 Inc::ObjectiveChanged o;
 const auto fm = dynamic_cast< const FunctionMod * >( & m );
 const auto lm = dynamic_cast< const C05FunctionModLin * >( & m );
 if( fm && ( ! lm ) && std::isfinite( fm->shift() ) ) {
  const double d = sg * fm->shift();
  o.correction = [ d ]( const BXNode & ) {
   return( std::optional< double >( d ) );
   };
  }
 else {
  // the ColVariable, the change of their coefficient in the search and
  // the epoch from which their bounds hold
  std::vector< std::tuple< std::uint32_t , double , long > > t;
  bool known = lm && std::isnan( lm->shift() ) &&
               dynamic_cast< LinearFunction * >( lm->function() );
  for( std::size_t i = 0 ; known && ( i < lm->vars().size() ) ; ++i ) {
   const double d = lm->delta()[ i ];
   if( d == 0 )
    continue;
   const auto it = b.boxes.index.find( lm->vars()[ i ] );
   if( it == b.boxes.index.end() )
    known = false;
   else
    t.emplace_back( it->second , sg * d , b.valid( it->second ) );
   }
  if( known )
   o.correction = [ t , fair ]( const BXNode & n ) {
    const auto none = fair ? std::optional< double >( 0 ) : std::nullopt;
    double sum = 0;
    for( const auto & [ jj , d , v ] : t ) {
     const auto x = box_of( n.p.get() , jj , v );
     if( ! x )
      return( none );
     const double least = std::min( d * x->first , d * x->second );
     if( ! std::isfinite( least ) )
      return( none );
     sum += least;
     }
    return( std::optional< double >( fair ? std::max( 0.0 , sum ) : sum ) );
    };
  else
   if( fair )
    o.correction = []( const BXNode & ) {
     return( std::optional< double >( 0 ) );
     };
  }
 inc.on( std::move( o ) );
 }

}  // anonymous namespace

/*--------------------------------------------------------------------------*/
/*----------------- METHODS OF BranchAndXSolver ----------------------------*/
/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

double BranchAndXSolver::no_incumbent( void ) const
{
 return( f_Block->get_objective_sense() == Objective::eMax
	 ? - Inf< double >() : Inf< double >() );
 }

/*--------------------------------------------------------------------------*/

double BranchAndXSolver::start_incumbent( void ) const
{
 return( f_Block->get_objective_sense() == Objective::eMax ? lwCutOff
                                                           : upCutOff );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

Solver::OFValue BranchAndXSolver::get_lb( void )
{
 if( f_Block->get_objective_sense() == Objective::eMax )
  return( bestBound );                 // the incumbent is a lower bound
 // the whole tree explored, which a proof of infeasibility also requires,
 // proves the incumbent; otherwise the nodes left open bound it
 if( f_state == kInfeasible )
  return( bestBound );
 return( std::min( f_open_bound , bestBound ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue BranchAndXSolver::get_ub( void )
{
 if( f_Block->get_objective_sense() == Objective::eMin )
  return( bestBound );                 // the incumbent is an upper bound
 // the whole tree explored, which a proof of infeasibility also requires,
 // proves the incumbent; otherwise the nodes left open bound it
 if( f_state == kInfeasible )
  return( bestBound );
 return( std::max( f_open_bound , bestBound ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

void BranchAndXSolver::node_step( ExploringNode * node , int status )
{
 if( v_events[ eEveryNode ].empty() )
  return;
 const auto father = node->get_parent();
 f_node_step.id = node->get_name();
 f_node_step.parent = father ? father->get_name() : -1;
 f_node_step.depth = node->get_level();
 f_node_step.bound = node->get_bound();
 f_node_step.incumbent = f_incumbentCell->load();
 f_node_step.status = node->is_infeasible() ? int( NodeStep::eFathomed )
					    : status;
 f_node_step.change = node->get_f_change();
 for( auto & ev : v_events[ eEveryNode ] )
  ev();
 }

/*--------------------------------------------------------------------------*/

int BranchAndXSolver::compute( bool changedvars )
{
 // Release the Solver on every exit, including errors and exceptions.
 std::lock_guard< BranchAndXSolver > lockGuard( *this );
 process_outstanding_Modification();
 int old_state = f_state;
 const double old_open_bound = f_open_bound;
 if( f_state == kStillRunning )
  return( kError );
 f_state = kStillRunning;
 f_evaluated_nodes.store( 0 , std::memory_order_relaxed );
 // no bound until an exploration says otherwise [see explore()]
 f_open_bound = ( f_Block->get_objective_sense() == Objective::eMax )
		  ? Inf< double >()
		  : -Inf< double >();
 f_fenced_bound.store( f_Block->get_objective_sense() == Objective::eMax
			 ? -Inf< double >()
			 : Inf< double >() ,
		       std::memory_order_relaxed );
 v_unresolved.clear();
 f_unresolved_status = Solver::kLowPrecision;
 std::mutex globalMutex;

 // per-solve budgets and tolerances from the inherited standard parameters
 nodeBudget = get_int_par( intMaxNodes );
 timeBudget = get_dbl_par( dblMaxTime );
 // a time budget beyond what the clock can count (say, an infinite one)
 // must not be duration_cast, as it would overflow into a deadline in the
 // past: it simply means no deadline at all
 {
  const auto now = std::chrono::steady_clock::now();
  const double most = std::chrono::duration< double >(
   std::chrono::steady_clock::time_point::max() - now ).count();
  f_deadline = ( timeBudget < most / 2 ) ?
   now + std::chrono::duration_cast< std::chrono::steady_clock::duration >(
                             std::chrono::duration< double >( timeBudget ) ) :
   std::chrono::steady_clock::time_point::max();
  }
 relTol = get_dbl_par( dblRelAcc );
 absTol = get_dbl_par( dblAbsAcc );

 // the tree is retained by any serial exploration, but not by the parallel
 // depth-first one, whose worker forest is not kept [see ParallelDFSSolve()]
 const bool parallelDFS = ( solveType == DFS ) &&
                          ( get_int_par( intMaxThread ) > 1 );
 // the branch-and-bound of PBeFS, which keeps its own [see PBeFSSolve()]
 const bool astar = ( treeExplorer != OwnExplorer );

 // incumbent-dependent local fixing folded into the branching Changes is
 // unsafe when the tree is retained across re-solves with different
 // incumbents: forbid it in that case, allow it otherwise [see
 // GlobalInformation::local_fixing_allowed()]
 f_lfaCell->store( ! ( ( reoptimize > 0 ) &&
                       ( astar || ( ! parallelDFS ) ) ) );

 // nothing changed since the last solve, which has ended: its answer
 // stands; one stopped by a budget goes on instead [see Solver::kStopTime]
 if( ( changes == 0 ) &&
     ( ( old_state == kOK ) || ( old_state == kInfeasible ) ||
       ( old_state == kUnbounded ) ) ) {
  f_state = old_state;
  f_open_bound = old_open_bound;
  }
 else {
  // the outstanding changes say what the Modification have changed [see
  // process_outstanding_Modification()], where one that the tree does not
  // survive [see keeps_tree()] has made them anything: when they are not, a
  // serial re-solve with retention enabled reoptimizes out of the fenced
  // frontier of the previous tree rather than solving from scratch [see
  // intReoptimize / reseedFrontier()]; otherwise the retained tree (if any)
  // is discarded; the test is not keeps_tree( changes ), since the bits of
  // different Modification or-ed together (an added Variable and an added
  // Constraint, say) may read as one that the tree does not survive
  // that of PBeFS is kept unless changed anything [see PBeFSSolve()]
  if( ( changes == Modification::eModAll ) || ( ! reoptimize ) ||
      parallelDFS || astar )
   discardRetainedTree( astar && ( changes != Modification::eModAll ) );

  bestBound = no_incumbent();
  // no incumbent yet [see no_incumbent() and GlobalInformation::str_Incumbent]
  // but the cutoff, if any, which the nodes are pruned against as if it were
  // one [see start_incumbent()]
  f_incumbentCell->store( start_incumbent() );
  // one exploration, parameterized by the open set that the strategy asks
  // for [see treeSolve()]; the only separate one is the parallel depth-first,
  // which runs its own workers [see ParallelDFSSolve()]
  {
   // Publish the result on success, or kError if exploration throws.
   // The exception propagates; lockGuard releases the Solver afterwards.
   struct SolveStateGuard
   {
    int & state;
    int result = Solver::kError;
    ~SolveStateGuard() { state = result; }
    } stateGuard{ f_state };
   if( astar )
    stateGuard.result = PBeFSSolve( globalMutex ,
				    get_int_par( intMaxThread ) );
   else
    stateGuard.result =
      parallelDFS ? ParallelDFSSolve( globalMutex ,
				      get_int_par( intMaxThread ) )
		  : treeSolve( globalMutex );
   }

  const bool minimizing = f_Block->get_objective_sense() != Objective::eMax;
  const double fenced = f_fenced_bound.load( std::memory_order_relaxed );
  f_open_bound = minimizing ? std::min( f_open_bound , fenced )
			    : std::max( f_open_bound , fenced );

  // an exploration that has been completed without ever finding a feasible
  // solution proves that there is none, or, with a cutoff, none better than
  // it, which the bound on the side of the nodes then says [see get_lb()]
  if( ( f_state == kOK ) && ( bestBound == no_incumbent() ) ) {
   if( start_incumbent() == no_incumbent() )
    f_state = kInfeasible;
   else {
    f_state = kCutOff;
    f_open_bound = start_incumbent();
    }
   }
  }

 // The summary also covers an eager root closed without entering explore(),
 // and the parallel search, whose worker nodes do not use the serial CSV log.
 if( f_log )
  ( *f_log ) << "[BranchAndXSolver] nodes_evaluated="
             << get_evaluated_nodes() << std::endl;

 changes = 0;
 v_changes.clear();
 return( f_state );

 }  // end( BranchAndXSolver::compute )


/*--------------------------------------------------------------------------*/

void BranchAndXSolver::discardTree( ExploringNode * root , OpenList & open ,
                                    std::list< ChangeSolver * > * solvers ,
                                    const ExploringNode * current )
{
 // the global relaxation bound: the best among those of the nodes left open
 // and of the one being evaluated, whose region covers that of its children;
 // with none of them there is no bound
 const bool minimizing =
  ( f_Block->get_objective_sense() != Objective::eMax );
 std::vector< double > bounds;
 if( current )
  bounds.push_back( current->get_bound() );

 // the nodes still in the open set are also children in the tree, so the
 // recursive deletion of the tree covers them; emptying the open set first
 // (without deleting) avoids a double delete
 while( ! open.empty() )
  bounds.push_back( open.pop()->get_bound() );

 if( bounds.empty() )
  f_open_bound = minimizing ? - Inf< double >() : Inf< double >();
 else
  f_open_bound = minimizing ? *std::min_element( bounds.begin() ,
                                                 bounds.end() )
                            : *std::max_element( bounds.begin() ,
                                                 bounds.end() );
 if( ! bounds.empty() )        // so do the nodes set aside unresolved
  add_unresolved_bounds( minimizing );
 delete_tree( root );
 delete solvers;
 f_treeRoot = nullptr;
 subOptimalNodes.clear();
 infeasibleNodes.clear();
 }

/*--------------------------------------------------------------------------*/

int BranchAndXSolver::reseedFrontier( OpenList & open ,
                                     std::list< ChangeSolver * > * solvers ,
                                     bool minimizing ,
                                     ExploringNode * & rootNode ,
                                     ExploringNode * & currentNode )
{
 // the retained tree is taken back: compute() guarantees it is only reused
 // under changes that leave it valid [see keeps_tree()], so its interior is
 // NOT re-derived, only its fenced frontier is re-evaluated
 rootNode = f_treeRoot;
 rootNode->initializeBound( minimizing );
 f_treeRoot = nullptr;  // ownership back to this solve
 currentNode = rootNode;
 // an undo Change made under the old data would bring them back, say a
 // bound that a Modification has moved since
 forget_undo( rootNode );

 std::list< ExploringNode * > frontier;
 frontier.swap( subOptimalNodes );
 if( Modification::may_grow_region( changes ) ) {
  // only a feasible region that may grow can un-fence an infeasible node:
  // otherwise (say, when only the Objective changes) that part of the
  // frontier stays fenced, with no re-evaluation at all
  frontier.splice( frontier.end() , infeasibleNodes );
  infeasibleNodes.clear();
  }

 // best (previous) bound first: the optimum almost surely lives in the first
 // few nodes, so the incumbent warms up immediately and the rest of the
 // frontier mostly just re-fences
 frontier.sort( [ minimizing ]( ExploringNode * a , ExploringNode * b ) {
  return( minimizing ? a->get_bound() < b->get_bound()
                     : a->get_bound() > b->get_bound() );
  } );

 int res = Solver::kOK;
 std::vector< ExploringNode * > reopened;  // pushed after the loop
 for( auto F : frontier ) {
  ExploringNode::moveBetweenNodes( currentNode , F , solvers );
  currentNode = F;
  F->initializeBound( minimizing );
  F->set_evaluated( true );
  bool toPrune = false;
  RelaxationSolver * nodeBranchSolver = nullptr;
  f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
  res = computeRelaxations( &f_RelaxationSolvers , F , minimizing , bestBound ,
			    bestSolution , f_incumbentCell , f_deadline ,
			    toPrune ,
			    nodeBranchSolver , relTol , absTol ,
			    maxThreadForSolvers );
  if( ( res == Solver::kOK ) && ( ! toPrune ) )
   res = computeHeuristic( &f_HeuristicSolvers , F , minimizing , bestBound ,
			   bestSolution , f_incumbentCell , f_deadline ,
			   toPrune ,
			   maxThreadForSolvers );
  if( inconclusive( res ) ) {  // set aside, still in the frontier
   record_unresolved( F->get_bound() , res );
   subOptimalNodes.push_back( F );
   res = Solver::kOK;
   continue;
   }
  if( res != Solver::kOK )
   break;
  if( ( ! toPrune ) &&
      ( ! cannot_improve( F->get_bound() , f_incumbentCell->load() ,
                          minimizing , relTol , absTol ) ) ) {
   // re-opened: the branching Changes of the previous solve, if any, are
   // still valid (any branching is), so they are reused rather than leaked
   if( F->getBranches().empty() )
    F->obtainBranchList( nodeBranchSolver );
   reopened.push_back( F );
   }
  else {
   record_fenced( F->get_bound() , minimizing );
   if( F->is_infeasible() )
    infeasibleNodes.push_back( F );
   else
    subOptimalNodes.push_back( F );
   }
  }

 if( res != Solver::kOK ) {          // leave the solvers at the root
  ExploringNode::moveBetweenNodes( currentNode , rootNode , solvers );
  currentNode = rootNode;
  return( res );
  }

 // hand the re-opened nodes to the open set so that the most promising is
 // explored first whatever the discipline: a LIFO stack receives them in
 // reverse, the others in bound order [see explore()]
 if( open.isLIFO() )
  for( auto it = reopened.rbegin() ; it != reopened.rend() ; ++it )
   open.push( *it );
 else
  for( auto n : reopened )
   open.push( n );

 return( Solver::kOK );

 }  // end( BranchAndXSolver::reseedFrontier )

/*--------------------------------------------------------------------------*/

int BranchAndXSolver::explore( OpenList & open , std::mutex & globalMutex ,
                               std::list< ChangeSolver * > * solvers ,
                               bool minimizing , int & counter ,
                               ExploringNode * rootNode ,
                               ExploringNode * currentNode , bool retain ,
                               std::chrono::high_resolution_clock::time_point
                                                                       start )
{
 RelaxationSolver * branchSolver = nullptr;
 int res = Solver::kOK;
 MoveStats moves;   // for the log only
 ExploringNode * oldNode = nullptr;
 int iterations = 0;      // extractions from the open set, for the log
 std::vector< ExploringNode * > kept;  // surviving children of a node
 // the child being evaluated, if any: the Solver are on it rather than on
 // currentNode until they are moved back to its father
 ExploringNode * child = nullptr;
 // if an inner Solver throws, the Solver are moved back to the root, so that
 // none of the Changes of the nodes is left on the Block, and the tree is
 // discarded, the child included if it is not in the tree yet
 OnUnwind unwind( [ & ]() {
  ExploringNode::moveBetweenNodes( child ? child : currentNode , rootNode ,
                                   solvers );
  if( child ) {
   // a child not in the tree yet shares its Change with the branching list
   // of its parent, which gives it up first, as when it fails
   auto parent = child->get_parent();
   auto & sibs = parent->get_children();
   if( std::find( sibs.begin() , sibs.end() , child ) == sibs.end() ) {
    for( auto & ch : parent->getBranches() )
     if( ch == child->get_f_change() )
      ch = nullptr;
    delete child;
    }
   }
  discardTree( rootNode , open , solvers , nullptr );
  } );
 // whether the loop stopped at a node whose bound cannot improve the
 // incumbent, which the open set gives best bound first: none of the open
 // nodes can, and they are all fenced as they would be at their pop
 bool fenced = false;

 while( ( ! open.empty() ) && ( nodeBudget > 1 ) &&
        ( timeBudget > std::chrono::duration< double >(
           std::chrono::high_resolution_clock::now() - start ).count() ) ) {
  if( double next ; open.next_bound( next ) &&
      cannot_improve( next , f_incumbentCell->load() , minimizing , relTol ,
                      absTol ) ) {
   fenced = true;
   break;
   }
  nodeBudget--;
  ++iterations;
  oldNode = currentNode;
  currentNode = open.pop();

  // a node that can no longer improve the incumbent is pruned where it is,
  // the solvers staying where they are, unless that would delete the node
  // they are on; a retained tree keeps it in the fenced frontier instead,
  // which needs the solvers on it
  if( ( ! retain ) &&
      cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
                      minimizing , relTol , absTol ) &&
      ExploringNode::can_prune_away( currentNode , oldNode ) ) {
   // its bound, which may be below the incumbent within the tolerances,
   // still bounds the region it fences [see get_lb()]; it was not evaluated
   // here, hence it has no row of its own in the log
   record_fenced( currentNode->get_bound() , minimizing );
   ExploringNode::prune_away( currentNode );
   currentNode = oldNode;
   continue;
   }

  // otherwise, a node not evaluated yet whose inherited bound cannot
  // improve the incumbent is fenced, or pruned, as it is: the solvers do not
  // descend into it, and no evaluation is logged
  if( currentNode->get_parent() && ( ! currentNode->is_evaluated() ) &&
      cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
		      minimizing , relTol , absTol ) ) {
   record_fenced( currentNode->get_bound() , minimizing );
   if( retain ) {  // it belongs to the fenced frontier
    subOptimalNodes.push_back( currentNode );
    currentNode = oldNode;
    }
   else
    currentNode =
      ExploringNode::pruneUnvisited( currentNode , oldNode , solvers );
   continue;
   }

  if( currentNode->get_parent() ) {  // at the root the solvers already are
   if( f_log ) {  // the clock is read for the log only
    const auto moveStart = std::chrono::high_resolution_clock::now();
    moves.changes += ExploringNode::moveBetweenNodes( oldNode , currentNode ,
                                                      solvers );
    ++moves.moves;
    moves.time += std::chrono::duration< double >(
                 std::chrono::high_resolution_clock::now() - moveStart )
                 .count();
    }
   else
    ExploringNode::moveBetweenNodes( oldNode , currentNode , solvers );
   }

  // with the lazy protocol the node is evaluated now, upon extraction,
  // rather than when it was created [see intBoundingProtocol]; a node is
  // evaluated at most once, whichever the protocol, and not at all if the
  // bound it carries (that of its parent) can no longer improve the
  // incumbent
  bool prunedHere = false;
  if( ( ! currentNode->is_evaluated() ) &&
      cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
                      minimizing , relTol , absTol ) ) {
   prunedHere = true;
   // No evaluation took place: do not add a row to the evaluation log.
   node_step( currentNode , NodeStep::ePruned );
   }
  else if( ! currentNode->is_evaluated() ) {
   decltype( start ) evalStart;  // the clock is read for the log only
   if( f_log )
    evalStart = std::chrono::high_resolution_clock::now();
   const double before = f_incumbentCell->load();
   f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
   res = evaluateNode( currentNode , *solvers , &f_RelaxationSolvers ,
		       &f_HeuristicSolvers , minimizing , bestBound ,
		       bestSolution , f_incumbentCell , f_deadline ,
		       prunedHere ,
		       branchSolver , maxThreadForSolvers , relTol , absTol ,
		       globalMutex , nullptr , false );
   const bool unresolved = inconclusive( res );
   if( unresolved ) {  // set aside, as if fenced
    record_unresolved( currentNode->get_bound() , res );
    prunedHere = true;
    res = Solver::kOK;
    }
   if( res == Solver::kInfeasible )
    currentNode->set_infeasible( true );
   logNode( f_log , iterations , currentNode , bestBound ,
	    std::chrono::duration< double >(
	      std::chrono::high_resolution_clock::now() - start )
	      .count() ,
	    std::chrono::duration< double >(
	      std::chrono::high_resolution_clock::now() - evalStart )
	      .count() ,
	    prunedHere || cannot_improve( currentNode->get_bound() ,
					  f_incumbentCell->load() ,
					  minimizing ,
					  relTol , absTol ) , & moves );
   node_step( currentNode , node_status( prunedHere ||
			      cannot_improve( currentNode->get_bound() ,
					      f_incumbentCell->load() ,
					      minimizing , relTol , absTol ) ,
					 unresolved ,
					 f_incumbentCell->load() != before ) );
   if( res != Solver::kOK ) {  // an infeasible root ends up here
    // leave the solvers at the root, the Changes of the node undone
    ExploringNode::moveBetweenNodes( currentNode , rootNode , solvers );
    discardTree( rootNode , open , solvers , currentNode );
    return( res );
    }
   if( ! prunedHere )
    currentNode->obtainBranchList( branchSolver );
   }

  // branching and evaluation of the new children
  if( ( ! prunedHere ) &&
      ( ! cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
                          minimizing , relTol , absTol ) ) ) {
   node_step( currentNode , NodeStep::eBranched );
   auto & branches = currentNode->getBranches();
   // a leaf, of which the brancher gives no Change, bounds the region it
   // closes: its bound joins those of the fenced nodes [see get_lb()]
   if( branches.empty() )
    record_fenced( currentNode->get_bound() , minimizing );
   kept.clear();         // survivors, pushed after the loop
   for( std::size_t i = 0 ; i < branches.size() ; ++i ) {
    ExploringNode * new_node = new ExploringNode( branches[ i ] ,
                                                  currentNode ,
                                                  currentNode->get_level()
                                                  + 1 , ++counter );
    // the relaxation bound of the parent is valid for the child, whose region
    // is a part of that of the parent: the child starts from it, and its own
    // evaluation can only improve it; the estimate is the one given by the
    // RelaxationSolver that branched, if any [see BranchEstimator]
    new_node->set_bound( currentNode->get_bound() );
    new_node->set_estimate( currentNode->child_estimate( i ) );
    if( boundingProtocol == Lazy ) {
     // the child is not evaluated now: it goes into the open set carrying the
     // relaxation bound of its parent, and will be evaluated if and when it is
     // extracted [see intBoundingProtocol]
     currentNode->get_children().push_back( new_node );
     // the child now owns the branching Change as its f_change: null the
     // entry so that ~Node does not double-delete it on teardown
     *( std::find( branches.begin() , branches.end() ,
                   new_node->get_f_change() ) ) = nullptr;
     kept.push_back( new_node );
     continue;
     }
    bool toPrune = false;
    decltype( start ) evalStart;  // the clock is read for the log only
    if( f_log )
     evalStart = std::chrono::high_resolution_clock::now();
    const double before = f_incumbentCell->load();
    f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
    child = new_node;
    res =
      evaluateNode( new_node , *solvers , &f_RelaxationSolvers ,
		    &f_HeuristicSolvers , minimizing , bestBound ,
		    bestSolution ,
		    f_incumbentCell , f_deadline , toPrune , branchSolver ,
		    maxThreadForSolvers , relTol , absTol , globalMutex );
    const bool unresolved = inconclusive( res );
    if( unresolved ) {  // set aside, as if fenced
     record_unresolved( new_node->get_bound() , res );
     toPrune = true;
     res = Solver::kOK;
     }
    logNode( f_log , iterations , new_node , bestBound ,
	     std::chrono::duration< double >(
	      std::chrono::high_resolution_clock::now() - start ).count() ,
	     std::chrono::duration< double >(
	      std::chrono::high_resolution_clock::now() - evalStart ).count() ,
	     toPrune || cannot_improve( new_node->get_bound() ,
					f_incumbentCell->load() , minimizing , relTol ,
					absTol ) , & moves );
    node_step( new_node , node_status( toPrune ||
			    cannot_improve( new_node->get_bound() ,
					    f_incumbentCell->load() ,
					    minimizing , relTol , absTol ) ,
				       unresolved ,
				       f_incumbentCell->load() != before ) );
    if( res != Solver::kOK ) {
     // leave the solvers at the root, the Changes of the child undone
     ExploringNode::moveBetweenNodes( new_node , rootNode , solvers );
     // This child is not linked into the tree yet. Transfer the Change
     // out of its parent's branch list before destroying the failed child.
     branches[ i ] = nullptr;
     delete new_node;
     discardTree( rootNode , open , solvers , currentNode );
     return( res );
     }
    // keep the node only if its relaxation bound can improve the incumbent
    if( ( ! toPrune ) &&
        ( ! cannot_improve( new_node->get_bound() , f_incumbentCell->load() ,
                            minimizing , relTol , absTol ) ) ) {
     new_node->obtainBranchList( branchSolver );
     currentNode->get_children().push_back( new_node );
     // the kept child now owns the branching Change as its f_change: null
     // the entry so that ~Node does not double-delete it on teardown
     *( std::find( branches.begin() , branches.end() ,
                   new_node->get_f_change() ) ) = nullptr;
     moveSolverToFather( new_node , solvers );
     child = nullptr;
     kept.push_back( new_node );  // pushed to the open set after the loop
     }
    else {  // fenced or pruned child
     record_fenced( new_node->get_bound() , minimizing );
     moveSolverToFather( new_node , solvers );
     child = nullptr;
     *( std::find( branches.begin() , branches.end() ,
                   new_node->get_f_change() ) ) = nullptr;
     if( retain ) {              // it belongs to the fenced frontier:
      currentNode->get_children().push_back( new_node );
      if( new_node->is_infeasible() )  // infeasibility certificates survive
       infeasibleNodes.push_back( new_node );  //  a region that cannot grow
      else
       subOptimalNodes.push_back( new_node );
      }
     else
      delete new_node;
     }
    }
   // hand the surviving children to the open set so that the most promising
   // (the first from branch()) is explored first whatever the discipline:
   // a LIFO stack receives them in reverse, the others in branching order
   if( open.isLIFO() )
    for( auto it = kept.rbegin() ; it != kept.rend() ; ++it )
     open.push( *it );
   else
    for( auto n : kept )
     open.push( n );
   branches.erase( std::remove( branches.begin() , branches.end() ,
                                nullptr ) , branches.end() );
   currentNode->clear_estimates();   // they went with their children
   if( currentNode->get_children().empty() ) {
    if( retain )                 // fathomed leaf: fenced frontier
     subOptimalNodes.push_back( currentNode );
    if( currentNode->get_toFather() ) {   // the root has nowhere to climb
     if( retain ) {
      for( const auto s : *solvers )
       s->apply( currentNode->get_toFather() , false );
      currentNode = currentNode->get_parent();
      }
     else
      currentNode = ExploringNode::prune( currentNode , solvers );
     }
    }
   }
  else {
   record_fenced( currentNode->get_bound() , minimizing );
   // fenced at pop: it belongs to the fenced frontier, the root included -
   // a retained tree whose root is fathomed would otherwise have an empty
   // frontier, and the next re-solve would have nothing to re-explore
   if( retain )
    subOptimalNodes.push_back( currentNode );
   if( currentNode->get_toFather() ) {   // the root has nowhere to climb
    if( retain ) {
     for( const auto s : *solvers )
      s->apply( currentNode->get_toFather() , false );
     currentNode = currentNode->get_parent();
     }
    else
     currentNode = ExploringNode::prune( currentNode , solvers );
    }
   }
  }

 // the nodes left open when a budget stops the loop are taken out of the
 // open set: the exploration is complete only if none of them can improve
 // the incumbent, whatever the budgets that remain; those left when the
 // loop stopped at a fenced node are all fenced
 bool complete = true;
 std::vector< ExploringNode * > leftOpen;
 // the global relaxation bound: the best among those of the open nodes
 f_open_bound = minimizing ? Inf< double >() : - Inf< double >();
 while( ! open.empty() ) {
  auto node = open.pop();
  leftOpen.push_back( node );
  if( fenced ) {           // fenced, as at their pop: no open bound
   record_fenced( node->get_bound() , minimizing );
   continue;
   }
  if( ! cannot_improve( node->get_bound() , f_incumbentCell->load() ,
                        minimizing , relTol , absTol ) )
   complete = false;
  f_open_bound = minimizing ? std::min( f_open_bound ,
                                        node->get_bound() )
                            : std::max( f_open_bound ,
                                        node->get_bound() );
  }

 // move the :ChangeSolver back to the root
 while( currentNode->get_toFather() ) {
  for( const auto s : *solvers )
   s->apply( currentNode->get_toFather() , false );
  currentNode = currentNode->get_parent();
  }

 if( retain ) {
  // retain the tree for future reoptimizations: the nodes left in the open
  // set (early stops) are open work, and those fenced are of the fenced
  // frontier, hence both part of the frontier to re-seed
  subOptimalNodes.insert( subOptimalNodes.end() , leftOpen.begin() ,
                          leftOpen.end() );
  f_treeRoot = rootNode;
  }
 else {
  // the nodes left in the open set are also children in the tree: the
  // recursive deletion of the tree covers them
  delete_tree( rootNode );
  }
 delete solvers;

 // open nodes that can improve are left only when the loop has run out of
 // one of the budgets: the node one is gone when a single node is left
 if( ! complete ) {
  add_unresolved_bounds( minimizing );
  return( nodeBudget <= 1 ? Solver::kStopIter : Solver::kStopTime );
  }
 if( add_unresolved_bounds( minimizing ) )
  return( out_of_time() ? int( Solver::kStopTime ) : f_unresolved_status );
 return( kOK );

 }  // end( BranchAndXSolver::explore )

/*--------------------------------------------------------------------------*/

int BranchAndXSolver::treeSolve( std::mutex & globalMutex )
{
 auto * solvers = new std::list< ChangeSolver * >();
 bool minimizing;
 initializeVariables( solvers , &f_RelaxationSolvers , &f_HeuristicSolvers ,
                      minimizing );

 auto start = std::chrono::high_resolution_clock::now();
 int counter = 0;

 // the open set *is* the exploration strategy: a LIFO stack explores
 // depth-first, a FIFO queue breadth-first, a relaxation-bound priority queue
 // best-first, and the dive variant wraps the latter so that each best node
 // is followed depth-first down to a leaf [see DiveOpenList]; best-estimate
 // is a priority queue on the estimates [see Node::estimate_key()]
 const BoundCmp cmp{ minimizing };
 std::unique_ptr< OpenList > openPtr;
 switch( solveType ) {
  case( DFS ):
   openPtr.reset( new StackOpenList() );
   break;
  case( BFS ):
   openPtr.reset( new QueueOpenList() );
   break;
  case( BestFS ):
   openPtr.reset( new PriorityOpenList( cmp ) );
   break;
  case( BestFSDive ):
   openPtr.reset( new DiveOpenList( cmp ) );
   break;
  case( BestEstimate ):
   openPtr.reset( new PriorityOpenList( BoundCmp{ minimizing , true } ) );
   break;
  default:
   delete solvers;
   throw( std::invalid_argument( "BranchAndXSolver::treeSolve: invalid "
                                 "intSolveMethod" ) );
  }
 OpenList & open = *openPtr;

 logHeader( f_log );

 ExploringNode * rootNode = new ExploringNode( nullptr , nullptr , 0 );
 RelaxationSolver * branchSolver = nullptr;
 // the tree is retained for reoptimization whatever the strategy [see
 // intReoptimize]: a re-solve re-seeds from the frontier of the retained
 // tree, in the order that the open set of this very strategy dictates
 const bool retain = ( reoptimize > 0 );
 int res;
 ExploringNode * currentNode = nullptr;
 // if an inner Solver throws at the root or in the re-seeding of the
 // frontier, the Solver are moved back to the root and the tree is
 // discarded; explore() does the same for itself
 bool exploring = false;
 OnUnwind unwind( [ & ]() {
  if( exploring )
   return;
  if( currentNode )
   ExploringNode::moveBetweenNodes( currentNode , rootNode , solvers );
  discardTree( rootNode , open , solvers , nullptr );
  } );
 if( f_treeRoot ) {
  delete rootNode;                  // the fresh root is not needed
  res = reseedFrontier( open , solvers , minimizing , rootNode , currentNode );
  }
 else {
  if( boundingProtocol == Lazy ) {
   // like any other node, the root is evaluated when it is extracted
   rootNode->initializeBound( minimizing );
   res = Solver::kOK;
   }
  else {
   const auto evalStart = std::chrono::high_resolution_clock::now();
   const double before = f_incumbentCell->load();
   f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
   res =
     initializeRoot( &f_RelaxationSolvers , &f_HeuristicSolvers , rootNode ,
		     minimizing , bestBound , bestSolution , f_incumbentCell ,
		     f_deadline , branchSolver , globalMutex , relTol ,
		     absTol );
   // Eager roots are already evaluated when explore() sees them, including
   // roots that close the entire solve: record them here exactly once.
   if( res == Solver::kInfeasible )
    rootNode->set_infeasible( true );
   logNode( f_log , 0 , rootNode , bestBound ,
	    std::chrono::duration< double >(
	      std::chrono::high_resolution_clock::now() - start )
	      .count() ,
	    std::chrono::duration< double >(
	      std::chrono::high_resolution_clock::now() - evalStart )
	      .count() ,
	    cannot_improve( rootNode->get_bound() , f_incumbentCell->load() ,
			    minimizing , relTol , absTol ) );
   if( res == Solver::kInfeasible )
    node_step( rootNode , NodeStep::eFathomed );
   else
    if( res == Solver::kOK )
     node_step( rootNode , node_status(
		 cannot_improve( rootNode->get_bound() ,
				 f_incumbentCell->load() , minimizing ,
				 relTol , absTol ) , false ,
		 f_incumbentCell->load() != before ) );
    else
     if( inconclusive( res ) )
      node_step( rootNode , NodeStep::eUnresolved );
   }
  if( res == Solver::kOK )
   open.push( rootNode );
  currentNode = rootNode;
  }

 if( res != Solver::kOK ) {
  if( inconclusive( res ) && retain ) {
   f_open_bound = rootNode->get_bound();
   f_treeRoot = rootNode;
   subOptimalNodes.push_back( rootNode );
   delete solvers;
   }
  else
   discardTree( rootNode , open , solvers , currentNode );
  return( res );
  }

 exploring = true;
 return( explore( open , globalMutex , solvers , minimizing , counter ,
                  rootNode , currentNode , retain , start ) );

 }  // end( BranchAndXSolver::treeSolve )

/*--------------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/

int BranchAndXSolver::workerDFS( Node * currentNode ,
                                 std::list< ChangeSolver * > & solvers ,
                                 std::vector< std::pair< RelaxationSolver * ,
                                              Solver * > > & relaxation ,
                                 std::vector< std::pair< ChangeSolver * ,
                                              Solver * > > & heuristic ,
                                 bool minimizing ,
                                 std::mutex & incumbentMutex ,
                                 std::atomic< int > & nodeBdg ,
                                 std::chrono::steady_clock::time_point
                                                                  deadline ,
                                 int & nameCounter )
{
 if( --nodeBdg <= 0 )
  return( Solver::kStopIter );
 if( std::chrono::steady_clock::now() > deadline )
  return( Solver::kStopTime );

 RelaxationSolver * branchSolver = nullptr;
 bool toPrune = false;
 // out-of-mutex reads of the shared incumbent may be slightly stale, only
 // making the pruning marginally less aggressive; every incumbent update
 // happens under incumbentMutex with a double check. The solvers run serially
 // (the per-node-solvers parallelism does not lock the incumbent), so the
 // globalMutex argument is unused here
 f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
 // if an inner Solver throws, the Solver go back to the father, and so on
 // up to the subtree that the worker has claimed [see ParallelDFSSolve()]
 OnUnwind back( [ & ]() { moveSolverToFather( currentNode , &solvers ); } );
 int res = evaluateNode( currentNode , solvers , &relaxation , &heuristic ,
			 minimizing , bestBound , bestSolution ,
			 f_incumbentCell ,
			 f_deadline , toPrune , branchSolver , 1 , relTol ,
			 absTol ,
			 incumbentMutex , &incumbentMutex );
 if( inconclusive( res ) ) {  // set aside, as if fenced
  {
   std::lock_guard< std::mutex > guard( incumbentMutex );
   record_unresolved( currentNode->get_bound() , res );
   }
  moveSolverToFather( currentNode , &solvers );
  return( Solver::kOK );
  }
 // whatever the outcome, the Solver go back to the father, so that a stopped
 // worker leaves them at the root of the subtree it has claimed
 if( res != ThinComputeInterface::kOK ) {
  moveSolverToFather( currentNode , &solvers );
  return( res );
  }

 if( toPrune ||
     cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
		     minimizing , relTol , absTol ) )
  record_fenced( currentNode->get_bound() , minimizing );
 if( ( ! toPrune ) &&
     ( ! cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
                         minimizing , relTol , absTol ) ) ) {
  // a leaf, of which the brancher gives no Change, bounds the region it
  // closes
  auto branches = branchSolver->branch();
  if( branches.empty() )
   record_fenced( currentNode->get_bound() , minimizing );
  struct UnusedBranches
  {
   std::vector< Change * > & branches;
   ~UnusedBranches() {
    for( auto change : branches )
     delete change;
    }
   } cleanup{ branches };
  for( auto & br : branches ) {
   // the node lives as long as its exploration, i.e., in this frame
   DFSNode new_node( br , ++nameCounter );
   br = nullptr;  // the stack node owns this Change; the guard owns the rest
   new_node.set_bound( currentNode->get_bound() );  // inherited
   int RV = workerDFS( & new_node , solvers , relaxation , heuristic ,
                       minimizing , incumbentMutex , nodeBdg , deadline ,
                       nameCounter );
   if( RV != Solver::kOK ) {
    moveSolverToFather( currentNode , &solvers );
    return( RV );
    }
   }
  }

 moveSolverToFather( currentNode , &solvers );
 return( Solver::kOK );

 }  // end( BranchAndXSolver::workerDFS )

/*--------------------------------------------------------------------------*/

int BranchAndXSolver::ParallelDFSSolve( std::mutex & globalMutex , int K )
{
 // the copies of the Block and their Solver last as long as this solve
 struct DropWorkers {
  BranchAndXSolver * bxs;
  ~DropWorkers() { bxs->dropWorkerSolvers(); }
  } dropWorkers{ this };
 createWorkerSolvers( K );

 // the serial Solver set drives the ramp-up
 std::list< ChangeSolver * > solvers;
 bool minimizing;
 initializeVariables( &solvers , &f_RelaxationSolvers , &f_HeuristicSolvers ,
                      minimizing );

 const auto deadline = f_deadline;
 std::atomic< int > nodeBdg( nodeBudget );

 // ramp-up- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // ordered (FIFO = discovery order) BestFS-style expansion with the serial
 // Solver set: every node put in the pool has its relaxation bound, branching
 // Changes (see obtainBranchList()) and undo (toFather) already computed,
 // so the workers can later claim it by just re-applying the Changes found
 // on its path, which are plain data usable by any Solver
 int nameCounter = 0;
 ExploringNode * rootNode = new ExploringNode( nullptr , nullptr , 0 );
 ExploringNode * currentNode = rootNode;
 // the child being evaluated, if any; if an inner Solver throws at the root
 // or during the ramp-up, the Solver are moved back to the root and the
 // ramp-up tree is deleted, the child included (it owns its Change, which
 // left the branches of its father)
 ExploringNode * child = nullptr;
 bool rampUp = true;
 OnUnwind rampUnwind( [ & ]() {
  if( ! rampUp )
   return;
  ExploringNode::moveBetweenNodes( child ? child : currentNode , rootNode ,
                                   &solvers );
  if( child ) {
   auto & sibs = child->get_parent()->get_children();
   if( std::find( sibs.begin() , sibs.end() , child ) == sibs.end() )
    delete child;
   }
  delete_tree( rootNode );
  } );
 RelaxationSolver * branchSolver = nullptr;
 f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
 int res = initializeRoot( &f_RelaxationSolvers , &f_HeuristicSolvers ,
                           rootNode , minimizing , bestBound , bestSolution ,
                           f_incumbentCell , f_deadline , branchSolver ,
                           globalMutex , relTol , absTol );
 if( res != Solver::kOK ) {
  if( inconclusive( res ) )        // the bound of the root, if any
   f_open_bound = rootNode->get_bound();
  delete rootNode;
  return( res );
  }

 std::deque< ExploringNode * > pool;
 pool.push_back( rootNode );
 const std::size_t target = std::size_t( 4 * K );

 while( ( ! pool.empty() ) && ( pool.size() < target ) &&
        ( --nodeBdg > 0 ) &&
        ( std::chrono::steady_clock::now() < deadline ) ) {
  ExploringNode * oldNode = currentNode;
  currentNode = pool.front();
  pool.pop_front();
  if( currentNode->get_parent() )
   ExploringNode::moveBetweenNodes( oldNode , currentNode , &solvers );

  if( cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
		      minimizing , relTol , absTol ) )
   record_fenced( currentNode->get_bound() , minimizing );
  if( ! cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
                        minimizing , relTol , absTol ) ) {
   auto & branches = currentNode->getBranches();
   if( branches.empty() )  // a leaf: its bound bounds the region it closes
    record_fenced( currentNode->get_bound() , minimizing );
   for( Change *& br : branches ) {
    auto new_node = new ExploringNode(
      br , currentNode , currentNode->get_level() + 1 , ++nameCounter );
    br = nullptr;  // transfer ownership before any error/stop can destroy it
    new_node->set_bound( currentNode->get_bound() );  // inherited
    bool toPrune = false;
    RelaxationSolver * nodeBranchSolver = nullptr;
    f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
    child = new_node;
    res = evaluateNode( new_node , solvers , &f_RelaxationSolvers ,
			&f_HeuristicSolvers , minimizing , bestBound ,
			bestSolution , f_incumbentCell , f_deadline , toPrune ,
			nodeBranchSolver , 1 , relTol , absTol , globalMutex );
    if( inconclusive( res ) ) {  // set aside, as if fenced
     record_unresolved( new_node->get_bound() , res );
     toPrune = true;
     res = Solver::kOK;
     }
    if( res != Solver::kOK ) {
     moveSolverToFather( new_node , &solvers );
     child = nullptr;
     delete new_node;
     break;
     }
    // either way the ownership of br leaves the branches of currentNode
    // (the kept child owns it as its f_change, the discarded one died
    // with it): null the entry so that ~Node does not double-delete it

    if( ( ! toPrune ) &&
        ( ! cannot_improve( new_node->get_bound() , f_incumbentCell->load() ,
                            minimizing , relTol , absTol ) ) ) {
     new_node->obtainBranchList( nodeBranchSolver );
     pool.push_back( new_node );
     currentNode->get_children().push_back( new_node );
     moveSolverToFather( new_node , &solvers );
     child = nullptr;
     }
    else {  // fenced or pruned: discard the child
     record_fenced( new_node->get_bound() , minimizing );
     moveSolverToFather( new_node , &solvers );
     child = nullptr;
     delete new_node;
     }
    }
   if( res != Solver::kOK )
    break;
   }
  }

 // back to the root, ready for the workers
 ExploringNode::moveBetweenNodes( currentNode , rootNode , &solvers );
 rampUp = false;

 // workers - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // each worker repeatedly claims the OLDEST open subtree of the pool
 // (preserving the sequential search order), positions its own Solver set
 // on it by re-applying the Changes of its path, explores it depth-first
 // and un-winds back to the root via the (already computed) toFather
 std::atomic< int > result( res );
 // the first exception of a worker, given to the caller once all are done
 // and the tree is deleted
 std::exception_ptr error;
 std::mutex errorMutex;
 if( ( res == Solver::kOK ) && ( ! pool.empty() ) ) {
  std::mutex poolMutex , incumbentMutex;
  std::atomic< std::size_t > poolSize( pool.size() );
  std::atomic< int > busy( 0 );
  // an idle worker waits on this for the pool to be fed or for the last
  // busy worker to finish, both of which happen under poolMutex
  std::condition_variable poolChanged;

  auto workerBody = [ & ]( int w ) {
   auto & ws = v_workerSolvers[ w ];
   std::list< ChangeSolver * > wsolvers;
   for( auto & pr : ws.relaxation )
    wsolvers.push_back( pr.first );
   for( auto & pr : ws.heuristic )
    wsolvers.push_back( pr.first );
   int wNameCounter = ( w + 1 ) * 10000000;  // disjoint per-worker names
   std::vector< Change * > path;  // the Changes from a node to the root

   while( result.load() == Solver::kOK ) {
    ExploringNode * node;
    {
     std::unique_lock< std::mutex > guard( poolMutex );
     // the pool may be re-fed by the work-sharing of a busy worker: only an
     // empty pool with NO busy worker means there is no work left
     poolChanged.wait( guard , [ & ] {
      return( ( ! pool.empty() ) || ( busy.load() == 0 ) ||
              ( result.load() != Solver::kOK ) );
      } );
     if( pool.empty() || ( result.load() != Solver::kOK ) )
      break;
     node = pool.front();
     pool.pop_front();
     --poolSize;
     ++busy;
     }

    // claim the subtree: re-apply the path of Changes from the root
    path.clear();
    for( auto n = node ; n ; n = n->get_parent() )
     if( n->get_f_change() )
      path.push_back( n->get_f_change() );
    for( auto it = path.rbegin() ; it != path.rend() ; ++it )
     for( auto s : wsolvers )
      s->apply( *it , false );
    // if an inner Solver throws, the Solver are back at node [see
    // workerDFS()], and from there they go back to the root
    OnUnwind unclaim( [ & ]() {
     for( auto n = node ; n ; n = n->get_parent() )
      if( n->get_toFather() )
       for( auto s : wsolvers )
        s->apply( n->get_toFather() , false );
     } );

    // explore the subtree depth-first, unless meanwhile fenced
    if( cannot_improve( node->get_bound() , f_incumbentCell->load() ,
			minimizing ,
			relTol , absTol ) )
     record_fenced( node->get_bound() , minimizing );
    if( ! cannot_improve( node->get_bound() , f_incumbentCell->load() ,
                          minimizing , relTol , absTol ) ) {
     bool first = true;
     for( auto & br : node->getBranches() ) {
      if( ! br )                 // child discarded during the ramp-up
       continue;

      // work-sharing: if the pool is REALLY starving (less than half the
      // workers could claim something), donate this branch to it (eagerly
      // evaluated like in the ramp-up, so it is claimable) rather than
      // exploring it; the donated child hangs off the claimed node, which
      // always outlives it, so the path stays replayable. The first branch
      // is always explored locally, and the threshold is conservative: on
      // small subtrees an aggressive donation policy costs more (one eager
      // evaluation per donation) than it parallelizes
      if( ( ! first ) && ( 2 * poolSize.load() < std::size_t( K ) ) ) {
       auto new_node = new ExploringNode( br , node ,
                                          node->get_level() + 1 ,
                                          ++wNameCounter );
       br = nullptr;
       moveSolverToSon( new_node , &wsolvers );
       // if an inner Solver throws, the Solver go back to the claimed node,
       // and the child, not donated yet, is deleted
       bool settled = false;
       OnUnwind back( [ & ]() {
        if( settled )
         return;
        moveSolverToFather( new_node , &wsolvers );
        delete new_node;
        } );
       new_node->set_bound( node->get_bound() );  // inherited
       bool toPrune = false;
       RelaxationSolver * nodeBranchSolver = nullptr;
       f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
       int RV = computeRelaxations( &ws.relaxation , new_node , minimizing ,
				    bestBound , bestSolution ,
				    f_incumbentCell ,
				    f_deadline , toPrune , nodeBranchSolver ,
				    relTol , absTol , 1 , &incumbentMutex );
       if( RV == Solver::kOK && ! toPrune )
	RV = computeHeuristic( &ws.heuristic , new_node , minimizing ,
			       bestBound ,
			       bestSolution , f_incumbentCell , f_deadline ,
			       toPrune , 1 , &incumbentMutex );
       if( inconclusive( RV ) ) {  // set aside, as if fenced
	{
	 std::lock_guard< std::mutex > guard( incumbentMutex );
	 record_unresolved( new_node->get_bound() , RV );
	 }
	toPrune = true;
	RV = Solver::kOK;
        }
       // the branches are asked while the Solver are still at the child,
       // whose relaxation they come out of, as everywhere else [see
       // obtainBranchList()]: only then the Solver goes back to the father
       const bool donate = ( RV == Solver::kOK ) && ( ! toPrune ) &&
                           ( ! cannot_improve( new_node->get_bound() ,
                                               f_incumbentCell->load() ,
                                               minimizing , relTol ,
                                               absTol ) );
       if( donate )
        new_node->obtainBranchList( nodeBranchSolver );
       moveSolverToFather( new_node , &wsolvers );
       settled = true;               // the Solver are back: nothing to undo
       if( RV != Solver::kOK ) {
        delete new_node;
        int expected = Solver::kOK;
        result.compare_exchange_strong( expected , RV );
        break;
        }
       if( donate ) {
        node->get_children().push_back( new_node );
        {
         std::lock_guard< std::mutex > guard( poolMutex );
         pool.push_back( new_node );
         ++poolSize;
         }
        poolChanged.notify_one();
        }
       else {  // pruned or fenced: nothing to donate
	record_fenced( new_node->get_bound() , minimizing );
	delete new_node;
        }
       continue;
       }

      // the DFSNode takes the ownership of the branching Change: null the
      // entry so that ~Node does not double-delete it on the final cleanup
      DFSNode new_node( br , ++wNameCounter );
      new_node.set_bound( node->get_bound() );  // inherited
      br = nullptr;
      first = false;
      int RV = workerDFS( & new_node , wsolvers , ws.relaxation ,
                          ws.heuristic , minimizing , incumbentMutex ,
                          nodeBdg , deadline , wNameCounter );
      if( RV != Solver::kOK ) {
       int expected = Solver::kOK;
       result.compare_exchange_strong( expected , RV );
       break;
       }
      }
     }

    // un-wind back to the root via the toFather of the path
    for( auto n = node ; n ; n = n->get_parent() )
     if( n->get_toFather() )
      for( auto s : wsolvers )
       s->apply( n->get_toFather() , false );

    {
     std::lock_guard< std::mutex > guard( poolMutex );
     --busy;
     }
    poolChanged.notify_all();
    }
   };

  // an exception of a worker stops all of them: the others claim no more
  // subtrees, and the spent node budget ends the one they are exploring
  auto workerLoop = [ & ]( int w ) {
   try {
    workerBody( w );
    }
   catch( ... ) {
    {
     std::lock_guard< std::mutex > guard( errorMutex );
     if( ! error )
      error = std::current_exception();
     }
    nodeBdg.store( 0 );
    {
     std::lock_guard< std::mutex > guard( poolMutex );
     result.store( Solver::kError );
     }
    poolChanged.notify_all();
    }
   };

  std::vector< std::thread > workers;
  workers.reserve( K );
  for( int w = 0 ; w < K ; ++w )
   workers.emplace_back( workerLoop , w );
  for( auto & t : workers )
   t.join();
  }



 // The root region covers every unfinished worker/subtree, including work
 // interrupted before its local bound could be reduced. Preserve it before
 // destroying the temporary parallel tree.
 if( result.load() != Solver::kOK || nodeBdg <= 0 )
  f_open_bound = rootNode->get_bound();

 // cleanup of the ramp-up tree- - - - - - - - - - - - - - - - - - - - - - - -
 delete_tree( rootNode );
 if( error )
  std::rethrow_exception( error );

 if( ( result.load() == Solver::kOK ) && ( nodeBdg <= 0 ) )
  return( Solver::kStopIter );
 // all explored but the nodes set aside unresolved, which alone bound what
 // is left [see add_unresolved_bounds()]
 if( result.load() == Solver::kOK ) {
  f_open_bound = minimizing ? Inf< double >() : - Inf< double >();
  if( add_unresolved_bounds( minimizing ) )
   return( out_of_time() ? int( Solver::kStopTime ) : f_unresolved_status );
  }
 return( result.load() );

 }  // end( BranchAndXSolver::ParallelDFSSolve )

/*--------------------------------------------------------------------------*/

int BranchAndXSolver::PBeFSSolve( std::mutex & globalMutex , int K )
{
 // as in the other explorations [see initializeVariables()]
 if( f_RelaxationSolvers.empty() )
  throw( std::logic_error( "BranchAndXSolver::PBeFSSolve: no "
         "RelaxationSolver, the BlockSolverConfig must describe one" ) );
 K = std::max( 1 , K );
 // the copies of the Block and their Solver last as long as this solve
 struct DropWorkers {
  BranchAndXSolver * bxs;
  ~DropWorkers() { bxs->dropWorkerSolvers(); }
  } dropWorkers{ this };
 createWorkerSolvers( Index( K ) );
 const bool minimizing =
  ( f_Block->get_objective_sense() != Objective::eMax );
 BXContext c( relTol , absTol , minimizing , boundingProtocol == Eager ,
              ( solveType == DFS ) || ( solveType == BestFSDive ) ,
              globalMutex , f_deadline , * f_incumbentCell ,
              f_evaluated_nodes );
 for( auto & ws : v_workerSolvers ) {
  c.relaxation.push_back( & ws.relaxation );
  c.heuristic.push_back( & ws.heuristic );
  }

 // the strategy as a selection of PBeFS: the dive of BestFSDive goes
 // down to a leaf whatever the bound of the child
 PB::ParallelBBOptions o;
 const auto select = []( auto & b , int m ) {
  switch( m ) {
   case( DFS ):    b.selection = PB::Selection::depth_first; break;
   case( BFS ):    b.selection = PB::Selection::breadth_first; break;
   case( BestFS ): b.selection = PB::Selection::best_first; break;
   case( BestEstimate ): b.selection = PB::Selection::best_estimate; break;
   default:
    b.selection = PB::Selection::plunging;
    b.plunge_gap = Inf< double >();
   }
  };
 select( o , solveType );
 // the racers, at most one per worker [see vintPBeFSRace]
 for( std::size_t k = 0 ; ( k < pbefsRace.size() ) && ( k < Index( K ) ) ;
      ++k ) {
  o.race.emplace_back();
  select( o.race.back() , pbefsRace[ k ] );
  }
 if( pbefsRaceNodes > 0 )
  o.race_nodes = std::size_t( pbefsRaceNodes );
 o.rel_gap = relTol;
 o.abs_gap = absTol == Inf< double >() ? 0 : absTol;
 if( nodeBudget < INT_MAX )
  o.node_limit = std::size_t( std::max( 1 , nodeBudget ) );
 if( timeBudget < Inf< double >() )
  o.time_limit = timeBudget;
 o.threads = unsigned( K );
 if( pbefsSpawnDepth > 0 )
  o.spawn_depth = unsigned( pbefsSpawnDepth );
 if( pbefsBudget > 0 )
  o.budget = std::uint64_t( pbefsBudget );
 o.split_shared = pbefsSplitShared;
 if( start_incumbent() != no_incumbent() )
  o.incumbent = c.sign() * start_incumbent();

 // the tree is kept with intReoptimize and no cutoff [see compute()]
 const std::vector< sp_Mod > told = std::move( v_changes );
 v_changes.clear();
 c.keep = ( reoptimize > 0 ) && ( ! o.incumbent );
 f_keptRepair = KeptTreeRepair{};
 if( ! c.keep )
  f_pbefsTree.reset();
 // the OneVarConstraint of the Block of each worker, whose bounds the
 // nodes keep [see BXBoxes]
 std::vector< std::unique_ptr< BXBoxes > > boxes;
 if( c.keep )
  for( Index w = 0 ; w < Index( K ) ; ++w ) {
   boxes.push_back( std::make_unique< BXBoxes >(
                     w ? v_workerSolvers[ w ].block : f_Block ) );
   c.boxes.push_back( boxes.back().get() );
   }
 const auto search = [ & ]( void ) {
  if( ! c.keep ) {
   const BXTree t{ & c };
   return( PB::parallel_branch_and_bound( t , PB::bb_scheme( pbefsScheme ) ,
                                          o ) );
   }
  BXSearch p{ pbefsScheme , K , int( solveType ) , c.eager , minimizing ,
              pbefsRace , pbefsRaceNodes , relTol , absTol , nodeBudget ,
              timeBudget , pbefsSpawnDepth , pbefsBudget ,
              pbefsSplitShared };
  const BXBoxes & b0 = * boxes.front();
  auto kept = std::static_pointer_cast< BXKept >( f_pbefsTree );
  if( kept && ( kept->search == p ) ) {
   // a re-solve, at the next epoch; when the Variable or the Constraint
   // change, the numbering of the ColVariable does, and no bounds read
   // before hold [see BXBoxes]
   ++kept->epoch;
   if( ( b0.size() != kept->tracked ) ||
       ( b0.cons.size() != kept->bounding ) ||
       std::any_of( told.begin() , told.end() , []( const sp_Mod & m ) {
        return( Modification::changes_structure( m->changes() ) ); } ) ) {
    kept->valid = kept->epoch;
    kept->tracked = b0.size();
    kept->bounding = b0.cons.size();
    kept->grown.assign( b0.size() , 0 );
    }
   kept->excluded = 0;
   if( ! told.empty() )             // the nodes are evaluated again
    kept->inc.on( PB::BBNodesUpdated< BXNode >{
     [ minimizing ]( BXNode & n ) {
      if( n.p )
       stale( *n.p , minimizing );
      } } );
   BXBatch b{ *kept , b0 , {} , kept->epoch , minimizing ,
              std::vector< bool >( b0.size() , false ) };
   b0.read( b.now );
   for( const auto & ch : told )
    tell( b , *ch );
   for( std::uint32_t j = 0 ; j < b0.size() ; ++j )
    if( b.all || b.grown[ j ] )
     kept->grown[ j ] = kept->epoch;
   revalue( *kept , told , f_Block , c.sign() );
   }
  else {                            // from the root
   kept = std::make_shared< BXKept >( o , PB::bb_scheme( pbefsScheme ) ,
                                      std::move( p ) );
   kept->tracked = b0.size();
   kept->bounding = b0.cons.size();
   kept->grown.assign( b0.size() , 0 );
   f_pbefsTree = kept;
   }
  c.epoch = kept->epoch;
  c.valid = kept->valid;
  // the tree is lost with an exception, and searched from the root after
  struct Guard {
   BranchAndXSolver * bxs;
   BXKept & k;
   bool done = false;
   ~Guard() {
    k.t.c = nullptr;
    if( ! done )
     bxs->f_pbefsTree.reset();
    }
   } guard{ this , *kept };
  kept->t.c = & c;
  auto sol = kept->inc.solve();
  guard.done = true;
  const auto & rs = kept->inc.repair_stats();
  f_keptRepair = KeptTreeRepair{ rs.leaves , rs.seeds ,
                                 kept->excluded.load() , rs.restarted };
  // the incumbent of the next re-solve, and whether its value can be
  // computed again out of the Objective [see revalue()]
  kept->value = sol.node ? c.sign() * sol.value
                         : std::numeric_limits< double >::quiet_NaN();
  kept->evaluable = false;
  if( sol.node && ( *sol.node )->solution ) {
   ( *sol.node )->solution->write( f_Block );
   const double v = objective_value( f_Block );
   kept->evaluable = std::abs( v - kept->value ) <=
                     1e-9 * std::max( 1.0 , std::abs( kept->value ) );
   }
  return( sol );
  };
 const auto s = search();

 if( c.error.load() != kOK ) {
  f_pbefsTree.reset();
  return( c.error.load() );
  }
 // the solution is that of the incumbent node
 if( s.node && ( *s.node )->solution ) {
  // the value of the search, which the incumbent kept by a re-solve may
  // have been given again [see revalue()]
  bestBound = c.sign() * s.value;
  f_incumbentCell->store( bestBound );
  delete bestSolution;
  bestSolution = ( *s.node )->solution.release();
  }
 // the nodes set aside unresolved bound what is left, as the open ones do
 // [see add_unresolved_bounds()]
 v_unresolved.insert( v_unresolved.end() , c.unresolved.begin() ,
                      c.unresolved.end() );
 switch( s.status ) {
  case( PB::BBStatus::node_limit ):
   f_open_bound = c.sign() * s.bound;
   add_unresolved_bounds( minimizing );
   return( kStopIter );
  case( PB::BBStatus::time_limit ):
   f_open_bound = c.sign() * s.bound;
   add_unresolved_bounds( minimizing );
   return( kStopTime );
  default:
   f_open_bound = minimizing ? Inf< double >() : - Inf< double >();
   if( add_unresolved_bounds( minimizing ) )
    return( out_of_time() ? kStopTime : kLowPrecision );
   return( kOK );
  }
 }  // end( BranchAndXSolver::PBeFSSolve )

/*--------------------------------------------------------------------------*/

void BranchAndXSolver::checkPBeFSScheme( const std::string & name )
{
 try {
  ( void ) PB::bb_scheme( name );
  }
 catch( const std::invalid_argument & ) {
  throw( std::invalid_argument( "BranchAndXSolver::set_par: PBeFS has no "
                                "scheme " + name ) );
  }
 }

/*--------------------------------------------------------------------------*/

bool BranchAndXSolver::add_unresolved_bounds( bool minimizing )
{
 bool open = false;
 for( const auto b : v_unresolved ) {
  f_open_bound = minimizing ? std::min( f_open_bound , b )
                            : std::max( f_open_bound , b );
  open |= ! cannot_improve( b , f_incumbentCell->load() , minimizing ,
                            relTol , absTol );
  }
 return( open );
 }

/*--------------------------------------------------------------------------*/

void BranchAndXSolver::discardRetainedTree( bool keepPBeFS )
{
 if( ! keepPBeFS )
  f_pbefsTree.reset();
 if( ! f_treeRoot )
  return;

 delete_tree( f_treeRoot );
 f_treeRoot = nullptr;
 subOptimalNodes.clear();
 infeasibleNodes.clear();

 }  // end( BranchAndXSolver::discardRetainedTree )

/*--------------------------------------------------------------------------*/

void BranchAndXSolver::process_outstanding_Modification( void )
{
 Lst_sp_Mod v_mod_tmp;              // temporary list of modifications

 // try to acquire lock, spin on failure
 while( f_mod_lock.test_and_set( std::memory_order_acquire ) );

 for( auto mod : v_mod )
  v_mod_tmp.push_back( mod );       // copy v_mod in v_mod_tmp

 v_mod.clear();

 f_mod_lock.clear( std::memory_order_release );  // release lock

 if( v_mod_tmp.empty() )
  return;

 // what the Modification change, composed by or-ing their bits: the
 // Modification say it themselves [see Modification::changes()], whatever
 // the RelaxationSolver; one at a time, those in a GroupModification
 // included, since whether the tree survives depends on the kind and the
 // direction of each change [see keeps_tree()], and this is lost once its
 // bits are or-ed with those of others: one that the tree does not survive,
 // or a physical one that says nothing of the model, counts as anything
 std::function< void( const sp_Mod & ) > add =
  [ & ]( const sp_Mod & mod ) {
   if( auto gmod = dynamic_cast< const GroupModification * >( mod.get() ) ) {
    for( const auto & sub : gmod->sub_Modifications() )
     add( sub );
    return;
    }
   const auto c = mod->changes();
   if( ( Modification::is_physical( c ) &&
         ( ! Modification::changes_variables( c ) ) &&
         ( ! Modification::changes_constraints( c ) ) &&
         ( ! Modification::changes_objective( c ) ) ) ||
       ( ! keeps_tree( c ) ) )
    changes = Modification::eModAll;
   else {
    changes |= c;
    v_changes.push_back( mod );
    }
   };

 for( const auto & mod : v_mod_tmp )
  add( mod );

 }  // end( BranchAndXSolver::process_outstanding_Modification )

/*--------------------------------------------------------------------------*/

bool BranchAndXSolver::keeps_tree( Modification::ModConcern c )
{
 // the branching Changes act on the Variable and on the Constraint (fixing
 // the former, changing the bounds of either): a change of the data of the
 // Variable may be undone by them when moving across the tree, a removed
 // Variable or Constraint may be one they act upon, and a Variable that
 // becomes continuous may have been branched upon as an integer one
 // (x <= 0 and x >= 1 do not cover ( 0 , 1 )), so that the leaves no longer
 // cover the region; anything else is a relaxation or a restriction that
 // the re-evaluation of the frontier takes care of [see reseedFrontier()],
 // an added Variable being free in every node and an added Constraint
 // holding in every node
 if( c & Modification::eModVarData )
  return( false );
 if( Modification::changes_integrality( c ) &&
     Modification::may_grow_region( c ) )
  return( false );
 if( ( c & Modification::eModVarSet ) &&
     Modification::may_shrink_region( c ) )
  return( false );
 if( ( c & Modification::eModCnsSet ) &&
     Modification::may_grow_region( c ) )
  return( false );
 return( true );

 }  // end( BranchAndXSolver::keeps_tree )

/*--------------------------------------------------------------------------*/
/*------------------ End File BranchAndXSolver.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
