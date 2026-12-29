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

#include <algorithm>
#include <chrono>
#include <iostream>
#include <cmath>
#include <deque>
#include <memory>
#include <stack>
#include <system_error>
#include <thread>
#include <functional>
#include <condition_variable>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>
#include <exception>
#include <mutex>
#include <optional>
#include <type_traits>

#include "BranchAndXSolver.h"

#include "Change.h"

#include "ColVariable.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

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

/// the depth of the nodes of the tree under \p node, \p node included,
/// that of \p node being \p level

static void set_levels( ExploringNode * node , int level )
{
 node->set_level( level );
 for( auto child : node->get_children() )
  set_levels( child , level + 1 );
 }

/// the leaves of the tree under \p node, appended to \p leaves

static void open_leaves( ExploringNode * node ,
                         std::vector< ExploringNode * > & leaves )
{
 if( node->get_children().empty() ) {
  leaves.push_back( node );
  return;
  }
 for( auto child : node->get_children() )
  open_leaves( child , leaves );
 }

/// the largest name of the nodes of the tree under \p node

static int max_name( ExploringNode * node )
{
 int name = node->get_name();
 for( auto child : node->get_children() )
  name = std::max( name , max_name( child ) );
 return( name );
 }

/// collapse into \p node each subtree of the retained tree under it whose
/// leaves are all infeasible, which \p node then is; returns whether
/// \p node is an infeasible leaf

static bool collapse_infeasible( ExploringNode * node , bool minimizing )
{
 auto & children = node->get_children();
 if( children.empty() )
  return( node->is_infeasible() );
 bool infeasible = true;
 for( auto child : children )
  infeasible &= collapse_infeasible( child , minimizing );
 if( ! infeasible )
  return( false );
 for( auto child : children )
  delete_tree( child );
 children.clear();
 node->clear_estimates();
 node->set_infeasible( true );
 node->set_bound( minimizing ? Inf< double >() : - Inf< double >() );
 return( true );
 }

/// the leaves of the tree under \p node, the infeasible ones in \p inf and
/// the others in \p sub

static void collect_leaves( ExploringNode * node ,
                            std::list< ExploringNode * > & sub ,
                            std::list< ExploringNode * > & inf )
{
 if( node->get_children().empty() ) {
  ( node->is_infeasible() ? inf : sub ).push_back( node );
  return;
  }
 for( auto child : node->get_children() )
  collect_leaves( child , sub , inf );
 }

/// whether the relaxation bounds of the nodes stay valid under \p c: the
/// optimum of a node can only get worse, i.e., the region does not grow and
/// the objective does not get better (lower when minimizing, higher when
/// maximizing)
static bool bounds_stay_valid( Modification::ModConcern c , bool minimizing )
{
 return( minimizing ? Modification::lower_bound_stays_valid( c )
                    : ! ( Modification::may_grow_region( c ) ||
                          ( c & Modification::eObjUp ) ) );
 }

/// the time by which a solve has to end, max() if none
using Deadline = std::chrono::steady_clock::time_point;

/// the seconds since \p t, for the ExploreStats of the log
static double seconds_since( std::chrono::steady_clock::time_point t )
{
 return( std::chrono::duration< double >(
          std::chrono::steady_clock::now() - t ).count() );
 }

/// the ExploreStats of the log, as BranchAndXSolver::ExploreStats
using ExploreStats = BranchAndXSolver::ExploreStats;

/// whether a Solver run by this thread since the last reset has been
/// stopped by the time budget of the solve [see compute_by()]
static thread_local bool t_timeStop = false;

/// run the compute() of \p s within the time left before \p deadline
/** The compute() is given changedvars == true [see
 * BranchAndXSolver::compute()]. The dblMaxTime of \p s is the smallest
 * between its own and the time left, and it gets its own back after; with
 * no time left \p s is not run, \p ran is set to false and the result is
 * kStopTime. When the time left
 * is the smaller, a kLowPrecision returned after at least half of it sets
 * t_timeStop: \p s has been stopped short of its accuracy by the time
 * budget of the solve (also when it keeps up to half of its dblMaxTime for
 * a last step, and hence returns before the deadline), which the
 * evaluation of the node then tells [see evaluateNode()]; the result is
 * that of \p s, which says how the node can be used. */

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
 const auto start = std::chrono::steady_clock::now();
 int z;
 try {
  z = s->compute();
  }
 catch( ... ) {
  s->set_par( Solver::dblMaxTime , own );
  throw;
  }
 s->set_par( Solver::dblMaxTime , own );
 if( ( z == Solver::kLowPrecision ) && ( seconds_since( start ) >= left / 2 ) )
  t_timeStop = true;
 return( z );
 }

/// the Solution corresponding to the current solution of \p slvr
/** Writes the current solution of \p slvr into its Block (under lock) and
 * returns the corresponding newly minted Solution object, whose ownership
 * is transferred to the caller. This is how a Solution is obtained from a
 * heuristic :ChangeSolver, which unlike a :RelaxationSolver [see
 * RelaxationSolver::get_true_solution()] has no way of its own to produce
 * one. The Block is locked with the identity of \p slvr unless it already
 * owns it, and then unlocked also if an exception is thrown; if it cannot
 * be locked, std::runtime_error is thrown. */

static Solution * solution_of( Solver * slvr ,
                               Configuration * solc = nullptr )
{
 auto blck = slvr->get_Block();
 BlockLock lck( blck , slvr->id() );
 if( ! lck )
  throw( std::runtime_error( "BranchAndXSolver: unable to lock the Block "
			     "of a Solver" ) );
 slvr->get_var_solution( solc );
 auto sol = blck->get_Solution( solc , false );  // loaded, not empty
 lck.unlock();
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
/// write on the log one line of ExploreStats, after \p head

static void logStatsLine( std::ostream & log , const std::string & head ,
                          const ExploreStats & st )
{
 const auto per = []( double x , long n ) { return( n > 0 ? x / n : 0.0 ); };
 log << "[BranchAndXSolver] " << head << " nodes=" << st.nodes
     << " iters=" << st.iters
     << " iters_per_node=" << per( double( st.iters ) , st.nodes )
     << " eval=" << st.eval
     << " eval_per_node=" << per( st.eval , st.nodes )
     << " first_eval=" << st.firstEval << " first_iters=" << st.firstIters
     << " iters_per_node_after_first="
     << per( double( st.iters - st.firstIters ) , st.nodes - 1 )
     << " eval_per_node_after_first="
     << per( st.eval - st.firstEval , st.nodes - 1 )
     << " jumps=" << st.jumps << " moves=" << st.moves
     << " changes=" << st.changes
     << " changes_per_move=" << per( double( st.changes ) , st.moves )
     << " move=" << st.move << std::endl;
 }

/*--------------------------------------------------------------------------*/
/// write on the log what the explorations of a compute() have done
/** One line for the serial exploration, when there are no workers;
 * otherwise one for the serial ramp-up, if there is one, one for each
 * worker and one for all the workers together [see
 * BranchAndXSolver::ExploreStats and intLogVerb]. */

static void logStats( std::ostream & log , const ExploreStats & serial ,
                      double rampTime ,
                      const std::vector< ExploreStats > & workers )
{
 if( workers.empty() ) {
  logStatsLine( log , "stats serial" , serial );
  return;
  }
 if( ( rampTime >= 0 ) || serial.nodes )
  logStatsLine( log , "stats ramp_up time=" +
                std::to_string( std::max( rampTime , 0.0 ) ) , serial );
 ExploreStats all;
 for( std::size_t w = 0 ; w < workers.size() ; ++w ) {
  const auto & st = workers[ w ];
  logStatsLine( log , "stats worker=" + std::to_string( w ) + " setup=" +
                std::to_string( st.setup ) + " wall=" +
                std::to_string( st.wall ) , st );
  all.setup += st.setup;
  all.wall += st.wall;
  all.nodes += st.nodes;
  all.iters += st.iters;
  all.jumps += st.jumps;
  all.eval += st.eval;
  all.moves += st.moves;
  all.changes += st.changes;
  all.move += st.move;
  // the first evaluations of all the workers, against all the others
  all.firstEval += st.firstEval;
  all.firstIters += st.firstIters;
  }
 // as one line per worker, the "first" of the total being those of all
 // the workers, the "after first" all their other evaluations
 const auto per = []( double x , long n ) { return( n > 0 ? x / n : 0.0 ); };
 long firsts = 0;
 for( const auto & st : workers )
  firsts += ( st.nodes > 0 );
 log << "[BranchAndXSolver] stats workers=" << workers.size()
     << " setup=" << all.setup << " wall=" << all.wall
     << " nodes=" << all.nodes << " iters=" << all.iters
     << " iters_per_node=" << per( double( all.iters ) , all.nodes )
     << " eval=" << all.eval
     << " eval_per_node=" << per( all.eval , all.nodes )
     << " first_evals=" << firsts
     << " first_eval=" << all.firstEval
     << " first_iters=" << all.firstIters
     << " iters_per_node_after_first="
     << per( double( all.iters - all.firstIters ) , all.nodes - firsts )
     << " eval_per_node_after_first="
     << per( all.eval - all.firstEval , all.nodes - firsts )
     << " jumps=" << all.jumps << " moves=" << all.moves
     << " changes=" << all.changes
     << " changes_per_move=" << per( double( all.changes ) , all.moves )
     << " move=" << all.move << std::endl;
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
/// the RelaxationSolver of a set of inner Solver
using RelaxationSet =
 std::vector< std::pair< RelaxationSolver * , Solver * > >;

/// the States of the RelaxationSolver in \p rs, by position, nullptr if
/// none of them gives one [see BranchAndXSolver::intNodeState]

static std::shared_ptr< const NodeStates > take_states(
                                                  const RelaxationSet & rs )
{
 auto states = std::make_shared< NodeStates >();
 bool any = false;
 for( const auto & pr : rs ) {
  states->emplace_back( pr.second->get_State() );
  any |= bool( states->back() );
  }
 if( ! any )
  return( nullptr );
 return( states );
 }

/// give the States in \p states to the RelaxationSolver in \p rs, by
/// position; a State is a warm start, and one that a Solver refuses is
/// ignored

static void give_states( const NodeStates & states , RelaxationSet & rs )
{
 for( std::size_t i = 0 ; ( i < states.size() ) && ( i < rs.size() ) ; ++i )
  if( states[ i ] )
   try {
    rs[ i ].second->put_State( *states[ i ] );
    }
   catch( const std::exception & ) {}
 }

/// drop the States of the nodes of the tree under \p root, \p root included

static void forget_states( ExploringNode * root )
{
 root->forget_states();
 for( auto child : root->get_children() )
  forget_states( child );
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
/// whether any of the Solver of \p slvrs has an identity other than its own
/** A Solver with an identity lent [see BranchAndXSolver::set_id()] finds a
 * Block owned by the lender owned by itself, and its lock() of it changes
 * nothing; several of them computed concurrently would then all write the
 * Block at once, hence they are computed one at a time [see
 * computeRelaxations() and computeHeuristic()]. */

template< typename SolverPtr >
static bool identity_lent( const std::vector< SolverPtr > & slvrs )
{
 for( const auto & p : slvrs )
  if( p.second->id() != static_cast< void * >( p.second ) )
   return( true );
 return( false );
 }

/*--------------------------------------------------------------------------*/
/// store in \p certs, if any, the certificate of the i-th relaxation, which
/// has just been computed at the node with return code \p z
static void take_certificate( std::vector< BoundCertificate * > * certs ,
                              std::size_t i , RelaxationSolver * rs , int z )
{
 if( certs && ( ( z == Solver::kOK ) || ( z == Solver::kInfeasible ) ||
                ( z == Solver::kCutOff ) ) )
  ( *certs )[ i ] = rs->get_bound_certificate();
 }

/*--------------------------------------------------------------------------*/
/// the values of the ColVariable of a Block and of the Blocks in it, in the
/// order in which they come, which is the same in a copy of the Block

static void read_point( Block * b , std::vector< double > & x )
{
 b->for_each_variable_group( [ & ]( const BaseGroup & g ) {
  g.for_each_as< ColVariable >( [ & ]( ColVariable & v ) {
   x.push_back( v.get_value() );
   } );
  } );
 for( auto n : b->get_nested_Blocks() )
  read_point( n , x );
 }

/// writes back in the Block b the values read by read_point(), from the
/// i-th on

static void write_point( Block * b , const std::vector< double > & x ,
                         std::size_t & i )
{
 b->for_each_variable_group( [ & ]( const BaseGroup & g ) {
  g.for_each_as< ColVariable >( [ & ]( ColVariable & v ) {
   if( i < x.size() )
    v.set_value( x[ i ] );
   ++i;
   } );
  } );
 for( auto n : b->get_nested_Blocks() )
  write_point( n , x , i );
 }

/*--------------------------------------------------------------------------*/
/// the feasible solutions kept besides the incumbent [see intMaxSol]
/** At most cap() of them, sorted from the best to the worst in the sense of
 * the Block, ties in the order of arrival; the incumbent stays out of it,
 * in bestSolution. A solution is wanted only if it is within dblRAccSol and
 * dblAAccSol of the incumbent and, when the pool is full, strictly better
 * than the worst one kept, which wants() reads without locking out of an
 * atomic threshold, so that the Solution is not even built otherwise;
 * offer() checks again under its own mutex. Two solutions of the same value
 * (up to a relative 1e-12) are told apart by writing both in a Block and
 * reading its ColVariable, the values read being kept with the entry, and
 * one equal to a solution kept (up to a relative 1e-9 in each ColVariable)
 * is dropped. */

class BXSolutionPool {

 public:

 /// a solution kept, of value \p value in the sense of the Block
 struct Entry {
  double value;                  ///< its value
  std::unique_ptr< Solution > sol;  ///< the solution
  std::vector< double > point;   ///< its ColVariable, if read [see same()]
  bool evaluable = false;        ///< see BranchAndXSolver::f_incEvaluable
  };

 /// sets the capacity, the sense and the filters; the entries beyond the
 /// capacity are dropped
 void configure( std::size_t cap , bool minimizing , double rel ,
                 double abs ) {
  std::lock_guard< std::mutex > guard( f_mutex );
  f_cap = cap;
  f_min = minimizing;
  f_rel = rel;
  f_abs = abs;
  if( v_entries.size() > f_cap )
   v_entries.erase( v_entries.begin() + f_cap , v_entries.end() );
  threshold();
  }

 /// whether a solution of value v, the incumbent being best, may enter
 [[nodiscard]] bool wants( double v , double best ) const {
  if( ( f_cap == 0 ) || ( ! std::isfinite( v ) ) || ( ! within( v , best ) ) )
   return( false );
  const double t = f_threshold.load( std::memory_order_relaxed );
  return( f_min ? v < t : v > t );
  }

 /// offers the solution s of value v, the incumbent being best, slvr being
 /// the Solver in whose Block it is compared with those of the same value
 void offer( double v , std::unique_ptr< Solution > s , double best ,
             Solver * slvr ) {
  if( ( ! s ) || ! wants( v , best ) )
   return;
  std::lock_guard< std::mutex > guard( f_mutex );
  // those beyond the incumbent now go
  while( ( ! v_entries.empty() ) && ! within( v_entries.back().value ,
                                              best ) )
   v_entries.pop_back();
  if( ( v_entries.size() >= f_cap ) &&
      ! better( v , v_entries.back().value ) )
   return;
  std::vector< double > point;
  auto it = v_entries.begin();
  for( ; it != v_entries.end() ; ++it ) {
   if( better( v , it->value ) )
    break;
   if( tie( v , it->value ) &&
       same( *it , point , s.get() , slvr->get_Block() , slvr->id() ) )
    return;
   }
  it = v_entries.insert( it , Entry{ v , std::move( s ) ,
                                     std::move( point ) , false } );
  if( v_entries.size() > f_cap )
   v_entries.pop_back();
  threshold();
  }

 /// puts in the solution s of value v without comparing it with the others
 /// [see BranchAndXSolver::readRestart()]
 void insert( double v , std::unique_ptr< Solution > s ) {
  std::lock_guard< std::mutex > guard( f_mutex );
  auto it = v_entries.begin();
  while( ( it != v_entries.end() ) && ! better( v , it->value ) )
   ++it;
  v_entries.insert( it , Entry{ v , std::move( s ) , {} , false } );
  if( v_entries.size() > f_cap )
   v_entries.pop_back();
  threshold();
  }

 /// the end of a solve whose incumbent of value best is bestSol, nullptr
 /// if there is none: the pool is emptied without one; otherwise, those
 /// worse than the cutoff and those not within dblRAccSol and dblAAccSol of
 /// bound go (of best, if bound is not finite), and so do those equal to
 /// the incumbent or to an entry before them, which are compared in the
 /// Block b, locked by owner
 void finalize( Solution * bestSol , double best , double bound ,
                double cutoff , Block * b , const void * owner ) {
  std::lock_guard< std::mutex > guard( f_mutex );
  if( ( ! bestSol ) || ( ! std::isfinite( best ) ) ) {
   v_entries.clear();
   threshold();
   return;
   }
  const double ref = std::isfinite( bound ) ? bound : best;
  std::erase_if( v_entries , [ & ]( const Entry & e ) {
   return( ( std::isfinite( cutoff ) && better( cutoff , e.value ) ) ||
           ! within( e.value , ref ) );
   } );
  // the copies of the incumbent, which offer() cannot see, and those of
  // another entry that offer() could not compare go
  std::vector< double > point;
  std::erase_if( v_entries , [ & ]( Entry & e ) {
   return( tie( best , e.value ) && same( e , point , bestSol , b , owner ) );
   } );
  for( std::size_t i = 0 ; i < v_entries.size() ; ++i )
   for( std::size_t j = i + 1 ; ( j < v_entries.size() ) &&
          tie( v_entries[ i ].value , v_entries[ j ].value ) ; )
    if( same( v_entries[ j ] , v_entries[ i ].point ,
              v_entries[ i ].sol.get() , b , owner ) )
     v_entries.erase( v_entries.begin() + j );
    else
     ++j;
  threshold();
  }

 /// keeps the entries for which f( entry ) gives a value other than NaN,
 /// with that value, sorted again
 template< class F >
 void revalue( F f ) {
  std::lock_guard< std::mutex > guard( f_mutex );
  for( auto & e : v_entries )
   e.value = f( e );
  std::erase_if( v_entries , []( const Entry & e ) {
   return( std::isnan( e.value ) );
   } );
  std::stable_sort( v_entries.begin() , v_entries.end() ,
                    [ this ]( const Entry & a , const Entry & b ) {
                     return( better( a.value , b.value ) );
                     } );
  threshold();
  }

 /// the best entry, taken out of the pool, which must not be empty [see
 /// promote()]
 Entry pop( void ) {
  std::lock_guard< std::mutex > guard( f_mutex );
  Entry e = std::move( v_entries.front() );
  v_entries.erase( v_entries.begin() );
  threshold();
  return( e );
  }

 /// drops all the entries
 void clear( void ) {
  std::lock_guard< std::mutex > guard( f_mutex );
  v_entries.clear();
  threshold();
  }

 /// the entries, to be read when nobody offers
 [[nodiscard]] std::vector< Entry > & entries( void ) { return( v_entries ); }

 [[nodiscard]] std::size_t size( void ) const { return( v_entries.size() ); }

 private:

 /// whether v is better than w in the sense of the Block
 [[nodiscard]] bool better( double v , double w ) const {
  return( f_min ? v < w : v > w );
  }

 /// whether v and w are the same value, up to a relative 1e-12
 [[nodiscard]] static bool tie( double v , double w ) {
  return( std::abs( v - w ) <=
          1e-12 * std::max( { 1.0 , std::abs( v ) , std::abs( w ) } ) );
  }

 /// whether v is within dblRAccSol and dblAAccSol of ref, i.e., for a
 /// minimization, v - ref <= dblAAccSol and v - ref <= dblRAccSol
 /// max{ |v| , |ref| , 1 } [see Solver::dblRAccSol]
 [[nodiscard]] bool within( double v , double ref ) const {
  if( ! std::isfinite( ref ) )
   return( true );
  const double gap = f_min ? v - ref : ref - v;
  if( gap <= 0 )
   return( true );
  if( gap > f_abs )
   return( false );
  return( gap <= f_rel * std::max( { 1.0 , std::abs( v ) ,
                                     std::abs( ref ) } ) );
  }

 /// whether the entry e and the solution s are the same point, written in
 /// turn in the Block b, locked by owner, whose ColVariable are then
 /// written back as they were; the points read are kept in e and in x
 bool same( Entry & e , std::vector< double > & x , Solution * s ,
            Block * b , const void * owner ) {
  BlockLock lck( b , owner );
  if( ! lck )
   return( false );
  std::vector< double > saved;
  read_point( b , saved );
  if( x.empty() ) {
   s->write( b );
   read_point( b , x );
   }
  if( e.point.empty() ) {
   e.sol->write( b );
   read_point( b , e.point );
   }
  std::size_t i = 0;
  write_point( b , saved , i );
  lck.unlock();
  if( x.size() != e.point.size() )
   return( false );
  for( std::size_t j = 0 ; j < x.size() ; ++j )
   if( std::abs( x[ j ] - e.point[ j ] ) >
       1e-9 * std::max( { 1.0 , std::abs( x[ j ] ) ,
                          std::abs( e.point[ j ] ) } ) )
    return( false );
  return( true );
  }

 /// the value that a solution has to be strictly better than to enter
 void threshold( void ) {
  const double inf = f_min ? Inf< double >() : - Inf< double >();
  f_threshold.store( ( f_cap > 0 ) && ( v_entries.size() >= f_cap )
                     ? v_entries.back().value : inf ,
                     std::memory_order_relaxed );
  }

 std::size_t f_cap = 0;              ///< intMaxSol - 1
 bool f_min = true;                  ///< the Block is minimized
 double f_rel = Inf< double >();     ///< dblRAccSol
 double f_abs = Inf< double >();     ///< dblAAccSol
 std::vector< Entry > v_entries;     ///< from the best to the worst
 std::atomic< double > f_threshold{ Inf< double >() };  ///< see wants()
 std::mutex f_mutex;                 ///< of v_entries

 };  // end( class( BXSolutionPool ) )

/// the pool of the BranchAndXSolver, nullptr if it keeps no other solution
/// than the incumbent [see intMaxSol]

static BXSolutionPool * pool_of( const std::shared_ptr< void > & p )
{
 return( static_cast< BXSolutionPool * >( p.get() ) );
 }

/// the best solution of the pool p takes the place of the incumbent sol of
/// value v (NaN if it is lost) if it is strictly better than beat, in the
/// sense of the Block (minimizing or not): sol and v become it and its
/// value, and the incumbent, unless lost, goes to p, while one lost is
/// deleted; the solution is taken out of p, or, with copy, it stays there
/// and sol is a copy of it, as for the schemes, whose pool keeps a copy of
/// each solution found, the incumbent included until the end [see
/// BXWorker]; false if p has nothing better [see
/// BranchAndXSolver::compute() and revalue()]

static bool promote( BXSolutionPool * p , double beat , bool minimizing ,
                     double & v , std::unique_ptr< Solution > & sol ,
                     bool copy = false )
{
 if( ( ! p ) || ( ! p->size() ) ||
     ( ! improves( p->entries().front().value , beat , minimizing ) ) )
  return( false );
 std::unique_ptr< Solution > s;
 double w;
 if( copy ) {
  s.reset( p->entries().front().sol->clone() );
  w = p->entries().front().value;
  }
 else {
  auto e = p->pop();
  s = std::move( e.sol );
  w = e.value;
  }
 if( sol && ( ! std::isnan( v ) ) )
  p->insert( v , std::move( sol ) );
 sol = std::move( s );
 v = w;
 return( true );
 }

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
 * the serial reduction [see computeAllParallel()], unless one has an
 * identity lent, when they are computed one at a time [see
 * identity_lent()]. With \p certs, the
 * certificate of the bound that each relaxation computed at the node gives
 * [see RelaxationSolver::get_bound_certificate()] is stored in the position
 * of the relaxation, nullptr for those not computed. With \p iters, the
 * iterations of the relaxations computed are added to it [see
 * ThinComputeInterface::get_elapsed_iterations()]. With \p sources, each
 * true solution read is counted in sources[ s ], s being its source [see
 * RelaxationSolver::get_true_solution_source()], and one that becomes the
 * incumbent also in sources[ eNumTrueSolutionSources + s ] [see
 * BranchAndXSolver::get_incumbent_sources()].
 *  @return the sol_type [see Solver.h] of the computation */

static int computeRelaxations(
                  std::vector< std::pair< RelaxationSolver * ,
                               Solver * > > * f_RelaxationSolvers ,
                  Node * currentNode , const bool minimizing ,
                  double & bestBound , Solution * & bestSol ,
                  BXSolutionPool * pool ,
                  std::atomic< double > * incumbentCell ,
                  const Deadline deadline ,
                  bool & toPrune , RelaxationSolver * & branchSolver ,
                  double relAcc = 0 , double absAcc = 0 ,
                  int nThreads = 1 , std::mutex * incumbentMutex = nullptr ,
                  std::vector< BoundCertificate * > * certs = nullptr ,
                  long * iters = nullptr ,
                  std::atomic< long > * sources = nullptr )
{
 if( certs ) {
  for( auto c : *certs )
   delete c;
  certs->assign( f_RelaxationSolvers->size() , nullptr );
  }

 // Branching information belongs to this evaluation, never to its parent
 // or to a previously visited sibling.
 branchSolver = nullptr;
 const double incumbent = incumbentCell->load();
 const bool has_incumbent = std::isfinite( incumbent );
 for( auto & pr : *f_RelaxationSolvers )
  pr.second->set_par( minimizing ? Solver::dblUpCutOff : Solver::dblLwCutOff ,
                      incumbent );

 // the source of the true solution that rs has now, counted [see
 // get_incumbent_sources()]
 const auto count = [ & ]( RelaxationSolver * rs ) -> int {
  int source = sources ? rs->get_true_solution_source()
                       : RelaxationSolver::eNoTrueSolution;
  if( ( source <= RelaxationSolver::eNoTrueSolution ) ||
      ( source >= RelaxationSolver::eNumTrueSolutionSources ) )
   source = RelaxationSolver::eNoTrueSolution;
  else
   sources[ source ].fetch_add( 1 , std::memory_order_relaxed );
  return( source );
  };

 // the true solution of value primal that rs has now: it becomes the
 // incumbent if it improves it, the old one going to the pool, if any, and
 // otherwise it goes to the pool, if it wants it; false if it cannot be read
 const auto take = [ & ]( RelaxationSolver * rs , Solver * s ,
			  double primal , int source ) -> bool {
  if( improves( primal , incumbentCell->load() , minimizing ) ) {
   // the solution is read before incumbentMutex is taken, since reading it
   // locks the Block of the Solver: under the mutex only the incumbent is
   // swapped, and a candidate that another worker has bettered meanwhile
   // is thrown away, or offered to the pool
   std::unique_ptr< Solution > candidate( rs->get_true_solution() );
   if( ! candidate )
    return( false );
   std::unique_ptr< Solution > old;
   double oldValue = 0;
   {
    std::unique_lock< std::mutex > guard;
    if( incumbentMutex )
     guard = std::unique_lock< std::mutex >( *incumbentMutex );
    if( improves( primal , incumbentCell->load() , minimizing ) ) {
     old.reset( bestSol );
     oldValue = bestBound;
     bestSol = candidate.release();
     bestBound = primal;
     incumbentCell->store( primal );
     if( source != RelaxationSolver::eNoTrueSolution )
      sources[ RelaxationSolver::eNumTrueSolutionSources + source ].
	fetch_add( 1 , std::memory_order_relaxed );
     }
    }
   if( pool ) {
    if( old && std::isfinite( oldValue ) )
     pool->offer( oldValue , std::move( old ) , incumbentCell->load() , s );
    pool->offer( primal , std::move( candidate ) , incumbentCell->load() ,
		 s );
    }
   return( true );
   }
  if( pool && pool->wants( primal , incumbentCell->load() ) ) {
   std::unique_ptr< Solution > candidate( rs->get_true_solution() );
   if( ! candidate )
    return( false );
   pool->offer( primal , std::move( candidate ) , incumbentCell->load() ,
		s );
   }
  return( true );
  };

 // Use the same validation and reduction for serial and parallel execution.
 // Never publish a solution until its certificate has been checked and the
 // Solution object has been constructed successfully.
 const auto reduce = [ & ]( RelaxationSolver * rs , Solver * s , int status ,
			    bool ran ) -> int {
  if( ! ran )
   return( status );  // No fresh certificate or solution to inspect.
  // kInfeasible with no bound at all [see Solver::get_lb()] proves nothing
  // (e.g., an inner Solver that has failed at its first iteration): the
  // node is not fenced, and the evaluation has failed
  if( s && ( status == Solver::kInfeasible ) &&
      ! rs->has_true_var_solution() &&
      ( minimizing ? s->get_lb() == - Inf< double >()
		   : s->get_ub() == Inf< double >() ) )
   return( Solver::kError );
  // a bound of +Inf (-Inf when maximizing) with no solution proves the node
  // empty whatever the status, and without an incumbent no cutoff would
  // prune it; with a solution the certificate is contradictory [see below]
  if( s && ( status < Solver::kError ) && ! rs->has_true_var_solution() &&
      ( minimizing ? s->get_lb() == Inf< double >()
		   : s->get_ub() == - Inf< double >() ) )
   status = Solver::kInfeasible;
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
   // a bound beyond the value of a true solution, up to the tolerances
   const auto inconsistent = [ & ]( double v ) {
    const long double tolerance = std::max(
      static_cast< long double >( std::isfinite( absAcc ) ? absAcc : 0.0 ) ,
      static_cast< long double >( relAcc ) *
	std::max( 1.0L , std::abs( static_cast< long double >( v ) ) ) );
    return( minimizing ? static_cast< long double >( bound ) > v + tolerance
		       : static_cast< long double >( bound ) < v - tolerance );
    };
   if( inconsistent( primal ) )
    return( Solver::kError );

   if( ! take( rs , s , primal , count( rs ) ) )
    return( Solver::kError );
   // the further true solutions, which only a pool keeps [see intMaxSol]
   if( pool )
    while( rs->new_true_var_solution() ) {
     const double v = minimizing ? rs->get_true_ub() : rs->get_true_lb();
     if( ( ! std::isfinite( v ) ) || inconsistent( v ) ||
         ! take( rs , s , v , count( rs ) ) )
      break;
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
 if( nThreads > 1 && f_RelaxationSolvers->size() > 1 && ! incumbentMutex &&
     ! identity_lent( *f_RelaxationSolvers ) ) {
  const auto n = f_RelaxationSolvers->size();
  std::vector< int > statuses( n , INT_MIN );
  std::vector< char > ran( n , 0 );
  const bool empty = computeAllParallel( *f_RelaxationSolvers , statuses ,
					 ran , nThreads , deadline );
  for( std::size_t i = 0 ; i < n ; ++i )
   if( ran[ i ] ) {
    take_certificate( certs , i , ( *f_RelaxationSolvers )[ i ].first ,
		      statuses[ i ] );
    if( iters )
     *iters += ( *f_RelaxationSolvers )[ i ].second->
                                               get_elapsed_iterations();
    }
  if( empty )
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
  for( std::size_t i = 0 ; i < f_RelaxationSolvers->size() ; ++i ) {
   auto & [ rs , s ] = ( *f_RelaxationSolvers )[ i ];
   bool ran;
   const int computed = compute_by( s , deadline , ran );
   if( ran )
    take_certificate( certs , i , rs , computed );
   if( ran && iters )
    *iters += s->get_elapsed_iterations();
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
/// the solutions of the heuristic s, which has just been computed
/** The solution of s, if feasible, becomes the incumbent bestBound /
 * bestSol if it improves it, the old one going to the pool, if any, and
 * otherwise goes to the pool, if it wants it; with a pool, so do the
 * further solutions of s [see Solver::new_var_solution()]. The solution is
 * read out of \p incumbentMutex, as in computeRelaxations(). */

static void take_heuristic( Solver * s , bool minimizing ,
                            double & bestBound , Solution * & bestSol ,
                            BXSolutionPool * pool ,
                            std::atomic< double > * incumbentCell ,
                            std::mutex * incumbentMutex )
{
 if( ! s->has_var_solution() )
  return;
 do {
  const double v = minimizing ? s->get_ub() : s->get_lb();
  if( ! s->is_var_feasible() )
   continue;
  if( improves( v , incumbentCell->load() , minimizing ) ) {
   std::unique_ptr< Solution > candidate( solution_of( s ) );
   std::unique_ptr< Solution > old;
   double oldValue = 0;
   {
    std::unique_lock< std::mutex > guard;
    if( incumbentMutex )
     guard = std::unique_lock< std::mutex >( *incumbentMutex );
    if( improves( v , incumbentCell->load() , minimizing ) ) {
     old.reset( bestSol );
     oldValue = bestBound;
     bestSol = candidate.release();
     bestBound = v;
     incumbentCell->store( v );
     }
    }
   if( pool ) {
    if( old && std::isfinite( oldValue ) )
     pool->offer( oldValue , std::move( old ) , incumbentCell->load() , s );
    pool->offer( v , std::move( candidate ) , incumbentCell->load() , s );
    }
   }
  else
   if( pool && pool->wants( v , incumbentCell->load() ) )
    pool->offer( v , std::unique_ptr< Solution >( solution_of( s ) ) ,
                 incumbentCell->load() , s );
  } while( pool && s->new_var_solution() );
 }

/*--------------------------------------------------------------------------*/
/// compute the heuristics at the current node
/** Computes every heuristic ChangeSolver at the current node, updating the
 * incumbent bestBound / bestSol when improved; sets \p toPrune when the
 * node can be discarded. With \p nThreads > 1 they are computed as the
 * relaxations are [see computeRelaxations()].
 *  @return the sol_type [see Solver.h] of the computation */

static int computeHeuristic(
                  std::vector< std::pair< ChangeSolver * ,
                               Solver * > > * f_HeuristicSolvers ,
                  Node * currentNode , const bool minimizing ,
                  double & bestBound , Solution * & bestSol ,
                  BXSolutionPool * pool ,
                  std::atomic< double > * incumbentCell ,
                  const Deadline deadline , bool & toPrune ,
                  int nThreads = 1 , std::mutex * incumbentMutex = nullptr )
{
 // parallel evaluation of the (several) heuristics of this node, bit-identical
 // to the serial path below [see computeRelaxations()]
 if( ( nThreads > 1 ) && ( f_HeuristicSolvers->size() > 1 ) &&
     ( ! incumbentMutex ) && ( ! identity_lent( *f_HeuristicSolvers ) ) ) {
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
   take_heuristic( s , minimizing , bestBound , bestSol , pool ,
                   incumbentCell , nullptr );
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

  take_heuristic( s , minimizing , bestBound , bestSol , pool ,
                  incumbentCell , incumbentMutex );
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
 std::atomic< bool > timed( false );       // t_timeStop of any thread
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
   if( t_timeStop )
    timed.store( true , std::memory_order_relaxed );
   }
  };
 // a thread that cannot be created (std::system_error) is left out, and
 // those that have been, the calling one included, run all the Solver
 std::vector< std::thread > pool;
 pool.reserve( K - 1 );
 try {
  for( int t = 0 ; t < K - 1 ; ++t )
   pool.emplace_back( work );
  }
 catch( const std::system_error & ) {}
 work();                       // the calling thread is a worker too
 for( auto & th : pool )
  th.join();
 if( timed.load() )
  t_timeStop = true;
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
                  BXSolutionPool * pool ,
                  std::atomic< double > * incumbentCell ,
                  const Deadline deadline ,
                  RelaxationSolver * & branchSolver ,
                  std::mutex & globalMutex ,
                  double relAcc , double absAcc , long * iters = nullptr ,
                  std::atomic< long > * sources = nullptr )
{
 rootNode->initializeBound( minimizing );
 rootNode->set_evaluated( true );
 bool toPrune = false;
 int res = computeRelaxations( f_RelaxationSolvers , rootNode , minimizing ,
                               bestBound , bestSol , pool , incumbentCell ,
                               deadline , toPrune , branchSolver , relAcc ,
                               absAcc , 1 , &globalMutex , nullptr , iters ,
                               sources );
 if( toPrune || ( res != ThinComputeInterface::kOK ) )
  return( res );
 res = computeHeuristic( f_HeuristicSolvers , rootNode , minimizing ,
                         bestBound , bestSol , pool , incumbentCell ,
                         deadline ,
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
 * Node::set_infeasible()] when its relaxation has no solution. \p certs,
 * if any, receives the certificates of the bounds of the relaxations [see
 * computeRelaxations()], \p iters, if any, their iterations, and \p
 * sources, if any, the sources of their true solutions.
 *  @return the sol_type [see Solver.h] of the evaluation */

static int evaluateNode(
                  Node * node , std::list< ChangeSolver * > & solvers ,
                  std::vector< std::pair< RelaxationSolver * ,
                               Solver * > > * relaxation ,
                  std::vector< std::pair< ChangeSolver * ,
                               Solver * > > * heuristic ,
                  bool minimizing , double & bestBound , Solution * & bestSol ,
                  BXSolutionPool * pool ,
                  std::atomic< double > * incumbentCell ,
                  const Deadline deadline ,
                  bool & toPrune , RelaxationSolver * & branchSolver ,
                  int nThreads ,
                  double relAcc , double absAcc , std::mutex & globalMutex ,
                  std::mutex * incumbentMutex = nullptr ,
                  bool moveToNode = true ,
                  std::vector< BoundCertificate * > * certs = nullptr ,
                  long * iters = nullptr ,
                  std::atomic< long > * sources = nullptr )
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
 t_timeStop = false;
 // a node that a Solver stopped by the time budget leaves unresolved is
 // so because of the budget [see compute_by()]
 const auto timed = []( int z ) {
  return( ( z == Solver::kLowPrecision ) && t_timeStop
          ? int( Solver::kStopTime ) : z );
  };

 // computeRelaxations() / computeHeuristic() dispatch internally on
 // nThreads: a worker of the parallel tree exploration (incumbentMutex set)
 // evaluates its per-node solvers serially, otherwise nThreads > 1 runs them
 // in parallel
 int res = computeRelaxations( relaxation , node , minimizing , bestBound ,
                               bestSol , pool , incumbentCell , deadline ,
                               toPrune ,
                               branchSolver , relAcc ,
                               absAcc , nThreads , incumbentMutex , certs ,
                               iters , sources );
 if( ( res != Solver::kOK ) || toPrune )
  return( timed( res ) );

 return( timed( computeHeuristic( heuristic , node , minimizing , bestBound ,
                                  bestSol , pool , incumbentCell , deadline ,
                                  toPrune , nThreads , incumbentMutex ) ) );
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
 * taken. With a finite quotient [see BranchAndXSolver::dblPlungeQuot] the
 * dive also ends when the bound of the child it would follow is farther from
 * the best bound than that share of the gap to the incumbent. */

class DiveOpenList final : public OpenList {

 using Cmp = BoundCmp;

 public:

 explicit DiveOpenList( Cmp cmp , double quot = Inf< double >() ,
                        const std::atomic< double > * inc = nullptr )
  : f_cmp( cmp ) , f_quot( quot ) , f_inc( inc ) , best( std::move( cmp ) ) {}

 [[nodiscard]] bool empty( void ) const override {
  return( best.empty() && children.empty() );
  }

 void push( ExploringNode * node ) override { children.push_back( node ); }

 ExploringNode * pop( void ) override {
  if( ( ! children.empty() ) && plunge( children.back()->get_bound() ) ) {
   // the loop is isLIFO(), so it pushed the children in reverse branching
   // order: back() is the first (most promising) branch, the dive follows it
   auto node = children.back();
   children.pop_back();
   for( auto sibling : children )
    best.push( sibling );
   children.clear();
   return( node );
   }
  for( auto child : children )   // the dive ends here
   best.push( child );
  children.clear();
  auto node = best.top();
  best.pop();
  return( node );
  }

 [[nodiscard]] bool isLIFO( void ) const override { return( true ); }

 private:

 /// whether the dive goes on to a child of the given bound: always with an
 /// infinite quotient or no incumbent, and otherwise if the bound is within
 /// the quotient of the gap from the best bound to the incumbent
 [[nodiscard]] bool plunge( double bound ) const {
  if( ( f_quot == Inf< double >() ) || ( ! f_inc ) )
   return( true );
  const double z = f_inc->load();
  double b0;
  if( ( ! std::isfinite( z ) ) || ( ! best_bound( b0 ) ) ||
      ( ! std::isfinite( b0 ) ) )
   return( true );
  return( f_cmp.minimizing ? bound <= b0 + f_quot * ( z - b0 )
                           : bound >= b0 - f_quot * ( b0 - z ) );
  }

 /// the best bound of the open nodes, the children included, if they are
 /// ordered by their bounds (the top of the queue is then the best of it);
 /// false if there is none, or if they are ordered by their estimates
 [[nodiscard]] bool best_bound( double & b ) const {
  if( f_cmp.estimate )
   return( false );
  bool any = false;
  const auto take = [ & ]( double x ) {
   if( ( ! any ) || ( f_cmp.minimizing ? x < b : x > b ) )
    b = x;
   any = true;
   };
  if( ! best.empty() )
   take( best.top()->get_bound() );
  for( auto child : children )
   take( child->get_bound() );
  return( any );
  }

 Cmp f_cmp;  ///< the order of the bounds

 double f_quot;  ///< the quotient of the dives [see dblPlungeQuot]

 const std::atomic< double > * f_inc;  ///< the incumbent, if any

 std::priority_queue< ExploringNode * , std::vector< ExploringNode * > , Cmp >
  best;

 std::vector< ExploringNode * > children;  // pushed since the last pop()

 };  // end( class( DiveOpenList ) )

}  // anonymous namespace

/*--------------------------------------------------------------------------*/
/*------------------ THE TREE AS A PROBLEM OF THE SCHEMES ------------------*/
/*--------------------------------------------------------------------------*/
// the tree of the BranchAndXSolver as a BranchAndBound problem of the
// schemes [see SchemeSolve()]: the classes live here, and not in the member
// function, since the evaluator has a member template

namespace {

namespace PB = PBeFS_di_unipi_it;

/// the bounds of a ColVariable at a node [see BXLink::box]

struct BXBound {
 std::uint32_t j;                               ///< the ColVariable
 double l;                                      ///< its lower bound
 double u;                                      ///< its upper bound
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a node of the tree for the branch-and-bound of SchemeSolve()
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
 /// the status of its evaluation if it has failed, kOK otherwise
 int failed = Solver::kOK;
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
/// a node of the tree as the scheme handles it: a BXLink whose copy is a
/// node of its own, with the Change, the parent and the solution of the
/// original, so that evaluating and branching a copy (as the dive of the
/// SelfSplit does) leaves the original as it was; moves keep the BXLink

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
  c->failed = l->failed;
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
/// same in a copy of the Block; those of the excluded sub-Block [see
/// Solver::set_excluded_blocks()] are left out, as the RelaxationSolver
/// ignore them: the bounds of a node are those of the region that its
/// relaxations bound, and a correction of its bound over a narrower box
/// [see tell()] would not be valid

struct BXBoxes {

 using Box = std::vector< std::pair< double , double > >;

 /// those of b, the Block in excluded and the Blocks in them left out
 BXBoxes( Block * b , const std::unordered_set< Block * > & excluded )
  { add( b , excluded ); }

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

 void add( Block * b , const std::unordered_set< Block * > & excluded ) {
  if( excluded.count( b ) )
   return;
  b->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
   g.for_each_as< OneVarConstraint >( [ & ]( OneVarConstraint & c ) {
    if( auto v = c.get_active_var( 0 ) ) {
     const auto [ it , added ] = index.emplace( v , size() );
     cons.emplace_back( & c , it->second );
     }
    } );
   } );
  for( auto n : b->get_nested_Blocks() )
   add( n , excluded );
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

 BXContext( double rt , double at , bool min , bool e ,
            std::mutex & gm , Deadline d , std::atomic< double > & inc ,
            std::atomic< long > & ev )
  : relTol( rt ) , absTol( at ) , minimizing( min ) , eager( e ) ,
    globalMutex( gm ) , deadline( d ) , incumbent( inc ) ,
    evaluated( ev ) {}

 double relTol;                          ///< the relative tolerance
 double absTol;                          ///< the absolute tolerance
 bool minimizing;                        ///< the sense of the Block
 bool eager;                             ///< the eager bounding protocol
 std::mutex & globalMutex;               ///< of the BranchAndXSolver
 Deadline deadline;                      ///< the end of the time budget
 /// the incumbent of the GlobalInformation, which the inner Solver read
 /// [see GlobalInformation::str_Incumbent]
 std::atomic< double > & incumbent;
 /// the evaluations of the search [see get_evaluated_nodes()]
 std::atomic< long > & evaluated;
 /// the bounds of the nodes set aside unresolved, under unresolvedMutex
 std::vector< double > unresolved;
 /// one has been set aside as its evaluation ran out of time
 std::atomic< bool > outOfTime{ false };
 std::mutex unresolvedMutex;             ///< of unresolved
 std::vector< Relaxations * > relaxation;  ///< of each worker
 std::vector< Heuristics * > heuristic;    ///< of each worker
 /// what each worker does, nullptr if not gathered [see intLogVerb]
 std::vector< ExploreStats * > stats;
 std::atomic< int > error{ Solver::kOK };  ///< the first error, if any
 /// the tree is kept [see intBnXIncremental]: every child is given to the
 /// search, and a node fenced by the bound or by a cutoff is given with
 /// its bound rather than as infeasible
 bool keep = false;
 /// with keep, the OneVarConstraint of the Block of each worker, whose
 /// bounds an evaluated node keeps [see BXLink::box]
 std::vector< const BXBoxes * > boxes;
 long epoch = 0;                         ///< the epoch of this solve
 long valid = 0;                         ///< the first with this numbering
 /// with keep, the evaluations of nodes evaluated at an earlier epoch
 std::atomic< long > reevaluated{ 0 };
 /// the counts of the sources of the true solutions, nullptr if none [see
 /// BranchAndXSolver::get_incumbent_sources()]
 std::atomic< long > * sources = nullptr;
 /// the solutions kept besides the incumbent, nullptr if none [see
 /// intMaxSol]
 BXSolutionPool * pool = nullptr;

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
    f_cell( f_best ) ,
    f_st( i < c.stats.size() ? c.stats[ i ] : nullptr ) ,
    f_born( std::chrono::steady_clock::now() ) {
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
    f_boxAt( std::move( w.f_boxAt ) ) , f_st( w.f_st ) ,
    f_born( w.f_born ) {
  w.v_path.clear();
  w.f_sol = nullptr;
  w.f_st = nullptr;
  }

 /// back to the root, so that the Solver are where they started
 ~BXWorker() {
  move_to( nullptr );
  delete f_sol;
  if( f_st )
   f_st->wall += seconds_since( f_born );
  }

 /// the incumbent z of the search, in the sense of the scheme, which the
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
 /// feasible value is the one found by the node; one that has failed is
 /// an error, which stops the search [see PB::BasicEvaluation::error]
 PB::Evaluation evaluate( BXNode & n ) {
  if( ! n->evaluated )
   evaluate_here( n.p );
  PB::Evaluation e;
  if( n->failed != Solver::kOK ) {
   e.error = true;
   e.error_code = n->failed;
   return( e );
   }
  e.bound = f_c.sign() * n->bound;
  e.infeasible = n->pruned && std::isnan( n->found ) &&
                 ( n->infeasible || ( ! f_c.keep ) );
  if( ! std::isnan( n->found ) )
   e.feasible = f_c.sign() * n->found;
  return( e );
  }

 /// the children of the evaluated node n in the order of the branches,
 /// which the scheme pushes in reverse so that the first is extracted first
 /// among siblings of equal key; with the eager protocol they are
 /// evaluated now and given only if they survive, with the value of the
 /// feasible solution their evaluation has found, if any, which the
 /// scheme offers to its incumbent at once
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
    // a failed one is given, for the search to stop at it [see evaluate()]
    if( k->pruned && std::isnan( k->found ) && ( ! f_c.keep ) &&
        ( k->failed == Solver::kOK ) )
     continue;
    }
   kids.push_back( std::move( k ) );
   }
  n->branches.clear();
  n->estimates.clear();
  for( auto & k : kids ) {
   const double b = f_c.sign() * k->bound;
   if constexpr( std::is_invocable_v< F & , BXNode , double ,
                                      std::optional< double > > ) {
    std::optional< double > v;
    if( ! std::isnan( k->found ) )
     v = f_c.sign() * k->found;
    f( BXNode( std::move( k ) ) , b , v );
    }
   else
    f( BXNode( std::move( k ) ) , b );
   }
  }

 private:

 // evaluates the node n [see evaluateNode()], and asks for its branching
 // Changes while the Solver are on it
 void evaluate_here( const std::shared_ptr< BXLink > & n ) {
  if( f_st ) {
   const auto moveStart = std::chrono::steady_clock::now();
   const auto ch = move_to( n );
   f_st->moved( ch , seconds_since( moveStart ) );
   }
  else
   move_to( n );
  const auto evalStart = std::chrono::steady_clock::now();
  long iters = 0;
  if( f_c.keep && ( f_i < f_c.boxes.size() ) ) {
   if( ( n->epoch >= 0 ) && ( n->epoch < f_c.epoch ) )
    f_c.reevaluated.fetch_add( 1 , std::memory_order_relaxed );
   record( n );
   }
  f_c.evaluated.fetch_add( 1 , std::memory_order_relaxed );
  // a node evaluated again under changed data [see stale()] forgets the
  // solution of its previous evaluation
  n->found = std::numeric_limits< double >::quiet_NaN();
  n->solution.reset();
  // the cutoff that the relaxations are given [see computeRelaxations()]
  const double cut = f_best;
  const double inherited = n->bound;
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
                                f_best , f_sol , f_c.pool , & f_cell ,
                                f_c.deadline ,
                                toPrune , bs , 1 , f_c.relTol , f_c.absTol ,
                                f_c.globalMutex , nullptr , false , nullptr ,
                                f_st ? & iters : nullptr , f_c.sources );
  if( f_st )
   f_st->evaluated( n.get() , n->parent.get() ,
                    seconds_since( evalStart ) , iters );
  n->evaluated = true;
  n->bound = tmp.get_bound();
  if( f_sol ) {                         // found by this node
   n->solution.reset( f_sol );
   n->found = f_best;
   f_sol = nullptr;
   // the node keeps its solution, and the pool a copy [see intMaxSol]
   if( f_c.pool && f_c.pool->wants( f_best , f_c.incumbent.load() ) )
    f_c.pool->offer( f_best , std::unique_ptr< Solution >(
                                n->solution->clone() ) ,
                     f_c.incumbent.load() ,
                     f_c.relaxation[ f_i ]->front().second );
   }
  if( inconclusive( res ) ) {           // set aside, as if fenced
   {
    std::lock_guard< std::mutex > guard( f_c.unresolvedMutex );
    f_c.unresolved.push_back( n->bound );
    }
   if( res == Solver::kStopTime )
    f_c.outOfTime.store( true , std::memory_order_relaxed );
   n->pruned = true;
   return;
   }
  if( res != Solver::kOK ) {
   // an infeasible root is no error: the search ends with no incumbent,
   // and compute() tells that the problem is infeasible
   if( ( res != Solver::kInfeasible ) || n->change ) {
    int ok = Solver::kOK;
    f_c.error.compare_exchange_strong( ok , res );
    // the bound it had, as the failed evaluation proves none, so that the
    // search reaches it rather than pruning it
    n->failed = res;
    n->bound = inherited;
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
 // so that a move costs its own steps rather than the depth of n; the
 // Changes applied are returned
 std::size_t move_to( const std::shared_ptr< BXLink > & n ) {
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
  const std::size_t moved = ( v_path.size() > k ? v_path.size() - k : 0 )
                            + v_down.size();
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
  return( moved );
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
 /// what the worker does, nullptr if not gathered or moved from
 ExploreStats * f_st;
 /// when the worker was made, for ExploreStats::wall
 std::chrono::steady_clock::time_point f_born;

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

 /// the cost of moving the Solver from the parent of n to n and back:
 /// the Changes of the edge, those in a GroupChange counted one by one;
 /// 1 for a node with no BXLink (one moved from)
 [[nodiscard]] double move_cost( const node_type & n ) const {
  if( ! n.p )
   return( 1 );
  return( double( change_count( n->change.get() ) ) );
  }

 private:

 static std::size_t change_count( const Change * c ) {
  if( ! c )
   return( 0 );
  const auto g = dynamic_cast< const GroupChange * >( c );
  if( ! g )
   return( 1 );
  std::size_t k = 0;
  for( const Change * s : g->sub_Changes() )
   k += change_count( s );
  return( k );
  }

 };  // end( struct( BXTree ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the parameters of the searches of the schemes that a kept tree is valid
/// for

struct BXSearch {
 std::string scheme;                   ///< strBnXScheme
 int workers;                          ///< the workers
 int method;                           ///< intSolveMethod
 bool eager;                           ///< the eager bounding protocol
 bool minimizing;                      ///< the sense of the Block
 std::vector< int > race;              ///< vintBnXRace
 int raceNodes;                        ///< intBnXRaceNodes
 double relTol;                        ///< dblRelAcc
 double absTol;                        ///< dblAbsAcc
 int nodes;                            ///< intMaxNodes
 double time;                          ///< dblMaxTime
 int spawnDepth;                       ///< intBnXSpawnDepth
 int budget;                           ///< intBnXBudget
 bool splitShared;                     ///< intBnXSplitShared
 bool tiesByDepth;                     ///< intBnXTiesByDepth
 bool locality;                        ///< intBnXLocality
 double localityGap;                   ///< dblBnXLocalityGap
 int localityScan;                     ///< intBnXLocalityScan
 int localityLockedScan;               ///< intBnXLocalityLockedScan

 bool operator==( const BXSearch & ) const = default;
 };

/// the restart of a re-solve of the tree kept [see
/// PB::BBRestartPolicy]: from the root when the seeds are more than rho
/// times the nodes evaluated by the last search from the root, counted
/// by the BranchAndXSolver (the eager bounding protocol evaluates the
/// children when it branches, out of the evaluations that the scheme
/// counts, which are then only the nodes branched or extracted), and
/// also when the repair has lost the bound of every leaf: then each leaf
/// must be evaluated again, about half of the nodes of the tree, with no
/// bound to choose among them, while the search from the root keeps the
/// incumbent and prunes with it

struct BXRestart : PB::BBRestartPolicy {
 std::uint64_t evaluated = 1;  ///< by the last search from the root
 /// the counters of the repair under way, those of the kept tree
 const PB::BBRepairStats * repair = nullptr;

 [[nodiscard]] bool scratch( ADS::ReoptStats s ) const {
  if( ( rho > 0 ) && repair && ( repair->leaves > 0 ) &&
      ( repair->lost >= repair->leaves ) )
   return( true );
  s.size = std::size_t( evaluated );
  return( PB::BBRestartPolicy::scratch( s ) );
  }
 };

/// the branch-and-bound that keeps the tree [see BXRestart]
using BXInc = PB::IncrementalBranchAndBound< BXTree , ADS::ThreadPool ,
                                             PB::NullObserver , BXRestart >;

/// the tree kept by the branch-and-bound of the schemes across the solves
/// [see BranchAndXSolver::SchemeSolve()]: the problem, whose BXContext is
/// that of the solve under way, the IncrementalBranchAndBound that keeps
/// the leaves and the parameters of its searches

struct BXKept {

 BXKept( const PB::ParallelBBOptions & o , PB::BBScheme s , BXSearch p )
  : t{ nullptr } , inc( t , o , s , PB::BBRepair::per_leaf ) ,
    search( std::move( p ) ) {
  inc.policy().repair = & inc.repair_stats();
  }

 BXTree t;                                       ///< the problem
 BXInc inc;                                      ///< the kept tree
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
 // the events told by the last re-solve [see tell()]
 std::size_t restricted = 0;        ///< RegionRestricted
 std::size_t enlarged = 0;          ///< RegionEnlarged
 std::size_t objective = 0;         ///< ObjectiveChanged
 std::size_t invalidated = 0;       ///< BoundsInvalidated
 std::size_t unlocalized = 0;       ///< with no test or correction
 std::size_t unclassified = 0;      ///< Modification no rule refined
 /// the nodes evaluated by the last search from the root
 std::uint64_t root = 0;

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
 n.failed = Solver::kOK;
 n.bound = minimizing ? - Inf< double >() : Inf< double >();
 n.branches.clear();
 n.estimates.clear();
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the RelaxationSolver of a BranchAndXSolver, each also as a Solver

using BXRelax = std::vector< std::pair< RelaxationSolver * , Solver * > >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the factor by which the Objective of the Block ob counts in the bounds
/// that the relaxations rs give of the Block root: the product of the
/// weights of the Objective from ob up to root, the latter excluded [see
/// Block::get_objective_weight( const Block * )], which is not negative;
/// 0 if every one of rs ignores that Objective [see
/// Solver::is_objective_excluded() and Solver::is_excluded()], NaN if only
/// some of them do or if ob is not root nor in it

double counted_weight( const BXRelax & rs , const Block * root , Block * ob )
{
 static constexpr double NaN = std::numeric_limits< double >::quiet_NaN();
 std::size_t out = 0;
 for( const auto & r : rs )
  if( r.second->is_objective_excluded( ob ) || r.second->is_excluded( ob ) )
   ++out;
 if( out )
  return( out == rs.size() ? 0 : NaN );
 try {
  return( ob->get_objective_weight( root ) );
  }
 catch( const std::invalid_argument & ) {
  return( NaN );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the Block whose Objective the Modification m changes, nullptr if m is
/// neither an ObjectiveMod nor one of the Function of an Objective

Block * objective_Block( const Modification & m )
{
 if( auto om = dynamic_cast< const ObjectiveMod * >( & m ) )
  return( om->of()->get_Block() );
 Function * f = nullptr;
 if( auto fm = dynamic_cast< const FunctionMod * >( & m ) )
  f = fm->function();
 else
  if( auto vm = dynamic_cast< const FunctionModVars * >( & m ) )
   f = vm->function();
 const auto o = f ? dynamic_cast< Objective * >( f->get_Observer() )
                  : nullptr;
 return( o ? o->get_Block() : nullptr );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the value of the objective of the Block root at the values of the
/// Variable, the sum of those of the Objective of b and of the Blocks in
/// it, each times the factor by which it counts in the bounds of the
/// relaxations rs [see counted_weight()], which are to be RealObjective of
/// a LinearFunction or of a DQuadFunction (or none) unless they count for
/// nothing; NaN if one is not, or if its factor is not known

double objective_value( const BXRelax & rs , Block * root , Block * b )
{
 double v = 0;
 if( auto o = b->get_objective() ) {
  const double w = counted_weight( rs , root , b );
  auto f = dynamic_cast< FRealObjective * >( o );
  if( std::isnan( w ) ||
      ( ( w != 0 ) &&
        ( ( ! f ) ||
          ! ( dynamic_cast< LinearFunction * >( f->get_function() ) ||
              dynamic_cast< DQuadFunction * >( f->get_function() ) ) ) ) )
   return( std::numeric_limits< double >::quiet_NaN() );
  if( w != 0 ) {
   f->compute();
   v += w * f->value();
   }
  }
 for( auto n : b->get_nested_Blocks() )
  v += objective_value( rs , root , n );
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
/// whether the values of the Variable, feasible before the Modification
/// mod that may shrink the region, are feasible after it: by satisfies()
/// for a RowConstraint and for a Variable made integer, otherwise by the
/// is_feasible() of the Block of mod, on its physical representation if
/// mod is physical and on the abstract one otherwise

bool still_feasible( const Modification & mod )
{
 if( satisfies( mod ) )
  return( true );
 if( auto cm = dynamic_cast< const ConstraintMod * >( & mod ) )
  if( dynamic_cast< RowConstraint * >( cm->constraint() ) )
   return( false );
 if( auto vm = dynamic_cast< const VariableMod * >( & mod ) )
  if( auto v = dynamic_cast< ColVariable * >( vm->variable() ) ;
      v && v->is_integer() )
   return( false );
 const auto b = mod.get_Block();
 return( b && b->is_feasible( ! mod.is_physical() ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// whether the Modification told change the region (shrinks: it may
/// shrink) or the objective (objective)

void what_changes( const std::vector< sp_Mod > & told , bool & shrinks ,
                   bool & objective )
{
 shrinks = objective = false;
 for( const auto & m : told ) {
  const auto c = m->changes();
  shrinks |= Modification::may_shrink_region( c );
  objective |= ( c & ( Modification::eObjUp | Modification::eObjDown ) ) !=
               0;
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the value, in the sense of the Block b, of the incumbent sol of value v
/// after the Modification told, NaN if it is lost: sol is written in b,
/// it has to be still feasible after every one that may shrink the region
/// [see still_feasible()], and its value is computed again out of the
/// Objective of b if they have changed it, which needs evaluable [see
/// objective_value()], rs being the relaxations, which tell how much each
/// Objective counts

double survives( const std::vector< sp_Mod > & told , Solution * sol ,
                 double v , bool evaluable , Block * b , const BXRelax & rs )
{
 static constexpr double NaN = std::numeric_limits< double >::quiet_NaN();
 bool shrinks , objective;
 what_changes( told , shrinks , objective );
 if( ! ( shrinks || objective ) )
  return( v );
 if( objective && ! evaluable )
  return( NaN );
 sol->write( b );
 for( const auto & m : told )
  if( Modification::may_shrink_region( m->changes() ) &&
      ! still_feasible( *m ) )
   return( NaN );
 return( objective ? objective_value( rs , b , b ) : v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// tells the tree kept that its incumbent stays when it survives the
/// Modification told [see survives()], with its value computed again if
/// they have changed the objective, and that it is lost otherwise; sign
/// turns a value of the Block b into one of the search; a change of
/// neither the region nor the objective tells nothing. The best solution
/// of the pool, which has survived them too [see compute()], takes the
/// place of the incumbent if it is better or if the incumbent is lost
/// [see promote()], the solution of the node of the incumbent becoming a
/// copy of it; the node is a copy too, and that of the tree is left as it
/// is, but the region of the node may no longer contain its solution,
/// which is why an incumbent lost is told to the tree rather than left to
/// the rules of the events told

void revalue( BXKept & kept , const std::vector< sp_Mod > & told ,
              Block * b , double sign , const BXRelax & rs ,
              BXSolutionPool * pool )
{
 const auto & n = kept.inc.incumbent_node();
 if( ( ! n ) || ( ! ( *n )->solution ) || std::isnan( kept.value ) )
  return;
 bool shrinks , objective;
 what_changes( told , shrinks , objective );
 if( ! ( shrinks || objective ) )
  return;
 double v = survives( told , ( *n )->solution.get() , kept.value ,
                      kept.evaluable , b , rs );
 const bool lost = std::isnan( v );
 if( promote( pool , lost ? sign * Inf< double >() : v , sign > 0 , v ,
              ( *n )->solution , true ) )
  ( *n )->found = v;
 else
  if( lost ) {
   kept.inc.on( BXInc::IncumbentInvalidated{} );
   return;
   }
 kept.inc.on( BXInc::IncumbentRevalued{ sign * v } );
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
 const BXRelax & relax;               ///< the relaxations of the Block
 Block * root;                        ///< the Block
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
/// node, both times the factor \f$ \omega \ge 0 \f$ by which the
/// Objective counts [see counted_weight()], with no change at all if it is
/// 0; the bounds of a node are those read when it was evaluated, as long
/// as no change since may have widened them [see BXBatch::valid()]; any
/// other test is empty, i.e., true on every node; the events are counted
/// by class in the tree kept [see BXKept]

void tell( BXBatch & b , const Modification & m )
{
 using Inc = BXInc;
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

 // m is unclassified when it tells some event that no rule refines
 bool told = false;
 bool refined = false;
 const auto done = [ & ]( void ) {
  if( told && ( ! refined ) )
   ++b.kept.unclassified;
  };

 if( shrink && grow ) {
  inc.on( Inc::BoundsInvalidated{} );
  inc.on( Inc::IncumbentInvalidated{} );
  ++b.kept.invalidated;
  told = true;
  }
 else
  if( shrink ) {
   Inc::RegionRestricted r;
   ++b.kept.restricted;
   told = true;
   if( ! j )
    ++b.kept.unlocalized;
   else {
    refined = true;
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
   if( grow ) {
    inc.on( Inc::RegionEnlarged{} );
    ++b.kept.enlarged;
    told = true;
    }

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
 if( ! ( up || down ) ) {
  done();
  return;
  }
 // the factor by which the Objective counts: not being negative, it keeps
 // the direction of the change, and one that counts for nothing changes
 // nothing; if it is not known, no correction but the fair one is given
 const auto ob = objective_Block( m );
 const double w = ob ? counted_weight( b.relax , b.root , ob )
                     : std::numeric_limits< double >::quiet_NaN();
 if( w == 0 ) {
  done();
  return;
  }
 // the objective of the search, the Block's times sg, cannot decrease:
 // the bounds stay valid
 const bool fair = b.minimizing ? ( ! down ) : ( ! up );
 const double sg = b.minimizing ? 1 : -1;
 Inc::ObjectiveChanged o;
 const auto fm = dynamic_cast< const FunctionMod * >( & m );
 const auto lm = dynamic_cast< const C05FunctionModLin * >( & m );
 if( fm && ( ! lm ) && std::isfinite( fm->shift() ) && ! std::isnan( w ) ) {
  const double d = sg * w * fm->shift();
  o.correction = [ d ]( const BXNode & ) {
   return( std::optional< double >( d ) );
   };
  refined = true;
  }
 else {
  // the ColVariable, the change of their coefficient in the search and
  // the epoch from which their bounds hold
  std::vector< std::tuple< std::uint32_t , double , long > > t;
  bool known = lm && std::isnan( lm->shift() ) && ( ! std::isnan( w ) ) &&
               dynamic_cast< LinearFunction * >( lm->function() );
  for( std::size_t i = 0 ; known && ( i < lm->vars().size() ) ; ++i ) {
   const double d = lm->delta()[ i ];
   if( d == 0 )
    continue;
   const auto it = b.boxes.index.find( lm->vars()[ i ] );
   if( it == b.boxes.index.end() )
    known = false;
   else
    t.emplace_back( it->second , sg * w * d , b.valid( it->second ) );
   }
  refined = refined || known;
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
 if( ! o.correction )
  ++b.kept.unlocalized;
 ++b.kept.objective;
 told = true;
 inc.on( std::move( o ) );
 done();
 }

}  // anonymous namespace

/*--------------------------------------------------------------------------*/
/*----------------- METHODS OF BranchAndXSolver ----------------------------*/
/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

void BranchAndXSolver::read_sense( void )
{
 if( ! f_Block )
  return;
 BlockLock lck( f_Block , id() , true );
 f_maximizing = ( f_Block->get_objective_sense() == Objective::eMax );
 }

/*--------------------------------------------------------------------------*/

double BranchAndXSolver::no_incumbent( void ) const
{
 return( f_maximizing ? - Inf< double >() : Inf< double >() );
 }

/*--------------------------------------------------------------------------*/

double BranchAndXSolver::start_incumbent( void ) const
{
 return( f_maximizing ? lwCutOff : upCutOff );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

/// the value of the k-th solution of the pool p [see
/// BranchAndXSolver::new_var_solution()], best if k < 0

static double cursor_value( const std::shared_ptr< void > & p , long k ,
                            double best )
{
 const auto pool = pool_of( p );
 if( ( k < 0 ) || ( ! pool ) || ( std::size_t( k ) >= pool->size() ) )
  return( best );
 return( pool->entries()[ k ].value );
 }

/*--------------------------------------------------------------------------*/

void BranchAndXSolver::get_var_solution( Configuration * solc )
{
 const auto pool = pool_of( f_pool );
 if( ( f_solCursor >= 0 ) && pool &&
     ( std::size_t( f_solCursor ) < pool->size() ) )
  pool->entries()[ f_solCursor ].sol->write( f_Block );
 else
  if( bestSolution )
   bestSolution->write( f_Block );
 }

/*--------------------------------------------------------------------------*/

bool BranchAndXSolver::new_var_solution( void )
{
 const auto pool = pool_of( f_pool );
 if( ( ! pool ) || ( ! has_var_solution() ) ||
     ( std::size_t( f_solCursor + 1 ) >= pool->size() ) )
  return( false );
 ++f_solCursor;
 return( true );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue BranchAndXSolver::get_var_value( void )
{
 return( cursor_value( f_pool , f_solCursor , bestBound ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue BranchAndXSolver::get_lb( void )
{
 if( f_maximizing )                    // the incumbent is a lower bound
  return( cursor_value( f_pool , f_solCursor , bestBound ) );
 // the whole tree explored, which a proof of infeasibility also requires,
 // proves the incumbent; otherwise the nodes left open bound it
 if( f_state == kInfeasible )
  return( bestBound );
 return( std::min( f_open_bound , bestBound ) );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue BranchAndXSolver::get_ub( void )
{
 if( ! f_maximizing )                  // the incumbent is an upper bound
  return( cursor_value( f_pool , f_solCursor , bestBound ) );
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
 // the sense of the Objective, read once under a read lock
 read_sense();
 // a relevant Variable whose value has changed changes everything [see
 // outside_changed()]
 if( outside_changed( changedvars ) )
  changes = Modification::eModAll;
 // the pool of the solutions besides the incumbent [see intMaxSol], read
 // from the incumbent on
 f_solCursor = -1;
 if( maxSol > 1 ) {
  if( ! f_pool )
   f_pool = std::make_shared< BXSolutionPool >();
  pool_of( f_pool )->configure( std::size_t( maxSol - 1 ) , ! f_maximizing ,
                                rAccSol , aAccSol );
  }
 else
  f_pool.reset();
 // from now on the Modification are those of the inner Solver, not kept
 // [see add_Modification()], also on errors and exceptions
 struct Computing {
  std::atomic< bool > & flag;
  explicit Computing( std::atomic< bool > & f ) : flag( f ) {
   flag.store( true , std::memory_order_release );
   }
  ~Computing() { flag.store( false , std::memory_order_release ); }
  } computing( f_computing );
 // the frontier of a file [see strRestartFile], read once and before
 // anything else, so that a file that cannot be read leaves all as it was
 const bool restarted = f_restartPending && ( treeExplorer == OwnExplorer );
 if( restarted ) {
  f_restartPending = false;
  readRestart();
  }
 f_state = kStillRunning;
 f_evaluated_nodes.store( 0 , std::memory_order_relaxed );
 f_frontier_counts = FrontierCounts();
 for( auto & c : f_sources )
  c.store( 0 , std::memory_order_relaxed );
 f_stats = f_log && ( logVerb >= 1 );
 f_serialStats = ExploreStats();
 f_rampTime = -1;
 v_workerStats.clear();
 // no bound until an exploration says otherwise [see explore()]
 f_open_bound = f_maximizing
		  ? Inf< double >()
		  : -Inf< double >();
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
                          ( max_thread( get_int_par( intMaxThread ) ) > 1 );
 // the branch-and-bound of the schemes, which keeps a tree of its own only
 // with intBnXIncremental [see SchemeSolve()]
 const bool astar = ( treeExplorer != OwnExplorer );

 // a solve of the explorations of this class stopped by a budget, with
 // nothing changed since, goes on from its frontier [see f_resumeOpen],
 // whatever the exploration and the workers now: what it has closed, the
 // regions set aside unresolved and the incumbent are those it has left;
 // otherwise everything starts anew
 const bool resume = restarted || ( ( changes == 0 ) &&
                                    ( ! f_resumeOpen.empty() ) &&
                                    ( ! astar ) );
 if( ! resume ) {
  f_fenced_bound.store( f_maximizing
			  ? -Inf< double >()
			  : Inf< double >() ,
			std::memory_order_relaxed );
  v_unresolved.clear();
  f_unresolved_status = Solver::kLowPrecision;
  }

 // incumbent-dependent local fixing folded into the branching Changes is
 // unsafe when the tree is retained across re-solves with different
 // incumbents: forbid it in that case, allow it otherwise [see
 // GlobalInformation::local_fixing_allowed()]
 f_lfaCell->store( ! ( astar ? bnxIncremental
                             : ( ( reoptimize > 0 ) && ( ! parallelDFS ) ) ) );

 // nothing changed since the last solve, which has ended: its answer
 // stands; one stopped by a budget goes on instead [see Solver::kStopTime]
 if( ( ! resume ) && ( changes == 0 ) &&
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
  if( ! resume ) {
   dropResume();
   // that of the schemes is kept unless anything has changed [see
   // SchemeSolve()]
   if( ( changes == Modification::eModAll ) || ( ! reoptimize ) ||
       parallelDFS || astar )
    discardRetainedTree( astar && ( changes != Modification::eModAll ) );

   // the pool goes with any change by eModAll and without reoptimization;
   // otherwise each of its solutions stays if it survives the changes, as
   // the incumbent does, with its value computed again [see survives()]
   if( auto pool = pool_of( f_pool ) ) {
    if( ( changes == Modification::eModAll ) || ( ! reoptimize ) )
     pool->clear();
    else
     if( pool->size() ) {
      std::vector< double > saved;
      read_point( f_Block , saved );
      pool->revalue( [ & ]( BXSolutionPool::Entry & e ) {
       return( survives( v_changes , e.sol.get() , e.value , e.evaluable ,
                         f_Block , f_RelaxationSolvers ) );
       } );
      std::size_t i = 0;
      write_point( f_Block , saved , i );
      }
    }

   const double old = bestBound;
   bestBound = no_incumbent();
   // no incumbent yet [see no_incumbent() and
   // GlobalInformation::str_Incumbent] but the cutoff, if any, which the
   // nodes are pruned against as if it were one [see start_incumbent()]
   f_incumbentCell->store( start_incumbent() );
   // the own serial exploration that keeps its tree keeps the incumbent
   // too, if it survives the changes [see survives()] and is better than
   // the cutoff; that of the schemes is told to their tree [see revalue()]
   if( ( ! astar ) && reoptimize && ( ! parallelDFS ) &&
       ( changes != Modification::eModAll ) && bestSolution &&
       ( old != no_incumbent() ) && ( old != start_incumbent() ) ) {
    const double v = survives( v_changes , bestSolution , old ,
                               f_incEvaluable , f_Block ,
                               f_RelaxationSolvers );
    if( ( ! std::isnan( v ) ) &&
        improves( v , start_incumbent() , ! f_maximizing ) ) {
     bestBound = v;
     f_incumbentCell->store( v );
     f_frontier_counts.incumbent = true;
     }
    }
   // and the best solution of the pool, which has survived the changes
   // too, takes the place of the incumbent if it is better, or of the
   // cutoff if the incumbent is lost [see promote()]
   if( ( ! astar ) && reoptimize && ( ! parallelDFS ) &&
       ( changes != Modification::eModAll ) ) {
    const bool kept = ( bestBound != no_incumbent() );
    double v = kept ? bestBound : std::numeric_limits< double >::quiet_NaN();
    std::unique_ptr< Solution > sol( kept ? bestSolution : nullptr );
    if( promote( pool_of( f_pool ) , f_incumbentCell->load() ,
                 ! f_maximizing , v , sol ) ) {
     if( ! kept )
      delete bestSolution;
     bestSolution = sol.release();
     bestBound = v;
     f_incumbentCell->store( v );
     f_frontier_counts.incumbent = true;
     }
    else
     ( void ) sol.release();
    }
   }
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
    stateGuard.result = SchemeSolve( globalMutex ,
				    max_thread( get_int_par( intMaxThread ) ) );
   else
    stateGuard.result =
      parallelDFS ? ParallelDFSSolve( globalMutex ,
				      max_thread( get_int_par( intMaxThread ) ) ,
				      resume )
		  : treeSolve( globalMutex , resume );
   }

  const bool minimizing = ! f_maximizing;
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

  // the pool at the end of the solve [see BXSolutionPool::finalize()], and,
  // for the next one, whether each solution can be valued again by the
  // Objective of the Block [see f_incEvaluable]
  if( auto pool = pool_of( f_pool ) ) {
   pool->finalize( has_var_solution() ? bestSolution : nullptr , bestBound ,
                   f_maximizing ? get_ub() : get_lb() , start_incumbent() ,
                   f_Block , id() );
   if( reoptimize && pool->size() ) {
    std::vector< double > saved;
    read_point( f_Block , saved );
    for( auto & e : pool->entries() ) {
     e.sol->write( f_Block );
     const double v = objective_value( f_RelaxationSolvers , f_Block ,
                                       f_Block );
     e.evaluable = std::abs( v - e.value ) <=
                   1e-9 * std::max( 1.0 , std::abs( e.value ) );
     }
    std::size_t i = 0;
    write_point( f_Block , saved , i );
    }
   }
  }

 // The summary also covers an eager root closed without entering explore(),
 // and the parallel search, whose worker nodes do not use the serial CSV log.
 if( f_log ) {
  ( *f_log ) << "[BranchAndXSolver] nodes_evaluated="
             << get_evaluated_nodes();
  if( reoptimize > 0 )      // what the re-seeding has done [see intReoptimize]
   ( *f_log ) << " frontier=" << f_frontier_counts.frontier
              << " frontier_evaluated=" << f_frontier_counts.evaluated
              << " shifted=" << f_frontier_counts.shifted
              << " shift_fenced=" << f_frontier_counts.shift_fenced
              << " lazy_fenced=" << f_frontier_counts.lazy_fenced;
  ( *f_log ) << std::endl;
  if( f_stats )
   logStats( *f_log , f_serialStats , f_rampTime , v_workerStats );
  }

 // whether the incumbent can be valued again by the Objective of the
 // Block, for the next compute() of the own serial exploration that keeps
 // its tree
 f_incEvaluable = false;
 if( ( ! astar ) && reoptimize && ( ! parallelDFS ) && bestSolution &&
     ( bestBound != no_incumbent() ) ) {
  bestSolution->write( f_Block );
  const double v = objective_value( f_RelaxationSolvers , f_Block ,
                                    f_Block );
  f_incEvaluable = std::abs( v - bestBound ) <=
                   1e-9 * std::max( 1.0 , std::abs( bestBound ) );
  }

 changes = 0;
 v_changes.clear();
 // a stop by a budget leaves a frontier, which goes to the file too
 if( ( ! checkpointFile.empty() ) && ( ! f_resumeOpen.empty() ) )
  writeCheckpoint();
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
 const bool minimizing = ! f_maximizing;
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
 // NOT re-derived, only its fenced frontier is bounded again
 rootNode = f_treeRoot;
 rootNode->initializeBound( minimizing );
 f_treeRoot = nullptr;  // ownership back to this solve
 currentNode = rootNode;
 // an undo Change made under the old data would bring them back, say a
 // bound that a Modification has moved since
 forget_undo( rootNode );
 forget_states( rootNode );  // the States too, taken under the old data

 // the relaxations that can bound a node again without evaluating it [see
 // RelaxationSolver::shifted_bound()]; asked before any compute(), as the
 // protocol wants, and only with intReoptimize == 2
 const std::size_t nR = f_RelaxationSolvers.size();
 std::vector< char > canShift( nR , 0 );
 bool anyShift = false;
 if( reoptimize >= 2 )
  for( std::size_t i = 0 ; i < nR ; ++i )
   if( f_RelaxationSolvers[ i ].first->prepare_bound_shift() )
    anyShift = canShift[ i ] = 1;

 std::list< ExploringNode * > frontier;
 frontier.swap( subOptimalNodes );
 if( Modification::may_grow_region( changes ) ) {
  // only a feasible region that may grow can un-fence an infeasible node:
  // otherwise (say, when only the Objective changes) that part of the
  // frontier stays fenced, with no re-evaluation at all
  frontier.splice( frontier.end() , infeasibleNodes );
  infeasibleNodes.clear();
  }
 f_frontier_counts.frontier = long( frontier.size() );

 // a certificate refers to the data under which it has been given or last
 // shifted [see RelaxationSolver::shifted_bound()]: one that is not shifted
 // under this change, i.e., that of a RelaxationSolver that cannot shift it
 // (all of them with intReoptimize < 2) and any of an infeasible node left
 // fenced, would refer to older data at the next change, when
 // prepare_bound_shift() takes in only the changes after this compute(),
 // and it is dropped
 for( auto F : frontier ) {
  auto & certs = F->get_certificates();
  for( std::size_t i = 0 ; i < certs.size() ; ++i )
   if( certs[ i ] && ( ( i >= nR ) || ( ! canShift[ i ] ) ) ) {
    delete certs[ i ];
    certs[ i ] = nullptr;
    }
  }
 for( auto F : infeasibleNodes )
  F->clear_certificates();

 // with intReoptimize == 2, each node of the frontier is first bounded
 // again by shifting its bound: moving the :ChangeSolver to it costs no
 // compute(); the tightest of the bounds of the relaxations is valid under
 // the new data, each of them being so [see ChangeSolver.h], and the
 // infinity that is not the "no information" one says that the node is
 // empty; a node no relaxation can say anything about is marked so, and it
 // is evaluated below
 const double empty = minimizing ? Inf< double >() : - Inf< double >();
 std::vector< ExploringNode * > shifted;    // the nodes bounded again
 if( anyShift ) {
  for( auto F : frontier ) {
   ExploringNode::moveBetweenNodes( currentNode , F , solvers );
   currentNode = F;
   auto & certs = F->get_certificates();
   double nb = std::numeric_limits< double >::quiet_NaN();
   for( std::size_t i = 0 ; i < nR ; ++i ) {
    if( ! canShift[ i ] )
     continue;
    BoundCertificate * cert = i < certs.size() ? certs[ i ] : nullptr;
    const double b = f_RelaxationSolvers[ i ].first->shifted_bound(
                                                      F->get_bound() , cert );
    if( std::isnan( b ) ) {       // nothing known: the certificate is gone
     if( cert ) {
      delete cert;
      certs[ i ] = nullptr;
      }
     continue;
     }
    if( std::isnan( nb ) || ( minimizing ? b > nb : b < nb ) )
     nb = b;
    }
   if( std::isnan( nb ) )
    continue;
   F->set_bound( nb );
   F->set_infeasible( nb == empty );
   shifted.push_back( F );
   }
  f_frontier_counts.shifted = long( shifted.size() );
  std::sort( shifted.begin() , shifted.end() );
  }
 auto is_shifted = [ & ]( ExploringNode * F ) {
  return( std::binary_search( shifted.begin() , shifted.end() , F ) );
  };

 // with bounds that stay valid (a region that may only shrink, an objective
 // that may only get worse) the nodes go to the open set unevaluated with
 // their bound, the shifted one if any, and are evaluated when extracted
 // only if it can still improve the incumbent: those that cannot are fenced
 // as they are, and those that the shifting has fenced already stay so
 if( bounds_stay_valid( changes , minimizing ) ) {
  for( auto F : frontier ) {
   if( anyShift && is_shifted( F ) ) {
    if( F->is_infeasible() ) {
     infeasibleNodes.push_back( F );
     ++f_frontier_counts.shift_fenced;
     continue;
     }
    if( cannot_improve( F->get_bound() , f_incumbentCell->load() ,
                        minimizing , relTol , absTol ) ) {
     subOptimalNodes.push_back( F );
     ++f_frontier_counts.shift_fenced;
     continue;
     }
    }
   F->set_evaluated( false );
   open.push( F );
   }
  return( Solver::kOK );
  }

 // best bound first (the previous one, or the shifted one when there is):
 // the optimum almost surely lives in the first few nodes, so the incumbent
 // warms up immediately and the rest of the frontier mostly just re-fences
 frontier.sort( [ minimizing ]( ExploringNode * a , ExploringNode * b ) {
  return( minimizing ? a->get_bound() < b->get_bound()
                     : a->get_bound() > b->get_bound() );
  } );

 const bool collect = ( reoptimize >= 2 );   // keep the certificates
 int res = Solver::kOK;
 std::vector< ExploringNode * > reopened;  // pushed after the loop
 for( auto F : frontier ) {
  const bool wasShifted = anyShift && is_shifted( F );
  if( wasShifted ) {
   // a node proven empty, or whose new bound cannot improve the incumbent,
   // is fenced again with no evaluation; any other waits in the open set,
   // carrying its new bound, to be evaluated when extracted, if the
   // protocol is the lazy one
   if( F->is_infeasible() ) {
    infeasibleNodes.push_back( F );
    ++f_frontier_counts.shift_fenced;
    continue;
    }
   if( cannot_improve( F->get_bound() , f_incumbentCell->load() ,
                       minimizing , relTol , absTol ) ) {
    subOptimalNodes.push_back( F );
    ++f_frontier_counts.shift_fenced;
    continue;
    }
   if( boundingProtocol == Lazy ) {
    F->set_evaluated( false );
    reopened.push_back( F );
    continue;
    }
   }

  {
   const auto moveStart = std::chrono::steady_clock::now();
   const auto ch = ExploringNode::moveBetweenNodes( currentNode , F ,
                                                    solvers );
   if( f_stats )
    f_serialStats.moved( ch , seconds_since( moveStart ) );
   }
  currentNode = F;
  // the bound of the previous solve is not valid under the new data, the
  // shifted one is, and the evaluation can only improve it
  const double inherited = F->get_bound();
  F->initializeBound( minimizing );
  if( wasShifted )
   F->set_bound( inherited );
  F->set_evaluated( true );
  bool toPrune = false;
  RelaxationSolver * nodeBranchSolver = nullptr;
  f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
  ++f_frontier_counts.evaluated;
  std::vector< BoundCertificate * > certs;
  const auto evalStart = std::chrono::steady_clock::now();
  long iters = 0;
  res = computeRelaxations( &f_RelaxationSolvers , F , minimizing , bestBound ,
			    bestSolution , pool_of( f_pool ) ,
			    f_incumbentCell , f_deadline ,
			    toPrune ,
			    nodeBranchSolver , relTol , absTol ,
			    maxThreadForSolvers , nullptr ,
			    collect ? &certs : nullptr ,
			    f_stats ? &iters : nullptr , f_sources.data() );
  if( collect )
   F->set_certificates( std::move( certs ) );
  else  // the old ones refer to the data before the change
   F->clear_certificates();
  if( ( res == Solver::kOK ) && ( ! toPrune ) )
   res = computeHeuristic( &f_HeuristicSolvers , F , minimizing , bestBound ,
			   bestSolution , pool_of( f_pool ) ,
			   f_incumbentCell , f_deadline ,
			   toPrune ,
			   maxThreadForSolvers );
  if( f_stats )  // the nodes of the frontier are not counted as jumps
   f_serialStats.evaluated( F , nullptr , seconds_since( evalStart ) ,
                            iters );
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
 // the certificates of the bounds are kept with the nodes when the tree is
 // retained to be bounded again by shifting [see intReoptimize]
 const bool collect = retain && ( reoptimize >= 2 );
 std::vector< BoundCertificate * > certs;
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
 // the States of the nodes [see intNodeState], and the node that the
 // RelaxationSolver have evaluated last, nullptr if not known
 const bool states = ( nodeState != 0 );
 const Node * lastEval = nullptr;

 while( ( ! open.empty() ) && ( nodeBudget > 1 ) &&
        ( timeBudget > std::chrono::duration< double >(
           std::chrono::high_resolution_clock::now() - start ).count() ) &&
        ( ! out_of_time() ) ) {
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
    currentNode->forget_states();
    subOptimalNodes.push_back( currentNode );
    currentNode = oldNode;
    }
   else
    currentNode =
      ExploringNode::pruneUnvisited( currentNode , oldNode , solvers );
   continue;
   }

  if( currentNode->get_parent() ) {  // at the root the solvers already are
   const auto move = [ & ]( ExploringNode * from , ExploringNode * to ) {
    if( f_log ) {  // the clock is read for the log only
     const auto moveStart = std::chrono::high_resolution_clock::now();
     const auto ch = ExploringNode::moveBetweenNodes( from , to , solvers );
     const double t = std::chrono::duration< double >(
                  std::chrono::high_resolution_clock::now() - moveStart )
                  .count();
     moves.changes += ch;
     ++moves.moves;
     moves.time += t;
     if( f_stats )
      f_serialStats.moved( ch , t );
     }
    else
     ExploringNode::moveBetweenNodes( from , to , solvers );
    };
   // a node to be evaluated whose father the RelaxationSolver have not
   // evaluated last has the States of the father given at the father,
   // whose data they were taken with, before the Change of the node
   const auto father = currentNode->get_parent();
   if( currentNode->get_warm() && ( ! currentNode->is_evaluated() ) &&
       ( lastEval != father ) ) {
    move( oldNode , father );
    give_states( *currentNode->get_warm() , f_RelaxationSolvers );
    move( father , currentNode );
    }
   else
    move( oldNode , currentNode );
   }

  // with the lazy protocol the node is evaluated now, upon extraction,
  // rather than when it was created [see intBoundingProtocol]; a node is
  // evaluated at most once, whichever the protocol, and not at all if the
  // bound it carries (that of its parent, or the shifted one of a re-seeded
  // node) can no longer improve the incumbent
  bool prunedHere = false;
  if( ( ! currentNode->is_evaluated() ) &&
      cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
                      minimizing , relTol , absTol ) ) {
   prunedHere = true;
   ++f_frontier_counts.lazy_fenced;
   // No evaluation took place: do not add a row to the evaluation log.
   node_step( currentNode , NodeStep::ePruned );
   }
  else if( ! currentNode->is_evaluated() ) {
   decltype( start ) evalStart;  // the clock is read for the log only
   if( f_log )
    evalStart = std::chrono::high_resolution_clock::now();
   const double before = f_incumbentCell->load();
   f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
   long iters = 0;
   res = evaluateNode( currentNode , *solvers , &f_RelaxationSolvers ,
		       &f_HeuristicSolvers , minimizing , bestBound ,
		       bestSolution , pool_of( f_pool ) ,
		       f_incumbentCell , f_deadline ,
		       prunedHere ,
		       branchSolver , maxThreadForSolvers , relTol , absTol ,
		       globalMutex , nullptr , false ,
		       collect ? &certs : nullptr , f_stats ? &iters : nullptr ,
		       f_sources.data() );
   if( f_stats )
    f_serialStats.evaluated( currentNode , currentNode->get_parent() ,
                             std::chrono::duration< double >(
                              std::chrono::high_resolution_clock::now() -
                              evalStart ).count() , iters );
   if( collect )
    currentNode->set_certificates( std::move( certs ) );
   else  // any old one refers to the data of an older evaluation
    currentNode->clear_certificates();
   lastEval = currentNode;
   if( inconclusive( res ) && out_of_time() ) {
    // interrupted by the time budget of the solve: back to the open set as
    // it was, with the bound it has, and the loop ends
    currentNode->set_evaluated( false );
    open.push( currentNode );
    res = Solver::kOK;
    continue;
    }
   currentNode->set_warm( nullptr );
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
   if( ! prunedHere ) {
    currentNode->obtainBranchList( branchSolver );
    if( states )
     currentNode->set_saved( take_states( f_RelaxationSolvers ) );
    }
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
   // the States of the node, which its children share and which go when
   // the last of them has been evaluated
   const auto warm = currentNode->take_saved();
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
     new_node->set_warm( warm );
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
    // the Solver are at the node, whose States are given if the
    // RelaxationSolver have evaluated another node since
    if( warm && ( lastEval != currentNode ) )
     give_states( *warm , f_RelaxationSolvers );
    long iters = 0;
    res =
      evaluateNode( new_node , *solvers , &f_RelaxationSolvers ,
		    &f_HeuristicSolvers , minimizing , bestBound ,
		    bestSolution , pool_of( f_pool ) ,
		    f_incumbentCell , f_deadline , toPrune , branchSolver ,
		    maxThreadForSolvers , relTol , absTol , globalMutex ,
		    nullptr , true , collect ? &certs : nullptr ,
		    f_stats ? &iters : nullptr , f_sources.data() );
    if( f_stats )
     f_serialStats.evaluated( new_node , currentNode ,
                              std::chrono::duration< double >(
                               std::chrono::high_resolution_clock::now() -
                               evalStart ).count() , iters );
    if( collect )
     new_node->set_certificates( std::move( certs ) );
    else
     new_node->clear_certificates();
    lastEval = new_node;
    if( inconclusive( res ) && out_of_time() ) {
     // interrupted by the time budget of the solve: it goes to the open
     // set as it was, with the bound it has
     new_node->set_evaluated( false );
     new_node->set_warm( warm );
     currentNode->get_children().push_back( new_node );
     *( std::find( branches.begin() , branches.end() ,
                   new_node->get_f_change() ) ) = nullptr;
     moveSolverToFather( new_node , solvers );
     child = nullptr;
     kept.push_back( new_node );
     res = Solver::kOK;
     continue;
     }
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
     if( states )
      new_node->set_saved( take_states( f_RelaxationSolvers ) );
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
   if( ! currentNode->get_children().empty() )
    currentNode->clear_certificates();  // no longer in the frontier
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
   currentNode->forget_states();   // no child needs them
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
 // open set, in its order: the exploration is complete only if none of
 // them can improve the incumbent, whatever the budgets that remain; those
 // left when the loop stopped at a fenced node are all fenced
 bool complete = true;
 std::vector< ExploringNode * > left;
 // the global relaxation bound: the best among those of the open nodes
 f_open_bound = minimizing ? Inf< double >() : - Inf< double >();
 while( ! open.empty() ) {
  auto node = open.pop();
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
  left.push_back( node );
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
  // frontier, hence both part of the frontier to re-seed; a subtree with
  // only infeasible leaves is collapsed into its root first (one fenced by
  // the bound is not: its leaves are what spares the next re-solve the
  // evaluation of the interior)
  collapse_infeasible( rootNode , minimizing );
  if( complete )                // taken with data that may change
   forget_states( rootNode );
  subOptimalNodes.clear();
  infeasibleNodes.clear();
  collect_leaves( rootNode , subOptimalNodes , infeasibleNodes );
  f_treeRoot = rootNode;
  }
 else
  if( ! complete )              // kept for the frontier only
   f_treeRoot = rootNode;
  else {
   // the nodes left in the open set are also children in the tree: the
   // recursive deletion of the tree covers them
   delete_tree( rootNode );
   }
 delete solvers;
 // a stop by a budget leaves the frontier that the next compute() goes on
 // from if nothing changes in between [see f_resumeOpen]
 if( ! complete ) {
  f_resumeOpen = std::move( left );
  f_resumeOnly = ! retain;
  }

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

int BranchAndXSolver::treeSolve( std::mutex & globalMutex , bool resume )
{
 auto * solvers = new std::list< ChangeSolver * >();
 bool minimizing;
 try {        // with no RelaxationSolver it throws
  initializeVariables( solvers , &f_RelaxationSolvers , &f_HeuristicSolvers ,
                       minimizing );
  }
 catch( ... ) {
  delete solvers;
  throw;
  }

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
   openPtr.reset( new DiveOpenList( cmp , plungeQuot , f_incumbentCell ) );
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
 // the frontier of a solve stopped by a budget goes to the open set, in
 // its order, and the exploration goes on from it [see f_resumeOpen]; the
 // tree goes on being retained [see intReoptimize] only if it was so
 if( resume ) {
  delete rootNode;                  // the fresh root is not needed
  rootNode = f_treeRoot;
  f_treeRoot = nullptr;             // ownership back to this solve
  const bool keep = retain && ( ! f_resumeOnly );
  std::vector< ExploringNode * > left;
  left.swap( f_resumeOpen );
  f_resumeOnly = false;
  if( ! keep ) {
   subOptimalNodes.clear();
   infeasibleNodes.clear();
   }
  // the undo Changes are made again by the first descent into each node,
  // since some were made by the Solver of the workers of a parallel solve
  forget_undo( rootNode );
  counter = max_name( rootNode );
  if( open.isLIFO() )
   for( auto it = left.rbegin() ; it != left.rend() ; ++it )
    open.push( *it );
  else
   for( auto n : left )
    open.push( n );
  currentNode = rootNode;
  exploring = true;
  return( explore( open , globalMutex , solvers , minimizing , counter ,
                   rootNode , currentNode , keep , start ) );
  }

 // a frontier to be re-evaluated whole that is larger than the nodes of
 // the last solve from scratch costs more than a new one: the tree is
 // discarded [see reseedFrontier()]
 if( f_treeRoot && ( ! bounds_stay_valid( changes , minimizing ) ) &&
     ( long( subOptimalNodes.size() +
             ( Modification::may_grow_region( changes ) ?
               infeasibleNodes.size() : 0 ) ) > f_scratchNodes ) )
  discardRetainedTree();
 const bool fromScratch = ( f_treeRoot == nullptr );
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
   long iters = 0;
   res =
     initializeRoot( &f_RelaxationSolvers , &f_HeuristicSolvers , rootNode ,
		     minimizing , bestBound , bestSolution ,
		     pool_of( f_pool ) ,
		     f_incumbentCell ,
		     f_deadline , branchSolver , globalMutex , relTol ,
		     absTol , f_stats ? &iters : nullptr ,
		     f_sources.data() );
   if( f_stats )
    f_serialStats.evaluated( rootNode , nullptr ,
                             std::chrono::duration< double >(
                              std::chrono::high_resolution_clock::now() -
                              evalStart ).count() , iters );
   if( inconclusive( res ) && out_of_time() ) {
    // interrupted by the time budget of the solve: the root is the frontier
    // [see f_resumeOpen], with the bound it has
    rootNode->set_evaluated( false );
    res = Solver::kOK;
    }
   else
    if( ( res == Solver::kOK ) && nodeState )  // for its children
     rootNode->set_saved( take_states( f_RelaxationSolvers ) );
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
 res = explore( open , globalMutex , solvers , minimizing , counter ,
                rootNode , currentNode , retain , start );
 if( fromScratch )
  f_scratchNodes = f_evaluated_nodes.load( std::memory_order_relaxed );
 return( res );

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
                                 int & nameCounter ,
                                 ExploringNode * & frag ,
                                 ExploreStats * st , const Node * father )
{
 frag = nullptr;
 // the node as an open node of the frontier, with the bound it has, not
 // evaluated: what a budget leaves of it [see ParallelDFSSolve()]
 const auto left_open = [ & ]() {
  frag = new ExploringNode( currentNode->release_f_change() , nullptr , 0 ,
                            currentNode->get_name() );
  frag->set_bound( currentNode->get_bound() );
  };
 if( --nodeBdg <= 0 ) {
  left_open();
  return( Solver::kStopIter );
  }
 if( std::chrono::steady_clock::now() > deadline ) {
  left_open();
  return( Solver::kStopTime );
  }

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
 const auto evalStart = std::chrono::steady_clock::now();
 long iters = 0;
 int res = evaluateNode( currentNode , solvers , &relaxation , &heuristic ,
			 minimizing , bestBound , bestSolution ,
			 pool_of( f_pool ) ,
			 f_incumbentCell ,
			 f_deadline , toPrune , branchSolver , 1 , relTol ,
			 absTol ,
			 incumbentMutex , &incumbentMutex , true , nullptr ,
			 st ? &iters : nullptr , f_sources.data() );
 if( st )
  st->evaluated( currentNode , father , seconds_since( evalStart ) , iters );
 if( inconclusive( res ) ) {
  moveSolverToFather( currentNode , &solvers );
  if( out_of_time() ) {      // interrupted by the time budget of the solve
   left_open();
   return( Solver::kStopTime );
   }
  {                          // set aside, as if fenced
   std::lock_guard< std::mutex > guard( incumbentMutex );
   record_unresolved( currentNode->get_bound() , res );
   }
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
  for( std::size_t i = 0 ; i < branches.size() ; ++i ) {
   // the node lives as long as its exploration, i.e., in this frame
   DFSNode new_node( branches[ i ] , ++nameCounter );
   branches[ i ] = nullptr;  // the stack node owns this Change; the guard
                             // owns the rest
   new_node.set_bound( currentNode->get_bound() );  // inherited
   ExploringNode * sub = nullptr;
   int RV = workerDFS( & new_node , solvers , relaxation , heuristic ,
                       minimizing , incumbentMutex , nodeBdg , deadline ,
                       nameCounter , sub , st , currentNode );
   if( RV != Solver::kOK ) {
    moveSolverToFather( currentNode , &solvers );
    if( ( RV == Solver::kStopIter ) || ( RV == Solver::kStopTime ) ) {
     // stopped by a budget: what is left under the node, i.e., what is
     // left of the child and the branches not explored yet, hangs off the
     // node, evaluated, as a fragment of the frontier
     frag = new ExploringNode( currentNode->release_f_change() , nullptr ,
                               0 , currentNode->get_name() );
     frag->set_bound( currentNode->get_bound() );
     frag->set_evaluated( true );
     if( sub ) {
      sub->set_parent( frag );
      frag->get_children().push_back( sub );
      }
     for( std::size_t j = i + 1 ; j < branches.size() ; ++j ) {
      auto n = new ExploringNode( branches[ j ] , frag , 0 , ++nameCounter );
      branches[ j ] = nullptr;
      n->set_bound( currentNode->get_bound() );
      frag->get_children().push_back( n );
      }
     }
    else
     delete sub;
    return( RV );
    }
   }
  }

 moveSolverToFather( currentNode , &solvers );
 return( Solver::kOK );

 }  // end( BranchAndXSolver::workerDFS )

/*--------------------------------------------------------------------------*/

int BranchAndXSolver::ParallelDFSSolve( std::mutex & globalMutex , int K ,
                                        bool resume )
{
 // the copies of the Block and their Solver last as long as this solve
 struct DropWorkers {
  BranchAndXSolver * bxs;
  ~DropWorkers() { bxs->dropWorkerSolvers(); }
  } dropWorkers{ this };
 createWorkerSolvers( K );
 const auto rampStart = std::chrono::steady_clock::now();

 // the serial Solver set drives the ramp-up
 std::list< ChangeSolver * > solvers;
 bool minimizing;
 initializeVariables( &solvers , &f_RelaxationSolvers , &f_HeuristicSolvers ,
                      minimizing );

 const auto deadline = f_deadline;
 std::atomic< int > nodeBdg( nodeBudget );
 // the States of the nodes of the pool, which the workers claiming them
 // give to their own RelaxationSolver [see intNodeState]
 const bool states = ( nodeState != 0 );

 // ramp-up- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // ordered (FIFO = discovery order) BestFS-style expansion with the serial
 // Solver set: every node put in the pool has its relaxation bound and its
 // branching Changes (see obtainBranchList()) already computed, so the
 // workers can later claim it by just re-applying the Changes found on its
 // path, which are plain data usable by any Solver; a solve resumed from
 // the frontier of one stopped by a budget [see compute()] has no ramp-up,
 // the pool being that frontier
 int nameCounter = 0;
 ExploringNode * rootNode;
 std::deque< ExploringNode * > pool;
 if( resume ) {
  rootNode = f_treeRoot;
  f_treeRoot = nullptr;
  pool.assign( f_resumeOpen.begin() , f_resumeOpen.end() );
  f_resumeOpen.clear();
  f_resumeOnly = false;
  subOptimalNodes.clear();     // the tree is not retained
  infeasibleNodes.clear();
  forget_undo( rootNode );     // the workers make their own
  }
 else
  rootNode = new ExploringNode( nullptr , nullptr , 0 );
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
 int res = Solver::kOK;
 if( ! resume ) {
  RelaxationSolver * branchSolver = nullptr;
  f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
  long iters = 0;
  res = initializeRoot( &f_RelaxationSolvers , &f_HeuristicSolvers ,
                        rootNode , minimizing , bestBound , bestSolution ,
                        pool_of( f_pool ) ,
                        f_incumbentCell , f_deadline , branchSolver ,
                        globalMutex , relTol , absTol ,
                        f_stats ? &iters : nullptr , f_sources.data() );
  if( f_stats )
   f_serialStats.evaluated( rootNode , nullptr ,
                            seconds_since( rampStart ) , iters );
  if( inconclusive( res ) && out_of_time() ) {
   // interrupted by the time budget of the solve: the root is the frontier
   rootNode->set_evaluated( false );
   res = Solver::kOK;
   }
  else
   if( res != Solver::kOK ) {
    if( inconclusive( res ) )        // the bound of the root, if any
     f_open_bound = rootNode->get_bound();
    rampUp = false;
    delete rootNode;
    return( res );
    }
   else
    if( states )
     rootNode->set_saved( take_states( f_RelaxationSolvers ) );
  pool.push_back( rootNode );
  }
 const Node * lastEval = rootNode;
 const std::size_t target = std::size_t( 4 * K );

 while( ( ! resume ) && ( ! pool.empty() ) && ( pool.size() < target ) &&
        pool.front()->is_evaluated() && ( --nodeBdg > 0 ) &&
        ( std::chrono::steady_clock::now() < deadline ) ) {
  ExploringNode * oldNode = currentNode;
  currentNode = pool.front();
  pool.pop_front();
  if( currentNode->get_parent() ) {
   const auto moveStart = std::chrono::steady_clock::now();
   const auto ch = ExploringNode::moveBetweenNodes( oldNode , currentNode ,
                                                    &solvers );
   if( f_stats )
    f_serialStats.moved( ch , seconds_since( moveStart ) );
   }

  if( cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
		      minimizing , relTol , absTol ) )
   record_fenced( currentNode->get_bound() , minimizing );
  if( ! cannot_improve( currentNode->get_bound() , f_incumbentCell->load() ,
                        minimizing , relTol , absTol ) ) {
   auto & branches = currentNode->getBranches();
   if( branches.empty() )  // a leaf: its bound bounds the region it closes
    record_fenced( currentNode->get_bound() , minimizing );
   const auto warm = currentNode->take_saved();
   for( Change *& br : branches ) {
    auto new_node = new ExploringNode(
      br , currentNode , currentNode->get_level() + 1 , ++nameCounter );
    br = nullptr;  // transfer ownership before any error/stop can destroy it
    new_node->set_bound( currentNode->get_bound() );  // inherited
    bool toPrune = false;
    RelaxationSolver * nodeBranchSolver = nullptr;
    f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
    child = new_node;
    if( warm && ( lastEval != currentNode ) )  // the Solver are at the node
     give_states( *warm , f_RelaxationSolvers );
    const auto evalStart = std::chrono::steady_clock::now();
    long iters = 0;
    res = evaluateNode( new_node , solvers , &f_RelaxationSolvers ,
			&f_HeuristicSolvers , minimizing , bestBound ,
			bestSolution , pool_of( f_pool ) ,
			f_incumbentCell , f_deadline , toPrune ,
			nodeBranchSolver , 1 , relTol , absTol , globalMutex ,
			nullptr , true , nullptr ,
			f_stats ? &iters : nullptr , f_sources.data() );
    if( f_stats )
     f_serialStats.evaluated( new_node , currentNode ,
                              seconds_since( evalStart ) , iters );
    lastEval = new_node;
    if( inconclusive( res ) && out_of_time() ) {
     // interrupted by the time budget of the solve: it goes to the pool
     // as it was, and it is evaluated by the worker that claims it
     new_node->set_evaluated( false );
     new_node->set_warm( warm );
     currentNode->get_children().push_back( new_node );
     pool.push_back( new_node );
     moveSolverToFather( new_node , &solvers );
     child = nullptr;
     res = Solver::kOK;
     continue;
     }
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
     if( states )
      new_node->set_saved( take_states( f_RelaxationSolvers ) );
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
 {
  const auto moveStart = std::chrono::steady_clock::now();
  const auto ch = ExploringNode::moveBetweenNodes( currentNode , rootNode ,
                                                   &solvers );
  if( f_stats ) {
   f_serialStats.moved( ch , seconds_since( moveStart ) );
   f_rampTime = seconds_since( rampStart );
   }
  }
 rampUp = false;

 // workers - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // each worker repeatedly claims the OLDEST open subtree of the pool
 // (preserving the sequential search order), positions its own Solver set
 // on it by re-applying the Changes of its path, with undo Changes of its
 // own, explores it depth-first and un-winds back to the root
 std::atomic< int > result( res );
 // the first exception of a worker, given to the caller once all are done
 // and the tree is deleted
 std::exception_ptr error;
 std::mutex errorMutex;
 // the open nodes that the workers leave when a budget stops them: those
 // of the pool not explored yet, what is left of the subtrees they were
 // exploring and the nodes they were evaluating, all hanging off the tree
 std::vector< ExploringNode * > stopped;
 std::mutex poolMutex;
 if( ( res == Solver::kOK ) && ( ! pool.empty() ) ) {
  std::mutex incumbentMutex;
  std::atomic< std::size_t > poolSize( pool.size() );
  std::atomic< int > busy( 0 );
  // an idle worker waits on this for the pool to be fed or for the last
  // busy worker to finish, both of which happen under poolMutex
  std::condition_variable poolChanged;

  // whether a budget of the solve is spent
  const auto spent = [ & ]() {
   return( ( nodeBdg.load() <= 0 ) ||
           ( std::chrono::steady_clock::now() > deadline ) );
   };
  // the stop by a budget, which the other workers see too
  const auto stop = [ & ]() {
   int expected = Solver::kOK;
   result.compare_exchange_strong( expected , nodeBdg.load() <= 0 ?
                                   int( Solver::kStopIter ) :
                                   int( Solver::kStopTime ) );
   };

  auto workerBody = [ & ]( int w ) {
   auto & ws = v_workerSolvers[ w ];
   // what the worker does, for the log only [see intLogVerb]
   ExploreStats * const st = f_stats ? & ws.stats : nullptr;
   std::list< ChangeSolver * > wsolvers;
   for( auto & pr : ws.relaxation )
    wsolvers.push_back( pr.first );
   for( auto & pr : ws.heuristic )
    wsolvers.push_back( pr.first );
   int wNameCounter = ( w + 1 ) * 10000000;  // disjoint per-worker names
   std::vector< ExploringNode * > path;  // from a node up to the root
   std::vector< Change * > undos;        // of the Changes of the path
   std::vector< ExploringNode * > left;  // the open nodes a stop leaves

   // the Solver of the worker down the Change ch, its undo made by the
   // first of them
   const auto down = [ & ]( Change * ch ) {
    Change * undo = nullptr;
    bool first = true;
    for( auto s : wsolvers ) {
     if( first )
      undo = s->apply( ch , true );
     else
      s->apply( ch , false );
     first = false;
     }
    undos.push_back( undo );
    };
   // the Solver of the worker back up the Changes they went down
   const auto up = [ & ]() {
    const auto moveStart = std::chrono::steady_clock::now();
    const auto ch = undos.size();
    for( auto it = undos.rbegin() ; it != undos.rend() ; ++it ) {
     if( *it )
      for( auto s : wsolvers )
       s->apply( *it , false );
     delete *it;
     }
    undos.clear();
    if( st && ch )
     st->moved( ch , seconds_since( moveStart ) );
    };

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

    // claim the subtree: re-apply the path of Changes from the root, that
    // of the node itself too if it is evaluated already; one that is not
    // (left by a stop) is evaluated here, from the States of its father
    left.clear();
    path.clear();
    const bool evaluated = node->is_evaluated();
    for( auto n = evaluated ? node : node->get_parent() ; n ;
         n = n->get_parent() )
     path.push_back( n );
    // whether the Solver are at the node by its own undo Change, rather
    // than by those of the worker
    bool atNode = false;
    // if an inner Solver throws, the Solver are back at node [see
    // workerDFS()], and from there they go back to the root
    OnUnwind unclaim( [ & ]() {
     if( atNode )
      moveSolverToFather( node , &wsolvers );
     up();
     } );
    {
     const auto moveStart = std::chrono::steady_clock::now();
     for( auto it = path.rbegin() ; it != path.rend() ; ++it )
      if( ( *it )->get_f_change() )
       down( ( *it )->get_f_change() );
     if( st && ( ! undos.empty() ) )
      st->moved( undos.size() , seconds_since( moveStart ) );
     }

    bool branching = evaluated;
    if( ! evaluated ) {
     if( ( --nodeBdg <= 0 ) ||
         ( std::chrono::steady_clock::now() > deadline ) ) {
      left.push_back( node );        // left as it is
      stop();
      }
     else {
      if( node->get_warm() )
       give_states( *node->get_warm() , ws.relaxation );
      delete node->get_toFather();   // made again by the descent into it
      node->set_toFather( nullptr );
      bool toPrune = false;
      RelaxationSolver * nodeBranchSolver = nullptr;
      f_evaluated_nodes.fetch_add( 1 , std::memory_order_relaxed );
      atNode = true;
      const auto evalStart = std::chrono::steady_clock::now();
      long iters = 0;
      int RV = evaluateNode( node , wsolvers , &ws.relaxation ,
                             &ws.heuristic , minimizing , bestBound ,
                             bestSolution , pool_of( f_pool ) ,
                             f_incumbentCell , f_deadline ,
                             toPrune , nodeBranchSolver , 1 , relTol ,
                             absTol , incumbentMutex , &incumbentMutex ,
                             true , nullptr , st ? &iters : nullptr ,
                             f_sources.data() );
      if( st )
       st->evaluated( node , node->get_parent() ,
                      seconds_since( evalStart ) , iters );
      if( inconclusive( RV ) && out_of_time() ) {
       node->set_evaluated( false );  // interrupted: left as it was
       left.push_back( node );
       stop();
       }
      else {
       node->set_warm( nullptr );
       if( inconclusive( RV ) ) {     // set aside, as if fenced
        std::lock_guard< std::mutex > guard( incumbentMutex );
        record_unresolved( node->get_bound() , RV );
        }
       else
        if( RV != Solver::kOK ) {
         int expected = Solver::kOK;
         result.compare_exchange_strong( expected , RV );
         }
        else
         if( toPrune || cannot_improve( node->get_bound() ,
                                        f_incumbentCell->load() ,
                                        minimizing , relTol , absTol ) )
          record_fenced( node->get_bound() , minimizing );
         else {
          node->obtainBranchList( nodeBranchSolver );
          if( states )
           node->set_saved( take_states( ws.relaxation ) );
          branching = true;
          }
       }
      }
     }

    // explore the subtree depth-first, unless meanwhile fenced
    if( branching &&
        cannot_improve( node->get_bound() , f_incumbentCell->load() ,
                        minimizing , relTol , absTol ) ) {
     record_fenced( node->get_bound() , minimizing );
     branching = false;
     }
    if( branching ) {
     // the States saved when the node was evaluated, given to the
     // RelaxationSolver of the worker before each child of the node
     const auto warm = node->take_saved();
     bool first = true;
     for( auto & br : node->getBranches() ) {
      if( ! br )                 // child discarded during the ramp-up
       continue;
      // a budget spent by the other workers: the branches left go to the
      // frontier [see below]
      if( ( result.load() != Solver::kOK ) || spent() ) {
       stop();
       break;
       }
      if( warm )                 // the Solver of the worker are at node
       give_states( *warm , ws.relaxation );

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
       const auto evalStart = std::chrono::steady_clock::now();
       long iters = 0;
       int RV = computeRelaxations( &ws.relaxation , new_node , minimizing ,
				    bestBound , bestSolution ,
				    pool_of( f_pool ) ,
				    f_incumbentCell ,
				    f_deadline , toPrune , nodeBranchSolver ,
				    relTol , absTol , 1 , &incumbentMutex ,
				    nullptr , st ? &iters : nullptr ,
				    f_sources.data() );
       if( RV == Solver::kOK && ! toPrune )
	RV = computeHeuristic( &ws.heuristic , new_node , minimizing ,
			       bestBound ,
			       bestSolution , pool_of( f_pool ) ,
			       f_incumbentCell , f_deadline ,
			       toPrune , 1 , &incumbentMutex );
       if( st )
        st->evaluated( new_node , node , seconds_since( evalStart ) ,
                       iters );
       if( inconclusive( RV ) && out_of_time() ) {
        // interrupted by the time budget of the solve: it hangs off the
        // node as it was
        moveSolverToFather( new_node , &wsolvers );
        settled = true;
        new_node->set_evaluated( false );
        new_node->set_warm( warm );
        node->get_children().push_back( new_node );
        left.push_back( new_node );
        stop();
        break;
        }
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
       if( donate ) {
        new_node->obtainBranchList( nodeBranchSolver );
        if( states )
         new_node->set_saved( take_states( ws.relaxation ) );
        }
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
      ExploringNode * frag = nullptr;
      int RV = workerDFS( & new_node , wsolvers , ws.relaxation ,
                          ws.heuristic , minimizing , incumbentMutex ,
                          nodeBdg , deadline , wNameCounter , frag , st ,
                          node );
      if( frag ) {  // what a budget has left of the subtree of the child
       frag->set_parent( node );
       node->get_children().push_back( frag );
       set_levels( frag , node->get_level() + 1 );
       open_leaves( frag , left );
       }
      if( RV != Solver::kOK ) {
       int expected = Solver::kOK;
       result.compare_exchange_strong( expected , RV );
       break;
       }
      }

     // the branches not explored, if a stop has left any, hang off the
     // node, not evaluated, with its States
     for( auto & br : node->getBranches() )
      if( br ) {
       auto n = new ExploringNode( br , node , node->get_level() + 1 ,
                                   ++wNameCounter );
       br = nullptr;
       n->set_bound( node->get_bound() );
       n->set_warm( warm );
       node->get_children().push_back( n );
       left.push_back( n );
       }
     }

    // un-wind back to the root
    if( atNode )
     moveSolverToFather( node , &wsolvers );
    atNode = false;
    up();

    {
     std::lock_guard< std::mutex > guard( poolMutex );
     stopped.insert( stopped.end() , left.begin() , left.end() );
     --busy;
     }
    poolChanged.notify_all();
    }
   };

  // an exception of a worker stops all of them: the others claim no more
  // subtrees, and the spent node budget ends the one they are exploring
  auto workerLoop = [ & ]( int w ) {
   const auto born = std::chrono::steady_clock::now();
   struct Wall {
    ExploreStats & st;
    std::chrono::steady_clock::time_point born;
    bool on;
    ~Wall() {
     if( on )
      st.wall = seconds_since( born );
     }
    } wall{ v_workerSolvers[ w ].stats , born , f_stats };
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

  // when worker w cannot be created (std::system_error) the calling thread
  // is worker w, and the workers after it are left out: the pool is shared,
  // and those there are explore all of it
  std::vector< std::thread > workers;
  workers.reserve( K );
  for( int w = 0 ; w < K ; ++w )
   try {
    workers.emplace_back( workerLoop , w );
    }
   catch( const std::system_error & ) {
    workerLoop( w );
    break;
    }
  for( auto & t : workers )
   t.join();
  }

 if( error ) {
  delete_tree( rootNode );
  std::rethrow_exception( error );
  }

 const int r = result.load();
 if( ( r != Solver::kOK ) && ( r != Solver::kStopIter ) &&
     ( r != Solver::kStopTime ) ) {
  // the root region covers every unfinished subtree
  f_open_bound = rootNode->get_bound();
  delete_tree( rootNode );
  return( r );
  }

 // the frontier: the nodes of the pool that no worker has claimed and
 // those that the workers have left, each region not explored yet once;
 // the exploration is complete if none of them can improve the incumbent
 std::vector< ExploringNode * > frontier( pool.begin() , pool.end() );
 frontier.insert( frontier.end() , stopped.begin() , stopped.end() );
 bool complete = true;
 f_open_bound = minimizing ? Inf< double >() : - Inf< double >();
 for( auto n : frontier ) {
  if( ! cannot_improve( n->get_bound() , f_incumbentCell->load() ,
                        minimizing , relTol , absTol ) )
   complete = false;
  f_open_bound = minimizing ? std::min( f_open_bound , n->get_bound() )
                            : std::max( f_open_bound , n->get_bound() );
  }

 if( ! complete ) {  // kept for the next compute() [see compute()]
  f_treeRoot = rootNode;
  f_resumeOpen = std::move( frontier );
  f_resumeOnly = true;
  add_unresolved_bounds( minimizing );
  if( r != Solver::kOK )
   return( r );
  return( nodeBdg <= 0 ? Solver::kStopIter : Solver::kStopTime );
  }

 delete_tree( rootNode );
 // all explored but the nodes set aside unresolved, which alone bound what
 // is left [see add_unresolved_bounds()]
 if( add_unresolved_bounds( minimizing ) )
  return( out_of_time() ? int( Solver::kStopTime ) : f_unresolved_status );
 return( Solver::kOK );

 }  // end( BranchAndXSolver::ParallelDFSSolve )

/*--------------------------------------------------------------------------*/

int BranchAndXSolver::SchemeSolve( std::mutex & globalMutex , int K )
{
 // as in the other explorations [see initializeVariables()]
 if( f_RelaxationSolvers.empty() )
  throw( std::logic_error( "BranchAndXSolver::SchemeSolve: no "
         "RelaxationSolver, the BlockSolverConfig must describe one" ) );
 K = std::max( 1 , K );
 // the copies of the Block and their Solver last as long as this solve
 struct DropWorkers {
  BranchAndXSolver * bxs;
  ~DropWorkers() { bxs->dropWorkerSolvers(); }
  } dropWorkers{ this };
 createWorkerSolvers( Index( K ) );
 const bool minimizing = ! f_maximizing;
 BXContext c( relTol , absTol , minimizing , boundingProtocol == Eager ,
              globalMutex , f_deadline , * f_incumbentCell ,
              f_evaluated_nodes );
 c.sources = f_sources.data();
 c.pool = pool_of( f_pool );
 for( auto & ws : v_workerSolvers ) {
  c.relaxation.push_back( & ws.relaxation );
  c.heuristic.push_back( & ws.heuristic );
  c.stats.push_back( f_stats ? & ws.stats : nullptr );
  }

 // the strategy as a selection of the scheme: the dive of BestFSDive goes
 // as far as dblPlungeQuot says, by default down to a leaf whatever the
 // bound of the child
 PB::ParallelBBOptions o;
 const auto select = [ this ]( auto & b , int m ) {
  switch( m ) {
   case( DFS ):    b.selection = PB::Selection::depth_first; break;
   case( BFS ):    b.selection = PB::Selection::breadth_first; break;
   case( BestFS ): b.selection = PB::Selection::best_first; break;
   case( BestEstimate ): b.selection = PB::Selection::best_estimate; break;
   default:
    b.selection = PB::Selection::plunging;
    b.plunge_gap = plungeQuot;
   }
  };
 select( o , solveType );
 // the racers, at most one per worker [see vintBnXRace]
 for( std::size_t k = 0 ; ( k < bnxRace.size() ) && ( k < Index( K ) ) ;
      ++k ) {
  o.race.emplace_back();
  select( o.race.back() , bnxRace[ k ] );
  }
 if( bnxRaceNodes > 0 )
  o.race_nodes = std::size_t( bnxRaceNodes );
 o.rel_gap = relTol;
 o.abs_gap = absTol == Inf< double >() ? 0 : absTol;
 if( nodeBudget < INT_MAX )
  o.node_limit = std::size_t( std::max( 1 , nodeBudget ) );
 if( timeBudget < Inf< double >() )
  o.time_limit = timeBudget;
 o.threads = unsigned( K );
 if( bnxSpawnDepth > 0 )
  o.spawn_depth = unsigned( bnxSpawnDepth );
 if( bnxBudget > 0 )
  o.budget = std::uint64_t( bnxBudget );
 o.split_shared = bnxSplitShared;
 o.ties_by_depth = bnxTiesByDepth;
 o.locality.select = bnxLocality;
 o.locality.gap = bnxLocalityGap;
 o.locality.scan = std::size_t( bnxLocalityScan );
 o.locality.locked_scan = std::size_t( bnxLocalityLockedScan );
 if( start_incumbent() != no_incumbent() )
  o.incumbent = c.sign() * start_incumbent();

 // the tree is kept with intBnXIncremental and no cutoff
 const std::vector< sp_Mod > told = std::move( v_changes );
 v_changes.clear();
 c.keep = bnxIncremental && ( ! o.incumbent );
 f_keptRepair = KeptTreeRepair{};
 if( ! c.keep )
  f_schemeTree.reset();
 // the OneVarConstraint of the Block of each worker, whose bounds the
 // nodes keep [see BXBoxes]
 std::vector< std::unique_ptr< BXBoxes > > boxes;
 if( c.keep )
  for( Index w = 0 ; w < Index( K ) ; ++w ) {
   const auto b = w ? v_workerSolvers[ w ].block : f_Block;
   boxes.push_back( std::make_unique< BXBoxes >(
                     b , excluded_in( get_excluded_blocks() , b ) ) );
   c.boxes.push_back( boxes.back().get() );
   }
 const auto search = [ & ]( void ) {
  if( ! c.keep ) {
   const BXTree t{ & c };
   return( PB::parallel_branch_and_bound( t , PB::bb_scheme( bnxScheme ) ,
                                          o ) );
   }
  BXSearch p{ bnxScheme , K , int( solveType ) , c.eager , minimizing ,
              bnxRace , bnxRaceNodes , relTol , absTol , nodeBudget ,
              timeBudget , bnxSpawnDepth , bnxBudget ,
              bnxSplitShared , bnxTiesByDepth , bnxLocality ,
              bnxLocalityGap , bnxLocalityScan ,
              bnxLocalityLockedScan };
  const BXBoxes & b0 = * boxes.front();
  auto kept = std::static_pointer_cast< BXKept >( f_schemeTree );
  // the time of the repair alone [see KeptTreeRepair]: that of the
  // re-solve before the search, and that of inc.solve() out of the search
  double repairTime = 0;
  const bool resolve = kept && ( kept->search == p );
  if( resolve ) {
   // a re-solve, at the next epoch; when the Variable or the Constraint
   // change, the numbering of the ColVariable does, and no bounds read
   // before hold [see BXBoxes]
   const auto repairStart = std::chrono::steady_clock::now();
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
   kept->restricted = kept->enlarged = kept->objective = 0;
   kept->invalidated = kept->unlocalized = kept->unclassified = 0;
   if( ! told.empty() )             // the nodes are evaluated again
    kept->inc.on( PB::BBNodesUpdated< BXNode >{
     [ minimizing ]( BXNode & n ) {
      if( n.p )
       stale( *n.p , minimizing );
      } } );
   BXBatch b{ *kept , b0 , {} , kept->epoch , minimizing ,
              std::vector< bool >( b0.size() , false ) ,
              f_RelaxationSolvers , f_Block };
   b0.read( b.now );
   for( const auto & ch : told )
    tell( b , *ch );
   for( std::uint32_t j = 0 ; j < b0.size() ; ++j )
    if( b.all || b.grown[ j ] )
     kept->grown[ j ] = kept->epoch;
   revalue( *kept , told , f_Block , c.sign() , f_RelaxationSolvers ,
            pool_of( f_pool ) );
   repairTime = seconds_since( repairStart );
   }
  else {                            // from the root
   kept = std::make_shared< BXKept >( o , PB::bb_scheme( bnxScheme ) ,
                                      std::move( p ) );
   kept->tracked = b0.size();
   kept->bounding = b0.cons.size();
   kept->grown.assign( b0.size() , 0 );
   f_schemeTree = kept;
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
     bxs->f_schemeTree.reset();
    }
   } guard{ this , *kept };
  kept->t.c = & c;
  const auto solveStart = std::chrono::steady_clock::now();
  auto sol = kept->inc.solve();
  const double solveTime = seconds_since( solveStart );
  guard.done = true;
  if( resolve ) {
   const auto & rs = kept->inc.repair_stats();
   auto & r = f_keptRepair;
   r.events = rs.events;
   r.merged = rs.merged;
   r.leaves = rs.leaves;
   r.seeds = rs.seeds;
   r.closed = rs.closed;
   r.corrected = rs.corrected;
   r.lost = rs.lost;
   r.reopened = rs.reopened;
   r.dropped = rs.dropped;
   r.kept = rs.kept;
   r.from_leaf = rs.from_leaf;
   r.restarted = rs.restarted;
   r.excluded = kept->excluded.load();
   r.restricted = kept->restricted;
   r.enlarged = kept->enlarged;
   r.objective = kept->objective;
   r.invalidated = kept->invalidated;
   r.unlocalized = kept->unlocalized;
   r.unclassified = kept->unclassified;
   r.reevaluated = std::size_t( c.reevaluated.load() );
   r.root = kept->root;
   r.time = repairTime + std::max( 0.0 , solveTime - sol.stats.seconds );
   }
  if( ( ! resolve ) || kept->inc.repair_stats().restarted ) {
   kept->root = std::uint64_t( c.evaluated.load() );
   kept->inc.policy().evaluated = std::max< std::uint64_t >( kept->root ,
                                                             1 );
   }
  // the incumbent of the next re-solve, and whether its value can be
  // computed again out of the Objective [see revalue()]
  kept->value = sol.node ? c.sign() * sol.value
                         : std::numeric_limits< double >::quiet_NaN();
  kept->evaluable = false;
  if( sol.node && ( *sol.node )->solution ) {
   ( *sol.node )->solution->write( f_Block );
   const double v = objective_value( f_RelaxationSolvers , f_Block ,
                                     f_Block );
   kept->evaluable = std::abs( v - kept->value ) <=
                     1e-9 * std::max( 1.0 , std::abs( kept->value ) );
   }
  return( sol );
  };
 const auto s = search();

 // the solution is that of the incumbent node, also when an evaluation has
 // failed and the search has stopped there, with no bound [see compute()]
 if( s.node && ( *s.node )->solution ) {
  // the value of the search, which the incumbent kept by a re-solve may
  // have been given again [see revalue()]
  bestBound = c.keep ? c.sign() * s.value : ( *s.node )->found;
  f_incumbentCell->store( bestBound );
  delete bestSolution;
  bestSolution = ( *s.node )->solution.release();
  }
 if( ( c.error.load() != kOK ) || ( s.status == PB::BBStatus::aborted ) ) {
  f_schemeTree.reset();
  return( c.error.load() != kOK ? c.error.load() : int( kError ) );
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
   // more time could resolve what is left if a node has been set aside by
   // a time limit [see compute_by()], even if the search has ended before
   // the deadline [see Solver::kStopTime and Solver::kLowPrecision]
   if( add_unresolved_bounds( minimizing ) )
    return( out_of_time() || c.outOfTime.load() ? kStopTime
                                                : kLowPrecision );
   return( kOK );
  }
 }  // end( BranchAndXSolver::SchemeSolve )

/*--------------------------------------------------------------------------*/

void BranchAndXSolver::checkScheme( const std::string & name )
{
 try {
  ( void ) PB::bb_scheme( name );
  }
 catch( const std::invalid_argument & ) {
  throw( std::invalid_argument( "BranchAndXSolver::set_par: there is no "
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

void BranchAndXSolver::discardRetainedTree( bool keepScheme )
{
 if( ! keepScheme )
  f_schemeTree.reset();
 f_resumeOpen.clear();
 f_resumeOnly = false;
 if( ! f_treeRoot )
  return;

 delete_tree( f_treeRoot );
 f_treeRoot = nullptr;
 subOptimalNodes.clear();
 infeasibleNodes.clear();

 }  // end( BranchAndXSolver::discardRetainedTree )

/*--------------------------------------------------------------------------*/
// the frontier in a netCDF file [see strCheckpointFile]: the attributes
// "type", "minimizing", "incumbent", "closed_bound", "unresolved_status"
// and "NumNodes" of the file, the bounds of the nodes set aside unresolved
// in the variable "Unresolved" (on the dimension "NumUnresolved", if any),
// the Solution of the incumbent in the group "Solution" (if any), the k-th
// solution of the pool in the group "Pool_k", with the attribute "value",
// and the k-th open node in the group "Node_k", with the attributes "bound"
// and "depth" and the j-th Change of its path from the root in the group
// "Change_j"

static const char * const checkpoint_type = "BranchAndXSolverFrontier";

void BranchAndXSolver::writeCheckpoint( void )
{
 static const std::string _prfx = "BranchAndXSolver::writeCheckpoint: ";
 const bool minimizing = ! f_maximizing;
 NcLock lock;
 netCDF::NcFile f( checkpointFile , netCDF::NcFile::replace );
 f.putAtt( "type" , std::string( checkpoint_type ) );
 f.putAtt( "minimizing" , netCDF::NcInt() , minimizing ? 1 : 0 );
 f.putAtt( "incumbent" , netCDF::NcDouble() , bestBound );
 f.putAtt( "closed_bound" , netCDF::NcDouble() ,
           f_fenced_bound.load( std::memory_order_relaxed ) );
 f.putAtt( "unresolved_status" , netCDF::NcInt() , f_unresolved_status );
 f.putAtt( "NumNodes" , netCDF::NcInt() , int( f_resumeOpen.size() ) );
 if( ! v_unresolved.empty() ) {
  auto d = f.addDim( "NumUnresolved" , v_unresolved.size() );
  f.addVar( "Unresolved" , netCDF::NcDouble() , d ).putVar(
                                                     v_unresolved.data() );
  }
 if( has_var_solution() ) {
  auto g = f.addGroup( "Solution" );
  bestSolution->serialize( g );
  }
 if( auto pool = pool_of( f_pool ) )
  for( std::size_t k = 0 ; k < pool->size() ; ++k ) {
   const auto & e = pool->entries()[ k ];
   auto g = f.addGroup( "Pool_" + std::to_string( k ) );
   g.putAtt( "value" , netCDF::NcDouble() , e.value );
   e.sol->serialize( g );
   }

 std::vector< const Change * > path;
 for( std::size_t k = 0 ; k < f_resumeOpen.size() ; ++k ) {
  auto node = f_resumeOpen[ k ];
  path.clear();
  for( auto n = node ; n ; n = n->get_parent() )
   if( n->get_f_change() )
    path.push_back( n->get_f_change() );
  auto g = f.addGroup( "Node_" + std::to_string( k ) );
  g.putAtt( "bound" , netCDF::NcDouble() , node->get_bound() );
  g.putAtt( "depth" , netCDF::NcInt() , int( path.size() ) );
  for( std::size_t j = 0 ; j < path.size() ; ++j ) {
   const auto ch = path[ path.size() - 1 - j ];
   auto cg = g.addGroup( "Change_" + std::to_string( j ) );
   // what is written has to be read back: the serialize() of the base
   // Change writes the type alone, out of which a Change with data of its
   // own cannot be made again
   try {
    ch->serialize( cg );
    std::unique_ptr< Change > back( Change::new_Change( ch->classname() ) );
    back->deserialize( cg );
    }
   catch( const std::exception & e ) {
    throw( std::logic_error( _prfx + "a Change " + ch->classname() +
                             " of the frontier cannot be serialized (" +
                             e.what() + ")" ) );
    }
   }
  }
 }  // end( BranchAndXSolver::writeCheckpoint )

/*--------------------------------------------------------------------------*/

void BranchAndXSolver::readRestart( void )
{
 static const std::string _prfx = "BranchAndXSolver::readRestart: ";
 const bool minimizing = ! f_maximizing;

 // the tree being built, deleted if the file cannot be read
 std::unique_ptr< ExploringNode , void ( * )( ExploringNode * ) > root(
                  new ExploringNode( nullptr , nullptr , 0 ) , delete_tree );
 std::vector< ExploringNode * > open;
 std::unique_ptr< Solution > sol;
 std::vector< std::pair< double , std::unique_ptr< Solution > > > pooled;
 std::vector< double > unresolved;
 double incumbent , closed;
 int status;
 try {
  NcLock lock;
  netCDF::NcFile f( restartFile , netCDF::NcFile::read );
  std::string type;
  if( auto a = f.getAtt( "type" ) ; ! a.isNull() )
   a.getValues( type );
  if( type != checkpoint_type )
   throw( std::invalid_argument( "not a frontier of BranchAndXSolver" ) );
  int min , n;
  f.getAtt( "minimizing" ).getValues( & min );
  if( ( min != 0 ) != minimizing )
   throw( std::invalid_argument( "the sense of the Objective is not the "
                                 "one it was written with" ) );
  f.getAtt( "incumbent" ).getValues( & incumbent );
  f.getAtt( "closed_bound" ).getValues( & closed );
  f.getAtt( "unresolved_status" ).getValues( & status );
  f.getAtt( "NumNodes" ).getValues( & n );
  if( n <= 0 )
   throw( std::invalid_argument( "no open node" ) );
  if( auto d = f.getDim( "NumUnresolved" ) ; ! d.isNull() ) {
   unresolved.resize( d.getSize() );
   f.getVar( "Unresolved" ).getVar( unresolved.data() );
   }
  if( auto g = f.getGroup( "Solution" ) ; ! g.isNull() ) {
   sol.reset( Solution::new_Solution( g ) );
   if( ! sol )
    throw( std::invalid_argument( "the Solution cannot be read" ) );
   }
  // the pool, if any, which an older file has not [see intMaxSol]
  for( int k = 0 ; ; ++k ) {
   auto g = f.getGroup( "Pool_" + std::to_string( k ) );
   if( g.isNull() )
    break;
   double v;
   g.getAtt( "value" ).getValues( & v );
   std::unique_ptr< Solution > s( Solution::new_Solution( g ) );
   if( ! s )
    throw( std::invalid_argument( "the Solution of Pool_" +
                                  std::to_string( k ) + " cannot be read" ) );
   pooled.emplace_back( v , std::move( s ) );
   }

  root->set_evaluated( true );
  int name = 0;
  for( int k = 0 ; k < n ; ++k ) {
   auto g = f.getGroup( "Node_" + std::to_string( k ) );
   if( g.isNull() )
    throw( std::invalid_argument( "no Node_" + std::to_string( k ) ) );
   double bound;
   int depth;
   g.getAtt( "bound" ).getValues( & bound );
   g.getAtt( "depth" ).getValues( & depth );
   // a path of its own from the root, its nodes evaluated but the last
   auto at = root.get();
   for( int j = 0 ; j < depth ; ++j ) {
    auto cg = g.getGroup( "Change_" + std::to_string( j ) );
    std::string ctype;
    if( ! cg.isNull() )
     if( auto a = cg.getAtt( "type" ) ; ! a.isNull() )
      a.getValues( ctype );
    std::unique_ptr< Change > ch;
    try {
     ch.reset( Change::new_Change( ctype ) );
     ch->deserialize( cg );
     }
    catch( const std::exception & e ) {
     throw( std::logic_error( _prfx + "the Change " + ctype + " of Node_" +
                              std::to_string( k ) + " cannot be read (" +
                              e.what() + ")" ) );
     }
    auto node = new ExploringNode( ch.release() , at , j + 1 , ++name );
    at->get_children().push_back( node );
    node->set_bound( bound );
    node->set_evaluated( true );
    at = node;
    }
   at->set_bound( bound );
   at->set_evaluated( false );
   open.push_back( at );
   }
  }
 catch( const std::logic_error & e ) {
  if( dynamic_cast< const std::invalid_argument * >( & e ) )
   throw( std::invalid_argument( _prfx + "cannot read " + restartFile +
                                 " (" + e.what() + ")" ) );
  throw;
  }
 catch( const std::exception & e ) {
  throw( std::invalid_argument( _prfx + "cannot read " + restartFile +
                                " (" + e.what() + ")" ) );
  }

 // all read: what the BranchAndXSolver had goes
 discardRetainedTree();
 f_treeRoot = root.release();
 f_resumeOpen = std::move( open );
 f_resumeOnly = true;
 bestBound = incumbent;
 delete bestSolution;
 bestSolution = sol.release();
 if( auto pool = pool_of( f_pool ) ) {
  pool->clear();
  for( auto & [ v , s ] : pooled )
   pool->insert( v , std::move( s ) );
  }
 f_incumbentCell->store( std::isfinite( incumbent ) ? incumbent
                                                     : start_incumbent() );
 f_fenced_bound.store( closed , std::memory_order_relaxed );
 v_unresolved = std::move( unresolved );
 f_unresolved_status = status;

 }  // end( BranchAndXSolver::readRestart )

/*--------------------------------------------------------------------------*/

void BranchAndXSolver::dropResume( void )
{
 if( f_resumeOpen.empty() )
  return;
 f_resumeOpen.clear();
 if( f_resumeOnly )
  discardRetainedTree();
 else
  forget_states( f_treeRoot );

 }  // end( BranchAndXSolver::dropResume )

/*--------------------------------------------------------------------------*/

void BranchAndXSolver::process_outstanding_Modification( void )
{
 Lst_sp_Mod v_mod_tmp;              // temporary list of modifications

 {
  FlagLock lck( f_mod_lock );  // also if push_back() throws

  for( auto mod : v_mod )
   v_mod_tmp.push_back( mod );       // copy v_mod in v_mod_tmp

  v_mod.clear();
  }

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
   note_outside( mod );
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

void BranchAndXSolver::note_outside( const sp_Mod & mod )
{
 // nothing to note while the whole Block is to be read again
 if( ! f_outRead )
  return;
 const auto m = mod.get();
 // a removal may leave a pointer of a noted Modification dangling: the
 // Block is read again, which also forgets the removed Variable
 if( auto ad = dynamic_cast< const BlockModAD * >( m ) ) {
  if( ! ad->is_added() ) {
   f_outRead = false;
   v_outMods.clear();
   }
  else
   if( ! ad->is_variable() )   // added Constraint, an added Variable
    v_outMods.push_back( mod );  // being in no Constraint yet
  return;
  }
 if( auto fv = dynamic_cast< const FunctionModVars * >( m ) ) {
  if( fv->added() )
   v_outMods.push_back( mod );
  else {                        // removed or substituted Variable
   f_outRead = false;
   v_outMods.clear();
   }
  return;
  }
 if( auto rm = dynamic_cast< const FRowConstraintMod * >( m ) ) {
  if( rm->type() == FRowConstraintMod::eFunctionChanged )
   v_outMods.push_back( mod );
  return;
  }
 if( auto om = dynamic_cast< const FRealObjectiveMod * >( m ) )
  if( om->type() == FRealObjectiveMod::eFunctionChanged )
   v_outMods.push_back( mod );

 }  // end( BranchAndXSolver::note_outside )

/*--------------------------------------------------------------------------*/

bool BranchAndXSolver::outside_changed( bool changedvars )
{
 // a change of everything (a new Block, another set of excluded Block, a
 // physical change or one that the tree does not survive) reads the Block
 // again
 if( changes == Modification::eModAll ) {
  f_outRead = false;
  v_outMods.clear();
  }

 // the Block is read under a read lock, unless the identity of the
 // Solver owns it already (say, one lent by a LagBFunction); the read lock
 // fails only if another entity of this thread has the Block locked, and
 // reading it in the same thread is safe all the same
 std::optional< BlockLock > lck;

 const auto take = [ & ]( const ThinVarDepInterface & t ) {
  for( Index i = 0 ; i < t.get_num_active_var() ; ++i )
   if( auto v = dynamic_cast< const ColVariable * >( t.get_active_var( i ) ) )
    if( ! f_outTree.count( v->get_Block() ) )
     v_outVars.emplace_back( v , v->get_value() );
  };

 bool changed = false;
 if( f_outRead ) {
  // the Variable that the noted Modification bring, in O( what they add ),
  // the ColVariable of a kind of added Constraint that is not known
  // making the Block be read again
  if( ! v_outMods.empty() ) {
   lck.emplace( f_Block , id() , true );
   const auto in = [ & ]( const Block * b ) {
    return( f_outTree.count( b ) > 0 );
    };
   for( const auto & mod : v_outMods ) {
    const auto m = mod.get();
    if( auto ad = dynamic_cast< const BlockModAdd< FRowConstraint > * >(
                                                                       m ) ) {
     for( auto c : ad->added() )
      if( in( c->get_Block() ) )
       take( *c );
     continue;
     }
    if( dynamic_cast< const BlockModAD * >( m ) ) {
     f_outRead = false;
     break;
     }
    if( auto fv = dynamic_cast< const FunctionModVars * >( m ) ) {
     const auto o = fv->function()->get_Observer();
     Block * b = nullptr;
     if( auto c = dynamic_cast< const Constraint * >( o ) )
      b = c->get_Block();
     else
      if( auto ob = dynamic_cast< const Objective * >( o ) )
       if( ! is_objective_excluded( ob->get_Block() ) )
        b = ob->get_Block();
     if( ! b ) {               // a Function inside something else
      f_outRead = false;
      break;
      }
     if( in( b ) )
      for( auto v : fv->vars() )
       if( auto cv = dynamic_cast< const ColVariable * >( v ) )
        if( ! in( cv->get_Block() ) )
         v_outVars.emplace_back( cv , cv->get_value() );
     continue;
     }
    if( auto rm = dynamic_cast< const FRowConstraintMod * >( m ) ) {
     if( in( rm->constraint()->get_Block() ) )
      take( *rm->constraint() );
     continue;
     }
    if( auto om = dynamic_cast< const FRealObjectiveMod * >( m ) ) {
     const auto b = om->of()->get_Block();
     if( in( b ) && ! is_objective_excluded( b ) )
      take( *om->of() );
     }
    }
   v_outMods.clear();
   }

  if( f_outRead ) {
   // the same Variable, maybe not the same values
   for( auto & [ v , x ] : v_outVars )
    if( const double y = v->get_value() ; y != x ) {
     changed = true;
     x = y;
     }
   return( changedvars && changed );
   }
  }

 // the Variable may be others: they are read again, and those that were
 // there at the last compute() are compared
 std::unordered_map< const ColVariable * , double > old;
 if( changedvars )
  for( const auto & [ v , x ] : v_outVars )
   old.emplace( v , x );
 v_outVars.clear();
 v_outMods.clear();
 if( ! lck )
  lck.emplace( f_Block , id() , true );

 // the Block of the problem: f_Block and its sub-Block that are not
 // excluded, found by descending the sub-Block rather than by climbing
 // the fathers, as a sub-Block that a Solver holds for a time under a
 // Block of its own (say, a component of LagrangianDualSolver) has that
 // Block as father [see excluded_in()]
 f_outTree.clear();
 std::vector< Block * > blocks;
 std::function< void( Block * ) > descend = [ & ]( Block * b ) {
  if( get_excluded_blocks().count( b ) )
   return;
  f_outTree.insert( b );
  blocks.push_back( b );
  for( auto n : b->get_nested_Blocks() )
   if( n )
    descend( n );
  };
 descend( f_Block );
 for( auto b : blocks ) {
  b->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
   g.for_each( std::function< void( Constraint & ) >(
                                  [ & ]( Constraint & c ) { take( c ); } ) );
   } );
  if( auto o = b->get_objective() ; o && ( ! is_objective_excluded( b ) ) )
   take( *o );
  }
 f_outRead = true;

 for( const auto & [ v , x ] : v_outVars )
  if( const auto it = old.find( v ) ; ( it != old.end() ) &&
                                      ( it->second != x ) )
   changed = true;
 return( changed );

 }  // end( BranchAndXSolver::outside_changed )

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
