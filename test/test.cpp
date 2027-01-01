/*--------------------------------------------------------------------------*/
/*---------------------------- File test.cpp -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of BranchAndXSolver on Blocks of the core alone.
 *
 * The Block is an AbstractBlock with N ColVariable x, a BoxConstraint on
 * each of them and a separable quadratic DQuadFunction as Objective,
 *
 *     min ( or max ) sum_i q_i x_i^2 + b_i x_i   s.t.   l_i <= x_i <= u_i ,
 *                                                        x_i integer ,
 *
 * with q_i > 0 for a minimization and q_i < 0 for a maximization, so that
 * the integer optimum is known in closed form: in each coordinate the
 * nearest integer to the unconstrained optimum - b_i / ( 2 q_i ) inside
 * [ ceil( l_i ) , floor( u_i ) ]. The closed form is checked against the
 * enumeration of all the integer points of the box.
 *
 * The core has no RelaxationSolver, so the test defines the two inner Solver
 * that BranchAndXSolver drives, both BoxSolver underneath:
 *
 * - BoxRelaxation, a BoxSolver and a RelaxationSolver: the ColVariable are
 *   continuous in the Block and their integrality is the knowledge of this
 *   Solver, which solves the continuous relaxation with BoxSolver, reports
 *   it as a true solution when it is integer, and branches on its most
 *   fractional coordinate by tightening the BoxConstraint (a BoundChange);
 *   its State [see BoxState] is the box, so that the test sees whether it
 *   is given back at the node it was taken at;
 *
 * - BoxRounding, a BoxSolver and a (heuristic) ChangeSolver, which rounds
 *   the solution of the relaxation to the nearest integer inside the box;
 *
 * - BoxEstimate, the BoxRelaxation that also estimates the best value under
 *   each child of a branching [see BranchEstimator], as the value of the
 *   rounding in the box of the child, and BoxWrongEstimate, which swaps the
 *   estimates of the two children and at times gives none;
 *
 * - BoxUnresolved, which models an advanced partial inner result at every
 *   third compute() and certifies its bound and branching information as kOK;
 *
 * - BoxThrow, the BoxRelaxation whose compute() throws at a given call;
 *
 * - BoxRoundingLocked, the BoxRounding whose Block is left lock()-ed by
 *   another entity of the same thread at a given call;
 *
 * - BoxExclusions, the BoxRelaxation that records the sets of excluded
 *   Block it is given [see Solver::set_excluded_blocks()], and whether it
 *   has them when it is attached to its Block;
 *
 * - BoxIgnoring, the BoxRelaxation that ignores the OneVarConstraint of the
 *   excluded sub-Block, as a relaxation that excludes them does.
 *
 * The inner Solver are given to BranchAndXSolver by the BlockSolverConfig
 * in InnerBSCfg.txt (the relaxation alone), InnerBSCfg-rounding.txt (the
 * relaxation and the heuristic), InnerBSCfg-estimate.txt and
 * InnerBSCfg-wrong-estimate.txt (the relaxations with the estimates),
 * InnerBSCfg-unresolved.txt (the inconclusive relaxation),
 * InnerBSCfg-throw.txt (the relaxation that throws),
 * InnerBSCfg-rounding-locked.txt (the heuristic whose Block is locked),
 * InnerBSCfg-exclusions.txt (the relaxation that records its exclusions),
 * InnerBSCfg-ignoring.txt (the relaxation that ignores the excluded Block) and
 * InnerBSCfg-columns.txt and InnerBSCfg-columns-mixed.txt (the relaxations
 * that read only some kinds), read from the working
 * directory, as are the ComputeConfig of the BranchAndXSolver whose re-solves
 * out of a kept tree are compared with solves from scratch (BXCfg*.txt) and
 * the BlockConfig whose Solution keeps no ColVariable (BlockCfg-rows.txt).
 *
 * The test needs nothing but the core, so that the CI of BranchAndXSolver
 * builds this module alone. The relaxation acts on the Block rather than on
 * its own state, hence the parallel depth-first exploration, whose workers
 * move their own Solver independently, needs one copy of the Block for each
 * of them: the instances of make_copyable() have a BoxBlock, which gives
 * one, while those of make() have a plain AbstractBlock, which does not.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#include "AbstractBlock.h"
#include "BoxSolver.h"
#include "BranchAndXSolver.h"
#include "BranchingRule.h"
#include "ChangeSolver.h"
#include "DQuadFunction.h"
#include "FRealObjective.h"
#include "FRowConstraint.h"
#include "LinearFunction.h"
#include "OneVarConstraint.h"
#include "PolyhedralFunction.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS BoundChange ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the Change tightening the bounds of the i-th BoxConstraint of the
/// static group "box" of the Block it is applied to to the given ones, or,
/// if exact, setting them; its undo is exact, while those of the branchings
/// tighten, so that they still split the box of a node after a Modification
/// of the bounds of the Block. Being made of the index, it applies to any
/// copy of the Block, and it is serialized [see Change::serialize()]

class BoundChange : public Change {

 public:

 explicit BoundChange( std::size_t i = 0 , double l = 0 , double u = 0 ,
                       bool exact = false )
  : Change() , f_i( i ) , f_l( l ) , f_u( u ) , f_exact( exact ) {}

 Change * apply( Block * block , bool doUndo = false ,
                 ModParam issueMod = eNoBlck ,
                 ModParam issueAMod = eNoBlck ) override {
  auto & c = ( *block->get_static_constraint_v< BoxConstraint >( "box" )
               )[ f_i ];
  auto undo = doUndo ? new BoundChange( f_i , c.get_lhs() , c.get_rhs() ,
                                        true ) : nullptr;
  c.set_lhs( f_exact ? f_l : std::max( f_l , c.get_lhs() ) , issueMod );
  c.set_rhs( f_exact ? f_u : std::min( f_u , c.get_rhs() ) , issueMod );
  return( undo );
  }

 void serialize( netCDF::NcGroup & group ) const override {
  Change::serialize( group );
  group.putAtt( "index" , netCDF::NcInt() , int( f_i ) );
  group.putAtt( "lower" , netCDF::NcDouble() , f_l );
  group.putAtt( "upper" , netCDF::NcDouble() , f_u );
  group.putAtt( "exact" , netCDF::NcInt() , f_exact ? 1 : 0 );
  }

 /// the index of the BoxConstraint
 [[nodiscard]] std::size_t index( void ) const { return( f_i ); }

 void deserialize( const netCDF::NcGroup & group ) override {
  int i , e;
  group.getAtt( "index" ).getValues( & i );
  group.getAtt( "lower" ).getValues( & f_l );
  group.getAtt( "upper" ).getValues( & f_u );
  group.getAtt( "exact" ).getValues( & e );
  f_i = std::size_t( i );
  f_exact = ( e != 0 );
  }

 private:

 std::size_t f_i;      ///< the index of the BoxConstraint
 double f_l;           ///< its new lower bound
 double f_u;           ///< its new upper bound
 bool f_exact;         ///< whether the bounds are set, not tightened

 SMSpp_insert_in_factory_h;

 };  // end( class( BoundChange ) )

SMSpp_insert_in_factory_cpp_0( BoundChange );

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS BoxBase ------------------------------*/
/*--------------------------------------------------------------------------*/
/// a BoxSolver that re-solves at each compute() and keeps its solution
/** The Block must have the static groups "x" of ColVariable and "box" of
 * BoxConstraint, one per ColVariable. Each compute() solves the problem
 * from scratch, since the BoundChange are applied to the Block without any
 * Modification, and keeps the values of the ColVariable it has found. */

class BoxBase : public BoxSolver {

 public:

 BoxBase( void ) : BoxSolver() { set_sol( 1 ); }

 void set_Block( Block * block ) override {
  BoxSolver::set_Block( block );
  f_x = nullptr;
  f_box = nullptr;
  if( ! block )
   return;
  f_x = block->get_static_variable_v< ColVariable >( "x" );
  f_box = block->get_static_constraint_v< BoxConstraint >( "box" );
  if( ( ! f_x ) || ( ! f_box ) || ( f_x->size() != f_box->size() ) ||
      f_x->empty() )
   throw( std::invalid_argument( "BoxBase::set_Block: unsupported Block" ) );
  }

 int compute( bool changedvars = true ) override {
  // a ConstraintMod on a BoxConstraint makes the BoxSolver forget its
  // solution, i.e., solve again
  sp_Mod mod = std::make_shared< ConstraintMod >( & f_box->front() );
  BoxSolver::add_Modification( mod );
  const int status = BoxSolver::compute( changedvars );
  ++n_compute;
  f_val.clear();
  if( BoxSolver::has_var_solution() )
   for( const auto & v : *f_x )
    f_val.push_back( v.get_value() );
  return( status );
  }

 protected:

 /// apply a BoundChange to the Block, issuing no Modification
 Change * apply_bounds( Change * chg , bool doUndo ) {
  if( ! dynamic_cast< BoundChange * >( chg ) )
   throw( std::invalid_argument( "BoxBase::apply_bounds: not a BoundChange"
                                 ) );
  return( chg->apply( f_Block , doUndo , eNoMod , eNoMod ) );
  }

 /// write the given values in the ColVariable
 void write( const std::vector< double > & val ) {
  for( std::size_t i = 0 ; i < val.size() ; ++i )
   ( *f_x )[ i ].set_value( val[ i ] );
  }

 /// the value of the Objective at the point x
 double objective_value( const std::vector< double > & x ) const {
  auto obj = static_cast< FRealObjective * >( f_Block->get_objective() );
  auto qf = static_cast< DQuadFunction * >( obj->get_function() );
  double v = qf->get_constant_term();
  for( const auto & el : qf->get_v_var() ) {
   const double r = x[ std::get< 0 >( el ) - & f_x->front() ];
   v += std::get< 2 >( el ) * r * r + std::get< 1 >( el ) * r;
   }
  return( v );
  }

 std::vector< ColVariable > * f_x = nullptr;     ///< the ColVariable
 std::vector< BoxConstraint > * f_box = nullptr;  ///< their bounds
 std::vector< double > f_val;  ///< the solution of the last compute()

 public:

 /// the compute() of all the BoxBase so far, which tells how many nodes a
 /// solve has evaluated
 static inline std::atomic< int > n_compute = 0;

 /// the Modification passed to all the BoxBase so far by add_Modification()
 static inline std::atomic< int > n_mod = 0;

 void add_Modification( sp_Mod & mod ) override {
  ++n_mod;
  BoxSolver::add_Modification( mod );
  }

 };  // end( class( BoxBase ) )

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASS BoxState ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the State of a BoxRelaxation: the bounds of the box when it is taken,
/// which tell whether it is given back at the same node

class BoxState : public State {

 public:

 std::vector< std::pair< double , double > > box;  ///< the bounds

 void deserialize( const netCDF::NcGroup & group ) override {
  throw( std::logic_error( "BoxState::deserialize: not supported" ) );
  }

 private:

 SMSpp_insert_in_factory_h;

 };  // end( class( BoxState ) )

SMSpp_insert_in_factory_cpp_0( BoxState );

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS BoxRelaxation --------------------------*/
/*--------------------------------------------------------------------------*/
/// the continuous relaxation of the integer box problem, as RelaxationSolver

class BoxRelaxation : public BoxBase , public RelaxationSolver {

 public:

 Change * apply( Change * chg , bool doUndo = false ) override {
  return( apply_bounds( chg , doUndo ) );
  }

 /// branch on the most fractional coordinate, the nearest side first
 std::vector< Change * > branch( void ) override {
  std::size_t j = f_val.size();
  double dist = 0;
  for( std::size_t i = 0 ; i < f_val.size() ; ++i ) {
   const double fr = f_val[ i ] - std::floor( f_val[ i ] );
   const double d = std::min( fr , 1 - fr );
   if( d > dist + eps ) {
    dist = d;
    j = i;
    }
   }
  if( j == f_val.size() )
   throw( std::logic_error( "BoxRelaxation::branch: integer solution" ) );

  const double v = f_val[ j ];
  Change * down = new BoundChange( j , - Inf< double >() , std::floor( v ) );
  Change * up = new BoundChange( j , std::ceil( v ) , Inf< double >() );
  f_j = j;
  f_down_first = v - std::floor( v ) < 0.5;
  {
   std::lock_guard< std::mutex > guard( trace_mutex );
   trace.push_back( double( j ) + v / 1000 );
   }
  if( f_down_first )
   return( std::vector< Change * >{ down , up } );
  return( std::vector< Change * >{ up , down } );
  }

 bool has_true_var_solution( void ) override {
  if( f_val.empty() )
   return( false );
  for( auto v : f_val )
   if( std::abs( v - std::round( v ) ) > eps )
    return( false );
  return( true );
  }

 Solver::OFValue get_true_lb( void ) override {
  return( has_true_var_solution() ? get_var_value()
                                  : - Inf< Solver::OFValue >() );
  }

 Solver::OFValue get_true_ub( void ) override {
  return( has_true_var_solution() ? get_var_value()
                                  : Inf< Solver::OFValue >() );
  }

 void get_true_var_solution( Configuration * solc = nullptr ) override {
  write( f_val );
  }

 Solution * get_true_solution( Configuration * solc = nullptr ) override {
  get_true_var_solution( solc );
  return( f_Block->get_Solution( solc , false ) );
  }

 /// the State of the box, as the RelaxationSolver at a node would give it
 /// [see BranchAndXSolver::intNodeState]
 State * get_State( void ) const override {
  ++n_get;
  auto s = new BoxState;
  for( const auto & c : *f_box )
   s->box.emplace_back( c.get_lhs() , c.get_rhs() );
  return( s );
  }

 /// count the States given back, and those given at another box
 void put_State( const State & state ) override {
  ++n_put;
  const auto & s = dynamic_cast< const BoxState & >( state );
  for( std::size_t i = 0 ; i < f_box->size() ; ++i )
   if( s.box[ i ] != std::make_pair( ( *f_box )[ i ].get_lhs() ,
                                     ( *f_box )[ i ].get_rhs() ) ) {
    ++n_wrong;
    break;
    }
  }

 /// the coordinate and the value branched upon by every branch() so far,
 /// which tells the order in which the nodes are explored
 static inline std::vector< double > trace;
 static inline std::mutex trace_mutex;  ///< for the workers

 /// the States taken and given back by all the BoxRelaxation so far, and
 /// those given back at a box other than the one they were taken at
 static inline std::atomic< int > n_get = 0;
 static inline std::atomic< int > n_put = 0;
 static inline std::atomic< int > n_wrong = 0;

 protected:

 std::size_t f_j = 0;          ///< the coordinate of the last branch()
 bool f_down_first = true;     ///< whether its "down" child came first

 private:

 static constexpr double eps = 1e-9;  ///< integrality tolerance

 SMSpp_insert_in_factory_h;

 };  // end( class( BoxRelaxation ) )

SMSpp_insert_in_factory_cpp_0( BoxRelaxation );

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS BoxFixing -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the BoxRelaxation whose branching also acts on the ColVariable of the
/// Block by Modification, as a relaxation that fixes them does: each
/// Change fixes and frees the ColVariable of its BoxConstraint, which
/// leaves the problem as it was but issues two Modification of the data of
/// the Variable

class BoxFixing : public BoxRelaxation
{
 public:

 Change * apply( Change * chg , bool doUndo = false ) override {
  auto undo = BoxRelaxation::apply( chg , doUndo );
  auto & x = ( *f_x )[ static_cast< BoundChange * >( chg )->index() ];
  x.is_fixed( true , eModBlck );
  x.is_fixed( false , eModBlck );
  return( undo );
  }

 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxFixing );

/// A controlled failure at the root or first child for the CSV regression.
class BoxLogFailure : public BoxRelaxation
{
 public:
 int compute( bool changedvars = true ) override {
  const int status = BoxRelaxation::compute( changedvars );
  return( ++f_calls == fail_at ? kError : status );
  }
 static inline int fail_at = 1;

 private:
 int f_calls = 0;
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxLogFailure );

/// the BoxRelaxation whose compute() throws at the call that the test asks
class BoxThrow : public BoxRelaxation
{
 public:
 int compute( bool changedvars = true ) override {
  if( ++n_calls == throw_at )
   throw( std::runtime_error( "BoxThrow::compute: injected failure" ) );
  return( BoxRelaxation::compute( changedvars ) );
  }
 static inline int throw_at = 0;  ///< the compute() that throws, 0 if none
 static inline int n_calls = 0;   ///< the compute() so far

 private:
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxThrow );

/// the BoxRelaxation that records the last sets of excluded Block it has
/// been given, and whether it had them when it was attached to its Block
class BoxExclusions : public BoxRelaxation
{
 public:
 void set_excluded_blocks( const std::unordered_set< Block * > * ignored
                                                     = nullptr ) override {
  BoxRelaxation::set_excluded_blocks( ignored );
  blocks = get_excluded_blocks();
  }
 void set_excluded_objectives( const std::unordered_set< Block * > * ignored
                                                     = nullptr ) override {
  BoxRelaxation::set_excluded_objectives( ignored );
  objectives = get_excluded_objectives();
  }
 void set_Block( Block * block ) override {
  if( block )
   at_attach = ! get_excluded_blocks().empty();
  BoxRelaxation::set_Block( block );
  }
 static inline bool at_attach = false;  ///< exclusions at set_Block()
 static inline std::unordered_set< Block * > blocks;      ///< the last ones
 static inline std::unordered_set< Block * > objectives;  ///< the last ones

 private:
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxExclusions );

/// the BoxRelaxation that ignores the OneVarConstraint of the excluded
/// sub-Block [see Solver::set_excluded_blocks()], relaxing them for the
/// time of its compute(), as a relaxation that excludes them does
class BoxIgnoring : public BoxRelaxation
{
 public:
 int compute( bool changedvars = true ) override {
  std::vector< OneVarConstraint * > off;
  for( auto b : get_excluded_blocks() )
   b->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
    g.for_each_as< OneVarConstraint >( [ & ]( OneVarConstraint & c ) {
     if( ! c.is_relaxed() ) {
      c.relax( true , eNoMod );
      off.push_back( & c );
      }
     } );
    } );
  const auto back = [ & ]( void ) {
   for( auto c : off )
    c->relax( false , eNoMod );
   };
  int status;
  try {
   status = BoxRelaxation::compute( changedvars );
   }
  catch( ... ) {
   back();
   throw;
   }
  back();
  return( status );
  }

 private:
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxIgnoring );

/// the BoxRelaxation whose compute() takes 2 milliseconds, or its own time
/// limit if smaller, in which case it stops with its (valid) bound and no
/// solution: the time budget of a solve then interrupts an evaluation
class BoxSlow : public BoxRelaxation
{
 public:
 using BoxRelaxation::set_par;
 using BoxRelaxation::get_dbl_par;
 void set_par( idx_type par , double value ) override {
  if( par == Solver::dblMaxTime )
   limit = value;
  else
   BoxRelaxation::set_par( par , value );
  }
 double get_dbl_par( idx_type par ) const override {
  return( par == Solver::dblMaxTime ? limit
                                     : BoxRelaxation::get_dbl_par( par ) );
  }
 int compute( bool changedvars = true ) override {
  cut = limit < 0.002;
  std::this_thread::sleep_for( std::chrono::duration< double >(
                                         cut ? std::max( limit , 0.0 ) :
                                         0.002 ) );
  const int status = BoxRelaxation::compute( changedvars );
  if( cut && ( status == kOK ) ) {
   ++n_cut;
   return( kStopTime );
   }
  return( status );
  }
 bool has_var_solution( void ) override {
  return( ( ! cut ) && BoxRelaxation::has_var_solution() );
  }
 bool has_true_var_solution( void ) override {
  return( ( ! cut ) && BoxRelaxation::has_true_var_solution() );
  }
 /// the compute() stopped by their time limit so far
 static inline std::atomic< int > n_cut = 0;

 private:
 double limit = std::numeric_limits< double >::infinity();
 bool cut = false;  ///< whether the last compute() was stopped
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxSlow );

/// a BoxRelaxation that records how many of its kind are in compute() at
/// once, each staying there 1 millisecond

class BoxOverlap : public BoxRelaxation
{
 public:
 int compute( bool changedvars = true ) override {
  const int now = ++active;
  for( int seen = most ; ( now > seen ) &&
	 ( ! most.compare_exchange_weak( seen , now ) ) ; ) {}
  std::this_thread::sleep_for( std::chrono::milliseconds( 1 ) );
  int status;
  try {
   status = BoxRelaxation::compute( changedvars );
   }
  catch( ... ) {
   --active;
   throw;
   }
  --active;
  return( status );
  }
 /// those in compute() now, and the most there have been at once
 static inline std::atomic< int > active = 0 , most = 0;

 private:
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxOverlap );

/// the BoxRelaxation whose branching Changes are GroupChange, which cannot
/// be read back [see GroupChange::deserialize()]
class BoxGroupBranch : public BoxRelaxation
{
 public:
 Change * apply( Change * chg , bool doUndo = false ) override {
  if( dynamic_cast< GroupChange * >( chg ) )
   return( chg->apply( f_Block , doUndo , eNoMod , eNoMod ) );
  return( BoxRelaxation::apply( chg , doUndo ) );
  }
 std::vector< Change * > branch( void ) override {
  auto branches = BoxRelaxation::branch();
  for( auto & c : branches ) {
   auto g = new GroupChange();
   g->add( c );
   c = g;
   }
  return( branches );
  }

 private:
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxGroupBranch );

/*--------------------------------------------------------------------------*/
/// a BoxRelaxation that reads only the given kinds of Modification

template< Modification::ModConcern reads >
class BoxReads : public BoxRelaxation
{
 public:
 [[nodiscard]] Modification::ModConcern concerned_by( void ) const override {
  return( reads );
  }
 };

/// the BoxRelaxation that deletes the columns whole
class BoxColumns : public BoxReads< Modification::eModAbst |
                                    Modification::eVariableOp >
{
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxColumns );

/// the BoxRelaxation that reads only the physical Modification
class BoxPhysical : public BoxReads< Modification::eModPhys >
{
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxPhysical );

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS BoxRounding ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the rounding of the relaxation inside the box, as heuristic ChangeSolver

class BoxRounding : public BoxBase , public ChangeSolver {

 public:

 Change * apply( Change * chg , bool doUndo = false ) override {
  return( apply_bounds( chg , doUndo ) );
  }

 int compute( bool changedvars = true ) override {
  f_status = BoxBase::compute( changedvars );
  if( f_status != kOK )
   return( f_status );

  f_round.resize( f_val.size() );
  for( std::size_t i = 0 ; i < f_val.size() ; ++i ) {
   const double lo = std::ceil( ( *f_box )[ i ].get_lhs() );
   const double hi = std::floor( ( *f_box )[ i ].get_rhs() );
   if( lo > hi )           // no integer point in the box
    return( f_status = kInfeasible );
   f_round[ i ] = std::clamp( std::round( f_val[ i ] ) , lo , hi );
   }

  f_value = objective_value( f_round );
  return( f_status );
  }

 Solver::OFValue get_lb( void ) override { return( f_value ); }

 Solver::OFValue get_ub( void ) override { return( f_value ); }

 Solver::OFValue get_var_value( void ) override { return( f_value ); }

 bool has_var_solution( void ) override { return( f_status == kOK ); }

 void get_var_solution( Configuration * solc = nullptr ) override {
  write( f_round );
  }

 private:

 int f_status = kUnEval;       ///< the status of the last compute()
 std::vector< double > f_round;  ///< the rounded solution
 double f_value = 0;           ///< its value

 SMSpp_insert_in_factory_h;

 };  // end( class( BoxRounding ) )

SMSpp_insert_in_factory_cpp_0( BoxRounding );

/// the BoxRounding whose Block, at the compute() that the test asks, is
/// left lock()-ed by another entity of the same thread, so that its
/// solution cannot be read under lock
class BoxRoundingLocked : public BoxRounding
{
 public:
 int compute( bool changedvars = true ) override {
  const int z = BoxRounding::compute( changedvars );
  if( ( ++n_calls == lock_at ) && ( ! get_Block()->lock( & owner ) ) )
   throw( std::logic_error( "BoxRoundingLocked: unable to lock the Block" ) );
  return( z );
  }
 static inline int lock_at = 0;  ///< the compute() that locks, 0 if none
 static inline int n_calls = 0;  ///< the compute() so far
 static inline int owner = 0;    ///< the address is the other entity

 private:
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( BoxRoundingLocked );

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS BoxEstimate ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the relaxation that also estimates the best value under each child of a
/// branching [see BranchEstimator]: the value of the rounding of the
/// solution of the relaxation to the nearest integer in the box of the
/// child, NaN if that box has no integer point

class BoxEstimate : public BoxRelaxation , public BranchEstimator {

 public:

 std::vector< double > branch_estimates( void ) override {
  ++n_estimates;
  std::vector< double > e;
  for( bool down : { f_down_first , ! f_down_first } )
   e.push_back( rounded_value( down ) );
  return( e );
  }

 /// the calls of branch_estimates() of all the BoxEstimate so far
 static inline int n_estimates = 0;

 protected:

 // the value of the rounding of the solution of the relaxation in the box
 // of the child "down" (or "up") of the last branch(), NaN if none
 double rounded_value( bool down ) const {
  std::vector< double > r( f_val.size() );
  for( std::size_t i = 0 ; i < f_val.size() ; ++i ) {
   double lo = std::ceil( ( *f_box )[ i ].get_lhs() );
   double hi = std::floor( ( *f_box )[ i ].get_rhs() );
   if( i == f_j ) {
    if( down )
     hi = std::min( hi , std::floor( f_val[ i ] ) );
    else
     lo = std::max( lo , std::ceil( f_val[ i ] ) );
    }
   if( lo > hi )
    return( std::numeric_limits< double >::quiet_NaN() );
   r[ i ] = std::clamp( std::round( f_val[ i ] ) , lo , hi );
   }
  return( objective_value( r ) );
  }

 SMSpp_insert_in_factory_h;

 };  // end( class( BoxEstimate ) )

SMSpp_insert_in_factory_cpp_0( BoxEstimate );

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS BoxWrongEstimate -------------------------*/
/*--------------------------------------------------------------------------*/
/// the BoxEstimate with the estimates of the two children swapped, and none
/// at every third branching: the order of a best-estimate search is
/// misled, but not its optimum, since the nodes are still pruned by their
/// bounds

class BoxWrongEstimate : public BoxEstimate {

 public:

 std::vector< double > branch_estimates( void ) override {
  auto e = BoxEstimate::branch_estimates();
  if( ( ++f_calls % 3 ) == 0 )
   return( std::vector< double >() );
  std::swap( e[ 0 ] , e[ 1 ] );
  return( e );
  }

 private:

 int f_calls = 0;              ///< the calls so far

 SMSpp_insert_in_factory_h;

 };  // end( class( BoxWrongEstimate ) )

SMSpp_insert_in_factory_cpp_0( BoxWrongEstimate );



/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS BoxUnresolved --------------------------*/
/*--------------------------------------------------------------------------*/
/// Bound-only partial results without certified branching information

// A valid continuous bound plus an independently feasible rounded incumbent,
// returned together with each standard partial-result status.
// compute() is read-only, so these mocks can run beside a solving relaxation.
// The zero incumbent is written only during serial solution extraction.
class BoxConstantPartial : public BoxRelaxation
{
 public:
 static inline int result = Solver::kStopTime;
 static inline bool provide_solution = true;
 int compute( bool = true ) override { return( result ); }
 OFValue get_lb() override { return( -1 ); }
 OFValue get_ub() override { return( 0 ); }
 bool has_true_var_solution() override { return( provide_solution ); }
 OFValue get_true_lb() override { return( 0 ); }
 OFValue get_true_ub() override { return( 0 ); }
 void get_true_var_solution( Configuration * = nullptr ) override {
  std::vector< double > point( f_box->size() );
  for( std::size_t i = 0 ; i < point.size() ; ++i ) {
   const double lo = std::ceil( ( *f_box )[ i ].get_lhs() );
   const double hi = std::floor( ( *f_box )[ i ].get_rhs() );
   if( lo > hi )
    throw( std::logic_error( "BoxConstantPartial: no integer point" ) );
   point[ i ] = std::clamp( 0.0 , lo , hi );
   }
  if( objective_value( point ) != 0 )
   throw( std::logic_error( "BoxConstantPartial: expected zero objective" ) );
  write( point );
  }
 Solution * get_true_solution( Configuration * c = nullptr ) override {
  get_true_var_solution( c );
  return( f_Block->get_Solution( c , false ) );
  }

 private:
 SMSpp_insert_in_factory_h;
 };
SMSpp_insert_in_factory_cpp_0( BoxConstantPartial );
class BoxStrongPartial : public BoxConstantPartial
{
 public:
 static inline int result = Solver::kStopTime;
 int compute( bool = true ) override { return( result ); }
 OFValue get_lb() override { return( -0.25 ); }

 private:
 SMSpp_insert_in_factory_h;
 };
SMSpp_insert_in_factory_cpp_0( BoxStrongPartial );

class BoxNearBound : public BoxConstantPartial
{
 public:
 int compute( bool = true ) override { return( kOK ); }
 OFValue get_lb() override { return( -5e-7 ); }
 OFValue get_ub() override { return( 5e-7 ); }

 private:
 SMSpp_insert_in_factory_h;
 };
SMSpp_insert_in_factory_cpp_0( BoxNearBound );

/// a relaxation that proves every node empty only by its bound: it returns
/// kOK with a bound of +Inf (-Inf when maximizing) and no solution
class BoxInfiniteBound : public BoxConstantPartial
{
 public:
 int compute( bool = true ) override { return( kOK ); }
 OFValue get_lb() override { return( Inf< OFValue >() ); }
 OFValue get_ub() override { return( - Inf< OFValue >() ); }
 bool has_true_var_solution() override { return( false ); }

 private:
 SMSpp_insert_in_factory_h;
 };
SMSpp_insert_in_factory_cpp_0( BoxInfiniteBound );

/// a relaxation that, after its first root_calls compute(), returns
/// kInfeasible with no bound (-Inf, +Inf when maximizing) and no solution,
/// which proves nothing [see test_no_proof()]
class BoxNoProof : public BoxRelaxation
{
 public:
 int compute( bool changedvars = true ) override {
  f_fail = ( calls++ >= root_calls );
  return( f_fail ? int( kInfeasible )
                 : BoxRelaxation::compute( changedvars ) );
  }
 OFValue get_lb() override {
  return( f_fail ? - Inf< OFValue >() : BoxRelaxation::get_lb() );
  }
 OFValue get_ub() override {
  return( f_fail ? Inf< OFValue >() : BoxRelaxation::get_ub() );
  }
 bool has_true_var_solution() override {
  return( ( ! f_fail ) && BoxRelaxation::has_true_var_solution() );
  }
 static inline int root_calls = 0;  ///< the compute() that do not fail

 private:
 int calls = 0;
 bool f_fail = false;
 SMSpp_insert_in_factory_h;
 };
SMSpp_insert_in_factory_cpp_0( BoxNoProof );

/// the relaxation of BoxRelaxation, whose bound is 5e-7 worse than its value
/// at every node, the leaves included [see test_leaf_bound()]
class BoxLeafBelow : public BoxRelaxation
{
 public:
 OFValue get_lb() override { return( BoxRelaxation::get_lb() - 5e-7 ); }
 OFValue get_ub() override { return( BoxRelaxation::get_ub() + 5e-7 ); }

 private:
 SMSpp_insert_in_factory_h;
 };
SMSpp_insert_in_factory_cpp_0( BoxLeafBelow );

class BoxBadCertificate : public BoxRelaxation
{
 public:
 static inline int mode = 0;
 OFValue get_lb() override {
  return( mode == 0   ? std::numeric_limits< double >::quiet_NaN()
	   : mode == 1 ? INFINITY
		       : BoxRelaxation::get_lb() + 100 );
  }
 OFValue get_ub() override {
  return( mode == 0   ? std::numeric_limits< double >::quiet_NaN()
	   : mode == 1 ? -INFINITY
		       : BoxRelaxation::get_ub() - 100 );
  }

 private:
 SMSpp_insert_in_factory_h;
 };
SMSpp_insert_in_factory_cpp_0( BoxBadCertificate );

class BoxPartial : public BoxRelaxation
{
 public:
 static inline int result = Solver::kStopIter;
 static inline bool stop = true;
 static inline bool bound_available = true;
 static inline bool root_only = false;
 static inline bool certify_partial = true;
 static inline int n_certified = 0;
 static inline int n_branch = 0;
 OFValue get_lb() override {
  return( ! bound_available        ? -Inf< OFValue >()
	   : root_only && calls > 1 ? -1.0
				    : BoxRelaxation::get_lb() );
  }
 OFValue get_ub() override {
  return( ! bound_available        ? Inf< OFValue >()
	   : root_only && calls > 1 ? 1.0
				    : BoxRelaxation::get_ub() );
  }
 bool has_var_solution() override {
  return( ( ! root_only || calls == 1 ) &&
	   BoxRelaxation::has_var_solution() );
  }
 int compute( bool changedvars = true ) override {
  ++calls;
  int status = BoxRelaxation::compute( changedvars );
  rounded = f_val;
  for( std::size_t i = 0 ; i < rounded.size() ; ++i )
   rounded[ i ] = std::max( std::ceil( ( *f_box )[ i ].get_lhs() ) ,
			    std::min( std::floor( ( *f_box )[ i ].get_rhs() ) ,
				      std::round( rounded[ i ] ) ) );
  if( status != kOK || ! stop )
   return( status );
  // The inner BoxSolver has completed its optimization. The wrapper knows
  // whether its current bound and branching solution are ready to be used.
  if( certify_partial && bound_available && has_var_solution() ) {
   ++n_certified;
   return( kOK );
   }
  return( result );
  }
 std::vector< Change * > branch() override {
  ++n_branch;
  return( BoxRelaxation::branch() );
  }
 bool has_true_var_solution() override { return( ! rounded.empty() ); }
 OFValue get_true_lb() override { return( objective_value( rounded ) ); }
 OFValue get_true_ub() override { return( objective_value( rounded ) ); }
 void get_true_var_solution( Configuration * = nullptr ) override {
  write( rounded );
  }
 Solution * get_true_solution( Configuration * c = nullptr ) override {
  write( rounded );
  return( f_Block->get_Solution( c , false ) );
  }

 private:
 unsigned calls = 0;
 std::vector< double > rounded;
 SMSpp_insert_in_factory_h;
 };
SMSpp_insert_in_factory_cpp_0( BoxPartial );

class BoxTimeProbe : public BoxPartial
{
 public:
 using BoxPartial::set_par;
 using BoxPartial::get_dbl_par;
 void set_par( idx_type par , double value ) override {
  if( par == Solver::dblMaxTime )
   limit = value;
  else
   BoxPartial::set_par( par , value );
  }
 double get_dbl_par( idx_type par ) const override {
  return( par == Solver::dblMaxTime ? limit
				     : BoxPartial::get_dbl_par( par ) );
  }
 int compute( bool changedvars = true ) override {
  ++calls;
  observed = limit;
  return( BoxPartial::compute( changedvars ) );
  }
 OFValue get_lb() override {
  ++queries;
  return( BoxPartial::get_lb() );
  }
 OFValue get_ub() override {
  ++queries;
  return( BoxPartial::get_ub() );
  }
 bool has_true_var_solution() override {
  ++queries;
  return( BoxPartial::has_true_var_solution() );
  }
 static inline int calls = 0;
 static inline int queries = 0;
 static inline double observed = -1;

 private:
 double limit = std::numeric_limits< double >::infinity();
 SMSpp_insert_in_factory_h;
 };
SMSpp_insert_in_factory_cpp_0( BoxTimeProbe );

class BoxUnresolved : public BoxRelaxation {

 public:

 int compute( bool changedvars = true ) override {
  const int status = BoxRelaxation::compute( changedvars );
  if( ( status == kOK ) && ( ( ++n_calls % 3 ) == 0 ) ) {
   ++n_partial;
   // Model an advanced inner result: the wrapper certifies the completed
   // relaxation and its branching information by returning kOK.
   }
  return( status );
  }

 /// the compute() of all the BoxUnresolved so far, and how many of them
 /// certified an advanced partial inner result
 static inline int n_calls = 0;
 static inline int n_partial = 0;

 private:

 SMSpp_insert_in_factory_h;

 };  // end( class( BoxUnresolved ) )

SMSpp_insert_in_factory_cpp_0( BoxUnresolved );


/*--------------------------------------------------------------------------*/
/*------------------------------- DATA -------------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

const int N = 6;            // number of ColVariable
const double tol = 1e-8;    // absolute accuracy asked of the value
const double INF = Inf< double >();

int n_fail = 0;             // number of failed checks

/// the data of one ColVariable: bounds and objective coefficients
struct Coord {
 double l , u , q , b;
 };

/// an instance: the data, the sense and the Block built out of them
struct Instance {
 std::vector< Coord > data;
 bool max = false;
 AbstractBlock * block = nullptr;
 DQuadFunction * f = nullptr;
 // the groups of the Block, which does not own them
 std::unique_ptr< std::vector< ColVariable > > x;
 std::unique_ptr< std::vector< BoxConstraint > > box;
 };

/*--------------------------------------------------------------------------*/
/// record a check, printing it when it fails

void check( bool ok , const std::string & what )
{
 if( ok )
  return;
 ++n_fail;
 std::cout << "  KO: " << what << std::endl;
 }

/*--------------------------------------------------------------------------*/
/// random data, with fixed seed: fractional bounds and a fractional
/// unconstrained optimum in each coordinate

std::vector< Coord > random_data( unsigned seed , bool max , int n = N )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution< double > ul( -4 , -0.5 ) , uu( 0.5 , 4 ) ,
  ua( 0.5 , 2 ) , ub( -6 , 6 );
 std::vector< Coord > data;
 for( int i = 0 ; i < n ; ++i ) {
  const double l = ul( rg ) , u = uu( rg ) , a = ua( rg ) , b = ub( rg );
  data.push_back( { l , u , max ? - a : a , b } );
  }
 return( data );
 }

/*--------------------------------------------------------------------------*/
/// the value of the integer point x

double value( const std::vector< Coord > & data ,
              const std::vector< double > & x )
{
 double v = 0;
 for( std::size_t i = 0 ; i < data.size() ; ++i )
  v += data[ i ].q * x[ i ] * x[ i ] + data[ i ].b * x[ i ];
 return( v );
 }

/*--------------------------------------------------------------------------*/
/// an integer optimal point in closed form, empty if there is none

std::vector< double > closed_point( const std::vector< Coord > & data ,
                                    bool max )
{
 std::vector< double > x;
 for( const auto & d : data ) {
  const double lo = std::ceil( d.l ) , hi = std::floor( d.u );
  if( lo > hi )
   return( std::vector< double >() );
  const double c = std::clamp( - d.b / ( 2 * d.q ) , lo , hi );
  const double f = std::floor( c ) , g = std::ceil( c );
  const double vf = d.q * f * f + d.b * f , vg = d.q * g * g + d.b * g;
  x.push_back( ( max ? vf >= vg : vf <= vg ) ? f : g );
  }
 return( x );
 }

/*--------------------------------------------------------------------------*/
/// the integer optimum in closed form, INF ( -INF ) if there is none

double closed_form( const std::vector< Coord > & data , bool max )
{
 const auto x = closed_point( data , max );
 if( x.empty() )
  return( max ? - INF : INF );
 return( value( data , x ) );
 }

/*--------------------------------------------------------------------------*/
/// the integer optimum by enumeration of all the integer points of the box

double enumeration( const std::vector< Coord > & data , bool max )
{
 double best = max ? - INF : INF;
 std::vector< double > x( data.size() );
 std::function< void( std::size_t ) > visit = [ & ]( std::size_t i ) {
  if( i == data.size() ) {
   const double v = value( data , x );
   if( max ? v > best : v < best )
    best = v;
   return;
   }
  for( double k = std::ceil( data[ i ].l ) ; k <= std::floor( data[ i ].u ) ;
       ++k ) {
   x[ i ] = k;
   visit( i + 1 );
   }
  };
 visit( 0 );
 return( best );
 }

/*--------------------------------------------------------------------------*/
/// build the Block of the instance

void build( Instance & inst )
{
 inst.block = new AbstractBlock();
 inst.x = std::make_unique< std::vector< ColVariable > >( inst.data.size() );
 auto & x = inst.x;
 inst.block->add_static_variable( *x , "x" );

 inst.box = std::make_unique< std::vector< BoxConstraint > >(
                                                          inst.data.size() );
 DQuadFunction::v_coeff_triple triples;
 for( std::size_t i = 0 ; i < inst.data.size() ; ++i ) {
  ( *inst.box )[ i ].set_variable( & ( *x )[ i ] );
  ( *inst.box )[ i ].set_lhs( inst.data[ i ].l );
  ( *inst.box )[ i ].set_rhs( inst.data[ i ].u );
  triples.emplace_back( & ( *x )[ i ] , inst.data[ i ].b ,
                        inst.data[ i ].q );
  }
 inst.block->add_static_constraint( *inst.box , "box" );

 inst.f = new DQuadFunction( std::move( triples ) );
 auto obj = new FRealObjective( inst.block , inst.f );
 obj->set_sense( inst.max ? Objective::eMax : Objective::eMin , eNoMod );
 inst.block->set_objective( obj );
 }

/// an instance with random data
Instance make( unsigned seed , bool max )
{
 Instance inst;
 inst.data = random_data( seed , max );
 inst.max = max;
 build( inst );
 return( inst );
 }

/*--------------------------------------------------------------------------*/
/// the storage of the groups and of the Objective of a BoxBlock, a base of
/// it so that it outlives the AbstractBlock, which clear()-s them

struct BoxStorage {
 std::vector< ColVariable > f_xs;      ///< the ColVariable
 std::vector< BoxConstraint > f_boxes;  ///< their bounds
 FRealObjective * f_obj = nullptr;     ///< the Objective
 explicit BoxStorage( std::size_t n ) : f_xs( n ) , f_boxes( n ) {}
 ~BoxStorage() { delete f_obj; }
 };

/// the AbstractBlock of an instance that gives an identical copy of itself
/// [see Block::get_R3_Block()], so that the parallel depth-first
/// exploration can give one to each of its workers

class BoxBlock : private BoxStorage , public AbstractBlock {

 public:

 BoxBlock( const std::vector< Coord > & data , bool max )
  : BoxStorage( data.size() ) , AbstractBlock() , f_data( data ) ,
    f_max( max ) {
  add_static_variable( f_xs , "x" );
  DQuadFunction::v_coeff_triple triples;
  for( std::size_t i = 0 ; i < data.size() ; ++i ) {
   f_boxes[ i ].set_variable( & f_xs[ i ] );
   f_boxes[ i ].set_lhs( data[ i ].l );
   f_boxes[ i ].set_rhs( data[ i ].u );
   triples.emplace_back( & f_xs[ i ] , data[ i ].b , data[ i ].q );
   }
  add_static_constraint( f_boxes , "box" );
  f_obj = new FRealObjective( this , new DQuadFunction(
                                                    std::move( triples ) ) );
  f_obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
  set_objective( f_obj );
  }

 /// the copy, with the bounds and the Objective that the box has now
 Block * get_R3_Block( Configuration * r3bc = nullptr ,
                       Block * base = nullptr ,
                       Block * father = nullptr ) override {
  if( r3bc || base )
   return( AbstractBlock::get_R3_Block( r3bc , base , father ) );
  auto copy = new BoxBlock( current_data() , f_max );
  copy->function()->set_constant_term( function()->get_constant_term() ,
                                       eNoMod );
  return( copy );
  }

 DQuadFunction * function( void ) {
  return( static_cast< DQuadFunction * >( f_obj->get_function() ) );
  }

 protected:

 /// the data it was built out of, with the bounds and the coefficients
 /// that the box has now
 std::vector< Coord > current_data( void ) const {
  auto data = f_data;
  const auto f = static_cast< const DQuadFunction * >(
                                                    f_obj->get_function() );
  for( std::size_t i = 0 ; i < data.size() ; ++i ) {
   data[ i ].l = f_boxes[ i ].get_lhs();
   data[ i ].u = f_boxes[ i ].get_rhs();
   data[ i ].b = f->get_linear_coefficient( i );
   data[ i ].q = f->get_quadratic_coefficient( i );
   }
  return( data );
  }

 std::vector< Coord > f_data;  ///< the data it was built out of
 bool f_max;                   ///< whether it is a maximization

 };  // end( class( BoxBlock ) )

/// an instance with random data and \p n ColVariable whose Block gives a
/// copy of itself [see BoxBlock]
Instance make_copyable( unsigned seed , bool max , int n )
{
 Instance inst;
 inst.data = random_data( seed , max , n );
 inst.max = max;
 auto b = new BoxBlock( inst.data , max );
 inst.block = b;
 inst.f = b->function();
 return( inst );
 }

/// a BoxBlock with sub-BoxBlock whose copy [see get_R3_Block()] has the
/// copies of its sub-BoxBlock but not their weights, as the copy that a
/// Block builds out of its data has none of them [see
/// Block::set_objective_weight()]

class WeightedBoxBlock : public BoxBlock {

 public:

 WeightedBoxBlock( const std::vector< Coord > & data ,
                   const std::vector< std::vector< Coord > > & subs ,
                   bool max ) : BoxBlock( data , max ) {
  for( const auto & d : subs )
   add_nested_Block( new BoxBlock( d , max ) );
  }

 /// the copy, with the copies of the sub-BoxBlock and no weight
 Block * get_R3_Block( Configuration * r3bc = nullptr ,
                       Block * base = nullptr ,
                       Block * father = nullptr ) override {
  if( r3bc || base )
   return( BoxBlock::get_R3_Block( r3bc , base , father ) );
  auto copy = new WeightedBoxBlock( current_data() , {} , f_max );
  for( Index i = 0 ; i < get_number_nested_Blocks() ; ++i )
   copy->add_nested_Block( get_nested_Block( i )->get_R3_Block() );
  return( copy );
  }

 };  // end( class( WeightedBoxBlock ) )

/// a BoxBlock whose sub-BoxBlock only appear when its abstract Variable are
/// generated [see generate_abstract_variables()], as those of a Block whose
/// structure is decided by its formulation, and whose copy [see
/// get_R3_Block()] has therefore none of them, nor their weights, until
/// its own are generated

class LazyBoxBlock : public BoxBlock {

 public:

 LazyBoxBlock( const std::vector< Coord > & data ,
               const std::vector< std::vector< Coord > > & subs ,
               bool max ) : BoxBlock( data , max ) , f_subs( subs ) {}

 /// the sub-BoxBlock first, if they are not there yet, then their Variable
 void generate_abstract_variables( Configuration * stvv = nullptr )
  override {
  if( ! get_number_nested_Blocks() )
   for( const auto & d : f_subs )
    add_nested_Block( new BoxBlock( d , f_max ) );
  BoxBlock::generate_abstract_variables( stvv );
  }

 /// the copy, with no sub-BoxBlock yet
 Block * get_R3_Block( Configuration * r3bc = nullptr ,
                       Block * base = nullptr ,
                       Block * father = nullptr ) override {
  if( r3bc || base )
   return( BoxBlock::get_R3_Block( r3bc , base , father ) );
  return( new LazyBoxBlock( current_data() , f_subs , f_max ) );
  }

 private:

 std::vector< std::vector< Coord > > f_subs;  ///< data of the sub-BoxBlock

 };  // end( class( LazyBoxBlock ) )

/*--------------------------------------------------------------------------*/
/// a BranchAndXSolver with the given inner BlockSolverConfig, parameters by
/// name

Solver * new_bnx( const std::string & bscfg = "InnerBSCfg.txt" )
{
 auto bnx = Solver::new_Solver( "BranchAndXSolver" );
 bnx->set_par( bnx->str_par_str2idx( "strNameOfBlockSolverConfigurationFile" )
               , bscfg );
 bnx->set_par( bnx->dbl_par_str2idx( "dblRelAcc" ) , 1e-12 );
 return( bnx );
 }

void set_int( Solver * s , const std::string & name , int value )
{
 s->set_par( s->int_par_str2idx( name ) , value );
 }

void set_str( Solver * s , const std::string & name ,
              const std::string & value )
{
 s->set_par( s->str_par_str2idx( name ) , value );
 }

int get_int( Solver * s , const std::string & name )
{
 return( s->get_int_par( s->int_par_str2idx( name ) ) );
 }

double get_dbl( Solver * s , const std::string & name )
{
 return( s->get_dbl_par( s->dbl_par_str2idx( name ) ) );
 }

std::string get_str( Solver * s , const std::string & name )
{
 return( s->get_str_par( s->str_par_str2idx( name ) ) );
 }

/*--------------------------------------------------------------------------*/
/// solve and check status, value, bounds and solution against the optimum,
/// shift being the constant term of the Objective

void solve_and_check( Solver * bnx , Instance & inst ,
                      const std::string & name , double shift = 0 )
{
 const double opt = closed_form( inst.data , inst.max ) + shift;
 int status = Solver::kError;
 try {
  status = bnx->compute();
  }
 catch( std::exception & e ) {
  check( false , name + ": compute() threw " + e.what() );
  return;
  }
 const double v = bnx->get_var_value();
 const double lb = bnx->get_lb() , ub = bnx->get_ub();
 const bool ok = ( status == Solver::kOK ) && ( std::abs( v - opt ) <= tol );
 std::cout << std::left << std::setw( 40 ) << name << std::right
           << std::scientific << std::setprecision( 9 ) << " value " << v
           << " optimum " << opt << " status " << status
           << ( ok ? "  OK" : "  KO" ) << std::endl;
 check( status == Solver::kOK , name + ": status " +
        std::to_string( status ) + ", not kOK" );
 check( std::abs( v - opt ) <= tol , name + ": wrong value" );
 // the enumeration is complete, so both bounds are the optimum
 check( ( std::abs( lb - opt ) <= tol ) && ( std::abs( ub - opt ) <= tol ) ,
        name + ": lb " + std::to_string( lb ) + " ub " +
        std::to_string( ub ) + " not the optimum" );

 // the solution written in the Block is integer, in the box, optimal
 bnx->get_var_solution();
 auto x = inst.block->get_static_variable_v< ColVariable >( "x" );
 std::vector< double > xv;
 bool in_box = true;
 for( std::size_t i = 0 ; i < x->size() ; ++i ) {
  const double xi = ( *x )[ i ].get_value();
  xv.push_back( xi );
  in_box &= ( std::abs( xi - std::round( xi ) ) <= 1e-9 ) &&
            ( xi >= inst.data[ i ].l ) && ( xi <= inst.data[ i ].u );
  }
 check( in_box , name + ": the solution is not an integer point of the box" );
 check( std::abs( value( inst.data , xv ) + shift - opt ) <= tol ,
        name + ": the solution is not optimal" );
 }

/*--------------------------------------------------------------------------*/
/// solve and check the status and that the bounds hold on both sides of the
/// optimum, as they have to after a stop

void solve_and_check_stop( Solver * bnx , Instance & inst , int expected ,
                           const std::string & name )
{
 const double opt = closed_form( inst.data , inst.max );
 int status = Solver::kError;
 try {
  status = bnx->compute();
  }
 catch( std::exception & e ) {
  check( false , name + ": compute() threw " + e.what() );
  return;
  }
 const double lb = bnx->get_lb() , ub = bnx->get_ub();
 std::cout << std::left << std::setw( 40 ) << name << std::right
           << std::scientific << std::setprecision( 9 ) << " lb " << lb
           << " ub " << ub << " status " << status
           << ( status == expected ? "  OK" : "  KO" ) << std::endl;
 check( status == expected , name + ": status " + std::to_string( status ) +
        ", not " + std::to_string( expected ) );
 check( ( lb <= opt + tol ) && ( ub >= opt - tol ) ,
        name + ": the bounds do not hold" );
 // the enumeration has not been completed: the bound on the side of the
 // nodes not yet explored is the best of their relaxation bounds, which is
 // finite once the root has been evaluated, as a budget of nodes ensures
 if( expected == Solver::kStopIter )
  check( inst.max ? ub < INF : lb > - INF ,
         name + ": no relaxation bound after the root has been evaluated" );
 }

/*--------------------------------------------------------------------------*/
/// A partial status with a valid bound and solution must not stop the search.

void solve_and_check_usable_partial( Solver * bnx , Instance & inst ,
				     const std::string & name )
{
 const double opt = closed_form( inst.data , inst.max );
 BoxUnresolved::n_calls = 0;
 BoxUnresolved::n_partial = 0;
 int status = Solver::kError;
 try {
  status = bnx->compute();
  }
 catch( std::exception & e ) {
  check( false , name + ": compute() threw " + e.what() );
  return;
  }
 const double v = bnx->get_var_value();
 const double lb = bnx->get_lb() , ub = bnx->get_ub();
 std::cout << std::left << std::setw( 40 ) << name << std::right
	   << std::scientific << std::setprecision( 9 ) << " lb " << lb
	   << " ub " << ub << " status " << status << " partial results "
	   << BoxUnresolved::n_partial << std::endl;
 check( status == Solver::kOK ,
	name + ": usable partial result stopped the search" );
 check( BoxUnresolved::n_calls > 3 ,
	name + ": the exploration stopped at the first partial result" );
 check( ( lb <= opt + tol ) && ( ub >= opt - tol ) ,
        name + ": the bounds do not hold" );
 check( std::abs( v - opt ) <= tol , name + ": wrong optimum" );
 }

/*--------------------------------------------------------------------------*/
/// delete the Block of the instance, the Solver registered to it and its
/// Objective, which the Block does not own

void destroy( Instance & inst )
{
 inst.block->unregister_Solvers( true );
 if( dynamic_cast< BoxBlock * >( inst.block ) ) {  // it owns its Objective
  delete inst.block;
  inst.block = nullptr;
  return;
  }
 auto obj = inst.block->get_objective();
 delete inst.block;  // it clear()-s the Objective, which is then deleted
 delete obj;
 inst.block = nullptr;
 inst.box.reset();
 inst.x.reset();
 }

/*--------------------------------------------------------------------------*/
/*------------------------------- THE CASES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the closed form agrees with the enumeration, minimization and maximization

void test_closed_form( void )
{
 std::cout << "closed form against enumeration" << std::endl;
 for( unsigned seed : { 7u , 11u , 13u } )
  for( bool max : { false , true } ) {
   const auto data = random_data( seed , max );
   const double cf = closed_form( data , max );
   const double en = enumeration( data , max );
   check( std::abs( cf - en ) <= tol , "seed " + std::to_string( seed ) +
          ( max ? " max" : " min" ) + ": closed form " + std::to_string( cf )
          + " enumeration " + std::to_string( en ) );
   }
 }

/*--------------------------------------------------------------------------*/
/// every exploration strategy under both bounding protocols, minimization

void test_strategies( void )
{
 std::cout << "strategies, minimization" << std::endl;
 const char * method[] = { "DFS" , "BFS" , "BestFS" , "BestFSDive" ,
                          "BestEstimate" };
 for( int m = 0 ; m < 5 ; ++m )
  for( int p = 0 ; p < 2 ; ++p ) {
   auto inst = make( 7 , false );
   auto bnx = new_bnx();
   set_int( bnx , "intSolveMethod" , m );
   set_int( bnx , "intBoundingProtocol" , p );
   inst.block->register_Solver( bnx );
   solve_and_check( bnx , inst , std::string( method[ m ] ) +
                    ( p ? ", lazy" : ", eager" ) );
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/
/// every exploration strategy on a maximization

void test_maximization( void )
{
 std::cout << "strategies, maximization" << std::endl;
 const char * method[] = { "DFS" , "BFS" , "BestFS" , "BestFSDive" ,
                          "BestEstimate" };
 for( int m = 0 ; m < 5 ; ++m ) {
  auto inst = make( 11 , true );
  auto bnx = new_bnx();
  set_int( bnx , "intSolveMethod" , m );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , std::string( "max, " ) + method[ m ] );
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/
/// the branch-and-bound of the schemes [see intTreeExplorer]: every
/// strategy under both bounding protocols, in both senses, by every scheme
/// that strBnXScheme names, a node budget stopping it, and the
/// infeasible boxes, while an unknown scheme is refused; one worker only,
/// since the Box Solver write their bounds in the Block that the workers
/// share (the tests with several workers are the batteries of the
/// BinaryKnapsackBlock)

void test_tree_explorer( void )
{
 std::cout << "the branch-and-bound of the schemes" << std::endl;
 const char * method[] = { "DFS" , "BFS" , "BestFS" , "BestFSDive" ,
                          "BestEstimate" };
 const auto label = []( const std::string & t ) {
  return( "scheme " + t + ", " );
  };
 const auto scheme = []( Solver * bnx , const std::string & t ) {
  set_int( bnx , "intTreeExplorer" , BranchAndXSolver::SchemeExplorer );
  set_str( bnx , "strBnXScheme" , t );
  };
 const std::string explorers[] = { "sequential" , "shared" , "distributed" ,
                                   "deterministic" , "selfsplit" ,
                                   "stealing" , "multiqueue" ,
                                   "depthbounded" , "budget" ,
                                   "stackstealing" , "ordered" ,
                                   "affinity" };

 bool refused = false;
 auto none = new_bnx();
 try {
  set_str( none , "strBnXScheme" , "nonesuch" );
  }
 catch( const std::invalid_argument & ) {
  refused = true;
  }
 delete none;
 check( refused , "strBnXScheme: an unknown scheme is refused" );

 for( const auto & t : explorers )
  for( bool max : { false , true } )
   for( int m = 0 ; m < 5 ; ++m )
    for( int p = 0 ; p < 2 ; ++p ) {
     auto inst = make( max ? 11 : 7 , max );
     auto bnx = new_bnx();
     scheme( bnx , t );
     set_int( bnx , "intSolveMethod" , m );
     set_int( bnx , "intBoundingProtocol" , p );
     inst.block->register_Solver( bnx );
     solve_and_check( bnx , inst , label( t ) +
                      ( max ? "max, " : "min, " ) + method[ m ] +
                      ( p ? ", lazy" : ", eager" ) );
     destroy( inst );
     }

 for( const auto & t : explorers )
  for( bool max : { false , true } ) {
   const std::string tag = max ? ", max" : ", min";
   auto inst = make( 7 , max );
   auto bnx = new_bnx();
   scheme( bnx , t );
   set_int( bnx , "intMaxNodes" , 2 );
   inst.block->register_Solver( bnx );
   solve_and_check_stop( bnx , inst , Solver::kStopIter ,
                         label( t ) + "two nodes" + tag );
   set_int( bnx , "intMaxNodes" , 0 );
   solve_and_check( bnx , inst , label( t ) + "no node limit" + tag );
   destroy( inst );
   }

 // the spawn depth and the budget of the skeletons, deeper and smaller
 // than the defaults
 for( const std::string t : { "depthbounded" , "budget" , "ordered" } )
  for( bool max : { false , true } ) {
   auto inst = make( max ? 11 : 7 , max );
   auto bnx = new_bnx();
   scheme( bnx , t );
   set_int( bnx , "intBnXSpawnDepth" , 5 );
   set_int( bnx , "intBnXBudget" , 3 );
   inst.block->register_Solver( bnx );
   solve_and_check( bnx , inst , label( t ) + "spawn depth 5, budget 3" +
                    ( max ? ", max" : ", min" ) );
   destroy( inst );
   }

 // the SelfSplit with the incumbent shared by the workers
 for( bool max : { false , true } ) {
  auto inst = make( max ? 11 : 7 , max );
  auto bnx = new_bnx();
  scheme( bnx , "selfsplit" );
  set_int( bnx , "intBnXSplitShared" , 1 );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , label( "selfsplit" ) + "shared incumbent" +
                   ( max ? ", max" : ", min" ) );
  destroy( inst );
  }

 // an empty box, and a box with no integer point whose relaxation is not
 // empty, as in test_infeasible(): an infeasible node is no infeasible root
 for( const auto & t : explorers )
  for( int kind = 0 ; kind < 2 ; ++kind )
   for( bool max : { false , true } ) {
    Instance inst;
    inst.data = random_data( 7 , max );
    inst.max = max;
    if( kind == 0 )
     inst.data[ 2 ].l = 1 , inst.data[ 2 ].u = 0;
    else
     inst.data[ 2 ].l = 0.2 , inst.data[ 2 ].u = 0.8;
    build( inst );
    auto bnx = new_bnx();
    scheme( bnx , t );
    inst.block->register_Solver( bnx );
    const std::string name = label( t ) +
                             ( kind ? "no integer point" : "empty box" ) +
                             ( max ? ", max" : ", min" );
    const int status = bnx->compute();
    std::cout << std::left << std::setw( 40 ) << name << std::right
              << " status " << status << std::endl;
    check( status == Solver::kInfeasible , name + ": status " +
           std::to_string( status ) + ", not kInfeasible" );
    destroy( inst );
    }
 }

/*--------------------------------------------------------------------------*/
/// the scheme sequential with one worker evaluates the nodes of the own
/// best-first search, in both senses, under both bounding protocols, with
/// and without the heuristic, since the values that the eager evaluation of
/// a child finds reach the incumbent of the scheme at once; the selection
/// by locality [see intBnXLocality], by the schemes that have it, and the
/// ties by the push alone [see intBnXTiesByDepth] give the optimum

void test_scheme_locality( void )
{
 std::cout << "the scheme against the own best-first search, and its "
           << "locality" << std::endl;
 for( const std::string cfg : { "InnerBSCfg.txt" ,
                                "InnerBSCfg-rounding.txt" } )
  for( unsigned seed : { 7u , 11u , 13u } )
   for( bool max : { false , true } )
    for( int p = 0 ; p < 2 ; ++p ) {
     long nodes[ 2 ];
     const std::string name = cfg + ", seed " + std::to_string( seed ) +
                              ( max ? ", max, " : ", min, " ) +
                              ( p ? "lazy" : "eager" );
     for( int t : { int( BranchAndXSolver::OwnExplorer ) ,
                    int( BranchAndXSolver::SchemeExplorer ) } ) {
      auto inst = make( seed , max );
      auto bnx = new_bnx( cfg );
      set_int( bnx , "intTreeExplorer" , t );
      set_str( bnx , "strBnXScheme" , "sequential" );
      set_int( bnx , "intSolveMethod" , BranchAndXSolver::BestFS );
      set_int( bnx , "intBoundingProtocol" , p );
      inst.block->register_Solver( bnx );
      solve_and_check( bnx , inst , std::string( t ? "scheme, " : "own, " )
                       + name );
      nodes[ t ] = long( dynamic_cast< BranchAndXSolver * >( bnx )
                         ->get_evaluated_nodes() );
      destroy( inst );
      }
     std::cout << "  " << name << ": own " << nodes[ 0 ] << " nodes, scheme "
               << nodes[ 1 ] << std::endl;
     check( nodes[ 0 ] == nodes[ 1 ] , name + ": the scheme evaluates " +
            std::to_string( nodes[ 1 ] ) + " nodes, the own search " +
            std::to_string( nodes[ 0 ] ) );
     }

 const char * method[] = { "BestFS" , "BestFSDive" };
 for( const std::string t : { "sequential" , "shared" , "affinity" } )
  for( bool max : { false , true } )
   for( int m = 0 ; m < 2 ; ++m )
    for( int p = 0 ; p < 2 ; ++p )
     for( int ties = 0 ; ties < 2 ; ++ties ) {
      auto inst = make( max ? 11 : 7 , max );
      auto bnx = new_bnx( "InnerBSCfg-rounding.txt" );
      set_int( bnx , "intTreeExplorer" , BranchAndXSolver::SchemeExplorer );
      set_str( bnx , "strBnXScheme" , t );
      set_int( bnx , "intSolveMethod" , m ? BranchAndXSolver::BestFSDive
                                          : BranchAndXSolver::BestFS );
      set_int( bnx , "intBoundingProtocol" , p );
      set_int( bnx , "intBnXLocality" , 1 );
      set_int( bnx , "intBnXLocalityScan" , 4 );
      set_int( bnx , "intBnXLocalityLockedScan" , 4 );
      set_int( bnx , "intBnXTiesByDepth" , ties );
      bnx->set_par( bnx->dbl_par_str2idx( "dblBnXLocalityGap" ) , 0.5 );
      inst.block->register_Solver( bnx );
      solve_and_check( bnx , inst , "scheme " + t + ", locality, " +
                       ( max ? "max, " : "min, " ) + method[ m ] +
                       ( p ? ", lazy" : ", eager" ) +
                       ( ties ? "" : ", ties by push" ) );
      destroy( inst );
      }
 }

/*--------------------------------------------------------------------------*/
/// the dives of BestFSDive cut by dblPlungeQuot, by both explorers, under
/// both bounding protocols, in both senses: the optimum is the same
/// whatever the quotient, from 0, by which a dive goes on only to a child of
/// the best bound, to the default, by which it goes down to a leaf

void test_plunge( void )
{
 std::cout << "the dives of BestFSDive cut by dblPlungeQuot" << std::endl;
 for( int t : { int( BranchAndXSolver::OwnExplorer ) ,
                int( BranchAndXSolver::SchemeExplorer ) } )
  for( unsigned seed : { 7u , 11u } )
   for( bool max : { false , true } )
    for( int p = 0 ; p < 2 ; ++p )
     for( double q : { 0.0 , 0.25 , 1.0 , INF } ) {
      auto inst = make( seed , max );
      auto bnx = new_bnx( "InnerBSCfg-rounding.txt" );
      set_int( bnx , "intTreeExplorer" , t );
      if( t == BranchAndXSolver::SchemeExplorer )
       set_str( bnx , "strBnXScheme" , "sequential" );
      set_int( bnx , "intSolveMethod" , BranchAndXSolver::BestFSDive );
      set_int( bnx , "intBoundingProtocol" , p );
      bnx->set_par( bnx->dbl_par_str2idx( "dblPlungeQuot" ) , q );
      inst.block->register_Solver( bnx );
      solve_and_check( bnx , inst , std::string( t ? "scheme" : "own" ) +
                       ", seed " + std::to_string( seed ) +
                       ( max ? ", max, " : ", min, " ) +
                       ( p ? "lazy" : "eager" ) + ", quotient " +
                       std::to_string( q ) );
      destroy( inst );
      }
 }

/*--------------------------------------------------------------------------*/
/// the best-estimate search with the estimates of the children given by
/// the relaxation [see BranchEstimator], right or misleading (swapped, and
/// at times none), by both explorers, under both bounding protocols, in
/// both senses: the estimates are asked for, the optimum is the same, and
/// the order of the branchings depends on the estimates in at least one
/// case of each explorer

void test_best_estimate( void )
{
 std::cout << "best-estimate with the estimates of the relaxation"
           << std::endl;
 std::map< std::tuple< bool , int , bool , int > ,
           std::vector< double > > order;
 for( const char * cfg : { "InnerBSCfg-estimate.txt" ,
                           "InnerBSCfg-wrong-estimate.txt" } )
  for( int t : { int( BranchAndXSolver::OwnExplorer ) ,
                 int( BranchAndXSolver::SchemeExplorer ) } )
   for( bool max : { false , true } )
    for( int p = 0 ; p < 2 ; ++p ) {
     auto inst = make( max ? 11 : 7 , max );
     auto bnx = new_bnx( cfg );
     set_int( bnx , "intTreeExplorer" , t );
     set_int( bnx , "intSolveMethod" , BranchAndXSolver::BestEstimate );
     set_int( bnx , "intBoundingProtocol" , p );
     inst.block->register_Solver( bnx );
     const int before = BoxEstimate::n_estimates;
     const bool wrong = std::string( cfg ).find( "wrong" ) !=
                        std::string::npos;
     const std::string name = std::string( wrong ? "wrong" : "right" ) +
                              " estimates, " +
                              ( t ? "scheme, " : "own, " ) +
                              ( max ? "max, " : "min, " ) +
                              ( p ? "lazy" : "eager" );
     BoxRelaxation::trace.clear();
     solve_and_check( bnx , inst , name );
     check( BoxEstimate::n_estimates > before ,
            name + ": no estimate asked for" );
     order[ { wrong , t , max , p } ] = BoxRelaxation::trace;
     destroy( inst );
     }

 for( int t : { int( BranchAndXSolver::OwnExplorer ) ,
                int( BranchAndXSolver::SchemeExplorer ) } ) {
  bool differ = false;
  for( bool max : { false , true } )
   for( int p = 0 ; p < 2 ; ++p )
    differ |= order[ { false , t , max , p } ] !=
              order[ { true , t , max , p } ];
  check( differ , std::string( t ? "scheme" : "own" ) +
         ": the order does not depend on the estimates" );
  }
 }

/*--------------------------------------------------------------------------*/
/// Usable partial results [see BoxUnresolved] must not stop exploration:
/// every strategy under both bounding protocols, both senses, and a
/// retained tree, whose unchanged re-solve reuses the completed search

void test_usable_partial_results( void )
{
 std::cout << "nodes with usable partial relaxations" << std::endl;
 const char * method[] = { "DFS" , "BFS" , "BestFS" , "BestFSDive" ,
                          "BestEstimate" };
 bool some = false;
 for( bool max : { false , true } )
  for( int m = 0 ; m < 5 ; ++m )
   for( int p = 0 ; p < 2 ; ++p ) {
    auto inst = make( max ? 11 : 7 , max );
    auto bnx = new_bnx( "InnerBSCfg-unresolved.txt" );
    set_int( bnx , "intSolveMethod" , m );
    set_int( bnx , "intBoundingProtocol" , p );
    inst.block->register_Solver( bnx );
    solve_and_check_usable_partial(
      bnx , inst ,
      std::string( "usable partial, " ) + ( max ? "max, " : "min, " ) +
	method[ m ] + ( p ? ", lazy" : ", eager" ) );
    some |= BoxUnresolved::n_partial > 0;
    destroy( inst );
    }
 check( some , "no partial result exercised" );

 auto inst = make( 7 , false );
 auto bnx = new_bnx( "InnerBSCfg-unresolved.txt" );
 set_int( bnx , "intReoptimize" , 1 );
 inst.block->register_Solver( bnx );
 solve_and_check_usable_partial( bnx , inst ,
				 "usable partial, retained tree" );
 solve_and_check( bnx , inst , "usable partial, unchanged re-solve" );
 destroy( inst );
 }

/*--------------------------------------------------------------------------*/
/// the rounding heuristic gives the incumbent, whose solution is kept

void test_heuristic( void )
{
 std::cout << "relaxation and rounding heuristic" << std::endl;
 for( bool max : { false , true } ) {
  auto inst = make( 13 , max );
  auto bnx = new_bnx( "InnerBSCfg-rounding.txt" );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , max ? "rounding, max" : "rounding, min" );
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/
/// an empty box, and a box with no integer point whose relaxation is not
/// empty: the problem is infeasible, and the bounds say so

void test_infeasible( void )
{
 std::cout << "infeasible boxes" << std::endl;
 for( int kind = 0 ; kind < 2 ; ++kind )
  for( bool max : { false , true } ) {
   Instance inst;
   inst.data = random_data( 7 , max );
   inst.max = max;
   if( kind == 0 )
    inst.data[ 2 ].l = 1 , inst.data[ 2 ].u = 0;
   else
    inst.data[ 2 ].l = 0.2 , inst.data[ 2 ].u = 0.8;
   build( inst );
   auto bnx = new_bnx();
   inst.block->register_Solver( bnx );
   const std::string name = std::string( kind ? "no integer point" :
                                         "empty box" ) + ( max ? ", max" :
                                                           ", min" );
   int status = Solver::kError;
   try {
    status = bnx->compute();
    }
   catch( std::exception & e ) {
    check( false , name + ": compute() threw " + e.what() );
    }
   const double worst = max ? - INF : INF;
   std::cout << std::left << std::setw( 40 ) << name << std::right
             << " status " << status << " lb " << bnx->get_lb() << " ub "
             << bnx->get_ub() << std::endl;
   check( status == Solver::kInfeasible , name + ": status " +
          std::to_string( status ) + ", not kInfeasible" );
   check( bnx->get_var_value() == worst , name + ": finite value" );
   // infeasibility is proven, so both bounds are the "optimum"
   check( ( bnx->get_lb() == worst ) && ( bnx->get_ub() == worst ) ,
          name + ": the bounds are not both the infinity of the sense" );
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/
/// the race of strategies [see vintBnXRace] before a scheme, by every
/// strategy as the racer and with a race short enough to leave the scheme
/// nodes to explore, in both senses; one worker only, hence one racer [see
/// test_tree_explorer()]

void test_race( void )
{
 std::cout << "the race of strategies" << std::endl;
 const char * method[] = { "DFS" , "BFS" , "BestFS" , "BestFSDive" ,
                          "BestEstimate" };
 for( const std::string t : { "sequential" , "shared" , "selfsplit" } )
  for( bool max : { false , true } )
   for( int m = 0 ; m < 5 ; ++m ) {
    auto inst = make( max ? 11 : 7 , max );
    auto bnx = new_bnx();
    set_int( bnx , "intTreeExplorer" , BranchAndXSolver::SchemeExplorer );
    set_str( bnx , "strBnXScheme" , t );
    bnx->set_par( BranchAndXSolver::vintBnXRace ,
                  std::vector< int >{ m , BranchAndXSolver::BestFS } );
    set_int( bnx , "intBnXRaceNodes" , 3 );
    inst.block->register_Solver( bnx );
    solve_and_check( bnx , inst , "race " + t + ", " + method[ m ] +
                     ( max ? ", max" : ", min" ) );
    destroy( inst );
    }
 }

/*--------------------------------------------------------------------------*/
/// a cutoff (dblUpCutOff when minimizing, dblLwCutOff when maximizing) is the
/// incumbent that the exploration starts from: one worse than the optimum
/// leaves it found, with no more nodes than without it, one better than the
/// optimum ends in kCutOff with no solution and the cutoff as the bound, and
/// back to no cutoff the same Solver finds the optimum again; by the own
/// exploration and by that of the schemes

void test_cutoff( void )
{
 std::cout << "cutoff" << std::endl;
 for( bool pb : { false , true } )
  for( bool max : { false , true } ) {
   const std::string name = std::string( pb ? "scheme" : "own" ) +
                            ( max ? ", max" : ", min" );
   const std::string par = max ? "dblLwCutOff" : "dblUpCutOff";
   const double none = max ? - INF : INF;
   auto inst = make( max ? 11 : 7 , max );
   const double opt = closed_form( inst.data , inst.max );
   auto bnx = new_bnx();
   // the own exploration retains its tree, which a change of the cutoff
   // has to discard
   if( pb )
    set_int( bnx , "intTreeExplorer" , BranchAndXSolver::SchemeExplorer );
   else
    set_int( bnx , "intReoptimize" , 1 );
   inst.block->register_Solver( bnx );
   auto bx = static_cast< BranchAndXSolver * >( bnx );

   solve_and_check( bnx , inst , name + ", no cutoff" );
   const auto nodes = bx->get_evaluated_nodes();

   bnx->set_par( bnx->dbl_par_str2idx( par ) , max ? opt - 1 : opt + 1 );
   solve_and_check( bnx , inst , name + ", cutoff worse than optimum" );
   check( bx->get_evaluated_nodes() <= nodes ,
          name + ": more nodes with the cutoff than without" );

   const double cut = max ? opt + 1 : opt - 1;
   bnx->set_par( bnx->dbl_par_str2idx( par ) , cut );
   int status = Solver::kError;
   try {
    status = bnx->compute();
    }
   catch( std::exception & e ) {
    check( false , name + ": compute() threw " + e.what() );
    }
   const double bound = max ? bnx->get_ub() : bnx->get_lb();
   std::cout << std::left << std::setw( 40 )
             << name + ", cutoff better than optimum" << std::right
             << " status " << status << " bound " << bound << std::endl;
   check( status == Solver::kCutOff , name + ": status " +
          std::to_string( status ) + ", not kCutOff" );
   check( bnx->get_var_value() == none , name + ": a solution beyond the "
          "cutoff" );
   check( bound == cut , name + ": the bound is not the cutoff" );

   bnx->set_par( bnx->dbl_par_str2idx( par ) , none );
   solve_and_check( bnx , inst , name + ", cutoff removed" );
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/
/// a BlockSolverConfig of a heuristic alone, with no RelaxationSolver to
/// branch, is refused with std::logic_error, rather than crashing

void test_heuristics_only( void )
{
 std::cout << "heuristics only" << std::endl;
 for( bool max : { false , true } ) {
  auto inst = make( 13 , max );
  auto bnx = new_bnx( "InnerBSCfg-heuristic-only.txt" );
  inst.block->register_Solver( bnx );
  bool refused = false;
  try {
   bnx->compute();
   }
  catch( std::logic_error & ) {
   refused = true;
   }
  catch( std::exception & e ) {
   check( false , std::string( "heuristics only: compute() threw " ) +
	  e.what() );
   }
  check( refused , "heuristics only: not refused" );
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/
/// a leaf, of which the brancher gives no Change, bounds the region it
/// closes: its bound, 5e-7 below its value, is that of the solve, under both
/// bounding protocols

void test_leaf_bound( void )
{
 std::cout << "bound of the leaves" << std::endl;
 for( bool max : { false , true } )
  for( int protocol : { 0 , 1 } ) {
   auto inst = make( 13 , max );
   const double opt = closed_form( inst.data , inst.max );
   auto bnx = new_bnx( "InnerBSCfg-leaf-below.txt" );
   set_int( bnx , "intBoundingProtocol" , protocol );
   set_int( bnx , "intSolveMethod" , BranchAndXSolver::BestFS );
   bnx->set_par( Solver::dblAbsAcc , 1e-6 );
   inst.block->register_Solver( bnx );
   const int status = bnx->compute();
   const double v = bnx->get_var_value();
   const double bound = max ? bnx->get_ub() : bnx->get_lb();
   const double gap = max ? bound - opt : opt - bound;
   check( status == Solver::kOK , "leaf bound: status " +
	  std::to_string( status ) );
   check( std::abs( v - opt ) <= 1e-9 * std::max( 1.0 , std::abs( opt ) ) ,
	  "leaf bound: wrong value" );
   check( ( gap >= 4e-7 ) && ( gap <= 2e-6 ) ,
	  "leaf bound: the bound of the leaves is lost, gap " +
	  std::to_string( gap ) );
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/
/// a root whose relaxation is already integer: solved at the root, which
/// a budget of a single node is enough for

void test_integral_root( void )
{
 std::cout << "integer root" << std::endl;
 for( int nodes : { 0 , 1 } ) {
  Instance inst;
  inst.data = random_data( 7 , false );
  // the unconstrained optimum of each coordinate is an integer in the box
  for( auto & d : inst.data )
   d.b = - 2 * d.q * std::ceil( d.l );
  build( inst );
  auto bnx = new_bnx();
  set_int( bnx , "intMaxNodes" , nodes );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , std::string( "integer root, " ) +
                   ( nodes ? "one node" : "no node limit" ) );
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/
/// Every evaluated serial node has one CSV row, including roots and nodes
/// whose evaluation returns before branching (infeasibility, stop or error);
/// the root has no move, and each move has at least one arc.
void test_tree_log( void )
{
 std::cout << "per-node CSV log" << std::endl;
 for( int protocol = 0 ; protocol < 2 ; ++protocol )
  for( int kind = 0 ; kind < 6 ; ++kind ) {
   std::ostringstream log;
   Instance inst;
   inst.data = random_data( 7 , false );
   if( kind == 0 )
    for( auto & d : inst.data )
     d.b = -2 * d.q * std::ceil( d.l );
   if( kind == 1 )
    inst.data[ 2 ].l = 1 , inst.data[ 2 ].u = 0;
   build( inst );
   BoxLogFailure::fail_at = kind == 4 ? 1 : 2;
   auto bnx = new_bnx( kind >= 4   ? "InnerBSCfg-log-failure.txt"
		       : kind == 3 ? "InnerBSCfg-unresolved.txt"
				   : "InnerBSCfg.txt" );
   set_int( bnx , "intBoundingProtocol" , protocol );
   bnx->set_log( &log );
   inst.block->register_Solver( bnx );
   const int status = bnx->compute();
   const std::string tag = "CSV protocol " + std::to_string( protocol ) +
			   " case " + std::to_string( kind );
   if( kind >= 4 )
    check( status == Solver::kError , tag + ": no injected failure" );
   else if( kind == 1 )
    check( status == Solver::kInfeasible , tag + ": not infeasible" );
   else
    check( status == Solver::kOK , tag + ": solve failed" );
   std::istringstream input( log.str() );
   std::string line;
   long rows = 0;
   while( std::getline( input , line ) ) {
    if( line.empty() || line[ 0 ] < '0' || line[ 0 ] > '9' )
     continue;
    check( std::count( line.begin() , line.end() , ',' ) == 12 ,
	   tag + ": wrong CSV column count" );
    std::vector< std::string > field;
    std::istringstream cells( line );
    for( std::string c ; std::getline( cells , c , ',' ) ; )
     field.push_back( c );
    if( field.size() != 13 )
     continue;
    const long moves = std::stol( field[ 10 ] );
    const long arcs = std::stol( field[ 11 ] );
    check( arcs >= moves && ( moves > 0 || arcs == 0 ) ,
	   tag + ": a move without arcs" );
    if( rows++ == 0 ) {
     check( field[ 1 ] == "0" && field[ 2 ] == "-1" && field[ 3 ] == "0" ,
	    tag + ": first row is not the root" );
     check( moves == 0 , tag + ": the root has a move" );
     if( kind == 1 )
      check( field[ 9 ] == "1" , tag + ": infeasible root not marked" );
     }
    }
   const auto evaluated =
     dynamic_cast< BranchAndXSolver * >( bnx )->get_evaluated_nodes();
   check( rows > 0 && rows == evaluated ,
	  tag + ": CSV rows differ from evaluated nodes" );
   if( kind == 0 || kind == 1 || kind == 4 )
    check( rows == 1 , tag + ": expected only the root" );
   if( kind == 5 )
    check( rows == 2 , tag + ": failing child not logged" );
   check( log.str().find( "[BranchAndXSolver] nodes_evaluated=" +
			  std::to_string( evaluated ) ) != std::string::npos ,
	  tag + ": missing summary" );
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/
/// the statistics of the explorations on the log with intLogVerb >= 1 [see
/// BranchAndXSolver::ExploreStats]: one line for the serial exploration,
/// otherwise one per worker and one for all of them, whose nodes, with
/// those of the ramp-up of the parallel depth-first exploration, are those
/// evaluated; none with intLogVerb 0

void test_worker_stats( void )
{
 std::cout << "statistics of the explorations on the log" << std::endl;
 // the value of key= in line, -1 if there is none
 const auto value = []( const std::string & line , const std::string & key ) {
  const auto at = line.find( " " + key + "=" );
  if( at == std::string::npos )
   return( -1.0 );
  return( std::stod( line.substr( at + key.size() + 2 ) ) );
  };
 for( int kind = 0 ; kind < 4 ; ++kind ) {
  // serial, parallel depth-first, scheme stealing, serial with no stats
  const int K = ( kind == 1 || kind == 2 ) ? 2 : 1;
  const std::string tag = "stats " + std::string(
   kind == 0 ? "serial" : kind == 1 ? "parallel DFS" :
   kind == 2 ? "scheme stealing" : "intLogVerb 0" );
  auto inst = make_copyable( 7 , false , 10 );
  auto bnx = new_bnx();
  if( kind == 1 )
   set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
  if( kind == 2 ) {
   set_int( bnx , "intTreeExplorer" , BranchAndXSolver::SchemeExplorer );
   set_str( bnx , "strBnXScheme" , "stealing" );
   }
  set_int( bnx , "intMaxThread" , K );
  set_int( bnx , "intLogVerb" , kind == 3 ? 0 : 1 );
  std::ostringstream log;
  bnx->set_log( &log );
  inst.block->register_Solver( bnx );
  check( bnx->compute() == Solver::kOK , tag + ": solve failed" );
  const long evaluated =
   static_cast< BranchAndXSolver * >( bnx )->get_evaluated_nodes();
  std::istringstream input( log.str() );
  long serial = -1 , ramp = 0 , workers = 0 , sum = 0 , total = -1;
  for( std::string line ; std::getline( input , line ) ; ) {
   if( line.rfind( "[BranchAndXSolver] stats " , 0 ) != 0 )
    continue;
   std::cout << "  " << line << std::endl;
   const long nodes = long( value( line , "nodes" ) );
   check( nodes >= 0 && value( line , "iters" ) >= 0 &&
          value( line , "moves" ) >= 0 && value( line , "changes" ) >=
          value( line , "moves" ) , tag + ": wrong counts" );
   if( line.find( " stats serial " ) != std::string::npos )
    serial = nodes;
   else if( line.find( " stats ramp_up " ) != std::string::npos )
    ramp = nodes;
   else if( line.find( " stats worker=" ) != std::string::npos ) {
    ++workers;
    sum += nodes;
    }
   else if( line.find( " stats workers=" ) != std::string::npos ) {
    total = nodes;
    check( long( value( line , "workers" ) ) == K ,
           tag + ": wrong number of workers" );
    }
   }
  if( kind == 3 )
   check( serial < 0 && workers == 0 && total < 0 ,
          tag + ": statistics with intLogVerb 0" );
  else if( kind == 0 )
   check( serial == evaluated , tag + ": " + std::to_string( serial ) +
          " nodes, " + std::to_string( evaluated ) + " evaluated" );
  else {
   check( workers == K , tag + ": " + std::to_string( workers ) +
          " worker lines" );
   check( total == sum , tag + ": the total is not the sum" );
   check( ramp + sum == evaluated , tag + ": " + std::to_string( ramp ) +
          " + " + std::to_string( sum ) + " nodes, " +
          std::to_string( evaluated ) + " evaluated" );
   }
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/
/// a node budget and a time budget that stop the enumeration

void test_bad_certificates()
{
 for( int mode : { 0 , 1 , 2 } )
  for( bool max : { false , true } )
   for( int protocol : { 0 , 1 } )
    for( int threads : { 1 , 2 } ) {
     Instance inst;
     inst.max = max;
     inst.data = { { 0.0 , 2.0 , max ? -1.0 : 1.0 , 0.0 } };
     build( inst );
     BoxBadCertificate::mode = mode;
     auto bnx = new_bnx( "InnerBSCfg-bad-certificate.txt" );
     set_int( bnx , "intBoundingProtocol" , protocol );
     set_int( bnx , "intMaxThread" , threads );
     inst.block->register_Solver( bnx );
     check(
       bnx->compute() == Solver::kError ,
       "certificate: NaN/infinite/contradictory bound falsely fenced node" );
     check( ! bnx->has_var_solution() ,
	    "certificate: invalid result was published as an incumbent" );
     destroy( inst );
     }
 }

void test_bound_only_partial_results()
{
 for( int first : std::vector< int >{ Solver::kStopTime , Solver::kStopIter ,
				      Solver::kLowPrecision , Solver::kCutOff ,
				      Solver::kError - 1 } )
  for( int second : std::vector< int >{ Solver::kStopTime , Solver::kStopIter ,
					Solver::kLowPrecision ,
					Solver::kCutOff ,
					Solver::kError - 1 } )
   for( int threads : { 1 , 2 } ) {
 BoxConstantPartial::result = first;
 BoxStrongPartial::result = second;
 Instance inst;inst.data={{0.0,2.0,1.0,-1.0}};build(inst);
 auto bnx=new_bnx("InnerBSCfg-parallel-partial.txt");
 set_int(bnx,"intBoundingProtocol",1);
 set_int(bnx,"intThreadForDifferentSolvers",threads);
 inst.block->register_Solver(bnx);
 // These bound-only mocks have no solution for branching. Keep the first
 // unresolved status without assigning priority to the second solver.
 const int expected = first == Solver::kCutOff ? Solver::kLowPrecision : first;
 check(bnx->compute()==expected,"bound-only result: first status was lost");
 check(std::abs(bnx->get_lb()+0.25)<1e-12 && bnx->get_ub()==0,
       "parallel reduction: later partial bound/incumbent discarded");
 destroy(inst);
 }
 BoxConstantPartial::result = BoxStrongPartial::result = Solver::kStopTime;
}

void test_large_finite_incumbent()
{
 for( bool max : { false , true } ) {
  Instance inst;
  inst.max = max;
  const double expected = max ? -1e201 : 1e201;
  inst.data = { { 1 , 1 , expected , 0 } };
  build( inst );
  auto bnx = new_bnx();
  inst.block->register_Solver( bnx );
  check( bnx->compute() == Solver::kOK ,
	 "large finite objective: solve failed" );
  check( bnx->has_var_solution() ,
	 "large finite objective: incumbent discarded" );
  check( std::abs( bnx->get_var_value() / expected - 1 ) < 1e-12 ,
	 "large finite objective: incorrect incumbent" );
  destroy( inst );
  }
 }


void test_numeric_closure_bound()
{
 for(bool max:{false,true}) for(int protocol:{0,1}) for(int threads:{1,2}) {
  Instance inst;inst.max=max;inst.data={{0.0,2.0,max?-1.0:1.0,0.0}};build(inst);
  auto bnx=new_bnx("InnerBSCfg-near-bound.txt");
  set_int(bnx,"intBoundingProtocol",protocol);set_int(bnx,"intMaxThread",threads);
  set_int(bnx,"intSolveMethod",BranchAndXSolver::BestFS);bnx->set_par(Solver::dblAbsAcc,1e-6);
  inst.block->register_Solver(bnx);
  for(int repeat=0;repeat<2;++repeat) {
   check(bnx->compute()==Solver::kOK,"numeric closure: failed");
   check(std::abs(bnx->get_lb()-(max?0:-5e-7))<1e-12 &&
         std::abs(bnx->get_ub()-(max?5e-7:0))<1e-12,
         "numeric closure: calculated certificate replaced by incumbent");
  }
  destroy(inst);
 }
}

void test_infinite_bound()
{
 for( bool max : { false , true } )
  for( int protocol : { 0 , 1 } )
   for( int threads : { 1 , 2 } )
    for( int method : { BranchAndXSolver::BestFS , BranchAndXSolver::DFS } ) {
     // the parallel depth-first search copies the Block for its workers
     // before the root, and the Block of these tests gives no copy
     if( ( threads > 1 ) && ( method == BranchAndXSolver::DFS ) )
      continue;
     Instance inst;
     inst.max = max;
     inst.data = { { 0.0 , 2.0 , max ? -1.0 : 1.0 , 0.0 } };
     build( inst );
     auto bnx = new_bnx( "InnerBSCfg-infinite-bound.txt" );
     set_int( bnx , "intBoundingProtocol" , protocol );
     set_int( bnx , "intMaxThread" , threads );
     set_int( bnx , "intSolveMethod" , method );
     inst.block->register_Solver( bnx );
     check( bnx->compute() == Solver::kInfeasible ,
	    "infinite bound: the root is not found infeasible" );
     check( static_cast< BranchAndXSolver * >( bnx )->get_evaluated_nodes()
	    == 1 ,
	    "infinite bound: the root is branched" );
     destroy( inst );
     }
 }

/// a relaxation returning kInfeasible with no bound and no solution proves
/// nothing: whether at the root or below it, the solve ends with kError
/// rather than finding the node empty, or beyond the incumbent, in the
/// serial explorations and in the branch-and-bound of the schemes, which then
/// gives no bound

void test_no_proof()
{
 std::cout << "kInfeasible with no bound" << std::endl;
 for( bool max : { false , true } )
  for( int root : { 0 , 1 } )
   for( int protocol : { 0 , 1 } )
    for( const std::string & scheme : { "" , "sequential" , "shared" } ) {
     Instance inst;
     inst.max = max;
     inst.data = random_data( 7 , max , 3 );
     build( inst );
     BoxNoProof::root_calls = root;
     auto bnx = new_bnx( "InnerBSCfg-no-proof.txt" );
     set_int( bnx , "intBoundingProtocol" , protocol );
     set_int( bnx , "intSolveMethod" , BranchAndXSolver::BestFS );
     set_int( bnx , "intMaxThread" , 1 );
     if( ! scheme.empty() ) {
      set_int( bnx , "intTreeExplorer" , BranchAndXSolver::SchemeExplorer );
      set_str( bnx , "strBnXScheme" , scheme );
      }
     inst.block->register_Solver( bnx );
     const std::string tag = std::string( "no proof, " ) +
                             ( max ? "max" : "min" ) +
                             ( root ? ", below the root" : ", root" ) +
                             ( protocol ? ", lazy" : ", eager" ) +
                             ( scheme.empty() ? ", own" : ", " + scheme );
     check( bnx->compute() == Solver::kError , tag + ": not kError" );
     if( ! scheme.empty() )
      check( max ? bnx->get_ub() == INF : bnx->get_lb() == -INF ,
             tag + ": a bound is given" );
     destroy( inst );
     }
 BoxNoProof::root_calls = 0;
 }

void test_partial_results()
{
 for( int status : { Solver::kStopIter , Solver::kStopTime ,
		     Solver::kLowPrecision , Solver::kCutOff } )
  for( bool max : { false , true } )
   for( int protocol : { 0 , 1 } )
    for( int retain : { 0 , 1 } )
     for( int threads : { 1 , 2 } ) {
      Instance inst;
      inst.max = max;
      inst.data = { { 0.0 , 2.0 , max ? -1.0 : 1.0 , max ? 1.0 : -1.0 } };
      build( inst );
      BoxPartial::result = status;
      BoxPartial::stop = true;
      BoxPartial::n_certified = 0;
      auto bnx = new_bnx( "InnerBSCfg-partial.txt" );
      set_int( bnx , "intBoundingProtocol" , protocol );
      set_int( bnx , "intReoptimize" , retain );
      set_int( bnx , "intMaxThread" , threads );
      inst.block->register_Solver( bnx );
      solve_and_check( bnx , inst , "usable partial result" );
      check( BoxPartial::n_certified > 0 ,
	     "partial result: no advanced inner computation certified" );
      BoxPartial::stop = false;
      solve_and_check( bnx , inst , "usable partial result, unchanged solve" );
      destroy( inst );
      }
 }

void test_partial_status_range()
{
 for( int status :
      std::vector< int >{ Solver::kOK , Solver::kStopIter , Solver::kStopTime ,
			  Solver::kCutOff , Solver::kError - 1 ,
			  Solver::kError ,
			  Solver::kBlockLocked , Solver::kLowPrecision } )
  for( bool max : { false , true } )
   for( int protocol : { 0 , 1 } )
    for( int retain : { 0 , 1 } ) {
     Instance inst;
     inst.max = max;
     inst.data = { { 0.0 , 2.0 , max ? -1.0 : 1.0 , max ? 1.0 : -1.0 } };
     build( inst );
     BoxPartial::result = status;
     BoxPartial::stop = true;
     BoxPartial::certify_partial = false;
     BoxPartial::n_branch = 0;
     auto bnx = new_bnx( "InnerBSCfg-partial.txt" );
     set_int( bnx , "intBoundingProtocol" , protocol );
     set_int( bnx , "intReoptimize" , retain );
     inst.block->register_Solver( bnx );
     if( status >= Solver::kOK && status < Solver::kError ) {
      solve_and_check( bnx , inst , "status in [kOK, kError)" );
      check( BoxPartial::n_branch > 0 ,
	     "status in [kOK, kError): no branching" );
      }
     else {
      check( bnx->compute() == status , "status outside range: was ignored" );
      check( BoxPartial::n_branch == 0 ,
	     "status outside range: branch() called" );
      if( status == Solver::kLowPrecision )
       check( bnx->has_var_solution() && std::isfinite( bnx->get_lb() ) &&
		std::isfinite( bnx->get_ub() ) ,
	      "kLowPrecision: valid values were discarded" );
      else
       check( ! bnx->has_var_solution() ,
	      "error result: incumbent published" );
      }
     BoxPartial::certify_partial = true;
     solve_and_check( bnx , inst , "status range, repeat or resume" );
     destroy( inst );
     }
 }

void test_missing_partial_bound()
{
 for( int status : std::vector< int >{ Solver::kStopIter , Solver::kStopTime ,
				       Solver::kLowPrecision ,
				       Solver::kCutOff ,
				       Solver::kError - 1 } )
  for( bool max : { false , true } )
   for( int protocol : { 0 , 1 } )
    for( int retain : { 0 , 1 } ) {
     Instance inst;
     inst.max = max;
     inst.data = { { 0.0 , 2.0 , max ? -1.0 : 1.0 , max ? 1.0 : -1.0 } };
     build( inst );
     BoxPartial::result = status;
     BoxPartial::stop = true;
     BoxPartial::bound_available = false;
     auto bnx = new_bnx( "InnerBSCfg-partial.txt" );
     set_int( bnx , "intBoundingProtocol" , protocol );
     set_int( bnx , "intReoptimize" , retain );
     inst.block->register_Solver( bnx );
     const int expected =
       status == Solver::kCutOff ? Solver::kLowPrecision : status;
     check( bnx->compute() == expected ,
	    "partial without a bound: falsely reported a completed search" );
     check( bnx->has_var_solution() ,
	    "partial without a bound: incumbent lost" );
     check( max ? bnx->get_ub() == INF : bnx->get_lb() == -INF ,
	    "partial without a bound: falsely claimed a finite certificate" );
     BoxPartial::bound_available = true;
     solve_and_check( bnx , inst , "partial without a bound, resume" );
     destroy( inst );
     }
 }

void test_partial_child_without_solution()
{
 for( bool max : { false , true } )
  for( int protocol : { 0 , 1 } )
   for( int retain : { 0 , 1 } ) {
    Instance inst;
    inst.max = max;
    inst.data = { { 0.0 , 2.0 , max ? -1.0 : 1.0 , max ? 1.0 : -1.0 } };
    build( inst );
    BoxPartial::result = Solver::kStopIter;
    BoxPartial::stop = true;
    BoxPartial::root_only = true;
    auto bnx = new_bnx( "InnerBSCfg-partial.txt" );
    set_int( bnx , "intBoundingProtocol" , protocol );
    set_int( bnx , "intReoptimize" , retain );
    inst.block->register_Solver( bnx );
    solve_and_check_stop( bnx , inst , Solver::kStopIter ,
			  "partial child without a branching solution" );
    BoxPartial::root_only = false;
    solve_and_check( bnx , inst , "partial child, resume" );
    destroy( inst );
    }
 }

void test_mixed_partial_results()
{
 class ReorderedSolver : public BranchAndXSolver
 {
  public:
  void reverse_relaxations() {
   std::reverse( f_RelaxationSolvers.begin() , f_RelaxationSolvers.end() );
   }
  };
 // Exercise both raw recoverable statuses and wrappers that normalize an
 // advanced inner result to kOK. In particular, do not hide the parallel
 // reduction's range checks behind BoxPartial::certify_partial.
 for( int status : std::vector< int >{ Solver::kStopIter , Solver::kStopTime ,
				       Solver::kLowPrecision ,
				       Solver::kCutOff ,
				       Solver::kError - 1 } )
  for( bool certified : { false , true } )
   for( int protocol : { 0 , 1 } )
    for( int threads : { 1 , 2 } )
     for( bool reverse : { false , true } ) {
      Instance inst;
      inst.data = { { 0.0 , 2.0 , 1.0 , -1.0 } };
      build( inst );
      BoxConstantPartial::result = Solver::kStopTime;
      BoxStrongPartial::result = Solver::kLowPrecision;
      BoxPartial::result = status;
      BoxPartial::stop = true;
      BoxPartial::certify_partial = certified;
      BoxPartial::n_branch = 0;
      auto bnx = new ReorderedSolver;
      bnx->set_par(
	bnx->str_par_str2idx( "strNameOfBlockSolverConfigurationFile" ) ,
	"InnerBSCfg-mixed-partial.txt" );
      set_int( bnx , "intThreadForDifferentSolvers" , threads );
      set_int( bnx , "intBoundingProtocol" , protocol );
      inst.block->register_Solver( bnx );
      if( reverse )
       bnx->reverse_relaxations();
      const std::string tag = "mixed partial status " +
			      std::to_string( status ) +
			      ( certified ? ", normalized" : ", raw" ) +
			      ( protocol ? ", lazy" : ", eager" ) +
			      ", threads=" + std::to_string( threads ) +
			      ( reverse ? ", reversed" : ", original" );
      if( certified || status != Solver::kLowPrecision ) {
       solve_and_check( bnx , inst , tag );
       check( bnx->get_evaluated_nodes() > 1 && BoxPartial::n_branch > 0 ,
	      tag + ": no children evaluated or branching performed" );
       }
      else {
       // Every solver is unresolved. The first status is reported, and the
       // finite values remain available without branching on kLowPrecision.
       solve_and_check_stop(
	 bnx , inst , reverse ? Solver::kLowPrecision : Solver::kStopTime ,
	 tag );
       check( BoxPartial::n_branch == 0 ,
	      tag + ": branched on kLowPrecision" );
       check( std::abs( bnx->get_lb() + 0.25 ) < tol && bnx->get_ub() == 0 ,
	      tag + ": partial bound or incumbent discarded" );
       }
      destroy( inst );
      }
 BoxConstantPartial::result = BoxStrongPartial::result = Solver::kStopTime;
 BoxPartial::certify_partial = true;
 }

/*--------------------------------------------------------------------------*/
/// what the BranchAndXSolver reads: the kinds read by any of its
/// RelaxationSolver, eVariableOp only if each of them that reads the deletion
/// of Variable reads it

void test_concerned_columns( void )
{
 std::cout << "columns whole" << std::endl;
 using M = Modification;
 const std::vector< std::tuple< std::string , M::ModConcern , bool > >
  cases = { { "InnerBSCfg.txt" , M::eModAnything , false } ,
	    { "InnerBSCfg-columns.txt" , M::eModAbst | M::eModPhys , true } ,
	    { "InnerBSCfg-columns-mixed.txt" , M::eModAnything , false } };
 for( const auto & [ cfg , kinds , whole ] : cases ) {
  auto inst = make( 3 , false );
  auto bnx = new_bnx( cfg );
  inst.block->register_Solver( bnx );
  const auto c = bnx->concerned_by();
  check( ( c & M::eModAll ) == kinds , cfg + ": wrong kinds read" );
  check( bool( c & M::eVariableOp ) == whole , cfg + ": wrong eVariableOp" );
  check( inst.block->variable_ops_taken_whole() == whole ,
	 cfg + ": wrong Block::variable_ops_taken_whole()" );
  inst.block->unregister_Solver( bnx );
  delete bnx;
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/

void test_limits( void )
{
 std::cout << "node and time limits" << std::endl;
 // the next compute() goes on, nothing having changed, once the budget is
 // lifted, from the frontier of the stopped solve, retained tree or not
 // [see intReoptimize]
 for( int reopt : { 0 , 1 } )
  for( bool max : { false , true } ) {
   const std::string tag = std::string( max ? ", max" : ", min" ) +
                           ( reopt ? ", retained tree" : "" );
   auto inst = make( 7 , max );
   auto bnx = new_bnx();
   set_int( bnx , "intMaxNodes" , 2 );
   set_int( bnx , "intReoptimize" , reopt );
   inst.block->register_Solver( bnx );
   solve_and_check_stop( bnx , inst , Solver::kStopIter , "two nodes" + tag );
   set_int( bnx , "intMaxNodes" , 0 );
   solve_and_check( bnx , inst , "no node limit" + tag );
   destroy( inst );
   }

 for( bool max : { false , true } ) {
  const std::string tag = max ? ", max" : ", min";
  auto inst = make( 7 , max );
  auto bnx = new_bnx();
  const auto t = bnx->dbl_par_str2idx( "dblMaxTime" );
  bnx->set_par( t , 0.0 );
  inst.block->register_Solver( bnx );
  solve_and_check_stop( bnx , inst , Solver::kStopTime , "no time" + tag );
  bnx->set_par( t , INF );
  solve_and_check( bnx , inst , "no time limit" + tag );
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/
/// the States of the RelaxationSolver given back at the father of a node
/// [see intNodeState]: the same nodes and the same optimum as without them,
/// and each State given back at the box it was taken at, by every strategy
/// under both bounding protocols and by the parallel depth-first
/// exploration, whose workers have States taken by the others

void test_node_state( void )
{
 std::cout << "States of the nodes" << std::endl;
 const char * method[] = { "DFS" , "BFS" , "BestFS" , "BestFSDive" ,
                          "BestEstimate" };
 const auto reset = []() {
  BoxRelaxation::n_get = 0;
  BoxRelaxation::n_put = 0;
  BoxRelaxation::n_wrong = 0;
  };
 for( int m = 0 ; m < 5 ; ++m )
  for( int p = 0 ; p < 2 ; ++p ) {
   const std::string tag = std::string( "States, " ) + method[ m ] +
                           ( p ? ", lazy" : ", eager" );
   long nodes[ 2 ];
   for( int st : { 0 , 1 } ) {
    auto inst = make( 7 , false );
    auto bnx = new_bnx();
    set_int( bnx , "intSolveMethod" , m );
    set_int( bnx , "intBoundingProtocol" , p );
    set_int( bnx , "intNodeState" , st );
    inst.block->register_Solver( bnx );
    reset();
    solve_and_check( bnx , inst , tag + ( st ? ", on" : ", off" ) );
    nodes[ st ] = static_cast< BranchAndXSolver * >( bnx )
                                                    ->get_evaluated_nodes();
    if( st ) {
     std::cout << "  nodes " << nodes[ st ] << ", States taken "
               << BoxRelaxation::n_get << ", given back "
               << BoxRelaxation::n_put << std::endl;
     check( BoxRelaxation::n_put > 0 , tag + ": no State given back" );
     check( BoxRelaxation::n_wrong == 0 , tag + ": " +
            std::to_string( BoxRelaxation::n_wrong ) +
            " States given back at another node" );
     }
    else
     check( BoxRelaxation::n_get == 0 , tag + ": States taken when off" );
    destroy( inst );
    }
   check( nodes[ 0 ] == nodes[ 1 ] , tag + ": nodes " +
          std::to_string( nodes[ 1 ] ) + " on, " +
          std::to_string( nodes[ 0 ] ) + " off" );
   }

 for( int K : { 2 , 4 } ) {
  const std::string tag = "States, parallel DFS, " + std::to_string( K ) +
                          " workers";
  auto inst = make_copyable( 7 , false , 10 );
  auto bnx = new_bnx();
  set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
  set_int( bnx , "intMaxThread" , K );
  set_int( bnx , "intNodeState" , 1 );
  inst.block->register_Solver( bnx );
  reset();
  solve_and_check( bnx , inst , tag );
  std::cout << "  nodes " << static_cast< BranchAndXSolver * >( bnx )
                                              ->get_evaluated_nodes()
            << ", States taken " << BoxRelaxation::n_get
            << ", given back " << BoxRelaxation::n_put << std::endl;
  check( BoxRelaxation::n_put > 0 , tag + ": no State given back" );
  check( BoxRelaxation::n_wrong == 0 , tag + ": " +
         std::to_string( BoxRelaxation::n_wrong ) +
         " States given back at another node" );
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/
/// a solve stopped by a budget and resumed by the next compute() [see
/// "Stopping and resuming" in BranchAndXSolver.h]: serial to serial (both
/// bounding protocols), serial to parallel with 4 workers, parallel with 4
/// workers to parallel with 2 and to serial, the States of the nodes on and
/// a stop by time; the resumed solve finds the optimum, and the nodes of
/// the stopped solve and of the resumed one add up to about those of a
/// solve from scratch. A change of the Objective in between discards the
/// frontier, and the next solve is that of the new data

void test_resume( void )
{
 std::cout << "a stopped solve resumed" << std::endl;
 const auto nodes = []( Solver * bnx ) {
  return( static_cast< BranchAndXSolver * >( bnx )->get_evaluated_nodes() );
  };
 // the exploration of a solve: strategy, bounding protocol and workers
 struct Run {
  int method , protocol , K;
  };
 const auto set = [ & ]( Solver * bnx , const Run & r ) {
  set_int( bnx , "intSolveMethod" , r.method );
  set_int( bnx , "intBoundingProtocol" , r.protocol );
  set_int( bnx , "intMaxThread" , r.K );
  };
 const auto name = []( const Run & r ) {
  const char * method[] = { "DFS" , "BFS" , "BestFS" , "BestFSDive" ,
                           "BestEstimate" };
  return( std::string( method[ r.method ] ) +
          ( r.protocol ? " lazy" : "" ) +
          ( r.K > 1 ? " K=" + std::to_string( r.K ) : "" ) );
  };
 using BXS = BranchAndXSolver;
 const Run serialBest{ BXS::BestFS , BXS::Eager , 1 };
 const Run serialLazy{ BXS::BestFS , BXS::Lazy , 1 };
 const Run serialDFS{ BXS::DFS , BXS::Eager , 1 };
 const Run par4{ BXS::DFS , BXS::Eager , 4 };
 const Run par2{ BXS::DFS , BXS::Eager , 2 };
 // the solve from scratch, the solve stopped after a third of its nodes
 // and the resumed ones, the last of which has no budget
 const auto chain = [ & ]( const Run & first ,
                           const std::vector< Run > & then ,
                           int states , bool exact ) {
  std::string tag = "resume, " + name( first );
  for( const auto & r : then )
   tag += " -> " + name( r );
  if( states )
   tag += ", States";
  long scratch;
  {
   auto inst = make_copyable( 7 , false , 10 );
   auto bnx = new_bnx();
   set( bnx , first );
   inst.block->register_Solver( bnx );
   solve_and_check( bnx , inst , tag + ", from scratch" );
   scratch = nodes( bnx );
   destroy( inst );
   }
  auto inst = make_copyable( 7 , false , 10 );
  auto bnx = new_bnx();
  set( bnx , first );
  set_int( bnx , "intNodeState" , states );
  set_int( bnx , "intMaxNodes" , std::max( 2L , scratch / 3 ) );
  inst.block->register_Solver( bnx );
  BoxRelaxation::n_wrong = 0;
  solve_and_check_stop( bnx , inst , Solver::kStopIter , tag + ", stopped" );
  long total = nodes( bnx );
  for( std::size_t i = 0 ; i < then.size() ; ++i ) {
   set( bnx , then[ i ] );
   if( i + 1 < then.size() )
    solve_and_check_stop( bnx , inst , Solver::kStopIter ,
                          tag + ", resumed " + std::to_string( i + 1 ) );
   else {
    set_int( bnx , "intMaxNodes" , 0 );
    solve_and_check( bnx , inst , tag + ", resumed" );
    }
   total += nodes( bnx );
   }
  std::cout << "  nodes " << total << " stopped and resumed, " << scratch
            << " from scratch" << std::endl;
  if( exact )
   check( total == scratch , tag + ": " + std::to_string( total ) +
          " nodes, " + std::to_string( scratch ) + " from scratch" );
  else
   check( total <= 2 * scratch + 8 , tag + ": " + std::to_string( total ) +
          " nodes, " + std::to_string( scratch ) + " from scratch" );
  check( BoxRelaxation::n_wrong == 0 , tag + ": States given back at "
         "another node" );
  destroy( inst );
  };

 // the serial ones go on exactly where they stopped
 chain( serialBest , { serialBest } , 0 , true );
 chain( serialLazy , { serialLazy } , 0 , true );
 chain( serialDFS , { serialDFS } , 1 , true );
 chain( serialBest , { par4 } , 0 , false );
 chain( serialLazy , { par4 } , 1 , false );
 chain( par4 , { par4 } , 0 , false );
 chain( par4 , { par2 } , 1 , false );
 chain( par4 , { par2 , serialBest } , 0 , false );
 chain( par4 , { serialLazy } , 0 , false );

 // a stop by time, with a relaxation that takes 2 milliseconds a node,
 // which may interrupt an evaluation; resumed by the other exploration
 for( const Run & r : { serialBest , serialLazy , par4 } ) {
  const std::string tag = "resume, " + name( r ) + ", stopped by time";
  auto inst = make_copyable( 7 , false , 10 );
  auto bnx = new_bnx( "InnerBSCfg-slow.txt" );
  set( bnx , r );
  const auto t = bnx->dbl_par_str2idx( "dblMaxTime" );
  bnx->set_par( t , 0.05 );
  inst.block->register_Solver( bnx );
  BoxSlow::n_cut = 0;
  solve_and_check_stop( bnx , inst , Solver::kStopTime , tag );
  const long stopped = nodes( bnx );
  const int cut = BoxSlow::n_cut;
  bnx->set_par( t , INF );
  set( bnx , r.K > 1 ? serialBest : par4 );
  solve_and_check( bnx , inst , tag + ", resumed" );
  std::cout << "  nodes " << stopped << " stopped (" << cut
            << " interrupted), " << nodes( bnx ) << " resumed" << std::endl;
  destroy( inst );
  }

 // a change in between: the frontier is discarded
 {
  auto inst = make( 7 , false );
  auto bnx = new_bnx();
  set_int( bnx , "intMaxNodes" , 3 );
  inst.block->register_Solver( bnx );
  solve_and_check_stop( bnx , inst , Solver::kStopIter ,
                        "resume, then a change, stopped" );
  for( int i : { 0 , 3 } ) {
   inst.data[ i ].b += 5;
   inst.f->modify_term( i , inst.data[ i ].b , inst.data[ i ].q );
   }
  set_int( bnx , "intMaxNodes" , 0 );
  solve_and_check( bnx , inst , "resume, then a change, solved" );
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/
/// the frontier of a stopped solve written to a file [see
/// strCheckpointFile], out of which a new BranchAndXSolver on another Block
/// with the same data goes on [see strRestartFile] by another exploration
/// or with another number of workers, finding the optimum, in both senses;
/// a file written for the other sense is refused, and a Change that cannot
/// be serialized makes compute() throw std::logic_error, the frontier
/// staying in memory for the next compute()

void test_checkpoint( void )
{
 std::cout << "a frontier written to a file and read back" << std::endl;
 const std::string file = ( std::filesystem::temp_directory_path() /
                            ( "BranchAndXSolver-frontier-" + std::to_string(
                              std::chrono::steady_clock::now()
                              .time_since_epoch().count() ) + ".nc" ) )
                          .string();
 const auto nodes = []( Solver * bnx ) {
  return( static_cast< BranchAndXSolver * >( bnx )->get_evaluated_nodes() );
  };
 struct Run {
  int method , K;
  };
 const auto set = [ & ]( Solver * bnx , const Run & r ) {
  set_int( bnx , "intSolveMethod" , r.method );
  set_int( bnx , "intMaxThread" , r.K );
  };
 const auto name = []( const Run & r ) {
  return( std::string( r.method == BranchAndXSolver::DFS ? "DFS" :
                       "BestFS" ) +
          ( r.K > 1 ? " K=" + std::to_string( r.K ) : "" ) );
  };
 const Run par4{ BranchAndXSolver::DFS , 4 };
 const Run par2{ BranchAndXSolver::DFS , 2 };
 const Run best{ BranchAndXSolver::BestFS , 1 };

 const auto chain = [ & ]( const Run & first , const Run & then , bool max ,
                           int states ) {
  const std::string tag = "checkpoint, " + name( first ) + " -> " +
                          name( then ) + ( max ? ", max" : ", min" ) +
                          ( states ? ", States" : "" );
  const unsigned seed = max ? 11 : 7;
  long scratch;
  {
   auto inst = make_copyable( seed , max , 10 );
   auto bnx = new_bnx();
   set( bnx , first );
   inst.block->register_Solver( bnx );
   solve_and_check( bnx , inst , tag + ", from scratch" );
   scratch = nodes( bnx );
   destroy( inst );
   }
  long stopped;
  {
   auto inst = make_copyable( seed , max , 10 );
   auto bnx = new_bnx();
   set( bnx , first );
   set_int( bnx , "intNodeState" , states );
   set_int( bnx , "intMaxNodes" , std::max( 2L , scratch / 3 ) );
   set_str( bnx , "strCheckpointFile" , file );
   inst.block->register_Solver( bnx );
   solve_and_check_stop( bnx , inst , Solver::kStopIter ,
                         tag + ", stopped" );
   stopped = nodes( bnx );
   destroy( inst );
   }
  auto inst = make_copyable( seed , max , 10 );
  auto bnx = new_bnx();
  set( bnx , then );
  set_int( bnx , "intNodeState" , states );
  set_str( bnx , "strRestartFile" , file );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , tag + ", restarted" );
  const long total = stopped + nodes( bnx );
  std::cout << "  nodes " << stopped << " stopped + " << nodes( bnx )
            << " restarted, " << scratch << " from scratch" << std::endl;
  check( total <= 2 * scratch + 8 , tag + ": " + std::to_string( total ) +
         " nodes, " + std::to_string( scratch ) + " from scratch" );
  destroy( inst );
  };

 chain( par4 , par2 , false , 0 );
 chain( par4 , best , false , 1 );
 chain( best , par4 , false , 0 );
 chain( best , best , true , 0 );

 // the file of the maximization, the last one, read for a minimization:
 // refused, and the next compute() solves from scratch
 {
  auto inst = make_copyable( 7 , false , 10 );
  auto bnx = new_bnx();
  set_str( bnx , "strRestartFile" , file );
  inst.block->register_Solver( bnx );
  bool refused = false;
  try {
   bnx->compute();
   }
  catch( const std::invalid_argument & e ) {
   refused = std::string( e.what() ).rfind( "BranchAndXSolver::" , 0 ) == 0;
   }
  check( refused , "checkpoint, the other sense: not refused" );
  solve_and_check( bnx , inst , "checkpoint, the other sense, from scratch" );
  destroy( inst );
  }

 // a Change that cannot be serialized
 {
  auto inst = make( 7 , false );
  auto bnx = new_bnx( "InnerBSCfg-group.txt" );
  set_int( bnx , "intMaxNodes" , 3 );
  set_str( bnx , "strCheckpointFile" , file );
  inst.block->register_Solver( bnx );
  bool thrown = false;
  try {
   bnx->compute();
   }
  catch( const std::logic_error & e ) {
   thrown = std::string( e.what() ).rfind( "BranchAndXSolver::" , 0 ) == 0;
   std::cout << "  " << e.what() << std::endl;
   }
  check( thrown , "checkpoint, a GroupChange: no std::logic_error" );
  set_int( bnx , "intMaxNodes" , 0 );
  set_str( bnx , "strCheckpointFile" , "" );
  solve_and_check( bnx , inst , "checkpoint, a GroupChange, resumed" );
  destroy( inst );
  }

 std::remove( file.c_str() );
 }

/*--------------------------------------------------------------------------*/
/// the values of the solutions of bnx, in the order of new_var_solution(),
/// the first being the incumbent; each one is checked to be an integer
/// point of the box with the value that get_var_value() and the bound on
/// its side give, different from those before it and not better than them

std::vector< double > read_pool( Solver * bnx , Instance & inst ,
                                 const std::string & tag )
{
 std::vector< double > vals;
 if( ! bnx->has_var_solution() )
  return( vals );
 auto x = inst.block->get_static_variable_v< ColVariable >( "x" );
 std::vector< std::vector< double > > points;
 do {
  const std::string k = tag + ", solution " + std::to_string( vals.size() );
  bnx->get_var_solution();
  std::vector< double > xv;
  bool in_box = true;
  for( std::size_t i = 0 ; i < x->size() ; ++i ) {
   const double xi = ( *x )[ i ].get_value();
   xv.push_back( xi );
   in_box &= ( std::abs( xi - std::round( xi ) ) <= 1e-9 ) &&
             ( xi >= inst.data[ i ].l ) && ( xi <= inst.data[ i ].u );
   }
  const double v = bnx->get_var_value();
  check( in_box , k + ": not an integer point of the box" );
  check( std::abs( value( inst.data , xv ) - v ) <= tol ,
         k + ": not of the value given" );
  check( std::abs( ( inst.max ? bnx->get_lb() : bnx->get_ub() ) - v ) <=
         tol , k + ": the bound on its side is not its value" );
  if( ! vals.empty() )
   check( inst.max ? v <= vals.back() + tol : v >= vals.back() - tol ,
          k + ": better than the one before it" );
  check( std::find( points.begin() , points.end() , xv ) == points.end() ,
         k + ": equal to one before it" );
  vals.push_back( v );
  points.push_back( std::move( xv ) );
  } while( bnx->new_var_solution() );
 return( vals );
 }

/*--------------------------------------------------------------------------*/
/// the pool of solutions [see intMaxSol]: up to intMaxSol different integer
/// points, sorted, read from the incumbent again after a compute() with
/// nothing changed, none with the default; the pool of a solve stopped by
/// a budget written to the file of the frontier [see strCheckpointFile]
/// with its values, and read back by the BranchAndXSolver that goes on,
/// whose solutions are then at least as good, one by one

void test_solution_pool( void )
{
 std::cout << "a pool of solutions" << std::endl;
 const std::string file = ( std::filesystem::temp_directory_path() /
                            ( "BranchAndXSolver-pool-" + std::to_string(
                              std::chrono::steady_clock::now()
                              .time_since_epoch().count() ) + ".nc" ) )
                          .string();
 struct Run {
  const char * name;
  int method , K , explorer;
  };
 const Run runs[] = {
  { "BestFS" , BranchAndXSolver::BestFS , 1 , BranchAndXSolver::OwnExplorer } ,
  { "DFS" , BranchAndXSolver::DFS , 1 , BranchAndXSolver::OwnExplorer } ,
  { "DFS K=4" , BranchAndXSolver::DFS , 4 , BranchAndXSolver::OwnExplorer } ,
  { "scheme K=4" , BranchAndXSolver::BestFS , 4 ,
                   BranchAndXSolver::SchemeExplorer } };
 for( bool max : { false , true } )
  for( const auto & r : runs ) {
   const std::string tag = std::string( "pool, " ) + r.name +
                           ( max ? ", max" : ", min" );
   auto inst = make_copyable( max ? 11 : 7 , max , 10 );
   auto bnx = new_bnx( "InnerBSCfg-rounding.txt" );
   set_int( bnx , "intSolveMethod" , r.method );
   set_int( bnx , "intMaxThread" , r.K );
   set_int( bnx , "intTreeExplorer" , r.explorer );
   set_int( bnx , "intMaxSol" , 4 );
   inst.block->register_Solver( bnx );
   solve_and_check( bnx , inst , tag );
   const auto vals = read_pool( bnx , inst , tag );
   std::cout << "  " << vals.size() << " solutions" << std::endl;
   check( ( vals.size() >= 2 ) && ( vals.size() <= 4 ) ,
          tag + ": " + std::to_string( vals.size() ) + " solutions" );
   // nothing changed: the same answer, from the incumbent again
   bnx->compute();
   check( read_pool( bnx , inst , tag + ", again" ) == vals ,
          tag + ": another pool with nothing changed" );
   // the default: the incumbent alone
   set_int( bnx , "intMaxSol" , 1 );
   solve_and_check( bnx , inst , tag + ", intMaxSol 1" );
   check( read_pool( bnx , inst , tag + ", intMaxSol 1" ).size() == 1 ,
          tag + ": more than one solution with intMaxSol 1" );
   destroy( inst );
   }

 // a stopped solve, its pool in the file, and the one that goes on from it
 for( bool max : { false , true } ) {
  const std::string tag = std::string( "pool, checkpoint" ) +
                          ( max ? ", max" : ", min" );
  std::vector< double > stopped;
  {
   auto inst = make_copyable( max ? 11 : 7 , max , 10 );
   auto bnx = new_bnx( "InnerBSCfg-rounding.txt" );
   set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
   set_int( bnx , "intMaxSol" , 3 );
   set_int( bnx , "intMaxNodes" , 12 );
   set_str( bnx , "strCheckpointFile" , file );
   inst.block->register_Solver( bnx );
   solve_and_check_stop( bnx , inst , Solver::kStopIter , tag + ", stopped" );
   stopped = read_pool( bnx , inst , tag + ", stopped" );
   destroy( inst );
   }
  std::cout << "  " << stopped.size() << " solutions when stopped"
            << std::endl;
  check( stopped.size() >= 2 , tag + ": " + std::to_string(
         stopped.size() ) + " solutions when stopped" );
  {
   NcLock lock;
   netCDF::NcFile f( file , netCDF::NcFile::read );
   std::size_t k = 0;
   for( ; ! f.getGroup( "Pool_" + std::to_string( k ) ).isNull() ; ++k ) {
    double v;
    f.getGroup( "Pool_" + std::to_string( k ) ).getAtt( "value" ).
      getValues( & v );
    check( ( k + 1 < stopped.size() ) && ( v == stopped[ k + 1 ] ) ,
           tag + ": Pool_" + std::to_string( k ) + " not in the file" );
    }
   check( k + 1 == stopped.size() , tag + ": " + std::to_string( k ) +
          " groups Pool_k in the file" );
   }
  auto inst = make_copyable( max ? 11 : 7 , max , 10 );
  auto bnx = new_bnx( "InnerBSCfg-rounding.txt" );
  set_int( bnx , "intSolveMethod" , BranchAndXSolver::BestFS );
  set_int( bnx , "intMaxSol" , 3 );
  set_str( bnx , "strRestartFile" , file );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , tag + ", restarted" );
  const auto vals = read_pool( bnx , inst , tag + ", restarted" );
  check( vals.size() >= stopped.size() , tag + ": fewer solutions" );
  for( std::size_t k = 0 ; k < std::min( vals.size() , stopped.size() ) ;
       ++k )
   check( max ? vals[ k ] >= stopped[ k ] - tol
              : vals[ k ] <= stopped[ k ] + tol ,
          tag + ": solution " + std::to_string( k ) + " worse" );
  destroy( inst );
  // the file read by a BranchAndXSolver that keeps no pool
  inst = make_copyable( max ? 11 : 7 , max , 10 );
  bnx = new_bnx( "InnerBSCfg-rounding.txt" );
  set_str( bnx , "strRestartFile" , file );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , tag + ", restarted with no pool" );
  check( ! bnx->new_var_solution() , tag + ": a pool with intMaxSol 1" );
  destroy( inst );
  }

 std::remove( file.c_str() );
 }

/*--------------------------------------------------------------------------*/
/// a parallel exploration of a Block that gives no copy of itself: each
/// worker explores an AbstractBlock mirroring it, and the optimum is found

void test_parallel_no_copy( void )
{
 std::cout << "parallel exploration without a copy of the Block" << std::endl;
 auto inst = make( 7 , false );
 auto bnx = new_bnx();
 set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
 set_int( bnx , "intMaxThread" , 2 );
 inst.block->register_Solver( bnx );
 solve_and_check( bnx , inst , "parallel solve on the mirror of the Block" );
 bool unlocked = false;
 std::thread probe( [ & ] {
  unlocked = bnx->try_lock();
  if( unlocked )
   bnx->unlock();
  } );
 probe.join();
 check( unlocked , "parallel solve on the mirror: Solver left locked" );
 destroy( inst );
 }

/*--------------------------------------------------------------------------*/
/// a parallel exploration of a Block with a sub-Block that gives no copy of
/// itself, as the default Block::get_R3_Block() throws when there is no
/// base: each worker explores the mirror, and the optimum is found; with a
/// sub-Block that the mirror cannot reproduce (a FRowConstraint over a
/// PolyhedralFunction) it is refused, and the message says both why there
/// is no copy and what the mirror misses

void test_parallel_composite_no_copy( void )
{
 std::cout << "parallel exploration of a Block with a sub-Block and no copy"
           << std::endl;
 {
  auto inst = make( 7 , false );
  inst.block->add_nested_Block( new AbstractBlock( inst.block ) );
  auto bnx = new_bnx();
  set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
  set_int( bnx , "intMaxThread" , 2 );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst ,
                   "parallel solve on the mirror of a composite Block" );
  destroy( inst );
  }

 // the groups of the sub-Block outlive it, as those of the Instance do
 std::vector< ColVariable > y( 1 );
 std::vector< FRowConstraint > row( 1 );
 auto inst = make( 7 , false );
 auto sub = new AbstractBlock( inst.block );
 sub->add_static_variable( y , "y" );
 row[ 0 ].set_function( new PolyhedralFunction(
  { & y[ 0 ] } , { { 1 } } , { 0 } ) , eNoMod );
 row[ 0 ].set_lhs( - INF , eNoMod );
 row[ 0 ].set_rhs( 10 , eNoMod );
 sub->add_static_constraint( row , "row" );
 inst.block->add_nested_Block( sub );
 auto bnx = new_bnx();
 set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
 set_int( bnx , "intMaxThread" , 2 );
 inst.block->register_Solver( bnx );
 std::string what;
 try {
  bnx->compute();
  }
 catch( const std::invalid_argument & e ) {
  what = e.what();
  std::cout << "  " << what << std::endl;
  }
 check( what.find( "with no base" ) != std::string::npos ,
        "composite Block with a relaxed mirror: why there is no copy" );
 check( what.find( "the row is relaxed" ) != std::string::npos ,
        "composite Block with a relaxed mirror: what the mirror misses" );
 destroy( inst );
 }

/*--------------------------------------------------------------------------*/
/// a parallel exploration of a Block whose sub-Block have weights of the
/// Objective other than 1 [see Block::set_objective_weight()] (a
/// BranchAndXSolver refuses constraints weights) and whose copy [see
/// Block::get_R3_Block()] does not carry them: each worker explores a copy
/// with the weights of the Block, and the parallel solve gives the optimum
/// and the value of the sequential one, which is that of the root plus the
/// optimum of each sub-Block times its weight, that of the continuous
/// relaxation, since a BoxRelaxation branches on the ColVariable of the
/// root alone; with \p lazy, the sub-Block only appear when the abstract
/// Variable are generated [see LazyBoxBlock], in the Block as in its copy

void parallel_weighted_copy( bool lazy )
{
 const std::vector< double > weights = { 0.25 , 0.5 , 0.125 };
 const auto root = random_data( 7 , false , 10 );
 std::vector< std::vector< Coord > > subs;
 // the optimum of the continuous relaxation of a minimization
 const auto relaxed = []( const std::vector< Coord > & data ) {
  double v = 0;
  for( const auto & d : data ) {
   const double x = std::clamp( - d.b / ( 2 * d.q ) , d.l , d.u );
   v += d.q * x * x + d.b * x;
   }
  return( v );
  };
 double opt = closed_form( root , false );
 for( std::size_t k = 0 ; k < weights.size() ; ++k ) {
  subs.push_back( random_data( 11 + k , false , 4 ) );
  opt += weights[ k ] * relaxed( subs.back() );
  }

 const auto close = []( double a , double b ) {
  return( std::abs( a - b ) <= 1e-6 * std::max( 1.0 , std::abs( b ) ) );
  };
 double value[ 2 ];
 for( int K : { 1 , 4 } ) {
  const std::string tag = std::string( lazy ? "generated " : "" ) +
                          "weighted sub-Block, " + std::to_string( K ) +
                          ( K > 1 ? " workers" : " worker" );
  Block * block;
  if( lazy ) {
   block = new LazyBoxBlock( root , subs , false );
   block->generate_abstract_variables();
   }
  else
   block = new WeightedBoxBlock( root , subs , false );
  for( std::size_t k = 0 ; k < weights.size() ; ++k )
   block->get_nested_Block( k )->set_objective_weight( weights[ k ] ,
                                                        eNoMod );
  auto bnx = new_bnx();
  set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
  set_int( bnx , "intMaxThread" , K );
  block->register_Solver( bnx );
  int status = Solver::kError;
  try {
   status = bnx->compute();
   }
  catch( const std::exception & e ) {
   check( false , tag + ": compute() threw " + e.what() );
   }
  check( status == Solver::kOK , tag + ": status " +
         std::to_string( status ) );
  value[ K > 1 ] = bnx->get_var_value();
  check( close( value[ K > 1 ] , opt ) ,
         tag + ": value " + std::to_string( value[ K > 1 ] ) +
         ", optimum " + std::to_string( opt ) );
  block->unregister_Solvers( true );
  delete block;
  }
 check( close( value[ 1 ] , value[ 0 ] ) ,
        "weighted sub-Block: parallel value " + std::to_string( value[ 1 ] ) +
        ", sequential " + std::to_string( value[ 0 ] ) );
 }

void test_parallel_weighted_copy( void )
{
 std::cout << "parallel exploration of a copy with weighted sub-Block"
           << std::endl;
 parallel_weighted_copy( false );
 }

/// as test_parallel_weighted_copy(), with sub-Block that only appear when
/// the abstract Variable are generated: the copy is given the weights after
/// its own are [see BranchAndXSolver::copy_of_Block()]

void test_parallel_generated_weighted_copy( void )
{
 std::cout << "parallel exploration of a copy whose weighted sub-Block are "
           << "generated" << std::endl;
 parallel_weighted_copy( true );
 }

/*--------------------------------------------------------------------------*/
/// the relaxations of a node evaluated in parallel [see
/// intThreadForDifferentSolvers] on a Block owned by the entity whose
/// identity is lent to the BranchAndXSolver, and hence to them, are
/// computed one at a time, since their lock() of the Block changes nothing
/// [see BranchAndXSolver::set_id()], and the Block stays owned

void test_parallel_solvers_identity_lent( void )
{
 std::cout << "relaxations of a node in parallel, identity lent"
           << std::endl;
 static int owner = 0;
 auto inst = make_copyable( 7 , false , 10 );
 auto bnx = new_bnx( "InnerBSCfg-overlap.txt" );
 set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
 set_int( bnx , "intThreadForDifferentSolvers" , 2 );
 inst.block->register_Solver( bnx );
 check( inst.block->lock( & owner ) , "lent identity: lock() failed" );
 bnx->set_id( & owner );
 BoxOverlap::most = 0;
 solve_and_check( bnx , inst , "parallel relaxations, identity lent" );
 check( BoxOverlap::most == 1 , "parallel relaxations, identity lent: " +
	std::to_string( BoxOverlap::most.load() ) + " computed at once" );
 const bool owned = inst.block->is_owned_by( & owner );
 check( owned , "parallel relaxations, identity lent: the Block is taken "
	"from its owner" );
 if( owned )
  inst.block->unlock( & owner );
 bnx->set_id();
 destroy( inst );
 }

/*--------------------------------------------------------------------------*/
/// the copies of the Block of a parallel exploration are made with the
/// Block read_lock()-ed with the identity of the BranchAndXSolver [see
/// BranchAndXSolver::copy_of_Block()]: a Block owned by the entity whose
/// identity is lent to it is solved, its relaxation and heuristic Solver
/// (BoxSolver, which lock() the Block to write its Variable) having the
/// identity lent as well [see BranchAndXSolver::set_id()], and stays owned,
/// while one owned by another entity of the same thread makes compute()
/// throw std::runtime_error and is left to that entity

void test_parallel_copy_locked_Block( void )
{
 std::cout << "parallel exploration of a Block owned by someone"
           << std::endl;
 static int owner = 0;
 {
  auto inst = make_copyable( 7 , false , 10 );
  auto bnx = new_bnx();
  set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
  set_int( bnx , "intMaxThread" , 2 );
  inst.block->register_Solver( bnx );
  check( inst.block->lock( & owner ) , "lent identity: lock() failed" );
  bnx->set_id( & owner );
  solve_and_check( bnx , inst , "parallel solve, identity lent" );
  const bool owned = inst.block->is_owned_by( & owner );
  check( owned , "identity lent: the Block is taken from its owner" );
  if( owned )
   inst.block->unlock( & owner );
  bnx->set_id();
  destroy( inst );
  }

 auto inst = make_copyable( 7 , false , 10 );
 auto bnx = new_bnx();
 set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
 set_int( bnx , "intMaxThread" , 2 );
 inst.block->register_Solver( bnx );
 check( inst.block->lock( & owner ) , "owned Block: lock() failed" );
 std::string what;
 try {
  bnx->compute();
  }
 catch( const std::runtime_error & e ) {
  what = e.what();
  }
 catch( const std::exception & e ) {
  check( false , std::string( "owned Block: " ) + e.what() );
  }
 check( what.find( "copy_of_Block: unable to lock the Block" ) !=
        std::string::npos , "owned Block: no std::runtime_error reached "
        "the caller (" + what + ")" );
 const bool owned = inst.block->is_owned_by( & owner );
 check( owned , "owned Block: the Block is taken from its owner" );
 if( owned )
  inst.block->unlock( & owner );
 solve_and_check( bnx , inst , "owned Block, solved again when free" );
 destroy( inst );
 }

/*--------------------------------------------------------------------------*/
/// an inner Solver that throws in the middle of the tree: compute() throws
/// its exception, the Block is left with the bounds it had, with none of
/// the Changes of the nodes, the BranchAndXSolver is not locked, and the
/// next solve finds the optimum; at the root, at a child and deeper, by
/// every strategy under both bounding protocols, in the re-seeding of a
/// retained tree, and in the branch-and-bound of the schemes

void test_inner_exception( void )
{
 std::cout << "an inner Solver that throws" << std::endl;
 const auto throwing = []( Solver * bnx , Instance & inst , int at ,
                           const std::string & name ) {
  BoxThrow::n_calls = 0;
  BoxThrow::throw_at = at;
  bool threw = false;
  try {
   bnx->compute();
   }
  catch( const std::runtime_error & ) {
   threw = true;
   }
  BoxThrow::throw_at = 0;
  check( threw , name + ": the exception did not reach the caller" );
  bool intact = true;
  for( std::size_t i = 0 ; i < inst.data.size() ; ++i )
   intact &= ( ( *inst.box )[ i ].get_lhs() == inst.data[ i ].l ) &&
             ( ( *inst.box )[ i ].get_rhs() == inst.data[ i ].u );
  check( intact , name + ": the Changes of a node are left on the Block" );
  bool unlocked = false;
  std::thread probe( [ & ] {
   unlocked = bnx->try_lock();
   if( unlocked )
    bnx->unlock();
   } );
  probe.join();
  check( unlocked , name + ": Solver left locked" );
  };
 const char * method[] = { "DFS" , "BFS" , "BestFS" , "BestFSDive" ,
                          "BestEstimate" };

 // serial explorations
 for( int m = 0 ; m < 5 ; ++m )
  for( int p = 0 ; p < 2 ; ++p )
   for( int at : { 1 , 2 , 6 } ) {
    const std::string name = std::string( "throw, " ) + method[ m ] +
                             ( p ? ", lazy" : ", eager" ) + ", call " +
                             std::to_string( at );
    auto inst = make( 7 , false );
    auto bnx = new_bnx( "InnerBSCfg-throw.txt" );
    set_int( bnx , "intSolveMethod" , m );
    set_int( bnx , "intBoundingProtocol" , p );
    inst.block->register_Solver( bnx );
    throwing( bnx , inst , at , name );
    solve_and_check( bnx , inst , name + ", solved again" );
    destroy( inst );
    }

 // the re-seeding of a retained tree, whose first compute() is at a node
 // of the frontier
 {
  auto inst = make( 7 , false );
  auto bnx = new_bnx( "InnerBSCfg-throw.txt" );
  set_int( bnx , "intReoptimize" , 1 );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , "throw, retained tree" );
  for( int i : { 0 , 3 } ) {
   inst.data[ i ].b += 5;
   inst.f->modify_term( i , inst.data[ i ].b , inst.data[ i ].q );
   }
  throwing( bnx , inst , 1 , "throw, re-seeding" );
  solve_and_check( bnx , inst , "throw, re-seeding, solved again" );
  destroy( inst );
  }

 // the branch-and-bound of the schemes, one worker only [see
 // test_tree_explorer()]
 for( const std::string t : { "sequential" , "shared" , "stealing" } )
  for( int at : { 1 , 2 , 6 } ) {
   const std::string name = "throw, scheme " + t + ", call " +
                            std::to_string( at );
   auto inst = make( 7 , false );
   auto bnx = new_bnx( "InnerBSCfg-throw.txt" );
   set_int( bnx , "intTreeExplorer" , BranchAndXSolver::SchemeExplorer );
   set_str( bnx , "strBnXScheme" , t );
   inst.block->register_Solver( bnx );
   throwing( bnx , inst , at , name );
   solve_and_check( bnx , inst , name + ", solved again" );
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/
/// a heuristic whose Block another entity of the same thread owns when its
/// solution improves the incumbent: the solution cannot be read under lock,
/// compute() throws std::runtime_error, the Block is left to its owner and
/// the next solve finds the optimum

void test_heuristic_locked_Block( void )
{
 std::cout << "a heuristic whose Block cannot be locked" << std::endl;
 auto inst = make( 13 , false );
 auto bnx = new_bnx( "InnerBSCfg-rounding-locked.txt" );
 inst.block->register_Solver( bnx );
 BoxRoundingLocked::n_calls = 0;
 BoxRoundingLocked::lock_at = 1;
 std::string what;
 try {
  bnx->compute();
  }
 catch( const std::runtime_error & e ) {
  what = e.what();
  }
 catch( const std::logic_error & e ) {
  check( false , std::string( "locked Block: " ) + e.what() );
  }
 BoxRoundingLocked::lock_at = 0;
 check( what.find( "unable to lock the Block" ) != std::string::npos ,
        "locked Block: no std::runtime_error reached the caller" );
 const bool owned = inst.block->is_owned_by( & BoxRoundingLocked::owner );
 check( owned , "locked Block: the Block is taken from its owner" );
 if( owned )
  inst.block->unlock( & BoxRoundingLocked::owner );
 solve_and_check( bnx , inst , "locked Block, solved again" );
 destroy( inst );
 }

/*--------------------------------------------------------------------------*/
/// the parameters: names, defaults, ComputeConfig, invalid values

void test_parameters( void )
{
 std::cout << "parameters" << std::endl;
 auto bnx = new_bnx();

 // every parameter of BranchAndXSolver goes from index to name and back
 const int n_int = bnx->get_num_int_par();
 for( int i = BranchAndXSolver::intSolveMethod ; i < n_int ; ++i )
  check( bnx->int_par_str2idx( bnx->int_par_idx2str( i ) ) == i ,
         "int parameter " + std::to_string( i ) + " name round trip" );
 const int s = BranchAndXSolver::strNameOfBlockSolverConfigurationFile;
 check( bnx->str_par_str2idx( bnx->str_par_idx2str( s ) ) == s ,
        "string parameter name round trip" );
 check( n_int == BranchAndXSolver::intLastBXSPar ,
        "number of int parameters" );
 const int d = BranchAndXSolver::dblBnXLocalityGap;
 check( bnx->dbl_par_str2idx( bnx->dbl_par_idx2str( d ) ) == d ,
        "double parameter name round trip" );
 const int pq = BranchAndXSolver::dblPlungeQuot;
 check( bnx->dbl_par_str2idx( bnx->dbl_par_idx2str( pq ) ) == pq ,
        "dblPlungeQuot name round trip" );
 check( bnx->get_num_dbl_par() == BranchAndXSolver::dblLastBXSPar ,
        "number of double parameters" );
 const int vi = BranchAndXSolver::vintBnXRace;
 const int vs = BranchAndXSolver::vstrWorkerBlockSolverConfigurationFile;
 check( bnx->vint_par_str2idx( bnx->vint_par_idx2str( vi ) ) == vi ,
        "vector-of-int parameter name round trip" );
 check( bnx->vstr_par_str2idx( bnx->vstr_par_idx2str( vs ) ) == vs ,
        "vector-of-string parameter name round trip" );
 check( ( bnx->get_num_vint_par() == BranchAndXSolver::vintLastBXSPar ) &&
        ( bnx->get_num_vstr_par() == BranchAndXSolver::vstrLastBXSPar ) ,
        "number of vector parameters" );

 // the defaults
 check( bnx->get_dflt_int_par( BranchAndXSolver::intSolveMethod ) ==
        BranchAndXSolver::BestFS , "default intSolveMethod" );
 check( bnx->get_dflt_int_par( BranchAndXSolver::intMaxNodes ) == INT_MAX ,
        "default intMaxNodes" );
 check( bnx->get_dflt_int_par( BranchAndXSolver::intTreeExplorer ) ==
        BranchAndXSolver::OwnExplorer , "default intTreeExplorer" );
 check( ( get_int( bnx , "intBnXLocality" ) == 0 ) &&
        ( get_int( bnx , "intBnXLocalityScan" ) == 16 ) &&
        ( get_int( bnx , "intBnXLocalityLockedScan" ) == 1 ) &&
        ( get_int( bnx , "intBnXTiesByDepth" ) == 1 ) &&
        ( get_dbl( bnx , "dblBnXLocalityGap" ) == 0.25 ) ,
        "defaults of the locality of the schemes" );
 check( get_int( bnx , "intBnXIncremental" ) == 0 ,
        "default intBnXIncremental" );
 check( get_dbl( bnx , "dblPlungeQuot" ) == INF , "default dblPlungeQuot" );

 // a ComputeConfig sets them by name, the double ones included
 ComputeConfig cc;
 cc.int_pars.push_back( { "intSolveMethod" , BranchAndXSolver::DFS } );
 cc.int_pars.push_back( { "intMaxNodes" , 7 } );
 cc.int_pars.push_back( { "intBoundingProtocol" , BranchAndXSolver::Lazy } );
 cc.dbl_pars.push_back( { "dblMaxTime" , 12.5 } );
 cc.dbl_pars.push_back( { "dblRelAcc" , 1e-9 } );
 cc.dbl_pars.push_back( { "dblAbsAcc" , 1e-7 } );
 cc.dbl_pars.push_back( { "dblBnXLocalityGap" , 0.125 } );
 cc.int_pars.push_back( { "intBnXLocality" , 1 } );
 cc.int_pars.push_back( { "intBnXTiesByDepth" , 0 } );
 cc.str_pars.push_back( { "strNameOfBlockSolverConfigurationFile" ,
                          "InnerBSCfg-rounding.txt" } );
 cc.vint_pars.push_back( { "vintBnXRace" , { BranchAndXSolver::DFS ,
                                              BranchAndXSolver::BestFS } } );
 cc.vstr_pars.push_back( { "vstrWorkerBlockSolverConfigurationFile" ,
                           { "" , "InnerBSCfg.txt" } } );
 try {
  bnx->set_ComputeConfig( & cc );
  }
 catch( std::exception & e ) {
  check( false , std::string( "set_ComputeConfig threw " ) + e.what() );
  }
 check( get_int( bnx , "intSolveMethod" ) == BranchAndXSolver::DFS ,
        "intSolveMethod by name" );
 check( get_int( bnx , "intMaxNodes" ) == 7 , "intMaxNodes by name" );
 check( get_int( bnx , "intBoundingProtocol" ) == BranchAndXSolver::Lazy ,
        "intBoundingProtocol by name" );
 check( get_dbl( bnx , "dblMaxTime" ) == 12.5 , "dblMaxTime by name" );
 check( get_dbl( bnx , "dblRelAcc" ) == 1e-9 , "dblRelAcc by name" );
 check( get_dbl( bnx , "dblAbsAcc" ) == 1e-7 , "dblAbsAcc by name" );
 check( get_dbl( bnx , "dblBnXLocalityGap" ) == 0.125 ,
        "dblBnXLocalityGap by name" );
 check( get_int( bnx , "intBnXLocality" ) == 1 ,
        "intBnXLocality by name" );
 check( get_int( bnx , "intBnXTiesByDepth" ) == 0 ,
        "intBnXTiesByDepth by name" );
 check( get_str( bnx , "strNameOfBlockSolverConfigurationFile" ) ==
        "InnerBSCfg-rounding.txt" , "the BlockSolverConfig file by name" );
 check( bnx->get_vint_par( vi ) == std::vector< int >{
         BranchAndXSolver::DFS , BranchAndXSolver::BestFS } ,
        "vintBnXRace by name" );
 check( bnx->get_vstr_par( vs ) == std::vector< std::string >{
         "" , "InnerBSCfg.txt" } ,
        "vstrWorkerBlockSolverConfigurationFile by name" );

 // intMaxNodes <= 0 means no limit
 set_int( bnx , "intMaxNodes" , -3 );
 check( get_int( bnx , "intMaxNodes" ) == INT_MAX ,
        "intMaxNodes <= 0 is no limit" );

 // invalid values are refused when they are set, not at compute() time
 const auto refused = [ & ]( const std::string & name , int value ) {
  try {
   set_int( bnx , name , value );
   }
  catch( std::invalid_argument & ) {
   return( true );
   }
  return( false );
  };
 check( refused( "intThreadForDifferentSolvers" , 0 ) ,
        "intThreadForDifferentSolvers = 0 accepted" );
 check( refused( "intSolveMethod" , 9 ) , "intSolveMethod = 9 accepted" );
 check( refused( "intBoundingProtocol" , -1 ) ,
        "intBoundingProtocol = -1 accepted" );
 check( refused( "intBnXLocality" , 2 ) ,
        "intBnXLocality = 2 accepted" );
 bool negative = false;
 try {
  bnx->set_par( d , -1.0 );
  }
 catch( std::invalid_argument & ) {
  negative = true;
  }
 check( negative , "dblBnXLocalityGap = -1 accepted" );
 negative = false;
 try {
  bnx->set_par( pq , -0.5 );
  }
 catch( std::invalid_argument & ) {
  negative = true;
  }
 check( negative , "dblPlungeQuot = -0.5 accepted" );

 // a missing BlockSolverConfig file is refused
 bool thrown = false;
 try {
  bnx->set_par( s , "no-such-file.txt" );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "a missing BlockSolverConfig file accepted" );
 thrown = false;
 try {
  bnx->set_par( vs , std::vector< std::string >{ "no-such-file.txt" } );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "a missing BlockSolverConfig file of a worker accepted" );
 thrown = false;
 try {
  bnx->set_par( vi , std::vector< int >{ BranchAndXSolver::DFS , 9 } );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "a racer with strategy 9 accepted" );

 // the factory reset brings every parameter back to its default, the name
 // of the BlockSolverConfig file (empty) included
 try {
  bnx->set_ComputeConfig( nullptr );
  }
 catch( std::exception & e ) {
  check( false , std::string( "the factory reset threw " ) + e.what() );
  }
 check( get_int( bnx , "intSolveMethod" ) == BranchAndXSolver::BestFS ,
        "intSolveMethod after the reset" );
 check( get_dbl( bnx , "dblMaxTime" ) == INF , "dblMaxTime after the reset"
        );
 check( ( get_int( bnx , "intBnXLocality" ) == 0 ) &&
        ( get_dbl( bnx , "dblBnXLocalityGap" ) == 0.25 ) ,
        "the locality of the schemes after the reset" );
 check( bnx->get_str_par( s ).empty() , "the file name after the reset" );
 check( bnx->get_vint_par( vi ).empty() && bnx->get_vstr_par( vs ).empty() ,
        "the vector parameters after the reset" );

 // a new BlockSolverConfig on an attached Solver replaces the inner Solver;
 // the name is given as a temporary, i.e., to the rvalue version
 auto inst = make( 7 , false );
 inst.block->register_Solver( bnx );
 bnx->set_par( s , "InnerBSCfg-rounding.txt" );
 bnx->set_par( s , "InnerBSCfg.txt" );
 check( get_str( bnx , "strNameOfBlockSolverConfigurationFile" ) ==
        "InnerBSCfg.txt" , "the file name given as a temporary" );
 bnx->set_par( bnx->dbl_par_str2idx( "dblRelAcc" ) , 1e-12 );
 solve_and_check( bnx , inst , "BlockSolverConfig replaced" );
 destroy( inst );
 }

/*--------------------------------------------------------------------------*/
/// the Solver is detached and attached to another Block, and back

void test_detach_reattach( void )
{
 std::cout << "detach and reattach" << std::endl;
 auto a = make( 7 , false );
 auto b = make( 11 , true );
 auto bnx = new_bnx();
 try {
  a.block->register_Solver( bnx );
  solve_and_check( bnx , a , "on the first Block" );
  a.block->unregister_Solver( bnx );
  b.block->register_Solver( bnx );
  solve_and_check( bnx , b , "on the second Block" );
  b.block->unregister_Solver( bnx );
  a.block->register_Solver( bnx );
  solve_and_check( bnx , a , "back on the first Block" );
  }
 catch( std::exception & e ) {
  check( false , std::string( "detach / reattach threw " ) + e.what() );
  }
 a.block->unregister_Solver( bnx );
 b.block->unregister_Solver( bnx );
 delete bnx;
 destroy( a );
 destroy( b );
 }

/*--------------------------------------------------------------------------*/
/// a Modification of the Objective between two compute(), from scratch and
/// reoptimizing the retained tree; a compute() with nothing changed

void test_objective_change( void )
{
 std::cout << "change of the Objective" << std::endl;
 for( int reopt : { 0 , 1 } ) {
  const std::string tag = reopt ? ", reoptimizing" : ", from scratch";
  auto inst = make( 7 , false );
  auto bnx = new_bnx();
  set_int( bnx , "intReoptimize" , reopt );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , "before the change" + tag );

  // nothing changed: the same answer
  solve_and_check( bnx , inst , "nothing changed" + tag );

  // the linear coefficients of two coordinates change (not their sign
  // alone, which in a box around 0 may leave the optimal value as it is)
  for( int i : { 0 , 3 } ) {
   inst.data[ i ].b += 5;
   inst.f->modify_term( i , inst.data[ i ].b , inst.data[ i ].q );
   }
  solve_and_check( bnx , inst , "after the change" + tag );

  // and a second change, a quadratic coefficient this time
  inst.data[ 1 ].q *= 3;
  inst.f->modify_term( 1 , inst.data[ 1 ].b , inst.data[ 1 ].q );
  solve_and_check( bnx , inst , "after a second change" + tag );
  destroy( inst );
  }
 }

/*--------------------------------------------------------------------------*/
/// a BranchAndXSolver whose Modification are inhibited, as a Solver that
/// drives it does while it changes the Block itself [see
/// Solver::inhibit_Modification()], passes none of them to its inner
/// Solver, which it does otherwise

void test_inhibited_Modification( void )
{
 std::cout << "inhibited Modification" << std::endl;
 auto inst = make( 7 , false );
 auto bnx = new_bnx();
 inst.block->register_Solver( bnx );
 solve_and_check( bnx , inst , "before the changes" );

 bnx->inhibit_Modification( true );
 const int before = BoxBase::n_mod;
 inst.data[ 0 ].b += 5;
 inst.f->modify_term( 0 , inst.data[ 0 ].b , inst.data[ 0 ].q );
 check( BoxBase::n_mod == before , "an inhibited Modification has reached "
	"the inner Solver" );

 bnx->inhibit_Modification( false );
 inst.data[ 0 ].b -= 5;
 inst.f->modify_term( 0 , inst.data[ 0 ].b , inst.data[ 0 ].q );
 check( BoxBase::n_mod > before , "a Modification has not reached the "
	"inner Solver" );
 destroy( inst );
 }

/*--------------------------------------------------------------------------*/
/// a Variable that becomes integer, a restriction which the retained tree
/// survives, and one that becomes continuous, which it does not, its
/// leaves no longer covering the region; the branching treats every
/// coordinate as integer, so the optimum is the same, and what tells the
/// two cases apart is the number of nodes evaluated by the re-solve, fewer
/// than from scratch on the same problem when the tree is reused

void test_integrality_change( void )
{
 std::cout << "change of the integrality" << std::endl;
 // the nodes evaluated by a re-solve after the given change, from scratch
 // or reoptimizing the retained tree
 const auto resolve = [ & ]( int reopt , bool integer ,
                             const std::string & tag ) {
  auto inst = make( 7 , false );
  if( ! integer )         // to be made continuous, it is integer first
   ( *inst.x )[ 2 ].set_type( ColVariable::kInteger , eNoMod );
  auto bnx = new_bnx();
  set_int( bnx , "intReoptimize" , reopt );
  inst.block->register_Solver( bnx );
  solve_and_check( bnx , inst , "before the change" + tag );
  ( *inst.x )[ 2 ].set_type( integer ? ColVariable::kInteger
                                     : ColVariable::kContinuous );
  const int before = BoxBase::n_compute;
  solve_and_check( bnx , inst , "after the change" + tag );
  const int nodes = BoxBase::n_compute - before;
  destroy( inst );
  return( nodes );
  };

 const int scratch_i = resolve( 0 , true , ", integer, from scratch" );
 const int reopt_i = resolve( 1 , true , ", integer, reoptimizing" );
 const int scratch_c = resolve( 0 , false , ", continuous, from scratch" );
 const int reopt_c = resolve( 1 , false , ", continuous, reoptimizing" );
 std::cout << "  nodes after the change: integer " << scratch_i << " / "
           << reopt_i << ", continuous " << scratch_c << " / " << reopt_c
           << " (from scratch / reoptimizing)" << std::endl;
 check( reopt_i < scratch_i ,
        "a Variable becoming integer has discarded the retained tree" );
 check( reopt_c == scratch_c ,
        "a Variable becoming continuous has kept the retained tree" );
 }

/*--------------------------------------------------------------------------*/
/// a BranchAndXSolver with the ComputeConfig of the given file

Solver * bnx_of( const std::string & file )
{
 std::unique_ptr< Configuration > c( Configuration::deserialize( file ) );
 auto cc = dynamic_cast< ComputeConfig * >( c.get() );
 if( ! cc )
  throw( std::invalid_argument( "bnx_of: " + file + " has no "
                                "ComputeConfig" ) );
 auto bnx = Solver::new_Solver( "BranchAndXSolver" );
 bnx->set_ComputeConfig( cc );
 return( bnx );
 }

/*--------------------------------------------------------------------------*/
/// moves a bound of the coordinate i to v; the Modification says that the
/// region may only shrink or only grow by c, or, if c is 0, is that of the
/// BoxConstraint, which may do both

void move_bound( Instance & inst , std::size_t i , bool upper , double v ,
                 Modification::ModConcern c )
{
 auto & box = inst.box ? ( *inst.box )[ i ]
                       : ( * inst.block->get_static_constraint_v<
                                             BoxConstraint >( "box" ) )[ i ];
 ( upper ? inst.data[ i ].u : inst.data[ i ].l ) = v;
 if( ! c ) {
  if( upper )
   box.set_rhs( v );
  else
   box.set_lhs( v );
  return;
  }
 if( upper )
  box.set_rhs( v , eNoMod );
 else
  box.set_lhs( v , eNoMod );
 auto mod = std::make_shared< OneVarConstraintMod >( & box , upper ?
                                                    RowConstraintMod::eChgRHS
                                                  : RowConstraintMod::eChgLHS
                                                    );
 mod->set_changes( c );
 inst.block->add_Modification( mod );
 }

/// cuts the optimal point off, keeping integer points in the box
void tighten( Instance & inst )
{
 const auto shrink = Modification::eModCnsSide | Modification::eRegnShrink;
 const auto x = closed_point( inst.data , inst.max );
 for( std::size_t i = 0 ; i < x.size() ; ++i )
  if( x[ i ] > std::ceil( inst.data[ i ].l ) ) {
   move_bound( inst , i , true , x[ i ] - 0.5 , shrink );
   return;
   }
 for( std::size_t i = 0 ; i < x.size() ; ++i )
  if( x[ i ] < std::floor( inst.data[ i ].u ) ) {
   move_bound( inst , i , false , x[ i ] + 0.5 , shrink );
   return;
   }
 }

/// relaxes the upper bound of a coordinate at its upper bound, if any
void relax( Instance & inst )
{
 const auto grow = Modification::eModCnsSide | Modification::eRegnGrow;
 const auto x = closed_point( inst.data , inst.max );
 std::size_t j = 0;
 for( std::size_t i = 0 ; i < x.size() ; ++i )
  if( x[ i ] == std::floor( inst.data[ i ].u ) ) {
   j = i;
   break;
   }
 move_bound( inst , j , true , inst.data[ j ].u + 1.5 , grow );
 }

/// shifts the objective by a constant that makes it no better
void worsen( Instance & inst )
{
 inst.f->set_constant_term( inst.f->get_constant_term() +
                            ( inst.max ? -3 : 3 ) );
 }

/// changes the coefficients of the coordinate i, which may move the
/// objective either way
void reweigh( Instance & inst , std::size_t i , double db , double fq )
{
 inst.data[ i ].b += db;
 inst.data[ i ].q *= fq;
 inst.f->modify_term( i , inst.data[ i ].b , inst.data[ i ].q );
 }

/// changes the sense of the Objective, and the sign of the quadratic
/// coefficients with it so that the problem stays convex, the linear ones
/// staying as they are: neither the optimum nor the bounds of the nodes
/// are those of before
void flip_sense( Instance & inst )
{
 inst.max = ! inst.max;
 for( std::size_t i = 0 ; i < inst.data.size() ; ++i ) {
  inst.data[ i ].q = - inst.data[ i ].q;
  inst.f->modify_term( i , inst.data[ i ].b , inst.data[ i ].q );
  }
 inst.f->set_constant_term( 0 );
 inst.block->get_objective()->set_sense( inst.max ? Objective::eMax
                                                  : Objective::eMin );
 }

/// replaces the Function of the Objective with a new one, whose linear
/// coefficients are shifted by db
void new_function( Instance & inst , double db )
{
 DQuadFunction::v_coeff_triple triples;
 for( std::size_t i = 0 ; i < inst.data.size() ; ++i ) {
  inst.data[ i ].b += db * ( i % 2 ? -1 : 1 );
  triples.emplace_back( & ( *inst.x )[ i ] , inst.data[ i ].b ,
                        inst.data[ i ].q );
  }
 auto f = new DQuadFunction( std::move( triples ) );
 static_cast< FRealObjective * >( inst.block->get_objective() )
                                                         ->set_function( f );
 inst.f = f;
 }

/*--------------------------------------------------------------------------*/
/// sequences of Modification of the bounds and of the Objective between
/// the compute(), by the own serial exploration and by the branch-and-bound
/// of the schemes, both keeping their tree [see intReoptimize and
/// intBnXIncremental]: after each step the value of the re-solve is that
/// of a solve from scratch of the same problem, and the nodes evaluated by
/// either are printed with what the repair of the kept tree did, each leaf
/// being a seed or closed and the bounds lost at most the leaves; with
/// intBnXIncremental at 0, the scheme keeps nothing

void test_incremental( void )
{
 std::cout << "re-solves of a kept tree after sequences of Modification"
           << std::endl;
 const std::vector< std::pair< std::string ,
                    std::function< void( Instance & ) > > > steps = {
  { "tightened bound" , tighten } ,
  { "relaxed bound" , relax } ,
  { "objective no better" , worsen } ,
  { "objective either way" ,
    []( Instance & i ) { reweigh( i , 2 , 2.5 , 1 ); } } ,
  { "bound either way" , []( Instance & i ) {
     move_bound( i , 3 , true , i.data[ 3 ].u + 0.7 , 0 ); } } ,
  { "integer" , []( Instance & i ) {
     ( *i.x )[ 4 ].set_type( ColVariable::kInteger ); } } ,
  { "mixed" , []( Instance & i ) {
     tighten( i );
     relax( i );
     reweigh( i , 5 , -1 , 1.5 );
     worsen( i ); } } ,
  { "tightened twice" , []( Instance & i ) {
     tighten( i );
     tighten( i ); } } ,
  { "continuous" , []( Instance & i ) {
     ( *i.x )[ 4 ].set_type( ColVariable::kContinuous ); } } ,
  { "sense" , flip_sense } ,
  { "new Function" , []( Instance & i ) { new_function( i , 1.5 ); } } ,
  { "sense back" , flip_sense } ,
  { "nothing" , []( Instance & ) {} }
  };

 for( const std::string cfg : { "BXCfg-reopt.txt" , "BXCfg-reopt2.txt" ,
                                "BXCfg-reopt-scheme.txt" ,
                                "BXCfg-reopt-scheme-sequential.txt" ,
                                "BXCfg-reopt-scheme-shared.txt" ,
                                "BXCfg-reopt-scheme-lazy.txt" } )
  for( bool max : { false , true } ) {
   auto kept = make( max ? 11 : 7 , max );
   auto scratch = make( max ? 11 : 7 , max );
   Solver * bk = nullptr;
   Solver * bs = nullptr;
   try {
    bk = bnx_of( cfg );
    bs = bnx_of( "BXCfg.txt" );
    }
   catch( std::exception & e ) {
    check( false , cfg + ": " + e.what() );
    delete bk;
    destroy( kept );
    destroy( scratch );
    continue;
    }
   kept.block->register_Solver( bk );
   scratch.block->register_Solver( bs );
   int total_k = 0 , total_s = 0;
   std::size_t total_x = 0;
   for( std::size_t k = 0 ; k <= steps.size() ; ++k ) {
    const std::string name = cfg + ( max ? ", max, " : ", min, " ) +
                             ( k ? steps[ k - 1 ].first : "first solve" );
    if( k ) {
     steps[ k - 1 ].second( kept );
     steps[ k - 1 ].second( scratch );
     }
    int sk = Solver::kError , ss = Solver::kError;
    int nk = BoxBase::n_compute;
    try {
     sk = bk->compute();
     nk = BoxBase::n_compute - nk;
     }
    catch( std::exception & e ) {
     check( false , name + ": compute() threw " + e.what() );
     break;
     }
    int ns = BoxBase::n_compute;
    try {
     ss = bs->compute();
     ns = BoxBase::n_compute - ns;
     }
    catch( std::exception & e ) {
     check( false , name + ", from scratch: compute() threw " + e.what() );
     break;
     }
    const double vk = bk->get_var_value() , vs = bs->get_var_value();
    const bool ok = ( sk == Solver::kOK ) && ( ss == Solver::kOK ) &&
                    ( std::abs( vk - vs ) <=
                      tol * std::max( 1.0 , std::abs( vs ) ) );
    // the leaves of the tree kept by the scheme, those searched again and
    // the tests that found a leaf not concerned by a change
    const auto rep = static_cast< BranchAndXSolver * >( bk )
                                                   ->get_kept_tree_repair();
    if( k ) {
     total_k += nk;
     total_s += ns;
     total_x += rep.excluded;
     }
    std::cout << std::left << std::setw( 58 ) << name << std::right
              << std::scientific << std::setprecision( 9 ) << " value "
              << vk << " / " << vs << " nodes " << std::setw( 3 ) << nk
              << " / " << std::setw( 3 ) << ns << " leaves "
              << std::setw( 3 ) << rep.leaves << " seeds " << std::setw( 3 )
              << rep.seeds << " excluded " << std::setw( 3 ) << rep.excluded
              << ( rep.restarted ? " restart" : "" )
              << ( ok ? "  OK" : "  KO" ) << std::endl;
    check( ok , name + ": status " + std::to_string( sk ) + " value " +
           std::to_string( vk ) + ", from scratch status " +
           std::to_string( ss ) + " value " + std::to_string( vs ) );
    // the rest of the repair: each leaf is a seed or closed, and no more
    // bounds are lost than there are leaves
    std::cout << "    events " << rep.events << " merged " << rep.merged
              << " closed " << rep.closed << " corrected " << rep.corrected
              << " lost " << rep.lost << " reopened " << rep.reopened
              << " dropped " << rep.dropped
              << ( rep.kept ? " kept" : "" )
              << ( rep.from_leaf ? " from_leaf" : "" ) << " | restricted "
              << rep.restricted << " enlarged " << rep.enlarged
              << " objective " << rep.objective << " invalidated "
              << rep.invalidated << " unlocalized " << rep.unlocalized
              << " unclassified " << rep.unclassified << " reevaluated "
              << rep.reevaluated << " root " << rep.root << std::endl;
    check( ( rep.seeds + rep.closed == rep.leaves ) &&
           ( rep.lost <= rep.leaves ) ,
           name + ": leaves " + std::to_string( rep.leaves ) + ", seeds " +
           std::to_string( rep.seeds ) + ", closed " +
           std::to_string( rep.closed ) + ", lost " +
           std::to_string( rep.lost ) );
    }
   std::cout << "  " << cfg << ( max ? ", max" : ", min" )
             << ": nodes of the re-solves " << total_k
             << " kept / " << total_s << " from scratch, " << total_x
             << " excluded" << std::endl;
   destroy( kept );
   destroy( scratch );
   }

 // intBnXIncremental at 0: the re-solve is from the root
 auto off = make( 7 , false );
 auto bo = bnx_of( "BXCfg-reopt-scheme.txt" );
 set_int( bo , "intBnXIncremental" , 0 );
 off.block->register_Solver( bo );
 bo->compute();
 tighten( off );
 int no = BoxBase::n_compute;
 const int so = bo->compute();
 no = BoxBase::n_compute - no;
 const auto & rep = static_cast< BranchAndXSolver * >( bo )
                                                ->get_kept_tree_repair();
 std::cout << "  intBnXIncremental 0: nodes " << no << " leaves "
           << rep.leaves << std::endl;
 check( ( so == Solver::kOK ) && ( rep.leaves == 0 ) && ( rep.seeds == 0 ) ,
        "intBnXIncremental 0 has kept the tree of the scheme" );
 destroy( off );
 }

/*--------------------------------------------------------------------------*/
/// a restriction of a bound that leaves the optimum in the region, then a
/// relaxation of one, each saying that the region only shrinks or only
/// grows: the re-solves of a kept tree, by the own serial exploration and
/// by the sequential scheme, keep the incumbent of the compute() before,
/// the scheme loses no bound after the restriction, and the value is the
/// optimum in closed form

void test_kept_incumbent( void )
{
 std::cout << "the incumbent kept by the re-solves of a kept tree"
           << std::endl;
 const auto loose = []( Instance & inst ) {
  const auto shrink = Modification::eModCnsSide | Modification::eRegnShrink;
  const auto x = closed_point( inst.data , inst.max );
  for( std::size_t i = 0 ; i < x.size() ; ++i )
   if( std::floor( inst.data[ i ].u ) > x[ i ] ) {
    move_bound( inst , i , true , x[ i ] + 0.5 , shrink );
    return;
    }
  for( std::size_t i = 0 ; i < x.size() ; ++i )
   if( std::ceil( inst.data[ i ].l ) < x[ i ] ) {
    move_bound( inst , i , false , x[ i ] - 0.5 , shrink );
    return;
    }
  };
 const std::vector< std::pair< std::string ,
                    std::function< void( Instance & ) > > > steps = {
  { "restriction off the optimum" , loose } , { "relaxed bound" , relax } };

 for( const std::string cfg : { "BXCfg-reopt.txt" ,
                                "BXCfg-reopt-scheme-sequential.txt" } )
  for( bool max : { false , true } ) {
   auto inst = make( max ? 11 : 7 , max );
   Solver * bk = nullptr;
   try {
    bk = bnx_of( cfg );
    }
   catch( std::exception & e ) {
    check( false , cfg + ": " + e.what() );
    destroy( inst );
    continue;
    }
   inst.block->register_Solver( bk );
   const auto bx = static_cast< BranchAndXSolver * >( bk );
   const bool scheme = get_int( bk , "intTreeExplorer" );
   bk->compute();
   for( const auto & [ what , step ] : steps ) {
    const std::string name = cfg + ( max ? ", max, " : ", min, " ) + what;
    step( inst );
    const int st = bk->compute();
    const double v = bk->get_var_value();
    const double z = closed_form( inst.data , inst.max );
    const auto & rep = bx->get_kept_tree_repair();
    const bool kept = scheme ? rep.kept
                             : bx->get_frontier_counts().incumbent;
    std::cout << std::left << std::setw( 58 ) << name << std::right
              << " lost " << rep.lost << " leaves " << rep.leaves
              << ( kept ? " incumbent kept" : " incumbent lost" )
              << std::endl;
    check( ( st == Solver::kOK ) &&
           ( std::abs( v - z ) <= tol * std::max( 1.0 , std::abs( z ) ) ) ,
           name + ": status " + std::to_string( st ) + " value " +
           std::to_string( v ) + " instead of " + std::to_string( z ) );
    check( kept , name + ": the incumbent is lost" );
    if( scheme && ( what == steps.front().first ) )
     check( rep.lost == 0 , name + ": " + std::to_string( rep.lost ) +
            " bounds lost" );
    }
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/
/// the Modification that the branching of the relaxation issues on the
/// Block while compute() runs [see BoxFixing] are not changes of the
/// problem: by the own serial exploration and by the sequential scheme,
/// both keeping their tree, each re-solve evaluates the nodes of the same
/// BranchAndXSolver with the BoxRelaxation, whose branching issues none,
/// and a compute() with nothing changed evaluates none; a change of the
/// data of a Variable between two compute() (one fixed and freed again)
/// still discards the kept tree. By the stealing scheme, whose workers
/// branch on copies of the Block, the nodes are not deterministic, and a
/// compute() with nothing changed evaluates none. Each value is that of a
/// solve from scratch

void test_own_branching_Modification( void )
{
 std::cout << "re-solves of a kept tree with a branching that issues "
           << "Modification" << std::endl;
 const auto user_fixing = []( Instance & i ) {
  ( *i.x )[ 1 ].is_fixed( true );
  ( *i.x )[ 1 ].is_fixed( false );
  };
 const std::vector< std::pair< std::string ,
                    std::function< void( Instance & ) > > > steps = {
  { "nothing" , []( Instance & ) {} } ,
  { "tightened bound" , tighten } ,
  { "objective either way" ,
    []( Instance & i ) { reweigh( i , 2 , 2.5 , 1 ); } } ,
  { "nothing again" , []( Instance & ) {} } ,
  { "Variable fixed and freed" , user_fixing } ,
  { "relaxed bound" , relax }
  };

 // the BranchAndXSolver with BoxFixing and its twin with BoxRelaxation,
 // none if the nodes are not deterministic
 const std::vector< std::pair< std::string , std::string > > cfgs = {
  { "BXCfg-reopt-fixing.txt" , "BXCfg-reopt.txt" } ,
  { "BXCfg-reopt-scheme-fixing.txt" , "BXCfg-reopt-scheme-sequential.txt" } ,
  { "BXCfg-reopt-scheme-steal-fixing.txt" , "" } };

 for( const auto & [ cfg , twin ] : cfgs )
  for( bool max : { false , true } ) {
   const bool scheme = ( cfg.find( "scheme" ) != std::string::npos );
   auto fix = make( max ? 11 : 7 , max );
   auto ref = make( max ? 11 : 7 , max );
   auto scratch = make( max ? 11 : 7 , max );
   Solver * bf = nullptr;
   Solver * br = nullptr;
   Solver * bs = nullptr;
   try {
    bf = bnx_of( cfg );
    br = bnx_of( twin.empty() ? std::string( "BXCfg.txt" ) : twin );
    bs = bnx_of( "BXCfg.txt" );
    }
   catch( std::exception & e ) {
    check( false , cfg + ": " + e.what() );
    delete bf;
    delete br;
    destroy( fix );
    destroy( ref );
    destroy( scratch );
    continue;
    }
   fix.block->register_Solver( bf );
   ref.block->register_Solver( br );
   scratch.block->register_Solver( bs );
   for( std::size_t k = 0 ; k <= steps.size() ; ++k ) {
    const std::string name = cfg + ( max ? ", max, " : ", min, " ) +
                             ( k ? steps[ k - 1 ].first : "first solve" );
    if( k ) {
     steps[ k - 1 ].second( fix );
     steps[ k - 1 ].second( ref );
     steps[ k - 1 ].second( scratch );
     }
    int sf = Solver::kError , sr = Solver::kError , ss = Solver::kError;
    int nf = 0 , nr = 0;
    try {
     nf = BoxBase::n_compute;
     sf = bf->compute();
     nf = BoxBase::n_compute - nf;
     nr = BoxBase::n_compute;
     sr = br->compute();
     nr = BoxBase::n_compute - nr;
     ss = bs->compute();
     }
    catch( std::exception & e ) {
     check( false , name + ": compute() threw " + e.what() );
     break;
     }
    const auto rep = static_cast< BranchAndXSolver * >( bf )
                                                   ->get_kept_tree_repair();
    const double vf = bf->get_var_value() , vs = bs->get_var_value();
    const bool nothing = k && ( steps[ k - 1 ].first.substr( 0 , 7 ) ==
                                "nothing" );
    const bool fixed = k && ( steps[ k - 1 ].first ==
                              "Variable fixed and freed" );
    std::cout << std::left << std::setw( 60 ) << name << std::right
              << " nodes " << std::setw( 3 ) << nf << " / "
              << std::setw( 3 ) << nr << " leaves " << std::setw( 3 )
              << rep.leaves << std::endl;
    check( ( sf == Solver::kOK ) && ( sr == Solver::kOK ) &&
           ( ss == Solver::kOK ) &&
           ( std::abs( vf - vs ) <= tol * std::max( 1.0 , std::abs( vs ) ) ) ,
           name + ": status " + std::to_string( sf ) + " value " +
           std::to_string( vf ) + ", from scratch status " +
           std::to_string( ss ) + " value " + std::to_string( vs ) );
    if( nothing )
     check( nf == 0 , name + ": " + std::to_string( nf ) + " nodes "
            "evaluated with nothing changed" );
    if( ! twin.empty() )
     check( nf == nr , name + ": " + std::to_string( nf ) + " nodes, " +
            std::to_string( nr ) + " with a branching that issues no "
            "Modification" );
    if( scheme && k && ( ! nothing ) )
     check( fixed ? ( rep.leaves == 0 ) : ( rep.leaves > 0 ) ,
            name + ": " + std::to_string( rep.leaves ) + " leaves kept" );
    }
   destroy( fix );
   destroy( ref );
   destroy( scratch );
   }
 }

/*--------------------------------------------------------------------------*/
/// re-solves of a kept tree [see intBnXIncremental] of a Block with
/// sub-Block, the first of which has a weight of the Objective other than 1
/// [see Block::set_objective_weight()], after a change of the constant of
/// the Objective of that sub-Block that makes the objective better and one
/// that makes it worse: the bounds of the leaves move by the change times
/// the weight, 0 included, and the value of each re-solve is that of a
/// solve from scratch of the same problem

void test_incremental_weighted_objective( void )
{
 std::cout << "re-solves of a kept tree after a change of the Objective of "
           << "a weighted sub-Block" << std::endl;
 const auto root = random_data( 7 , false , 10 );
 std::vector< std::vector< Coord > > subs;
 for( unsigned k = 0 ; k < 2 ; ++k )
  subs.push_back( random_data( 11 + k , false , 4 ) );
 const auto constant = []( Block * b , double d ) {
  auto f = static_cast< BoxBlock * >( b )->function();
  f->set_constant_term( f->get_constant_term() + d );
  };

 for( const std::string cfg : { "BXCfg-reopt-scheme.txt" ,
                                "BXCfg-reopt-scheme-lazy.txt" } )
  for( bool max : { false , true } )
   for( double w : { 2.0 , 0.5 , 0.0 } ) {
    WeightedBoxBlock kept( root , subs , max );
    WeightedBoxBlock scratch( root , subs , max );
    kept.get_nested_Block( 0 )->set_objective_weight( w , eNoMod );
    scratch.get_nested_Block( 0 )->set_objective_weight( w , eNoMod );
    Solver * bk = nullptr;
    Solver * bs = nullptr;
    try {
     bk = bnx_of( cfg );
     bs = bnx_of( "BXCfg.txt" );
     }
    catch( std::exception & e ) {
     check( false , cfg + ": " + e.what() );
     delete bk;
     continue;
     }
    kept.register_Solver( bk );
    scratch.register_Solver( bs );
    // the change of the constant that makes the objective better, then
    // the one that makes it worse
    const double better = max ? 100 : -100;
    for( double d : { 0.0 , better , - better } ) {
     const std::string name = cfg + ( max ? ", max" : ", min" ) +
                              ", weight " + std::to_string( w ) +
                              ( d == 0 ? ", first solve"
                                       : ( d == better ? ", better"
                                                       : ", worse" ) );
     if( d != 0 ) {
      constant( kept.get_nested_Block( 0 ) , d );
      constant( scratch.get_nested_Block( 0 ) , d );
      }
     int sk = Solver::kError , ss = Solver::kError;
     try {
      sk = bk->compute();
      ss = bs->compute();
      }
     catch( std::exception & e ) {
      check( false , name + ": compute() threw " + e.what() );
      break;
      }
     const double vk = bk->get_var_value() , vs = bs->get_var_value();
     check( ( sk == Solver::kOK ) && ( ss == Solver::kOK ) &&
            ( std::abs( vk - vs ) <= tol * std::max( 1.0 , std::abs( vs ) ) ) ,
            name + ": status " + std::to_string( sk ) + " value " +
            std::to_string( vk ) + ", from scratch status " +
            std::to_string( ss ) + " value " + std::to_string( vs ) );
     }
    kept.unregister_Solvers( true );
    scratch.unregister_Solvers( true );
    }
 }

/*--------------------------------------------------------------------------*/
/// all the data of the instance replaced by those of another seed, by the
/// Modification of each bound and of each term, as a reload does

void reload( Instance & inst , unsigned seed )
{
 inst.data = random_data( seed , inst.max );
 for( std::size_t i = 0 ; i < inst.data.size() ; ++i ) {
  ( *inst.box )[ i ].set_rhs( inst.data[ i ].u );
  ( *inst.box )[ i ].set_lhs( inst.data[ i ].l );
  inst.f->modify_term( i , inst.data[ i ].b , inst.data[ i ].q );
  }
 }

/*--------------------------------------------------------------------------*/
/// re-solves of a retained tree after the data of the Block are all
/// replaced, as a reload does, and after restrictions: each value is that of
/// a solve from scratch, and the nodes evaluated by the retained tree stay
/// within twice those from scratch, i.e., the frontier does not grow with
/// the re-solves

void test_kept_tree_growth( void )
{
 std::cout << "re-solves of a kept tree after reloads and restrictions"
           << std::endl;
 for( bool max : { false , true } ) {
  auto kept = make( 7 , max );
  auto scratch = make( 7 , max );
  auto bk = new_bnx();
  auto bs = new_bnx();
  set_int( bk , "intReoptimize" , 1 );
  kept.block->register_Solver( bk );
  scratch.block->register_Solver( bs );
  const std::string tag = max ? "max" : "min";
  long total_k = 0 , total_s = 0;
  bool ok = true;
  const auto solve = [ & ]( const std::string & what ) {
   int nk = BoxBase::n_compute;
   const int sk = bk->compute();
   nk = BoxBase::n_compute - nk;
   int ns = BoxBase::n_compute;
   const int ss = bs->compute();
   ns = BoxBase::n_compute - ns;
   total_k += nk;
   total_s += ns;
   // the constant term moved by worsen(), which closed_form() leaves out
   const double opt = closed_form( kept.data , max ) +
                      kept.f->get_constant_term();
   const bool good = ( sk == Solver::kOK ) && ( ss == Solver::kOK ) &&
                     ( std::abs( bk->get_var_value() - opt ) <= tol ) &&
                     ( std::abs( bs->get_var_value() - opt ) <= tol );
   ok &= good;
   check( good , "kept tree, " + tag + ", " + what + ": status " +
          std::to_string( sk ) + " value " +
          std::to_string( bk->get_var_value() ) + ", from scratch " +
          std::to_string( bs->get_var_value() ) + ", optimum " +
          std::to_string( opt ) );
   };
  try {
   solve( "first solve" );
   for( unsigned r = 1 ; r <= 10 ; ++r ) {
    const std::string round = "round " + std::to_string( r );
    reload( kept , 100 + r );
    reload( scratch , 100 + r );
    solve( round + ", reload" );
    for( int t = 0 ; t < 2 ; ++t ) {
     tighten( kept );
     tighten( scratch );
     solve( round + ", tightened" );
     }
    worsen( kept );
    worsen( scratch );
    solve( round + ", objective no better" );
    }
   }
  catch( std::exception & e ) {
   check( false , "kept tree, " + tag + ": compute() threw " + e.what() );
   }
  std::cout << "  " << tag << ": nodes " << total_k << " kept / " << total_s
            << " from scratch" << ( ok ? "  OK" : "  KO" ) << std::endl;
  check( total_k <= 2 * total_s , "kept tree, " + tag + ": " +
         std::to_string( total_k ) + " nodes kept, " +
         std::to_string( total_s ) + " from scratch" );
  destroy( kept );
  destroy( scratch );
  }
 }

void test_cutoff_without_incumbent()
{
 for( int protocol : { 0 , 1 } )
  for( int threads : { 1 , 2 } ) {
   Instance inst;
   inst.data = { { 0 , 2 , 1 , -1 } };
   build( inst );
   BoxConstantPartial::provide_solution = false;
   BoxConstantPartial::result = BoxStrongPartial::result = Solver::kCutOff;
   auto bnx = new_bnx( "InnerBSCfg-parallel-partial.txt" );
   set_int( bnx , "intBoundingProtocol" , protocol );
   set_int( bnx , "intThreadForDifferentSolvers" , threads );
   inst.block->register_Solver( bnx );
   check( bnx->compute() == Solver::kLowPrecision ,
	  "cutoff without incumbent: root falsely fenced" );
   check( ! bnx->has_var_solution() && bnx->get_ub() == INF &&
	    std::abs( bnx->get_lb() + 0.25 ) < tol ,
	  "cutoff without incumbent: bound or absence of solution lost" );
   destroy( inst );
   }
 BoxConstantPartial::provide_solution = true;
 BoxConstantPartial::result = BoxStrongPartial::result = Solver::kStopTime;
 }

void test_inner_time_budget()
{
 class InspectableSolver : public BranchAndXSolver
 {
  public:
  Solver * inner() { return( f_RelaxationSolvers.front().second ); }
  };
 for( double own : { 60.0 , 0.01 } ) {
  Instance inst;
  inst.data = { { 1 , 1 , 1 , 0 } };
  build( inst );
  auto bnx = new InspectableSolver;
  bnx->set_par(
    bnx->str_par_str2idx( "strNameOfBlockSolverConfigurationFile" ) ,
    "InnerBSCfg-time-probe.txt" );
  bnx->set_par( Solver::dblMaxTime , 30.0 );
  inst.block->register_Solver( bnx );
  bnx->inner()->set_par( Solver::dblMaxTime , own );
  BoxTimeProbe::observed = -1;
  check( bnx->compute() == Solver::kOK , "time budget: solve failed" );
  check( BoxTimeProbe::observed > 0 &&
	   BoxTimeProbe::observed <= std::min( own , 30.0 ) ,
	 "time budget: inner solver received too much time" );
  check( bnx->inner()->get_dbl_par( Solver::dblMaxTime ) == own ,
	 "time budget: inner limit not restored" );
  destroy( inst );
  }

 Instance inst;
 inst.data = { { 0 , 2 , 1 , -1 } };
 build( inst );
 auto bnx = new InspectableSolver;
 bnx->set_par( bnx->str_par_str2idx( "strNameOfBlockSolverConfigurationFile" ) ,
	       "InnerBSCfg-time-probe.txt" );
 bnx->set_par( Solver::dblMaxTime , 30.0 );
 inst.block->register_Solver( bnx );
 BoxPartial::stop = true;
 BoxPartial::result = Solver::kLowPrecision;
 BoxPartial::certify_partial = false;
 check( bnx->compute() == Solver::kLowPrecision ,
	"time budget: missing warm state" );
 const int before_calls = BoxTimeProbe::calls;
 const int before_queries = BoxTimeProbe::queries;
 BoxPartial::n_branch = 0;
 BoxPartial::certify_partial = true;
 bnx->set_par( Solver::dblMaxTime , 0.0 );
 check( bnx->compute() == Solver::kStopTime ,
	"time budget: expired limit ignored" );
 check( BoxTimeProbe::calls == before_calls &&
	  BoxTimeProbe::queries == before_queries && BoxPartial::n_branch == 0 ,
	"time budget: stale inner results used after skipping compute" );
 check( bnx->get_lb() == -INF && bnx->get_ub() == INF ,
	"time budget: skipped fresh root published a stale certificate" );
 bnx->set_par( Solver::dblMaxTime , 30.0 );
 solve_and_check( bnx , inst , "resume after exhausted time budget" );
 destroy( inst );
 }

// A recursive mutex must be probed from another thread to detect a leaked lock.
void test_compute_unlock()
{
 class InspectableSolver : public BranchAndXSolver
 {
  public:
  void set_state( int state ) { f_state = state; }
  int state() const { return( f_state ); }
  };
 Instance inst;
 inst.data = { { 0.0 , 2.0 , 1.0 , -1.0 } };
 build( inst );
 InspectableSolver bnx;
 inst.block->register_Solver( &bnx );
 const auto check_unlocked = [ & ]( const std::string & name ) {
  bool acquired = false;
  std::thread probe( [ & ] {
   acquired = bnx.try_lock();
   if( acquired )
    bnx.unlock();
   } );
  probe.join();
  check( acquired , name );
  };

 bnx.set_state( Solver::kStillRunning );
 check( bnx.compute() == Solver::kError ,
	"recursive compute: expected kError" );
 check_unlocked( "recursive compute: Solver left locked" );

 // No inner configuration: worker creation throws before allocating a tree.
 bnx.set_state( Solver::kUnEval );
 set_int( &bnx , "intSolveMethod" , BranchAndXSolver::DFS );
 set_int( &bnx , "intMaxThread" , 2 );
 bool threw = false;
 try {
  bnx.compute();
  }
 catch( const std::logic_error & ) {
  threw = true;
  }
 check( threw , "worker configuration: expected exception" );
 check( bnx.state() == Solver::kError , "exception: state is not kError" );
 check_unlocked( "exception: Solver left locked" );

 set_int( &bnx , "intMaxThread" , 1 );
 bnx.set_par( bnx.str_par_str2idx( "strNameOfBlockSolverConfigurationFile" ) ,
	      "InnerBSCfg.txt" );
 check( bnx.compute() == Solver::kOK , "compute after exception: failed" );
 check_unlocked( "successful compute: Solver left locked" );
 inst.block->unregister_Solver( &bnx );
 destroy( inst );
 }

}  // namespace

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/
/// the excluded Block given to BranchAndXSolver reach its inner Solver,
/// those given before register_Solver() and those given after

void test_exclusions( void )
{
 std::cout << "exclusions passed to the inner Solver" << std::endl;
 auto inst = make( 7 , false );
 auto sub = new AbstractBlock( inst.block );
 inst.block->add_nested_Block( sub );
 const std::unordered_set< Block * > set = { sub };
 auto bnx = new_bnx( "InnerBSCfg-exclusions.txt" );
 bnx->set_excluded_blocks( & set );
 bnx->set_excluded_objectives( & set );
 BoxExclusions::blocks.clear();
 BoxExclusions::objectives.clear();
 BoxExclusions::at_attach = false;
 inst.block->register_Solver( bnx );
 solve_and_check( bnx , inst , "exclusions" );
 check( BoxExclusions::at_attach , "excluded Block given before set_Block" );
 check( BoxExclusions::blocks == set , "excluded Block given before" );
 check( BoxExclusions::objectives == set ,
	"excluded Objective given before" );
 bnx->set_excluded_blocks( nullptr );
 bnx->set_excluded_objectives( nullptr );
 check( BoxExclusions::blocks.empty() , "excluded Block cleared after" );
 check( BoxExclusions::objectives.empty() ,
	"excluded Objective cleared after" );
 destroy( inst );
 }

/*--------------------------------------------------------------------------*/
/// an instance of 2 ColVariable, the first one with optimum 3 in its box
/// [ -4.5 , 4.5 ] and the second one with a fractional one, so that the
/// tree has a root and two children, with a sub-Block that bounds the
/// first ColVariable to [ -4 , 0 ] by the OneVarConstraint lim

Instance make_bounded( BoxConstraint & lim )
{
 Instance inst;
 inst.data = { { -4.5 , 4.5 , 1 , -6 } , { -3.5 , 3.5 , 1 , -1 } };
 build( inst );
 auto sub = new AbstractBlock( inst.block );
 lim.set_variable( & ( *inst.x )[ 0 ] );
 lim.set_lhs( -4 );
 lim.set_rhs( 0 );
 sub->add_static_constraint( lim , "lim" );
 inst.block->add_nested_Block( sub );
 return( inst );
 }

/// the optimum of the instance of make_bounded() with lim or without it
double bounded_optimum( const Instance & inst , bool lim )
{
 auto data = inst.data;
 if( lim ) {
  data[ 0 ].l = std::max( data[ 0 ].l , -4.0 );
  data[ 0 ].u = std::min( data[ 0 ].u , 0.0 );
  }
 return( closed_form( data , inst.max ) );
 }

/// delete the instance of make_bounded() or of make() with a Constraint c
/// out of its groups, which goes after the Block and before its Variable
void destroy_with( Instance & inst , std::unique_ptr< Constraint > c )
{
 inst.block->unregister_Solvers( true );
 auto obj = inst.block->get_objective();
 delete inst.block;
 delete obj;
 inst.block = nullptr;
 c.reset();
 inst.box.reset();
 inst.x.reset();
 }

/// a compute() of bnx whose value is checked against opt, with the
/// compute() of the inner Solver it has run
void compute_and_check( Solver * bnx , double opt , const std::string & name ,
                        bool changedvars = true , int * runs = nullptr )
{
 const int n0 = BoxBase::n_compute;
 int status = Solver::kError;
 try {
  status = bnx->compute( changedvars );
  }
 catch( std::exception & e ) {
  check( false , name + ": compute() threw " + e.what() );
  return;
  }
 const int n = BoxBase::n_compute - n0;
 if( runs )
  *runs = n;
 const double v = bnx->get_var_value();
 const bool ok = ( status == Solver::kOK ) && ( std::abs( v - opt ) <= tol );
 std::cout << std::left << std::setw( 58 ) << name << std::right
           << std::scientific << std::setprecision( 9 ) << " value " << v
           << " optimum " << opt << " nodes " << std::setw( 3 ) << n
           << ( ok ? "  OK" : "  KO" ) << std::endl;
 check( ok , name + ": status " + std::to_string( status ) + " value " +
        std::to_string( v ) + ", optimum " + std::to_string( opt ) );
 }

/*--------------------------------------------------------------------------*/
/// re-solves of a kept tree of a Block whose excluded sub-Block bounds a
/// ColVariable more tightly than the Block, the bounds of the nodes being
/// those of the region of the relaxations, i.e., without that bound [see
/// intBnXIncremental]: after a restriction of the box of the Block that
/// cuts off the solution of the incumbent, but not the box of the
/// excluded sub-Block, the value is the optimum of the new problem, and so
/// it is after a change of the Objective, also with the own exploration
/// [see intReoptimize]

void test_excluded_bounds( void )
{
 std::cout << "re-solves of a kept tree with an excluded sub-Block that "
           << "bounds a ColVariable" << std::endl;
 const auto shrink = Modification::eModCnsSide | Modification::eRegnShrink;
 for( const std::string cfg : { "BXCfg-reopt-scheme.txt" ,
                                "BXCfg-reopt.txt" , "BXCfg-reopt2.txt" } ) {
  auto lim = std::make_unique< BoxConstraint >();
  auto inst = make_bounded( *lim );
  const std::unordered_set< Block * > set = {
   inst.block->get_nested_Block( 0 ) };
  Solver * bnx = nullptr;
  try {
   bnx = bnx_of( cfg );
   }
  catch( std::exception & e ) {
   check( false , cfg + ": " + e.what() );
   destroy_with( inst , std::move( lim ) );
   continue;
   }
  set_str( bnx , "strNameOfBlockSolverConfigurationFile" ,
           "InnerBSCfg-ignoring.txt" );
  bnx->set_excluded_blocks( & set );
  inst.block->register_Solver( bnx );
  compute_and_check( bnx , bounded_optimum( inst , false ) ,
                     cfg + ", first solve" );
  move_bound( inst , 0 , true , 1.5 , shrink );
  compute_and_check( bnx , bounded_optimum( inst , false ) ,
                     cfg + ", box of the Block below the incumbent" );
  reweigh( inst , 0 , 4 , 1 );
  compute_and_check( bnx , bounded_optimum( inst , false ) ,
                     cfg + ", objective either way" );
  destroy_with( inst , std::move( lim ) );
  }
 }

/*--------------------------------------------------------------------------*/
/// the excluded Block given after a solve, with no Modification since,
/// change the problem: the next compute() solves it from scratch, the tree
/// kept for reoptimization dropped [see intReoptimize and
/// intBnXIncremental], and so it does when they are cleared

void test_exclusions_after_solve( void )
{
 std::cout << "excluded Block given after a solve" << std::endl;
 for( const std::string cfg : { "BXCfg.txt" , "BXCfg-reopt.txt" ,
                                "BXCfg-reopt2.txt" ,
                                "BXCfg-reopt-scheme.txt" } ) {
  auto lim = std::make_unique< BoxConstraint >();
  auto inst = make_bounded( *lim );
  const std::unordered_set< Block * > set = {
   inst.block->get_nested_Block( 0 ) };
  Solver * bnx = nullptr;
  try {
   bnx = bnx_of( cfg );
   }
  catch( std::exception & e ) {
   check( false , cfg + ": " + e.what() );
   destroy_with( inst , std::move( lim ) );
   continue;
   }
  set_str( bnx , "strNameOfBlockSolverConfigurationFile" ,
           "InnerBSCfg-ignoring.txt" );
  inst.block->register_Solver( bnx );
  compute_and_check( bnx , bounded_optimum( inst , true ) ,
                     cfg + ", no excluded Block" );
  bnx->set_excluded_blocks( & set );
  compute_and_check( bnx , bounded_optimum( inst , false ) ,
                     cfg + ", excluded Block given after" );
  int runs = -1;
  compute_and_check( bnx , bounded_optimum( inst , false ) ,
                     cfg + ", the same excluded Block again" , true ,
                     & runs );
  check( runs == 0 , cfg + ": nothing changed, and the relaxations have "
         "been run " + std::to_string( runs ) + " times" );
  bnx->set_excluded_blocks( & set );
  compute_and_check( bnx , bounded_optimum( inst , false ) ,
                     cfg + ", the same set given again" , true , & runs );
  check( runs == 0 , cfg + ": the same set given again, and the "
         "relaxations have been run " + std::to_string( runs ) + " times" );
  bnx->set_excluded_blocks( nullptr );
  compute_and_check( bnx , bounded_optimum( inst , true ) ,
                     cfg + ", excluded Block cleared" );
  destroy_with( inst , std::move( lim ) );
  }
 }

/*--------------------------------------------------------------------------*/
/// a Constraint of the Block with a ColVariable y that is not of the Block
/// [see BranchAndXSolver::compute()]: a compute() with changedvars true
/// after a change of the value of y solves from scratch, while one with
/// nothing changed, or with changedvars false, gives the last answer (or
/// re-solves what the Modification say) without running the relaxations,
/// also with the tree kept [see intReoptimize and intBnXIncremental]

void test_changed_vars( void )
{
 std::cout << "changedvars with a ColVariable out of the Block" << std::endl;
 for( const std::string cfg : { "BXCfg.txt" , "BXCfg-reopt.txt" ,
                                "BXCfg-reopt2.txt" ,
                                "BXCfg-reopt-scheme.txt" } ) {
  ColVariable y;
  y.set_value( 1 );
  auto inst = make( 7 , false );
  auto row = std::make_unique< FRowConstraint >();
  row->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
                      { & ( *inst.x )[ 0 ] , 1.0 } , { & y , 1.0 } } ) );
  row->set_lhs( - INF );
  row->set_rhs( 100 );
  inst.block->add_static_constraint( *row , "row" );
  Solver * bnx = nullptr;
  try {
   bnx = bnx_of( cfg );
   }
  catch( std::exception & e ) {
   check( false , cfg + ": " + e.what() );
   destroy_with( inst , std::move( row ) );
   continue;
   }
  inst.block->register_Solver( bnx );
  const double opt = closed_form( inst.data , inst.max );
  int runs = -1;
  compute_and_check( bnx , opt , cfg + ", first solve" );
  compute_and_check( bnx , opt , cfg + ", nothing changed" , true , & runs );
  check( runs == 0 , cfg + ": nothing changed, and the relaxations have "
         "been run " + std::to_string( runs ) + " times" );
  y.set_value( 2 );
  compute_and_check( bnx , opt , cfg + ", y changed, changedvars false" ,
                     false , & runs );
  check( runs == 0 , cfg + ": changedvars false, and the relaxations "
         "have been run " + std::to_string( runs ) + " times" );
  y.set_value( 3 );
  compute_and_check( bnx , opt , cfg + ", y changed, changedvars true" ,
                     true , & runs );
  check( runs > 0 , cfg + ": y changed with changedvars true, and the "
         "last answer has been given" );
  compute_and_check( bnx , opt , cfg + ", nothing changed after" , true ,
                     & runs );
  check( runs == 0 , cfg + ": nothing changed after, and the relaxations "
         "have been run " + std::to_string( runs ) + " times" );
  worsen( inst );
  y.set_value( 4 );
  compute_and_check( bnx , closed_form( inst.data , inst.max ) + 3 ,
                     cfg + ", objective no better and y changed" , true ,
                     & runs );
  destroy_with( inst , std::move( row ) );
  }
 }

/*--------------------------------------------------------------------------*/
namespace {

/// a sub-Block that a Solver holds for a time under a Block of its own, as
/// LagrangianDualSolver does with its components, has that Block as father
/// while it is still a sub-Block of its own father: its ColVariable are of
/// the problem, so that a change of their value, which the solve itself
/// makes, does not make the next compute() solve from scratch, and the
/// excluded Block given to the BranchAndXSolver reach the inner Solver of
/// the copies of a parallel exploration also when that sub-Block is one

void test_lent_sub_Block( void )
{
 std::cout << "sub-Block held under another father" << std::endl;
 {
  std::vector< ColVariable > z( 1 );
  AbstractBlock holder;
  auto inst = make( 7 , false );
  auto sub = new AbstractBlock( inst.block );
  sub->add_static_variable( z , "z" );
  inst.block->add_nested_Block( sub );
  auto row = std::make_unique< FRowConstraint >();
  row->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
                      { & ( *inst.x )[ 0 ] , 1.0 } , { & z[ 0 ] , 1.0 } } ) );
  row->set_lhs( - INF );
  row->set_rhs( 100 );
  inst.block->add_static_constraint( *row , "row" );
  sub->set_f_Block( & holder );
  auto bnx = bnx_of( "BXCfg-reopt.txt" );
  inst.block->register_Solver( bnx );
  const double opt = closed_form( inst.data , inst.max );
  int runs = -1;
  compute_and_check( bnx , opt , "held sub-Block, first solve" );
  z[ 0 ].set_value( z[ 0 ].get_value() + 5 );
  compute_and_check( bnx , opt , "held sub-Block, its ColVariable changed" ,
                     true , & runs );
  check( runs == 0 , "a ColVariable of a held sub-Block taken as one out "
         "of the Block: the relaxations have been run " +
         std::to_string( runs ) + " times" );
  sub->set_f_Block( inst.block );
  destroy_with( inst , std::move( row ) );
  }

 const auto root = random_data( 7 , false , 10 );
 std::vector< std::vector< Coord > > subs;
 for( unsigned k = 0 ; k < 3 ; ++k )
  subs.push_back( random_data( 11 + k , false , 4 ) );
 AbstractBlock holder;
 auto block = new WeightedBoxBlock( root , subs , false );
 auto sub = block->get_nested_Block( 1 );
 const std::unordered_set< Block * > set = { sub };
 auto bnx = new_bnx( "InnerBSCfg-exclusions.txt" );
 set_int( bnx , "intSolveMethod" , BranchAndXSolver::DFS );
 set_int( bnx , "intMaxThread" , 4 );
 bnx->set_excluded_blocks( & set );
 sub->set_f_Block( & holder );
 BoxExclusions::blocks.clear();
 block->register_Solver( bnx );
 try {
  bnx->compute();
  }
 catch( const std::exception & e ) {
  check( false , std::string( "held sub-Block, parallel: compute() threw " )
         + e.what() );
  }
 // the last inner Solver given its set is one of a copy
 check( ( BoxExclusions::blocks.size() == 1 ) &&
        ( ! BoxExclusions::blocks.count( sub ) ) ,
        "held excluded sub-Block not given to the inner Solver of a copy" );
 std::cout << "held excluded sub-Block given to the copies: "
           << BoxExclusions::blocks.size() << " Block" << std::endl;
 sub->set_f_Block( block );
 block->unregister_Solvers( true );
 delete block;
 }

}  // namespace

/*--------------------------------------------------------------------------*/
/// the ColVariable out of the Block that a Constraint gets by a new
/// Function [see FRowConstraint::set_function()], whose Modification says
/// only that the coefficients have changed, and those that it gets while
/// the Modification of the BranchAndXSolver are inhibited, whose
/// Modification is lost, are read [see BranchAndXSolver::compute()]: a
/// change of their value makes the next compute() solve from scratch

void test_changed_vars_new_function( void )
{
 std::cout << "changedvars with a ColVariable that a new Function brings"
           << std::endl;
 ColVariable y , w;
 y.set_value( 1 );
 w.set_value( 1 );
 auto inst = make( 7 , false );
 auto row = std::make_unique< FRowConstraint >();
 row->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
                     { & ( *inst.x )[ 0 ] , 1.0 } } ) );
 row->set_lhs( - INF );
 row->set_rhs( 100 );
 inst.block->add_static_constraint( *row , "row" );
 auto bnx = bnx_of( "BXCfg-reopt.txt" );
 inst.block->register_Solver( bnx );
 const double opt = closed_form( inst.data , inst.max );
 int runs = -1;
 compute_and_check( bnx , opt , "new Function, first solve" );

 row->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
                     { & ( *inst.x )[ 0 ] , 1.0 } , { & y , 1.0 } } ) );
 compute_and_check( bnx , opt , "new Function with y" );
 compute_and_check( bnx , opt , "new Function, nothing changed" , true ,
                    & runs );
 check( runs == 0 , "new Function, nothing changed, and the relaxations "
        "have been run " + std::to_string( runs ) + " times" );
 y.set_value( 2 );
 compute_and_check( bnx , opt , "new Function, y changed" , true , & runs );
 check( runs > 0 , "y brought by a new Function changed, and the last "
        "answer has been given" );

 bnx->inhibit_Modification( true );
 row->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
                     { & ( *inst.x )[ 0 ] , 1.0 } , { & y , 1.0 } ,
                     { & w , 1.0 } } ) );
 bnx->inhibit_Modification( false );
 compute_and_check( bnx , opt , "Function inhibited, with w" );
 w.set_value( 2 );
 compute_and_check( bnx , opt , "Function inhibited, w changed" , true ,
                    & runs );
 check( runs > 0 , "w brought by a Function whose Modification was "
        "inhibited changed, and the last answer has been given" );
 destroy_with( inst , std::move( row ) );
 }

/*--------------------------------------------------------------------------*/
/// the pool of solutions of a Block whose BlockConfig (BlockCfg-rows.txt)
/// asks for the Solution that keeps only the RowConstraint [see
/// AbstractBlock::get_Solution()], in the serial exploration, the parallel
/// depth-first one with 4 workers, whose copies of the Block are given its
/// BlockConfig, and the schemes with 4 workers: the optimum is found, the
/// pool has more than one solution, sorted by value, and none of them
/// writes the ColVariable; whether two of them of the same value are the
/// same point cannot be told, since they keep none of it [see
/// BXSolutionPool]

void test_solution_configuration( void )
{
 std::cout << "a pool of Solution chosen by the BlockConfig" << std::endl;
 static constexpr double mark = 1e30;   // in the ColVariable, never written
 for( bool max : { false , true } )
  for( const std::string cfg : { "BXCfg-pool.txt" , "BXCfg-pool-dfs.txt" ,
                                 "BXCfg-pool-dfs4.txt" ,
                                 "BXCfg-pool-scheme.txt" } ) {
   const std::string tag = "Solution chosen, " + cfg +
                           ( max ? ", max" : ", min" );
   auto inst = make_copyable( max ? 11 : 7 , max , 10 );
   std::unique_ptr< Configuration > c(
                         Configuration::deserialize( "BlockCfg-rows.txt" ) );
   auto bc = dynamic_cast< BlockConfig * >( c.get() );
   check( bc , tag + ": BlockCfg-rows.txt has no BlockConfig" );
   if( bc )
    bc->apply( inst.block );
   auto bnx = bnx_of( cfg );
   inst.block->register_Solver( bnx );
   int status = Solver::kError;
   try {
    status = bnx->compute();
    }
   catch( std::exception & e ) {
    check( false , tag + ": compute() threw " + e.what() );
    destroy( inst );
    continue;
    }
   const double opt = closed_form( inst.data , inst.max );
   check( ( status == Solver::kOK ) &&
          ( std::abs( bnx->get_var_value() - opt ) <= tol ) ,
          tag + ": status " + std::to_string( status ) + ", value " +
          std::to_string( bnx->get_var_value() ) );
   auto x = inst.block->get_static_variable_v< ColVariable >( "x" );
   std::vector< double > vals;
   do {
    const std::string k = tag + ", solution " +
                          std::to_string( vals.size() );
    for( auto & xi : *x )
     xi.set_value( mark );
    bnx->get_var_solution();
    bool kept = true;
    for( const auto & xi : *x )
     kept &= ( xi.get_value() == mark );
    check( kept , k + ": it writes the ColVariable" );
    const double v = bnx->get_var_value();
    if( ! vals.empty() )
     check( inst.max ? v <= vals.back() + tol : v >= vals.back() - tol ,
            k + ": better than the one before it" );
    vals.push_back( v );
    } while( bnx->new_var_solution() );
   std::cout << "  " << tag << ": " << vals.size() << " solutions"
             << std::endl;
   check( vals.size() >= 2 , tag + ": " + std::to_string( vals.size() ) +
          " solutions" );
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/
/// the best solution of the pool that becomes the incumbent: after a solve
/// with a pool and a tree kept, by the own serial exploration
/// (BXCfg-pool-reopt.txt) and by the scheme (BXCfg-pool-reopt-scheme.txt),
/// a bound is moved so as to cut the incumbent off but not the first
/// solution of the pool; the re-solve finds the optimum, and it has had an
/// incumbent from the start [see BranchAndXSolver::get_frontier_counts()
/// and BranchAndXSolver::get_kept_tree_repair()], which can only be the
/// solution of the pool

void test_pool_promotion( void )
{
 std::cout << "a solution of the pool promoted" << std::endl;
 const auto shrink = Modification::eModCnsSide | Modification::eRegnShrink;
 for( bool max : { false , true } )
  for( const std::string cfg : { "BXCfg-pool-reopt.txt" ,
                                 "BXCfg-pool-reopt-scheme.txt" } ) {
   const bool scheme = ( cfg == "BXCfg-pool-reopt-scheme.txt" );
   const std::string tag = "promotion, " + cfg + ( max ? ", max" : ", min" );
   auto inst = make( max ? 11 : 7 , max );
   auto bnx = bnx_of( cfg );
   inst.block->register_Solver( bnx );
   solve_and_check( bnx , inst , tag + ", first" );
   auto x = inst.block->get_static_variable_v< ColVariable >( "x" );
   const auto point = [ & ]( void ) {
    bnx->get_var_solution();
    std::vector< double > p;
    for( const auto & xi : *x )
     p.push_back( xi.get_value() );
    return( p );
    };
   const auto best = point();
   if( ! bnx->new_var_solution() ) {
    check( false , tag + ": no pool" );
    destroy( inst );
    continue;
    }
   const auto next = point();
   std::size_t i = 0;
   while( ( i < best.size() ) && ( best[ i ] == next[ i ] ) )
    ++i;
   if( i == best.size() ) {
    check( false , tag + ": the first solution of the pool is the "
           "incumbent" );
    destroy( inst );
    continue;
    }
   // the incumbent cut off, the solution of the pool in the region
   if( next[ i ] < best[ i ] )
    move_bound( inst , i , true , best[ i ] - 0.5 , shrink );
   else
    move_bound( inst , i , false , best[ i ] + 0.5 , shrink );
   solve_and_check( bnx , inst , tag + ", incumbent cut off" );
   const auto bx = static_cast< BranchAndXSolver * >( bnx );
   const bool promoted = scheme ? bx->get_kept_tree_repair().kept
                                : bx->get_frontier_counts().incumbent;
   check( promoted , tag + ": no incumbent from the pool" );
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/
/// the solutions carried across compute() whatever the exploration [see
/// BranchAndXSolver::carry_solutions()]: by the own serial exploration and
/// by the scheme, which keep their tree (BXCfg-pool-reopt.txt and
/// BXCfg-pool-reopt-scheme.txt), and by the parallel depth-first one and
/// the stealing scheme on 4 workers, which keep none
/// (BXCfg-pool-reopt-dfs4.txt and BXCfg-pool-reopt-scheme4.txt). After a
/// first solve, (i) a bound is moved so as to leave the incumbent in the
/// region, (ii) the Objective is shifted by a constant, which leaves the
/// incumbent optimal with another value, and (iii) a bound is moved so as
/// to cut the incumbent off but not the first solution of the pool; after
/// each, the re-solve finds the optimum and has started from a solution of
/// the last one [see BranchAndXSolver::get_frontier_counts()], which after
/// (ii) has been valued again, since the value found is the new optimum,
/// and after (iii) can only be the solution of the pool

void test_carried_solutions( void )
{
 std::cout << "the solutions carried by every exploration" << std::endl;
 const auto shrink = Modification::eModCnsSide | Modification::eRegnShrink;
 for( bool max : { false , true } )
  for( const std::string cfg : { "BXCfg-pool-reopt.txt" ,
                                 "BXCfg-pool-reopt-scheme.txt" ,
                                 "BXCfg-pool-reopt-dfs4.txt" ,
                                 "BXCfg-pool-reopt-scheme4.txt" } ) {
   const std::string tag = "carried, " + cfg + ( max ? ", max" : ", min" );
   auto inst = make_copyable( max ? 11 : 7 , max , 10 );
   auto bnx = bnx_of( cfg );
   inst.block->register_Solver( bnx );
   const auto bx = static_cast< BranchAndXSolver * >( bnx );
   auto x = inst.block->get_static_variable_v< ColVariable >( "x" );
   const auto point = [ & ]( void ) {
    bnx->get_var_solution();
    std::vector< double > p;
    for( const auto & xi : *x )
     p.push_back( xi.get_value() );
    return( p );
    };
   solve_and_check( bnx , inst , tag + ", first" );

   // (i) a bound off the incumbent
   auto inc = point();
   std::size_t i = 0;
   while( ( i < inc.size() ) &&
          ( std::floor( inst.data[ i ].u ) <= inc[ i ] ) &&
          ( std::ceil( inst.data[ i ].l ) >= inc[ i ] ) )
    ++i;
   if( i == inc.size() ) {
    check( false , tag + ": no bound off the incumbent" );
    destroy( inst );
    continue;
    }
   if( std::floor( inst.data[ i ].u ) > inc[ i ] )
    move_bound( inst , i , true , inc[ i ] + 0.5 , shrink );
   else
    move_bound( inst , i , false , inc[ i ] - 0.5 , shrink );
   solve_and_check( bnx , inst , tag + ", incumbent in the region" );
   check( bx->get_frontier_counts().incumbent ,
          tag + ", incumbent in the region: no solution carried" );

   // (ii) the Objective shifted, the incumbent valued again
   worsen( inst );
   const double shift = inst.f->get_constant_term();
   solve_and_check( bnx , inst , tag + ", Objective shifted" , shift );
   check( bx->get_frontier_counts().incumbent ,
          tag + ", Objective shifted: no solution carried" );

   // (iii) the incumbent cut off, the first solution of the pool promoted
   inc = point();
   if( ! bnx->new_var_solution() ) {
    check( false , tag + ": no pool" );
    destroy( inst );
    continue;
    }
   const auto next = point();
   i = 0;
   while( ( i < inc.size() ) && ( inc[ i ] == next[ i ] ) )
    ++i;
   if( i == inc.size() ) {
    check( false , tag + ": the first solution of the pool is the "
           "incumbent" );
    destroy( inst );
    continue;
    }
   if( next[ i ] < inc[ i ] )
    move_bound( inst , i , true , inc[ i ] - 0.5 , shrink );
   else
    move_bound( inst , i , false , inc[ i ] + 0.5 , shrink );
   solve_and_check( bnx , inst , tag + ", incumbent cut off" , shift );
   check( bx->get_frontier_counts().incumbent ,
          tag + ", incumbent cut off: no solution of the pool promoted" );
   destroy( inst );
   }
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::vector< void ( * )( void ) > cases = {
  test_closed_form ,
  test_strategies ,
  test_tree_explorer ,
  test_scheme_locality ,
  test_plunge ,
  test_maximization ,
  test_best_estimate ,
  test_usable_partial_results ,
  test_heuristic ,
  test_heuristic_locked_Block ,
  test_race ,
  test_cutoff ,
  test_infeasible ,
  test_integral_root ,
  test_heuristics_only ,
  test_leaf_bound ,
  test_tree_log ,
  test_worker_stats ,
  test_inner_exception ,
  test_limits ,
  test_node_state ,
  test_resume ,
  test_checkpoint ,
  test_solution_pool ,
  test_solution_configuration ,
  test_pool_promotion ,
  test_carried_solutions ,
  test_parameters ,
  test_detach_reattach ,
  test_objective_change ,
  test_inhibited_Modification ,
  test_integrality_change ,
  test_incremental ,
  test_kept_incumbent ,
  test_own_branching_Modification ,
  test_incremental_weighted_objective ,
  test_kept_tree_growth ,
  test_compute_unlock ,
  test_parallel_no_copy ,
  test_parallel_composite_no_copy ,
  test_parallel_weighted_copy ,
  test_parallel_generated_weighted_copy ,
  test_parallel_copy_locked_Block ,
  test_parallel_solvers_identity_lent ,
  test_cutoff_without_incumbent ,
  test_inner_time_budget ,
  test_bad_certificates ,
  test_bound_only_partial_results ,
  test_numeric_closure_bound ,
  test_infinite_bound ,
  test_no_proof ,
  test_exclusions ,
  test_excluded_bounds ,
  test_exclusions_after_solve ,
  test_changed_vars ,
  test_changed_vars_new_function ,
  test_lent_sub_Block ,
  test_partial_results ,
  test_partial_status_range ,
  test_missing_partial_bound ,
  test_partial_child_without_solution ,
  test_mixed_partial_results ,
  test_large_finite_incumbent ,
  test_concerned_columns
  };

 for( auto c : cases ) {
  try {
   c();
   }
  catch( std::exception & e ) {
   check( false , std::string( "exception " ) + e.what() );
   }
  }

 std::cout << ( n_fail ? "Some test FAILED!!" : "All tests passed!!" )
           << std::endl;
 return( n_fail ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File test.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
