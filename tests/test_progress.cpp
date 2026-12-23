#include "meshes.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/support/parallel.hpp"
#include "tetramesh/support/run_monitor.hpp"

#include <tetramesh/adapt.hpp>
#include <tetramesh/generate.hpp>
#include <tetramesh/progress.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <thread>
#include <vector>

namespace tetramesh
{
    namespace
    {
        generate_options improved( double h, unsigned threads )
        {
            generate_options o;
            o.refinement.enabled = true;
            o.refinement.size.global_size = h;
            o.optimization.enabled = true;
            o.threads = threads;
            return o;
        }

        // Records the calls, and checks what holds for all of them.
        class recorder
        {
        public:
            bool operator()( const progress& p )
            {
                EXPECT_EQ( std::this_thread::get_id(), m_caller );
                EXPECT_GE( p.fraction, m_fraction );
                EXPECT_LE( p.fraction, 1.0 );
                m_fraction = p.fraction;
                if ( m_stages.empty() || m_stages.back() != p.stage ) m_stages.push_back( p.stage );
                return true;
            }
            [[nodiscard]] const std::vector<progress_stage>& stages() const { return m_stages; }

        private:
            std::thread::id m_caller = std::this_thread::get_id();
            double m_fraction = 0;
            std::vector<progress_stage> m_stages;
        };

        // Stops at the given call within a stage.
        progress_callback stop_in( progress_stage stage, std::size_t call )
        {
            return [ stage, call, n = std::size_t{ 0 } ]( const progress& p ) mutable
            {
                return p.stage != stage || ++n != call;
            };
        }

        TEST( Progress, StagesOfGenerate )
        {
            const auto m = test::uv_sphere_mesh( 20, 40 );
            for ( const unsigned threads : { 1u, 3u } )
            {
                auto o = improved( 0.12, threads );
                const auto plain = generate( m.view(), o );
                recorder calls;
                o.on_progress = std::ref( calls );
                const auto reported = generate( m.view(), o );
                ASSERT_TRUE( plain );
                ASSERT_TRUE( reported );
                EXPECT_EQ( reported->mesh.tetrahedra, plain->mesh.tetrahedra );
                EXPECT_EQ( reported->mesh.coordinates, plain->mesh.coordinates );
                EXPECT_EQ( calls.stages(),
                           ( std::vector{ progress_stage::input_validation, progress_stage::tetrahedralization,
                                          progress_stage::boundary_recovery, progress_stage::refinement,
                                          progress_stage::optimization, progress_stage::output } ) );
            }
        }

        TEST( Progress, GenerateStopsInEveryStage )
        {
            const auto m = test::uv_sphere_mesh( 20, 40 );
            for ( const progress_stage stage : { progress_stage::input_validation, progress_stage::tetrahedralization,
                                                 progress_stage::boundary_recovery, progress_stage::refinement,
                                                 progress_stage::optimization, progress_stage::output } )
            {
                auto o = improved( 0.3, 2 );
                o.on_progress = stop_in( stage, 1 );
                const auto r = generate( m.view(), o );
                ASSERT_FALSE( r ) << to_string( stage );
                EXPECT_EQ( r.error().code, error_code::cancelled );
            }
        }

        TEST( Progress, GenerateStopsInsideTheRounds )
        {
            const auto m = test::hollow_box_mesh();
            for ( const unsigned threads : { 1u, 3u } )
                for ( const std::size_t call : { 2u, 5u, 9u } )
                {
                    auto o = improved( 0.12, threads );
                    o.on_progress = stop_in( progress_stage::refinement, call );
                    const auto r = generate( m.view(), o );
                    ASSERT_FALSE( r );
                    EXPECT_EQ( r.error().code, error_code::cancelled );
                }
            // The thread pool still works.
            EXPECT_TRUE( generate( m.view(), improved( 0.4, 3 ) ) );
        }

        TEST( Progress, ExceptionsOfTheCallbackPassThrough )
        {
            const auto m = test::hollow_box_mesh();
            auto o = improved( 0.15, 3 );
            std::size_t n = 0;
            o.on_progress = [ & ]( const progress& p )
            {
                if ( p.stage == progress_stage::refinement && ++n == 3 ) throw std::runtime_error( "mine" );
                return true;
            };
            EXPECT_THROW( ( void )generate( m.view(), o ), std::runtime_error );
        }

        TEST( Progress, FunctionsThatChangeAMesh )
        {
            const auto m = test::uv_sphere_mesh( 12, 24 );
            const auto g = generate( m.view(), improved( 0.3, 2 ) );
            ASSERT_TRUE( g );
            const auto check = [ & ]( progress_stage main, auto run )
            {
                recorder calls;
                EXPECT_TRUE( run( std::ref( calls ) ) );
                EXPECT_EQ( calls.stages(), ( std::vector{ progress_stage::input_validation, main,
                                                          progress_stage::optimization, progress_stage::output } ) );
                for ( const progress_stage stage : calls.stages() )
                {
                    const auto r = run( stop_in( stage, 1 ) );
                    ASSERT_FALSE( r ) << to_string( stage );
                    EXPECT_EQ( r.error().code, error_code::cancelled );
                }
            };
            check( progress_stage::refinement,
                   [ & ]( const progress_callback& f )
                   {
                       adapt_options o;
                       o.refinement.size.global_size = 0.2;
                       o.on_progress = f;
                       return refine_mesh( g->mesh, m.view(), o );
                   } );
            check( progress_stage::coarsening,
                   [ & ]( const progress_callback& f )
                   {
                       coarsen_options o;
                       o.size.global_size = 0.8;
                       o.on_progress = f;
                       return coarsen_mesh( g->mesh, m.view(), o );
                   } );
            check( progress_stage::anisotropic_adaptation,
                   [ & ]( const progress_callback& f )
                   {
                       anisotropic_options o;
                       o.metric.function = []( const std::array<double, 3>& )
                       {
                           return isotropic_metric( 0.3 );
                       };
                       o.on_progress = f;
                       return adapt_anisotropic( g->mesh, m.view(), o );
                   } );
        }

        TEST( RunMonitor, FractionsOfTheParts )
        {
            std::vector<double> fractions;
            const progress_callback record = [ & ]( const progress& p )
            {
                fractions.push_back( p.fraction );
                std::this_thread::sleep_for( std::chrono::milliseconds( 60 ) ); // so that the next call is due
                return true;
            };
            support::run_monitor monitor( record,
                                          { { progress_stage::refinement, 1 }, { progress_stage::output, 3 } } );
            const support::progress_scope refinement = monitor.begin( progress_stage::refinement );
            refinement.part( 0, 0.5 ).expect( 2 );
            refinement.advance();
            refinement.advance();
            refinement.advance(); // more than expected
            const support::progress_scope output = monitor.begin( progress_stage::output );
            output.pass( 1 ).expect( 1 );
            output.advance();
            const std::vector<double> expected{ 0, 0, 0.0625, 0.125, 0.125, 0.25, 0.625, 0.8125 };
            ASSERT_EQ( fractions.size(), expected.size() );
            for ( std::size_t i = 0; i < expected.size(); ++i ) EXPECT_NEAR( fractions[ i ], expected[ i ], 1e-12 );
        }

        TEST( RunMonitor, AnEstimateNeverReachesTheEnd )
        {
            double last = 0;
            const progress_callback record = [ & ]( const progress& p )
            {
                last = p.fraction;
                return true;
            };
            support::run_monitor monitor( record, { { progress_stage::refinement, 1 } } );
            const support::progress_scope scope = monitor.begin( progress_stage::refinement );
            scope.estimate( 10 );
            for ( int i = 0; i < 1000; ++i ) scope.advance();
            std::this_thread::sleep_for( std::chrono::milliseconds( 60 ) );
            scope.check();
            EXPECT_GT( last, 0.9 );
            EXPECT_LT( last, 1.0 );
        }

        TEST( RunMonitor, TheListGivesTheOrderOfTheStages )
        {
            std::vector<double> fractions;
            const progress_callback record = [ & ]( const progress& p )
            {
                fractions.push_back( p.fraction );
                return true;
            };
            support::run_monitor monitor( record, { { progress_stage::output, 1 },
                                                    { progress_stage::optimization, 2 },
                                                    { progress_stage::refinement, 1 } } );
            monitor.begin( progress_stage::output );
            monitor.begin( progress_stage::optimization );
            monitor.begin( progress_stage::refinement );
            EXPECT_EQ( fractions, ( std::vector<double>{ 0, 0.25, 0.75 } ) );
        }

        TEST( RunMonitor, StopsAllThreads )
        {
            const progress_callback stop = []( const progress& p )
            {
                return p.stage != progress_stage::output;
            };
            support::run_monitor monitor( stop, { { progress_stage::refinement, 1 }, { progress_stage::output, 1 } } );
            const support::progress_scope scope = monitor.begin( progress_stage::refinement );
            EXPECT_THROW( monitor.begin( progress_stage::output ), support::run_stopped );
            std::vector<char> stopped( 64, 0 );
            const auto r = support::guard( "f",
                                           [ & ]() -> result<void>
                                           {
                                               support::parallel_for( stopped.size(), 1, 4,
                                                                      [ & ]( std::size_t b, std::size_t )
                                                                      {
                                                                          stopped[ b ] = 1;
                                                                          scope.check();
                                                                          stopped[ b ] = 0;
                                                                      } );
                                               return {};
                                           } );
            ASSERT_FALSE( r );
            EXPECT_EQ( r.error().code, error_code::cancelled );
            EXPECT_EQ( std::count( stopped.begin(), stopped.end(), 1 ), 64 );
        }
    } // namespace
} // namespace tetramesh
