#pragma once
// Reports the progress of a long function to the user, and stops it on request. Stopping
// throws run_stopped, which guard() turns into error_code::cancelled.

#include <tetramesh/progress.hpp>

#include <algorithm>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstddef>
#include <thread>
#include <utility>
#include <vector>

namespace tetramesh::support
{
    struct run_stopped
    {
    };

    class progress_scope;

    class run_monitor
    {
    public:
        /// The stages of a function in their order. The weights are their usual shares of the
        /// time.
        using stages = std::vector<std::pair<progress_stage, double>>;

        /// To be created by the thread that called the function. If the callback is empty,
        /// nothing is measured.
        run_monitor( const progress_callback& callback, stages list )
            : m_callback( callback ), m_stages( std::move( list ) )
        {
        }
        run_monitor( const run_monitor& ) = delete;
        run_monitor& operator=( const run_monitor& ) = delete;

        /// Starts a stage of the list and reports it. Stages can be left out.
        progress_scope begin( progress_stage stage );

        /// By any thread: throws run_stopped if the run has to stop.
        void check()
        {
            if ( !m_callback ) return;
            if ( m_stopped.load( std::memory_order_relaxed ) ) throw run_stopped();
            if ( std::this_thread::get_id() != m_caller ) return;
            constexpr std::chrono::milliseconds interval( 50 );
            if ( std::chrono::steady_clock::now() - m_last >= interval ) report();
        }

    private:
        friend class progress_scope;

        // The calls of advance() that a part of the run is expected to take.
        struct work
        {
            double low = 0, high = 0; // of the whole run
            double units = 0;
            bool estimated = false;
        };

        void report()
        {
            m_last = std::chrono::steady_clock::now();
            m_fraction = std::clamp( m_work.low + ( m_work.high - m_work.low ) * part_done(), m_fraction, 1.0 );
            if ( m_callback( progress{ m_stage, m_fraction } ) ) return;
            m_stopped = true;
            throw run_stopped();
        }
        [[nodiscard]] double part_done() const
        {
            if ( !( m_work.units > 0 ) ) return 0;
            const double part = static_cast<double>( m_done.load( std::memory_order_relaxed ) ) / m_work.units;
            // An estimate can be too low: slows down from 0.8 on and never reaches 1.
            if ( m_work.estimated && part > 0.8 ) return 1.0 - 0.04 / ( part - 0.6 );
            return std::min( part, 1.0 );
        }

        const progress_callback& m_callback;
        stages m_stages;
        std::thread::id m_caller = std::this_thread::get_id();
        std::chrono::steady_clock::time_point m_last{};
        progress_stage m_stage{};
        double m_fraction = 0;
        work m_work;
        std::atomic<std::size_t> m_done{ 0 };
        std::atomic<bool> m_stopped{ false };
    };

    /// A part of the run. Empty: does nothing.
    class progress_scope
    {
    public:
        progress_scope() = default;

        [[nodiscard]] bool active() const noexcept { return m_monitor != nullptr; }

        /// The part between two fractions of this one.
        [[nodiscard]] progress_scope part( double from, double to ) const
        {
            const double size = m_high - m_low;
            return { m_monitor, m_low + from * size, m_low + to * size };
        }
        /// Pass k of a loop that ends when little is left: half of what the passes before it
        /// left.
        [[nodiscard]] progress_scope pass( std::size_t k ) const
        {
            double left = 1;
            for ( std::size_t i = 0; i < k; ++i ) left *= 0.5;
            return part( 1 - left, 1 - 0.5 * left );
        }

        // Only by the thread that called the function, outside of parallel loops.
        /// This part takes `units` calls of advance().
        void expect( std::size_t units ) const { start( static_cast<double>( units ), false ); }
        /// The same if `units` is an estimate.
        void estimate( double units ) const { start( units, true ); }

        // By any thread. These throw run_stopped if the run has to stop.
        void check() const
        {
            if ( m_monitor != nullptr ) m_monitor->check();
        }
        void advance() const
        {
            if ( m_monitor == nullptr ) return;
            m_monitor->m_done.fetch_add( 1, std::memory_order_relaxed );
            m_monitor->check();
        }

    private:
        friend class run_monitor;
        progress_scope( run_monitor* monitor, double low, double high )
            : m_monitor( monitor ), m_low( low ), m_high( high )
        {
        }

        void start( double units, bool estimated ) const
        {
            if ( m_monitor == nullptr ) return;
            m_monitor->m_work = { m_low, m_high, units, estimated };
            m_monitor->m_done = 0;
            m_monitor->check();
        }

        run_monitor* m_monitor = nullptr;
        double m_low = 0, m_high = 0;
    };

    inline progress_scope run_monitor::begin( progress_stage stage )
    {
        if ( !m_callback ) return {};
        double before = 0, own = 0, total = 0;
        bool found = false;
        for ( const auto& [ s, weight ] : m_stages )
        {
            if ( s == stage )
            {
                own = weight;
                found = true;
            }
            else if ( !found )
                before += weight;
            total += weight;
        }
        assert( found );
        const progress_scope scope( this, before / total, ( before + own ) / total );
        m_stage = stage;
        m_work = { scope.m_low, scope.m_high, 0, false };
        report();
        return scope;
    }
} // namespace tetramesh::support
