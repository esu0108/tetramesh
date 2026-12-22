#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <mutex>
#include <thread>
#include <vector>

namespace tetramesh::support
{
    namespace
    {
        thread_local bool t_in_parallel = false;

        struct job
        {
            std::size_t n = 0;
            std::size_t grain = 1;
            std::size_t chunks = 0;
            function_ref<void( std::size_t, std::size_t )> f;
            std::atomic<std::size_t> next{ 0 };
            std::mutex error_mutex;
            std::size_t error_chunk = std::numeric_limits<std::size_t>::max();
            std::exception_ptr error;

            void run_chunks()
            {
                for ( ;; )
                {
                    const std::size_t k = next.fetch_add( 1, std::memory_order_relaxed );
                    if ( k >= chunks ) return;
                    const std::size_t b = k * grain;
                    const std::size_t e = std::min( n, b + grain );
                    try
                    {
                        f( b, e );
                    }
                    catch ( ... )
                    {
                        std::lock_guard<std::mutex> lock( error_mutex );
                        if ( k < error_chunk )
                        {
                            error_chunk = k;
                            error = std::current_exception();
                        }
                    }
                }
            }
        };

        // One job at a time; a second caller runs its loop itself.
        class pool
        {
        public:
            ~pool()
            {
                {
                    std::lock_guard<std::mutex> lock( m_mutex );
                    m_stop = true;
                }
                m_wake.notify_all();
                for ( auto& t : m_workers ) t.join();
            }

            // False if the pool is busy.
            bool run( job& j, unsigned helpers )
            {
                std::unique_lock<std::mutex> busy( m_run_mutex, std::try_to_lock );
                if ( !busy.owns_lock() ) return false;
                {
                    std::lock_guard<std::mutex> lock( m_mutex );
                    while ( m_workers.size() < helpers )
                        m_workers.emplace_back(
                            [ this ]
                            {
                                work();
                            } );
                    m_job = &j;
                    m_wanted = helpers;
                    m_active = 0;
                    ++m_generation;
                }
                m_wake.notify_all();
                t_in_parallel = true;
                j.run_chunks();
                t_in_parallel = false;
                // Wait for the helpers that took part.
                std::unique_lock<std::mutex> lock( m_mutex );
                m_done.wait( lock,
                             [ & ]
                             {
                                 return m_active == 0;
                             } );
                m_job = nullptr;
                m_wanted = 0;
                return true;
            }

        private:
            void work()
            {
                std::uint64_t seen = 0;
                std::unique_lock<std::mutex> lock( m_mutex );
                for ( ;; )
                {
                    m_wake.wait( lock,
                                 [ & ]
                                 {
                                     return m_stop || ( m_generation != seen && m_job != nullptr && m_wanted > 0 );
                                 } );
                    if ( m_stop ) return;
                    seen = m_generation;
                    --m_wanted;
                    ++m_active;
                    job* j = m_job;
                    lock.unlock();
                    t_in_parallel = true;
                    j->run_chunks();
                    t_in_parallel = false;
                    lock.lock();
                    if ( --m_active == 0 ) m_done.notify_all();
                }
            }

            std::mutex m_run_mutex;
            std::mutex m_mutex;
            std::condition_variable m_wake, m_done;
            std::vector<std::thread> m_workers;
            job* m_job = nullptr;
            unsigned m_wanted = 0;
            unsigned m_active = 0;
            std::uint64_t m_generation = 0;
            bool m_stop = false;
        };

        pool& global_pool()
        {
            static pool p;
            return p;
        }
    } // namespace

    unsigned resolve_threads( unsigned threads ) noexcept
    {
        if ( threads != 0 ) return threads;
        const unsigned h = std::thread::hardware_concurrency();
        return h == 0 ? 1 : h;
    }

    void parallel_for( std::size_t n, std::size_t grain, unsigned threads,
                       function_ref<void( std::size_t, std::size_t )> f )
    {
        if ( n == 0 ) return;
        if ( grain == 0 ) grain = 1;
        job j;
        j.n = n;
        j.grain = grain;
        j.chunks = ( n + grain - 1 ) / grain;
        j.f = f;
        const unsigned want = resolve_threads( threads );
        const auto helpers = static_cast<unsigned>( std::min<std::size_t>( want, j.chunks ) - 1 );
        if ( helpers == 0 || t_in_parallel || !global_pool().run( j, helpers ) ) j.run_chunks();
        if ( j.error ) std::rethrow_exception( j.error );
    }
} // namespace tetramesh::support
