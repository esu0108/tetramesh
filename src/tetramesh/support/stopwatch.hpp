#pragma once

#include <chrono>

namespace tetramesh::support
{
    /// Measures wall-clock seconds.
    class stopwatch
    {
    public:
        using clock = std::chrono::steady_clock;

        /// Adds the time since the last call, or since the start.
        void lap( double& seconds )
        {
            const auto now = clock::now();
            seconds += std::chrono::duration<double>( now - m_mark ).count();
            m_mark = now;
        }
        /// The next lap starts now.
        void skip() { m_mark = clock::now(); }

        [[nodiscard]] double total() const { return std::chrono::duration<double>( clock::now() - m_start ).count(); }

    private:
        clock::time_point m_start = clock::now();
        clock::time_point m_mark = m_start;
    };
} // namespace tetramesh::support
