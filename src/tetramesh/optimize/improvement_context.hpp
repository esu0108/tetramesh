#pragma once

#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/optimize/attempt_memory.hpp"
#include "tetramesh/optimize/optimizer.hpp"
#include "tetramesh/optimize/quality_limits.hpp"
#include "tetramesh/rounds/region_round.hpp"

#include <cstddef>
#include <span>

namespace tetramesh::optimize
{
    using namespace editing;

    /// Sorted by quality, the worst first, then by slot.
    struct rated_tetrahedron
    {
        double quality;
        index_t t;
        auto operator<=>( const rated_tetrahedron& ) const = default;
    };

    struct operation_counts
    {
        std::size_t face_removals = 0;
        std::size_t edge_removals = 0;
        std::size_t smoothed = 0;
        std::size_t boundary_smoothed = 0;

        operation_counts& operator+=( const operation_counts& other ) noexcept;
    };

    /// What the operations of the optimizer share. The main loop has one, and so has each
    /// region of a parallel round.
    struct improvement_context
    {
        constrained_mesh& mesh;
        const optimize_options& options;
        constraint_table constraints;
        quality_measure measure;
        double threshold; ///< quality below which a tetrahedron is poor
        attempt_memory attempts;
        operation_counts counts;
        const rounds::round_region* region = nullptr; ///< nullptr outside rounds
        bool foreign = false;                         ///< the current operation needs another region

        /// For the main loop.
        improvement_context( constrained_mesh& working, const optimize_options& opt );
        /// For a region.
        improvement_context( improvement_context& main, const rounds::round_region& own );
        improvement_context( const improvement_context& ) = delete;
        improvement_context& operator=( const improvement_context& ) = delete;

        [[nodiscard]] bool is_poor( index_t t ) const
        {
            return mesh.is_tetrahedron( t ) && measure.quality( mesh.tr().tet( t ).v ) < threshold;
        }

        /// Whether t may be changed. If not, sets `foreign`.
        [[nodiscard]] bool owns( index_t t )
        {
            if ( region == nullptr || region->owns( mesh.tr().tet( t ).v ) ) return true;
            foreign = true;
            return false;
        }
        /// `failed` is called unless the attempt succeeds or needs another region.
        template <typename Attempt, typename Failed>
        bool try_once( Attempt&& attempt, Failed&& failed )
        {
            const bool was_foreign = foreign;
            foreign = false;
            if ( attempt() ) return true;
            if ( !foreign ) failed();
            foreign = foreign || was_foreign;
            return false;
        }

        /// Replaces tetrahedra of one space. False if the exact checks refuse it.
        bool replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> tets );
        /// Marks the vertices of the tetrahedra as changed: failed attempts there are worth
        /// another try.
        void touch( std::span<const index_t> tets );
    };
} // namespace tetramesh::optimize
