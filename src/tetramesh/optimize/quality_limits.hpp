#pragma once

#include "tetramesh/optimize/optimizer.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace tetramesh::optimize
{
    using namespace editing;

    /// How far a tetrahedron is above each limit: radius-edge ratio / limit and longest
    /// edge / target.
    struct limit_excess
    {
        double ratio = 0;
        double size = 0;
    };

    /// Per limit: the largest excess, at least 1, and the number of tetrahedra above it.
    struct limit_budget
    {
        double max_ratio = 1, max_size = 1;
        std::size_t over_ratio = 0, over_size = 0;

        void add( const limit_excess& e )
        {
            max_ratio = std::max( max_ratio, e.ratio );
            max_size = std::max( max_size, e.size );
            over_ratio += e.ratio > 1 ? 1 : 0;
            over_size += e.size > 1 ? 1 : 0;
        }
        /// Then it is within every budget.
        [[nodiscard]] bool nothing_over() const { return over_ratio == 0 && over_size == 0; }
        [[nodiscard]] bool within( const limit_budget& b ) const
        {
            return max_ratio <= b.max_ratio && max_size <= b.max_size && over_ratio <= b.over_ratio &&
                   over_size <= b.over_size;
        }
    };

    struct insertion_limits
    {
        bool kept = true;              ///< by all edges
        bool kept_by_new_edges = true; ///< the size by the edges at the new point
        double excess = 0;             ///< the largest of the new edges and of the radius-edge ratio
    };

    class quality_measure
    {
    public:
        quality_measure( const constrained_mesh& mesh, const optimize_options& options )
            : m_mesh( mesh ), m_target( options.target ), m_max_ratio( options.max_radius_edge_ratio )
        {
        }

        /// The smallest sine of the dihedral angles; -1 if inverted by rounding. A result up
        /// to the cutoff only says that the quality is not above it.
        [[nodiscard]] double quality( const std::array<vec, 4>& corners, double cutoff = -1 ) const;
        [[nodiscard]] double quality( const tetrahedron_vertices& v, double cutoff = -1 ) const
        {
            return quality( m_mesh.corners( v ), cutoff );
        }
        [[nodiscard]] double worst_quality( std::span<const tetrahedron_vertices> tets ) const;
        [[nodiscard]] double worst_quality( std::span<const index_t> tets ) const;
        /// Whether every quality is above the limit.
        [[nodiscard]] bool all_better( std::span<const tetrahedron_vertices> tets, double limit ) const;

        [[nodiscard]] bool has_limits() const { return m_max_ratio > 0 || m_target.has_lengths(); }
        [[nodiscard]] limit_excess excess( const std::array<vec, 4>& corners, std::int32_t region ) const;
        /// What may replace the tetrahedra: nothing worse than they are. But if one of them is
        /// flat, any number may be above the limit of the radius-edge ratio, up to twice as far:
        /// that does less harm than a flat one.
        [[nodiscard]] limit_budget allowed_for( std::span<const index_t> tets ) const;
        /// Whether `tets` may replace `old`, by allowed_for().
        [[nodiscard]] bool keeps_limits( std::span<const index_t> old,
                                         std::span<const tetrahedron_vertices> tets ) const;
        /// The same for tetrahedra that join the new point p to the boundary of `old`. The insertion
        /// answers for the size of the edges at p only: the others were there before, and can be too
        /// long for a new tetrahedron wherever p is.
        [[nodiscard]] insertion_limits limits_of_insertion( std::span<const index_t> old,
                                                            std::span<const tetrahedron_vertices> tets,
                                                            index_t p ) const;

    private:
        [[nodiscard]] limit_excess excess( const target_measure::tetrahedron& m ) const;

        const constrained_mesh& m_mesh;
        target_measure m_target;
        double m_max_ratio;
    };
} // namespace tetramesh::optimize
