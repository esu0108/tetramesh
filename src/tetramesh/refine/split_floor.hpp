#pragma once

#include "tetramesh/refine/edge_floor.hpp"
#include "tetramesh/refine/feature_size.hpp"
#include "tetramesh/refine/geometry.hpp"
#include "tetramesh/editing/constrained_mesh.hpp"
#include "tetramesh/sizing/size_evaluator.hpp"

#include <initializer_list>
#include <limits>
#include <vector>

namespace tetramesh::refine
{
    using namespace editing;

    /// The bounds for the edges that the refinement of a mesh makes.
    class split_floor
    {
    public:
        /// local_factor 0: only the global bound. size may be nullptr.
        split_floor( const constrained_mesh& mesh, const sizing::size_evaluator* size, double local_factor )
            : m_mesh( mesh ), m_size( size ), m_local_factor( local_factor )
        {
        }

        void set_global( double floor ) noexcept { m_global = floor; }
        [[nodiscard]] double global() const noexcept { return m_global; }

        [[nodiscard]] bool has_local() const noexcept { return m_local_factor > 0; }

        /// Why an edge is made.
        struct purpose
        {
            double ratio = 1.0; ///< scales the local bound
            /// The size asked for, if that is why. It can be smaller than that at the new
            /// point.
            double size = std::numeric_limits<double>::infinity();

            /// Whether it is to meet a size.
            [[nodiscard]] bool is_size() const { return size < std::numeric_limits<double>::infinity(); }
        };
        /// To meet a size. Without any local bound, the same constraints near a small angle
        /// can be split again and again.
        [[nodiscard]] static purpose to_meet( double size ) { return { 0.25, size }; }

        /// The bound for a new point at x in tetrahedron t.
        [[nodiscard]] edge_floor at( const vec& x, index_t t, const purpose& why ) const;

        /// The bound for splitting the constraint with these vertices.
        [[nodiscard]] double of_constraint( std::initializer_list<index_t> vertices, const purpose& why ) const;

        /// Computes the feature size of each vertex: that of the input, growing with the
        /// distance along the edges of the output.
        void init_feature_size( const feature_field& field, unsigned threads );
        [[nodiscard]] std::vector<double>& feature_size() noexcept { return m_feature_size; }
        /// v becomes new_id[ v ] (invalid_index: removed).
        void rename_vertices( const std::vector<index_t>& new_id );

    private:
        const constrained_mesh& m_mesh;
        const sizing::size_evaluator* m_size;
        double m_local_factor;
        double m_global = 0;
        std::vector<double> m_feature_size;
    };
} // namespace tetramesh::refine
