#pragma once
// How short the refinement may make edges: the larger of a global bound, relative to the
// shortest input edge, and a local one, relative to the local feature size but limited by
// the size asked for.

#include "tetramesh/refine/feature_size.hpp"
#include "tetramesh/refine/geometry.hpp"
#include "tetramesh/refine/working_mesh.hpp"

#include <tetramesh/size_field.hpp>

#include <initializer_list>
#include <vector>

namespace tetramesh::refine
{
    class split_floor
    {
    public:
        /// local_factor 0: only the global bound. size may be nullptr.
        split_floor( const working_mesh& mesh, const size_field* size, double local_factor )
            : m_mesh( mesh ), m_size( size ), m_local_factor( local_factor )
        {
        }

        void set_global( double floor ) noexcept { m_global = floor; }
        [[nodiscard]] double global() const noexcept { return m_global; }

        [[nodiscard]] bool has_local() const noexcept { return m_local_factor > 0; }
        [[nodiscard]] double local_factor() const noexcept { return m_local_factor; }

        /// Of the local bound at x in tetrahedron t.
        [[nodiscard]] double local_cap( const vec& x, index_t t ) const;

        /// For splitting the constraint with these vertices; `ratio` scales the local
        /// bound.
        [[nodiscard]] double at( std::initializer_list<index_t> vertices, double ratio ) const;

        /// Per vertex: that of the input, growing with the distance along the edges.
        void init_feature_size( const feature_field& field, unsigned threads );
        [[nodiscard]] std::vector<double>& feature_size() noexcept { return m_feature_size; }
        /// v becomes new_id[ v ] (invalid_index: removed).
        void rename_vertices( const std::vector<index_t>& new_id );

    private:
        const working_mesh& m_mesh;
        const size_field* m_size;
        double m_local_factor;
        double m_global = 0;
        std::vector<double> m_feature_size;
    };
} // namespace tetramesh::refine
