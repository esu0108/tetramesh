#include "tetramesh/optimize/improvement_context.hpp"

#include <cmath>
#include <numbers>
#include <vector>

namespace tetramesh::optimize
{
    operation_counts& operation_counts::operator+=( const operation_counts& other ) noexcept
    {
        face_removals += other.face_removals;
        edge_removals += other.edge_removals;
        smoothed += other.smoothed;
        boundary_smoothed += other.boundary_smoothed;
        return *this;
    }

    improvement_context::improvement_context( working_mesh& working, const optimize_options& opt )
        : mesh( working ), options( opt ), constraints( working ), measure( working, opt ),
          threshold( std::sin( opt.min_dihedral_deg * std::numbers::pi / 180.0 ) )
    {
    }

    improvement_context::improvement_context( improvement_context& main, const rounds::round_region& own )
        : mesh( main.mesh ), options( main.options ), constraints( main.mesh ), measure( main.measure ),
          threshold( main.threshold ), attempts( main.attempts ), region( &own )
    {
    }

    void improvement_context::touch( std::span<const index_t> tets )
    {
        for ( index_t t : tets )
            for ( index_t v : mesh.tr.tet( t ).v )
                if ( v != delaunay::infinite_vertex ) attempts.touch( v );
    }

    bool improvement_context::replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> tets )
    {
        for ( const tetrahedron_vertices& v : tets )
            if ( !mesh.is_positive( v ) ) return false;
        if ( region != nullptr && region->context->slots_left() < tets.size() )
        {
            foreign = true; // no slots left: the next round
            return false;
        }
        const std::int32_t in_region = mesh.region[ old.front() ];
        std::vector<index_t> created;
        if ( !mesh.tr.replace_tetrahedra( old, tets, &created, region != nullptr ? region->context : nullptr ) )
            return false;
        // These include all vertices of the old ones.
        touch( created );
        mesh.ensure_slots();
        for ( index_t t : created ) mesh.region[ t ] = in_region;
        return true;
    }
} // namespace tetramesh::optimize
