#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/refine/feature_size.hpp"

#include <tetramesh/quality.hpp>
#include <tetramesh/report.hpp>
#include <tetramesh/sizing.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace tetramesh
{
    static_assert( static_cast<std::size_t>( unmet_cause::other ) + 1 == unmet_cause_count );

    namespace
    {
        using geometry::point3d;

        using corners = std::array<point3d, 4>;

        class unmet_classifier
        {
        public:
            unmet_classifier( const tet_mesh& mesh, const generate_options& options,
                              const refinement_statistics& refinement )
                : m_mesh( mesh ), m_ref( options.refinement ), m_opt( options.optimization ),
                  m_floor2( 2 * refinement.feature_floor ), m_budget_exhausted( refinement.budget_exhausted )
            {
            }

            // Measures the tetrahedron and flags the targets it misses.
            unmet_tetrahedron evaluate( std::size_t t, const corners& p, tetrahedron_quality& q ) const
            {
                q = evaluate_tetrahedron( p[ 0 ], p[ 1 ], p[ 2 ], p[ 3 ] );
                unmet_tetrahedron u;
                u.tetrahedron = static_cast<index_t>( t );
                u.radius_edge_ratio = q.radius_edge_ratio;
                u.min_dihedral_deg = q.min_dihedral_deg;
                const bool check_ratio = m_ref.enabled && m_ref.max_radius_edge_ratio > 0;
                const bool check_dihedral = m_opt.enabled && m_opt.min_dihedral_deg > 0;
                if ( check_ratio && !( q.radius_edge_ratio <= m_ref.max_radius_edge_ratio ) ) u.radius_edge = true;
                if ( m_ref.enabled )
                {
                    const double h = evaluate_size( m_ref.size, centroid( p ), m_mesh.tetrahedron_regions[ t ] );
                    if ( std::isfinite( h ) )
                    {
                        u.size_ratio = q.longest_edge / h;
                        u.size = u.size_ratio > 1;
                    }
                }
                if ( check_dihedral && !( q.min_dihedral_deg >= m_opt.min_dihedral_deg ) ) u.dihedral = true;
                return u;
            }

            // The first that applies, in the order of unmet_cause.
            unmet_cause cause( const unmet_tetrahedron& u, const tetrahedron_quality& q, std::size_t t,
                               const std::array<index_t, 4>& v, const corners& p ) const
            {
                if ( m_budget_exhausted && ( u.radius_edge || u.size ) ) return unmet_cause::budget_exhausted;
                if ( m_ref.enabled && near_acute( p ) ) return unmet_cause::acute_input_angle;
                if ( m_ref.enabled && q.shortest_edge <= std::max( m_floor2, 2 * local_floor( v, p, t ) ) )
                    return unmet_cause::feature_floor;
                if ( on_boundary( v[ 0 ] ) && on_boundary( v[ 1 ] ) && on_boundary( v[ 2 ] ) && on_boundary( v[ 3 ] ) )
                    return unmet_cause::boundary_only;
                return unmet_cause::other;
            }

            [[nodiscard]] point3d at( index_t v ) const { return geometry::point_at( m_mesh.coordinates, v ); }

        private:
            static point3d centroid( const corners& p )
            {
                point3d c{ 0, 0, 0 };
                for ( const auto& x : p )
                    for ( std::size_t d = 0; d < 3; ++d ) c[ d ] += 0.25 * x[ d ];
                return c;
            }

            [[nodiscard]] bool on_boundary( index_t v ) const
            {
                const std::size_t inputs = m_mesh.input_vertex_count;
                if ( v < inputs ) return true;
                return m_mesh.steiner_points[ v - inputs ].kind != steiner_kind::interior;
            }

            // As the refinement computes it.
            [[nodiscard]] double local_floor( const std::array<index_t, 4>& v, const corners& p, std::size_t t ) const
            {
                if ( !( m_ref.feature_size_factor > 0 ) || m_mesh.diagnostics.feature_size.empty() ) return 0.0;
                double s = std::numeric_limits<double>::infinity();
                for ( const index_t x : v )
                    if ( x < m_mesh.diagnostics.feature_size.size() )
                        s = std::min( s, m_mesh.diagnostics.feature_size[ x ] );
                const double h = evaluate_size( m_ref.size, centroid( p ), m_mesh.tetrahedron_regions[ t ] );
                const double cap = h > 0 && std::isfinite( h ) ? refine::size_floor_ratio * h
                                                               : std::numeric_limits<double>::infinity();
                const double f = std::min( m_ref.feature_size_factor * s, cap );
                return std::isfinite( f ) ? f : 0.0;
            }

            [[nodiscard]] bool protected_at( const point3d& x ) const
            {
                const mesh_diagnostics& d = m_mesh.diagnostics;
                const auto inside = [ & ]( index_t a, index_t b, double radius )
                {
                    return geometry::segment_distance2( x, at( a ), at( b ) ) < radius * radius;
                };
                for ( std::size_t i = 0; i < d.protected_vertices.size(); ++i )
                    if ( inside( d.protected_vertices[ i ], d.protected_vertices[ i ], d.protected_radii[ i ] ) )
                        return true;
                for ( std::size_t i = 0; i < d.protected_segment_radii.size(); ++i )
                    if ( inside( d.protected_segments[ 2 * i ], d.protected_segments[ 2 * i + 1 ],
                                 d.protected_segment_radii[ i ] ) )
                        return true;
                return false;
            }

            [[nodiscard]] bool near_acute( const corners& pts ) const
            {
                if ( m_mesh.diagnostics.protected_vertices.empty() &&
                     m_mesh.diagnostics.protected_segment_radii.empty() )
                    return false;
                for ( const auto& x : pts )
                    if ( protected_at( x ) ) return true;
                return protected_at( geometry::tetrahedron_circumcenter( pts[ 0 ], pts[ 1 ], pts[ 2 ], pts[ 3 ] ) );
            }

            const tet_mesh& m_mesh;
            const refinement_options& m_ref;
            const optimization_options& m_opt;
            double m_floor2;
            bool m_budget_exhausted;
        };
    } // namespace

    unmet_report report_unmet( const tet_mesh& mesh, const generate_options& options,
                               const refinement_statistics& refinement )
    {
        unmet_report r;
        const unmet_classifier classifier( mesh, options, refinement );
        const std::size_t count = mesh.tetrahedra.size() / 4;
        for ( std::size_t t = 0; t < count; ++t )
        {
            std::array<index_t, 4> v;
            corners p;
            for ( std::size_t k = 0; k < 4; ++k )
            {
                v[ k ] = mesh.tetrahedra[ 4 * t + k ];
                p[ k ] = classifier.at( v[ k ] );
            }
            tetrahedron_quality q;
            unmet_tetrahedron u = classifier.evaluate( t, p, q );
            if ( !u.radius_edge && !u.size && !u.dihedral ) continue;
            r.radius_edge_violations += u.radius_edge ? 1 : 0;
            r.size_violations += u.size ? 1 : 0;
            r.dihedral_violations += u.dihedral ? 1 : 0;
            u.cause = classifier.cause( u, q, t, v, p );
            ++r.by_cause[ static_cast<std::size_t>( u.cause ) ];
            if ( r.tetrahedra.size() < 1000 ) r.tetrahedra.push_back( u );
        }
        r.all_met = r.radius_edge_violations + r.size_violations + r.dihedral_violations == 0;
        return r;
    }
} // namespace tetramesh
