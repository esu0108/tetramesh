#pragma once
// A triangulation in which missing segments and facets are recovered one after another.
// Recovered ones stay, and apart from them the triangulation is kept Delaunay.
//
// What is in the way of a missing constraint are the faces that it crosses. They are
// removed by flips, of which each must leave fewer of them. If that does not remove all, a
// point is put on the constraint, as in a Delaunay triangulation.

#include "tetramesh/constrained/kept_constraints.hpp"
#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/support/mesh_maps.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::constrained
{
    using support::triple;

    /// A segment or facet whose vertices and border are in the triangulation.
    class missing_constraint
    {
    public:
        virtual ~missing_constraint() = default;
        /// The faces that it crosses are reached from the tetrahedra at these.
        [[nodiscard]] virtual std::span<const index_t> vertices() const = 0;
        /// A face with common points with its inside, but not in its line or plane.
        [[nodiscard]] virtual bool crosses( const triple& f ) = 0;
    };

    /// Face i of tetrahedron t.
    struct tetrahedron_face
    {
        index_t t;
        std::size_t i;
    };

    class constrained_triangulation
    {
    public:
        explicit constrained_triangulation( delaunay::triangulation& tr ) : m_tr( tr ) {}

        /// Edges and faces to keep. They may still be missing.
        void keep_edge( index_t a, index_t b ) { m_kept.add_edge( a, b ); }
        void keep_face( const triple& f ) { m_kept.add_face( f ); }

        /// Each once. Valid until the triangulation changes.
        [[nodiscard]] std::vector<tetrahedron_face> crossed_faces( missing_constraint& c );

        /// Removes the faces that c crosses by flips. False if that is not possible; the
        /// flips are then taken back.
        [[nodiscard]] bool remove_crossed_faces( missing_constraint& c );

        /// Inserts the point p of the store as in a Delaunay triangulation, but only if that
        /// removes one of the faces; otherwise nothing changes. start: near p.
        [[nodiscard]] bool insert( index_t p, index_t start, std::span<const tetrahedron_face> crossed );

        /// Inserts p, which lies on the face up to rounding. Removes the tetrahedra on both sides,
        /// and others until p sees all faces around them. Nothing changes if that is not possible.
        [[nodiscard]] bool insert_on_face( index_t p, const tetrahedron_face& f );
        /// The last point of the store, which is not inserted.
        void remove_last_point() { delaunay::point_editor( m_tr ).remove_last(); }

        /// Flips the faces that are not locally Delaunay after the changes since the last call.
        void restore_delaunay();

    private:
        using tetrahedron_vertices = std::array<index_t, 4>;
        struct replacement
        {
            std::vector<index_t> removed;
            std::vector<tetrahedron_vertices> before; ///< the vertices of the removed ones
            std::vector<index_t> created;
        };

        [[nodiscard]] bool is_positive( const tetrahedron_vertices& v ) const;
        [[nodiscard]] tetrahedron_vertices vertices_of( index_t t ) const { return m_tr.tet( t ).v; }
        [[nodiscard]] bool is_crossed( missing_constraint& c, const tetrahedron_face& f ) const;
        // Tries each of the faces. The flips for one of them can replace the tetrahedra of others:
        // what is no longer a crossed face is left out. False if none could be removed.
        bool remove_some( missing_constraint& c, std::span<const tetrahedron_face> faces );
        // Replaces a face by the edge between the vertices opposite it, or an edge by a
        // triangulation of its ring, if c then crosses fewer faces.
        bool remove_face( missing_constraint& c, const tetrahedron_face& f );
        bool remove_edge( missing_constraint& c, index_t t, index_t x, index_t y );
        void remember( std::span<const index_t> created );
        bool replace( std::span<const index_t> old, std::span<const tetrahedron_vertices> now );
        // Takes back the replacements since remove_crossed_faces() started. False if there is no
        // room for the tetrahedra; the triangulation is then valid too, but not as it was.
        bool undo();
        // Flips face i of t if it is not locally Delaunay.
        bool flip( index_t t, std::size_t i );

        delaunay::triangulation& m_tr;
        kept_constraints m_kept;
        std::vector<replacement> m_replacements; ///< that undo() takes back
        support::edge_hash_map<char> m_stuck;    ///< edges at which remove_edge() failed and nothing changed since
        struct changed_tetrahedron
        {
            index_t t;
            tetrahedron_vertices v;
        };
        std::vector<changed_tetrahedron> m_changed; ///< whose faces are to be checked
    };
} // namespace tetramesh::constrained
