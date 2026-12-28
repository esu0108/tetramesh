#pragma once
// Points by id: explicit points, and points defined on an input segment or triangle. The
// latter are never rounded for a decision: the predicates below use their exact position.
// After Attene 2020 (doi:10.1016/j.cad.2020.102856) and Diazzi et al. 2023
// (arXiv:2309.09805).

#include "tetramesh/geometry/common_planes.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/numeric/expansion.hpp"
#include "tetramesh/numeric/interval.hpp"

#include <tetramesh/index.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <initializer_list>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace tetramesh::geometry
{
    /// The usual step of t and s. Fewer bits make the exact computations faster.
    inline constexpr double lnc_parameter_step = 0x1p-30;
    /// The smallest step of t, for points on segments whose place must be more accurate.
    inline constexpr double fine_lnc_parameter_step = 0x1p-48;

    struct lnc_point
    {
        index_t a;
        index_t b;
        double t;
    };

    /// The nearest multiple of the step in ( 0, 1 ).
    [[nodiscard]] double quantize_lnc_parameter( double t, double step = lnc_parameter_step ) noexcept;

    using exact_coordinates = std::array<numeric::expansion, 3>;
    using coordinate_box = std::array<numeric::interval, 3>;

    /// a + t (b - a) + s (c - a), with t, s > 0 and t + s < 1.
    struct facet_point
    {
        index_t a;
        index_t b;
        index_t c;
        double t;
        double s;
    };

    enum class point_kind : std::uint8_t
    {
        input,    ///< given to the constructor
        interior, ///< added inside the volume, so on no constraint; with exact coordinates
        segment,
        facet,
        unused, ///< reserved for a parallel round and not used
    };

    /// Ids reserved for one region of a parallel round: [ first, end ), free from `next`.
    struct point_block
    {
        index_t first = 0;
        index_t next = 0;
        index_t end = 0;
        /// The same for the records of segment and facet points.
        index_t segment_next = 0, segment_end = 0;
        index_t facet_next = 0, facet_end = 0;
    };

    /// p = base + sum_k coef[ k ] ( to[ k ] - base ).
    struct affine_form
    {
        index_t base;
        std::size_t terms;
        std::array<double, 2> coef;
        std::array<index_t, 2> to;
    };

    class point_store
    {
    public:
        point_store() = default;
        /// planes: nullptr if every sign is to be exact.
        explicit point_store( std::span<const point3d> input_points,
                              std::shared_ptr<const common_planes> planes = nullptr );

        [[nodiscard]] std::size_t size() const noexcept { return m_approx.size(); }
        [[nodiscard]] std::size_t input_count() const noexcept { return m_input_count; }
        [[nodiscard]] bool has_planes() const noexcept { return m_planes != nullptr; }
        /// Only if has_planes().
        [[nodiscard]] const common_planes& planes() const noexcept { return *m_planes; }
        /// How far point v can be from where it should be. A point on a segment or in a triangle is
        /// as uncertain as its vertices are, wherever it is moved. 0 for a point inside the volume and
        /// the infinite vertex.
        [[nodiscard]] double uncertainty( index_t v ) const noexcept { return v < size() ? m_uncertainty[ v ] : 0.0; }
        /// If not, their signs are exact.
        template <std::size_t N>
        [[nodiscard]] bool any_uncertain( const std::array<index_t, N>& points ) const noexcept
        {
            return has_planes() && std::any_of( points.begin(), points.end(),
                                                [ this ]( index_t v )
                                                {
                                                    return uncertainty( v ) > 0;
                                                } );
        }
        [[nodiscard]] const std::shared_ptr<const common_planes>& shared_planes() const noexcept { return m_planes; }
        [[nodiscard]] point_kind kind( index_t v ) const noexcept { return m_kind[ v ]; }
        /// False for ids that are none of the store.
        [[nodiscard]] bool is_interior( index_t v ) const noexcept
        {
            return v < size() && m_kind[ v ] == point_kind::interior;
        }
        /// How many of the vertices can be on constraints: all but the infinite vertex and those
        /// inserted inside the volume.
        [[nodiscard]] std::size_t count_possibly_constrained( const std::array<index_t, 4>& vertices ) const noexcept
        {
            std::size_t count = 0;
            for ( const index_t v : vertices ) count += v < size() && m_kind[ v ] != point_kind::interior ? 1u : 0u;
            return count;
        }
        /// Input or interior.
        [[nodiscard]] bool is_explicit( index_t v ) const noexcept
        {
            return v < m_input_count || m_kind[ v ] == point_kind::interior;
        }

        /// Rounded for segment and facet points.
        [[nodiscard]] const point3d& approx( index_t v ) const noexcept { return m_approx[ v ]; }
        /// Bound of |approx( v ) - exact| on every axis.
        [[nodiscard]] double approx_error( index_t v ) const noexcept { return m_approx_error[ v ]; }
        /// v must be of this kind.
        [[nodiscard]] const lnc_point& segment_point( index_t v ) const noexcept { return m_segment[ m_slot[ v ] ]; }
        /// v must be of this kind.
        [[nodiscard]] const facet_point& facet_point_of( index_t v ) const noexcept { return m_facet[ m_slot[ v ] ]; }
        [[nodiscard]] affine_form form( index_t v ) const noexcept;
        [[nodiscard]] exact_coordinates exact( index_t v ) const;

        /// Coordinates below 2^-100 become 0. invalid_index if they are not finite or
        /// above 2^140.
        [[nodiscard]] index_t add_explicit( const point3d& p );
        /// a + t (b - a). invalid_index if a or b is not explicit, a == b, or t is not
        /// valid.
        [[nodiscard]] index_t add_implicit( index_t a, index_t b, double t );
        /// a + t (b - a) + s (c - a). invalid_index if a, b, c are not explicit or
        /// collinear, or t, s are not valid.
        [[nodiscard]] index_t add_facet_point( index_t a, index_t b, index_t c, double t, double s );
        /// Moves; false and no change if v is of another kind or the position is not
        /// valid.
        [[nodiscard]] bool move_interior( index_t v, const point3d& p ) noexcept;
        [[nodiscard]] bool move_segment_point( index_t v, double t );
        [[nodiscard]] bool move_facet_point( index_t v, double t, double s );
        /// Removes the last point, which nothing may refer to.
        void pop_back() noexcept;

        // Parallel rounds: threads may add points at once, each into its own block.
        // Nothing is reallocated, and the ids do not depend on timing.

        /// One block per entry of `sizes`, with room for as many segment and facet points
        /// as given.
        [[nodiscard]] std::vector<point_block> reserve_blocks( std::span<const std::size_t> sizes,
                                                               std::span<const std::size_t> segment_sizes = {},
                                                               std::span<const std::size_t> facet_sizes = {} );
        /// invalid_index also if the block is full.
        [[nodiscard]] index_t add_explicit_in( point_block& b, const point3d& p ) noexcept;
        /// invalid_index also if the block is full.
        [[nodiscard]] index_t add_implicit_in( point_block& b, index_t a, index_t c, double t );
        [[nodiscard]] index_t add_facet_point_in( point_block& b, index_t a, index_t c, index_t d, double t, double s );
        void remove_last_in( point_block& b ) noexcept;
        /// Makes v unused; nothing may refer to it.
        void remove( index_t v ) noexcept;
        /// Removes unused ids, keeping the order. Returns old id -> new id (invalid_index
        /// if removed).
        [[nodiscard]] std::vector<index_t> compact();

    private:
        // What is stored of every point. The defaults are those of an unused one.
        struct point_record
        {
            point_kind kind = point_kind::unused;
            index_t slot = invalid_index; ///< index into m_segment or m_facet
            point3d approx{};
            double approx_error = 0;
            double uncertainty = 0;
        };
        // The slot is left open. nullopt if the point is not valid.
        [[nodiscard]] std::optional<point_record> segment_record( index_t a, index_t b, double t ) const;
        [[nodiscard]] std::optional<point_record> facet_record( index_t a, index_t b, index_t c, double t,
                                                                double s ) const;
        [[nodiscard]] double largest_uncertainty( std::initializer_list<index_t> points ) const noexcept;

        [[nodiscard]] point_record record( index_t v ) const noexcept;
        void set( index_t v, const point_record& p ) noexcept;
        // New points are unused.
        void resize( std::size_t n );
        index_t push( const point_record& p );

        // The entries of point_record.
        std::vector<point_kind> m_kind;
        std::vector<index_t> m_slot;
        std::vector<point3d> m_approx;
        std::vector<double> m_approx_error;
        std::vector<double> m_uncertainty;

        std::vector<lnc_point> m_segment;
        std::vector<facet_point> m_facet;
        std::size_t m_input_count = 0;
        std::shared_ptr<const common_planes> m_planes;
    };

    /// The nearest valid parameters; false if there are none.
    [[nodiscard]] bool quantize_facet_parameters( double& t, double& s ) noexcept;

    // Exact predicates, with the signs of predicates.hpp. If the store has common planes,
    // orient3d, insphere and incircle_coplanar are 0 if the errors of the points can change them.
    [[nodiscard]] sign orient3d( const point_store& s, index_t a, index_t b, index_t c, index_t d );
    [[nodiscard]] sign insphere( const point_store& s, index_t a, index_t b, index_t c, index_t d, index_t e );
    [[nodiscard]] sign orient3d( const point_store& s, index_t a, index_t b, index_t c, const point3d& d );
    /// Projected by dropping `axis`.
    [[nodiscard]] sign orient2d_dropped( const point_store& s, index_t a, index_t b, index_t c, int axis );
    /// The axis that can be dropped without making a, b, c collinear; -1 if they are.
    [[nodiscard]] int projection_axis( const point_store& s, index_t a, index_t b, index_t c );
    /// Positive iff p is inside the circle through a, b, c, whatever their orientation.
    /// The points must be coplanar.
    [[nodiscard]] sign incircle_coplanar( const point_store& s, index_t a, index_t b, index_t c, index_t p );
    [[nodiscard]] bool same_point( const point_store& s, index_t a, index_t b );

    namespace detail
    {
        /// Encloses the exact u - v.
        [[nodiscard]] coordinate_box difference_box( const point_store& s, index_t u, index_t v ) noexcept;
        /// Filters: the sign if it is certain, else 0.
        [[nodiscard]] int orient3d_interval( const point_store& s, index_t a, index_t b, index_t c,
                                             index_t d ) noexcept;
        [[nodiscard]] int orient3d_rounded( const point_store& s, index_t a, index_t b, index_t c, index_t d ) noexcept;
        [[nodiscard]] int insphere_rounded( const point_store& s, index_t a, index_t b, index_t c, index_t d,
                                            index_t e ) noexcept;
        [[nodiscard]] int insphere_interval( const point_store& s, index_t a, index_t b, index_t c, index_t d,
                                             index_t e ) noexcept;
    } // namespace detail
} // namespace tetramesh::geometry
