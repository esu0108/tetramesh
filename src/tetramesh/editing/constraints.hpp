#pragma once

#include "tetramesh/support/mesh_maps.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <tetramesh/index.hpp>

#include <array>
#include <cstdint>

namespace tetramesh::editing
{
    using support::edge_key;
    using support::edge_vertices;
    using support::no_edge;
    using support::triple;
    using support::triple_hash;

    /// The smaller vertex first.
    using input_segment = std::array<index_t, 2>;

    /// sorted face -> input facet
    using face_map = support::face_hash_map<index_t>;
    /// edge key -> input segment
    using edge_map = support::edge_hash_map<input_segment>;
} // namespace tetramesh::editing
