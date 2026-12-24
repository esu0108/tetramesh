#pragma once
// Hash maps and sets of edges (edge_key() or directed_edge_key()) and of faces.

#include "tetramesh/support/flat_hash_map.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <cstdint>

namespace tetramesh::support
{
    template <class Value>
    using edge_hash_map = flat_hash_map<std::uint64_t, Value, mix_hash>;
    using edge_hash_set = flat_hash_set<std::uint64_t, mix_hash>;

    template <class Value>
    using face_hash_map = flat_hash_map<triple, Value, triple_hash>;
    using face_hash_set = flat_hash_set<triple, triple_hash>;
} // namespace tetramesh::support
