#pragma once
// The options that the functions of generate.hpp and adapt.hpp share. `who` is the name of the
// function, which starts the messages.

#include <tetramesh/generate.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/size_field.hpp>

#include <cstddef>
#include <expected>
#include <optional>
#include <string>

namespace tetramesh::detail
{
    [[nodiscard]] std::unexpected<error> invalid_input( const std::string& who, const std::string& what );

    [[nodiscard]] result<void> check_refinement( const std::string& who, const refinement_options& options );
    [[nodiscard]] result<void> check_optimization( const std::string& who,
                                                   const std::optional<optimization_options>& options );

    [[nodiscard]] result<void> check_size( const std::string& who, const size_field& size );
    /// What a contraction may not make worse.
    [[nodiscard]] result<void> check_shape_limits( const std::string& who, double max_radius_edge_ratio,
                                                   double min_dihedral_deg );
    /// An array with `size` entries that is empty or has one per tetrahedron.
    [[nodiscard]] result<void> check_per_tetrahedron( const std::string& who, const std::string& name, std::size_t size,
                                                      std::size_t tetrahedra );
} // namespace tetramesh::detail
