#pragma once
// The internal options from the public ones.

#include <tetramesh/generate.hpp>

#include "tetramesh/editing/measure.hpp"
#include "tetramesh/optimize/optimizer.hpp"
#include "tetramesh/refine/refiner.hpp"

#include <optional>

namespace tetramesh::detail
{
    /// The caller adds the facets, the segments and the given points.
    inline refine::refine_options refiner_options( const refinement_options& r, const sizing::size_evaluator* size,
                                                   unsigned threads )
    {
        refine::refine_options ro;
        ro.max_radius_edge_ratio = r.max_radius_edge_ratio;
        ro.size = size;
        ro.max_points = r.max_points;
        ro.threads = threads;
        ro.regions.number = r.regions;
        ro.feature_size_factor = r.feature_size_factor;
        return ro;
    }

    /// Keeps max_radius_edge_ratio (0: none) and the lengths of `target`.
    inline optimize::optimize_options optimizer_options( const optimization_options& o, double max_radius_edge_ratio,
                                                         editing::target_measure target, unsigned threads )
    {
        optimize::optimize_options oo;
        oo.min_dihedral_deg = o.min_dihedral_deg;
        oo.max_passes = o.max_passes;
        oo.flips = o.flips;
        oo.smoothing = o.smoothing;
        oo.boundary_smoothing = o.boundary_smoothing;
        oo.insertion = o.insertion;
        oo.threads = threads;
        oo.regions.number = o.regions;
        oo.max_radius_edge_ratio = max_radius_edge_ratio;
        oo.target = target;
        return oo;
    }

    /// Only tetrahedra inverted by rounding, with the operations that the optimization may use.
    inline optimize::optimize_options repair_options( const std::optional<optimization_options>& optimization,
                                                      double max_radius_edge_ratio, editing::target_measure target,
                                                      unsigned threads )
    {
        optimize::optimize_options rp;
        rp.repair_only = true;
        rp.max_passes = 8;
        const optimization_options o = optimization.value_or( optimization_options{} );
        rp.flips = o.flips;
        rp.smoothing = o.smoothing;
        rp.boundary_smoothing = false;
        rp.threads = threads;
        rp.max_radius_edge_ratio = max_radius_edge_ratio;
        rp.target = target;
        return rp;
    }
} // namespace tetramesh::detail
