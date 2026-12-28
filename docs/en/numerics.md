# Numerics

[日本語](../ja/numerics.md) | English

tetramesh evaluates all geometric predicates exactly, such as on which side of a face a point lies or whether it is inside a circumsphere. This page gives the assumptions behind them, and derives when floating-point arithmetic alone is enough.

The only exception is `merge_coplanar_facets` with triangles that are slightly off a common plane. One principle then decides all signs:

> Where a point should be is only known up to the measured deviation of its planes and the rounding of its coordinates. A sign is trusted only if it stays the same wherever the points are within that range, and counts as 0 otherwise.

- The deviation of a plane is the largest distance from it to a vertex of the merged triangles, measured from the input coordinates. It is 0 if the vertices are exactly coplanar.
- The error ε of an input vertex is the largest deviation of the planes it belongs to, but at least √3 uM, where u = 2⁻⁵³ and M is the largest absolute coordinate of the input: rounding a coordinate to double moves the point by up to uM along each axis. For a vertex in none of the merged planes, it is 0: the coordinates are taken to be where the point should be. For a point added on a segment or a face, ε is the largest ε of the original vertices. For points added inside the volume, it is 0, because their double coordinates are where they should be.
- Whether a sign can change is estimated by the sum, over the points, of ε times the length of the gradient of the determinant with respect to the point. Four points of the same plane always count as coplanar.

`coplanar_tolerance` decides only which triangles are merged into one plane. ε is measured from the result, not set by it.

If signs that count as 0 contradict each other, the mesh is made again with exact predicates only.

## 1. How predicates are evaluated

1. The determinant is computed in double. If its absolute value is larger than the error bound, its sign is returned (the filter).
2. Otherwise, it is computed with a method that represents the exact value as a sum of doubles (expansions, Shewchuk 1997).

Sign conventions:

| Predicate | Positive if |
|---|---|
| `orient2d( a, b, c )` | a, b, c are counterclockwise |
| `orient3d( a, b, c, d )` | det[ b − a, c − a, d − a ] > 0 |
| `incircle( a, b, c, d )` | d is inside the circumcircle, where `orient2d( a, b, c ) > 0` |
| `insphere( a, b, c, d, e )` | e is inside the circumsphere, where `orient3d( a, b, c, d ) > 0` |

Cases where a predicate is 0, such as five points on a sphere, are decided by an infinitesimal perturbation based on the vertex indices (Simulation of Simplicity, Edelsbrunner & Mücke 1990).

## 2. Error bounds of the filters

Let ε = 2⁻⁵³. The input is exact, and every operation satisfies fl(x ∘ y) = (x ∘ y)(1 + δ), |δ| ≤ ε.

Expand the determinant into a sum of products of coordinate differences, Σ mᵢ. The computed value is then Σ mᵢ (1 + θᵢ). Count the number k of roundings in θᵢ as follows: 1 for a coordinate difference, max(left, right) + 1 for an addition or subtraction, and left + right + 1 for a multiplication. Then |θᵢ| ≤ γₖ = kε / (1 − kε), and so

|computed − exact| ≤ γₖ P, P = Σ |mᵢ|

P is computed with the same expression, using absolute values and additions, and its computed value P̃ is at least P (1 − γₖ). It is therefore sufficient to use Cₖ P̃ with Cₖ = (k + 1) ε as the error bound.

| Predicate | k | Cₖ |
|---|---|---|
| orient2d | 4 | 5ε |
| orient3d | 8 | 9ε |
| incircle | 11 | 12ε |
| insphere | 16 | 17ε |

If P̃ = 0, all products are 0 and the determinant is exactly 0.

The worst-case rounding error almost never occurs, so tests cannot confirm that these bounds are correct. Review the derivation before changing the constants.

## 3. Range of coordinates

A coordinate c is 0 or satisfies 2⁻¹⁰⁰ ≤ |c| ≤ 2¹⁴⁰.

- Upper limit: insphere has degree 5 in the coordinate differences, and (2¹⁴¹)⁵ = 2⁷⁰⁵ does not overflow.
- Lower limit: coordinates are multiples of 2⁻¹⁵², and the points of §4 are multiples of 2⁻²⁰⁰. Intermediate values of expressions of degree 5 are multiples of 2⁻¹⁰⁰⁰ and do not underflow.

## 4. Points added on the surface

Rounding a point on an input edge or face to double moves it off the edge or face. Such points are therefore stored as a + t (b − a) or a + t (b − a) + s (c − a), where t and s are multiples of 2⁻³⁰ (for t, down to 2⁻⁴⁸ where the recovery of an edge needs it), and the predicates use this exact position (Attene 2020; Diazzi et al. 2023). Coordinates are rounded only for the output.

Predicates on these points first try a filter on the rounded coordinates.

- Each point has an upper bound δ of the distance between its rounded coordinates and its exact position (0 for input points).
- Let u = 2⁻⁵³, x̃ = fl(p̃ − q̃) the difference of the rounded coordinates and x the exact difference. Then |x − x̃| ≤ e = (δₚ + δ_q + 2u |x̃|)(1 + 4u).
- Let D be the expression of the determinant, and P the same expression with absolute values and with additions in place of subtractions. By induction on the structure of the expression, |D(x) − D(x̃)| ≤ P(|x̃| + e) − P(|x̃|).
- The error of the computation is |fl(D(x̃)) − D(x̃)| ≤ θ P(|x̃|). The depth of the expression is 5 for orient3d and 8 for insphere, so θ = 8u and 16u are sufficient.
- A simpler and larger bound is tried first. P is a sum of n products of k differences (n = 6, k = 3 for orient3d; n = 72, k = 5 for insphere). With v the largest |x̃| and ε the error bound computed from v and the largest δₚ + δ_q, which is at least every e, P(|x̃| + e) − P(|x̃|) ≤ n k ε (v + ε)^(k−1) and P(|x̃|) ≤ n (v + ε)^k.
- The computed value of P is within a factor of (1 ± 16u) of the exact one, and both bounds allow for this.

If |fl(D)| is larger than the sum of the two bounds, the sign is correct. If P is below 2⁻⁹⁰⁰, the relative error estimate does not hold and the filter is not used.

## 5. Compiler settings

These computations assume that double operations are rounded as IEEE 754 specifies. The CMake function `tetramesh_apply_strict_fp()` sets flags that ensure the following:

- Multiplications and additions are not combined into one instruction (FMA).
- There are no optimizations that change values, such as `-ffast-math` and `/fp:fast`.
- Extended precision (x87) is not used.

If other parts of the program are built with `-ffast-math`, GCC and some other compilers make the whole program treat subnormal numbers as 0. With coordinates in the range of §3, no subnormal numbers occur in the predicates, so this has no effect.

## 6. Rough bounds for uncertain signs

With merged planes, a predicate counts as 0 if |determinant| ≤ Σ εᵢ gᵢ, where εᵢ is the error of point i, and gᵢ the length of the gradient with respect to it. Computing the right side takes time, so an upper bound that is easy to compute is tried first. Let ε be the largest εᵢ, G = Σ gᵢ, and Ḡ ≥ G an upper bound. If |determinant| > ε Ḡ, the predicate is not 0, and the right side is not needed.

Take one of the points as the origin, and let M be the largest absolute coordinate of the others. Then |x| ≤ √3 M, and so |x × y| ≤ 3 M². The gradient with respect to the origin is the negative sum of the other gradients, so it is not longer than their lengths together.

- **orient3d**: the gradient with respect to each of the three points is the cross product of the other two, with a length of at most 3 M². With the origin, G ≤ 2 × 3 × 3 M² = 18 M².
- **insphere**: the gradient with respect to a point x, with the other three points p, q, r, is 2 (p · (q × r)) x − (|p|² q × r + |q|² r × p + |r|² p × q). The length of the first term is at most 2 × 3√3 M³ × √3 M = 18 M⁴, and that of the second at most 3 × 3 M² × 3 M² = 27 M⁴. With all four points and the origin, G ≤ 2 × 4 × 45 M⁴ = 360 M⁴.

- **Circles in a plane**, with the components u and v of the two axes that are kept: the gradient with respect to a point x, with the other two points p, q, is 2 (p_u q_v − p_v q_u) x, plus the components p_v |q|² − |p|² q_v in the direction of u and |p|² q_u − p_u |q|² in that of v. The length of the first term is at most 2 × 2 M² × √3 M = 4√3 M³. The two components are at most 6 M³ each, so their length is at most 6√2 M³. With all three points and the origin, G ≤ 2 × 3 × (4√3 + 6√2) M³ < 93 M³.

To allow for rounding errors, Ḡ is 20 M², 400 M⁴, and 100 M³, in this order.

The value of the determinant is rounded too, and can be off by more than Σ εᵢ gᵢ. Signs that should count as 0 would then be trusted, and tetrahedra on the two sides of a face could contradict each other. Therefore the error of the value is estimated by the simple bound of §4 (n = 18, k = 4, θ = 16u for circles). Where it could decide the comparison, the value is computed again as the sum of two doubles (about 32 digits). An exact value is not needed, because Σ εᵢ gᵢ is an estimate itself.

## References

- J. R. Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates", Discrete Comput. Geom. 18, 1997.
- H. Edelsbrunner, E. P. Mücke, "Simulation of Simplicity", ACM Trans. Graph. 9(1), 1990. doi:10.1145/77635.77639
- M. Attene, "Indirect Predicates for Geometric Constructions", Comput.-Aided Des., 2020. doi:10.1016/j.cad.2020.102856
- L. Diazzi et al., "Constrained Delaunay Tetrahedrization: A Robust and Practical Approach", 2023. arXiv:2309.09805
