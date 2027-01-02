# Continuum quantities (draft)

An evaluated map from N independent coordinates to M output coordinates.
The derivative order is a compile-time parameter:

| Order | Physical value | Jacobian | Component Hessians |
|---|---|---|---|
| 0 | yes | no | no |
| 1 | yes | yes | no |
| 2 | yes | yes | yes |

`Quantity<M,N,Order>` stores a vector by default. An optional fourth
template parameter selects an existing physical value type instead. For
example, `DeformationGradientQuantity<24,2>::value` is a
`DeformationGradient`, and `GreenLagrangeStrainQuantity<24,2>::value`
is a `GreenLagrangeStrain`. This preserves existing tensor storage, Voigt
conventions, material interfaces and transformations. There is exactly one
stored physical value, not a second flattened copy. Existing continuum
types and their names are deliberately unchanged in this draft; the
wrapper is a proposed first step toward unifying that API. In particular,
the existing determinant accessor `DeformationGradient::jacobian()` is
distinct from the derivative matrix in Quantity.

Disabled derivatives have an empty member type via `std::conditional_t`.
No specialization, dynamic allocation, expression graph, or code generation
is needed. Concrete constructors fill their values and requested derivatives;
the default constructor of the base leaves numeric storage for the caller
to fill, just as a default-constructed fixed-size Eigen matrix does.
Constructing from a value denotes a constant map and zeroes its derivatives.
The input ordering must agree throughout a chain.

## Examples

```cpp
using namespace fem::kinematics;

// q: twelve nodal translations, dNdX: 4x3 reference gradients.
const DeformationGradientQuantity<12,2> F(q,dNdX);
const auto E = F.green_lagrange();
const auto C = F.right_cauchy_green();
const auto E_again = C.green_lagrange();
const auto E_local = E.transformed(global_basis,material_basis);

// The existing section/material API receives E_local.value directly.
// E_local.jacobian is the engineering-Voigt B matrix.
```

The derivative coordinates of F and R are column-major vec(F/R).
Three-dimensional symmetric tensor derivatives use the engineering-shear
order of Strain: [xx, yy, zz, 2yz, 2xz, 2xy]. The corresponding C/b
derivatives use that same convention. Generalized strains keep their existing
component ordering.

## Scope of this draft

- Shared order-dependent storage and internal second-order chain rule.
- Norm, nodal rotation/director, affine nodal deformation gradient,
  left/right Cauchy-Green, Green-Lagrange strain and basis changes.
- Generalized beam/shell value storage, shell basis and thickness maps.
- Compatible shell and drilling kernels ported from the benchmark, honoring
  all three orders; fixed linear accumulation also supports explicit tying.
  Final physical shell strains are typed only after the reference map to
  the local basis. Element-specific tying weights remain with the element.
- Hencky value conversion is available at order 0. Analytical first/second
  derivatives of the matrix logarithm and the complete GEBT relative-rotation
  interpolation remain follow-ups; there is no silent derivative fallback.

No element, section, material, CMake or solver implementation has been
modified. The original benchmark kernels have not been retimed with this
storage API. The design is intentionally a draft for review before migration.

## Tests

`tests/test_continuum_quantities.cpp` is picked up by the existing test
target. The same test body can be run standalone with Eigen 5.0.1, without
configuring the solver or GoogleTest:

```sh
g++ -std=c++20 -O1 -DDOUBLE_PRECISION -DFEM_QUANTITY_STANDALONE_TEST \
    -I"$EIGEN_DIR" tests/test_continuum_quantities.cpp \
    src/continuum/kinematics/*.cpp src/continuum/strain/*.cpp \
    src/continuum/generalized/{beam,shell}_generalized_strain.cpp \
    src/math/{so3,vec_util}.cpp -o test_quantities
./test_quantities
```

Tests compare values across orders 0/1/2, derivative storage types,
directional finite differences of both order 0 values and order 1 Jacobians,
Hessian symmetry, direct/chained Green-Lagrange and nonlinear inner-map
derivatives, shell linear maps and thickness reconstruction.
