# Continuum quantities (draft)

Every existing kinematic tensor and generalized strain is now a quantity,
not a value wrapped inside a second differentiable object. The common base
is `continuum/quantity.h`:

- `Quantity<M,N,Order>` stores M scalar output components.
- Its optional fourth parameter is **raw Eigen storage** (e.g. Mat3 for
  tensor measures). It never contains another physical class.
- `Order=0` stores a value, `Order=1` also stores its gradient (Jacobian
  matrix), and `Order=2` also stores the component Hessians.
- Missing derivatives are empty member types via `std::conditional_t`.
  Derivative calculations are guarded by `if constexpr`.

The physical class names are the actual templates. Both the input dimension
and derivative order default to zero in `continuum/quantity_fwd.h`, so
`GreenLagrangeStrain<>` is exactly `GreenLagrangeStrain<0,0>`.
Material/section virtual signatures explicitly use `<>`; existing element
formulations are unchanged apart from these type spellings. There are no
value-only aliases or parallel quantity classes.

```cpp
// Physical value only (default arguments):
DeformationGradient<> F(F_matrix);
GreenLagrangeStrain<> E = F.green_lagrange();

// Twelve independent nodal translations:
DeformationGradient<12,2> F2(q,dNdX);
auto E2 = F2.green_lagrange();
auto C2 = F2.right_cauchy_green();
auto E3 = C2.green_lagrange();

E2.tensor();        // physical tensor
E2.voigt();         // engineering-shear components
E2.gradient;        // B matrix
E2.hessian;         // one Hessian per Voigt component
```

The derivative field is called `gradient` to avoid conflict with the
existing `DeformationGradient::jacobian()` / `CauchyGreen::jacobian()`
determinant/volume-ratio accessors. F and R derivatives follow column-major
vec(F/R); symmetric tensor derivatives use the existing engineering-shear
order [xx, yy, zz, 2yz, 2xz, 2xy]. The generalized strain order is unchanged.

The old public headers continue to work. Interdependent F, C, b, Green-Lagrange
and Hencky classes are implemented together in
`continuum/kinematics/tensor_kinematics.h` and share the existing spectral
value routines in .cpp files. Generalized beam/shell strains and the
three-dimensional Strain base have their own original headers.
Stress and stress-resultant classes derive from the same base at order zero;
this does not introduce constitutive differentiation.

## Scope

- Shared order-dependent storage; internal second-order composition
  and linear coordinate/tying transformations.
- Norm, nodal rotation/director, affine nodal deformation gradient,
  left/right Cauchy-Green, Green-Lagrange strain and basis changes.
- Generalized beam/shell strains, shell basis and thickness maps,
  compatible shell and drilling kernels with all three orders.
- Hencky logarithm/exponential, metric square root, and multiplicative-split
  operations retain their value-only API. Differentiating those operations
  and complete GEBT interpolation remain follow-ups; there is no silent
  derivative fallback.
- No element implementation, material law or section algorithm changed.
  Only the type references were adjusted to use default template arguments.

## Tests

`tests/test_continuum_quantities.cpp` is picked up by the existing test
target. The same test body can be run standalone with Eigen 5.0.1:

```sh
g++ -std=c++20 -O1 -DDOUBLE_PRECISION -DFEM_QUANTITY_STANDALONE_TEST \
    -I"$EIGEN_DIR" tests/test_continuum_quantities.cpp \
    src/continuum/kinematics/*.cpp src/continuum/strain/*.cpp \
    src/continuum/generalized/*.cpp src/continuum/stress/*.cpp \
    src/math/{so3,vec_util}.cpp -o test_quantities
./test_quantities
```

Tests compare values across orders 0/1/2, derivative storage types,
directional finite differences of both order 0 values and order 1 gradients,
Hessian symmetry, direct/chained Green-Lagrange and nonlinear inner-map
derivatives, shell linear maps and thickness reconstruction.
