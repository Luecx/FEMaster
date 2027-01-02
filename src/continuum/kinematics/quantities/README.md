# Continuum quantities

Continuum measures use `Quantity<M, N, Order>` with fixed-size vector storage:

- `Order = 0` stores the value, `1` adds the gradient, `2` the Hessians.
- N is the number of independent inputs.
- `fem::GreenLagrangeStrain` etc. are the value-only forms `<0, 0>` used by
  elements, sections and materials.

```cpp
// Value only
DeformationGradient F(F_matrix);
GreenLagrangeStrain E = F.green_lagrange();

// Twelve nodal translations with first and second derivatives
continuum::DeformationGradient<12, 2> F2(q, dNdX);
auto E2 = F2.green_lagrange();

E2.value;      // engineering Voigt vector
E2.tensor();   // reconstructed tensor value
E2.gradient;   // B matrix
E2.hessian;    // one Hessian per Voigt component
```

Value components and derivative rows have identical coordinates. F, R and
Mandel stress use column-major vectorization; strains and metrics use
engineering Voigt [xx, yy, zz, 2yz, 2xz, 2xy]; symmetric stresses use physical
Voigt [xx, yy, zz, yz, xz, xy]. Tensor measures return a Mat3 by value
from tensor(); use construction or the stored value to change components.

The matrix logarithm, exponential and square root exist only without
derivatives, as does the multiplicative split.
