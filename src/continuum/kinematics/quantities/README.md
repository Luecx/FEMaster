# Continuum quantities

Every continuum measure is one class template in `fem::continuum` on top of
`Quantity<M, N, Order, Storage>`:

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

E2.tensor();   // tensor value
E2.gradient;   // B matrix
E2.hessian;    // one Hessian per Voigt component
```

Derivative rows use vec(F) in column-major order for F and R and the
engineering Voigt order [xx, yy, zz, 2yz, 2xz, 2xy] for symmetric tensors.

The matrix logarithm, exponential and square root exist only without
derivatives, as does the multiplicative split.
