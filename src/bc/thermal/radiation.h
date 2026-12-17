#pragma once

#include "../condition.h"
#include "../../data/region.h"

namespace fem::bc {

// Diffuse-gray surface radiation against a prescribed large isothermal
// environment, with unit view factor. All temperatures are in Kelvin.
struct Radiation : Condition {
    using Ptr = std::shared_ptr<Radiation>;
    static constexpr Precision sigma_si = Precision(5.670374419e-8);

    model::SurfaceRegion::Ptr region_ = nullptr;
    Precision emissivity_ = 0;
    Precision ambient_temperature_ = 0;
    Precision stefan_boltzmann_ = sigma_si;

    Precision coefficient(Precision scale) const;

    // Accumulate outward heat flow and its consistent temperature derivative.
    // Negative trial quadrature temperatures are extended with zero emission
    // for Newton globalization; physical is false for such trial states.
    void assemble(const model::ModelData& data, const model::SystemDofs& dofs,
                  const DynamicVector& temperature, DynamicVector& heat,
                  TripletList& tangent, Precision scale, bool& physical) const;

    void apply(model::ModelData& data, model::Field& load, TripletList* load_tangent,
               constraint::Equations&, const model::SystemDofs& dofs,
               TripletList&, Precision scale) override;

    std::string str() const override;
};

} // namespace fem::bc
