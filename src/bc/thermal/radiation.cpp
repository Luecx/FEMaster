#include "radiation.h"

#include "../../core/logging.h"
#include "../../model/model_data.h"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace fem::bc {

Precision Radiation::coefficient(Precision scale) const {
    logging::error(std::isfinite(emissivity_) && emissivity_ >= 0 && emissivity_ <= 1,
        "RADIATION: emissivity must lie in [0,1]");
    logging::error(std::isfinite(ambient_temperature_) && ambient_temperature_ >= 0,
        "RADIATION: ambient temperature must be nonnegative Kelvin");
    logging::error(std::isfinite(stefan_boltzmann_) && stefan_boltzmann_ > 0,
        "RADIATION: Stefan-Boltzmann constant must be positive");
    logging::error(std::isfinite(scale) && scale >= 0,
        "RADIATION: amplitude must be finite and nonnegative");
    const Precision c = scale * emissivity_ * stefan_boltzmann_;
    logging::error(std::isfinite(c), "RADIATION: invalid effective coefficient");
    return c;
}

void Radiation::assemble(const model::ModelData& data, const model::SystemDofs& dofs,
                         const DynamicVector& temperature, DynamicVector& heat,
                         TripletList& tangent, Precision scale, bool& physical) const {
    logging::error(region_ != nullptr && data.positions_reference != nullptr,
        "RADIATION: missing surface or reference positions");
    logging::error(dofs.width() == 1 && dofs.nodes() == data.positions_reference->rows
                && temperature.size() == dofs.size() && heat.size() == dofs.size(),
        "RADIATION: inconsistent scalar thermal DOF map");

    const Precision c = coefficient(scale);
    if (c == 0) return;
    const Precision ambient = ambient_temperature_;
    for (const Index id : region_->data()) {
        logging::error(id >= 0 && id < static_cast<Index>(data.surfaces.size())
                    && data.surfaces[id] != nullptr, "RADIATION: invalid surface ", id);
        const auto& surface = *data.surfaces[id];
        DynamicVector local_temperature(surface.n_nodes);
        std::vector<Index> ids(surface.n_nodes);
        for (Index i = 0; i < surface.n_nodes; ++i) {
            const Index node = surface.nodes()[i];
            logging::error(node >= 0 && node < dofs.nodes(),
                "RADIATION: invalid surface node ", node);
            ids[i] = dofs(node, 0);
            logging::error(ids[i] >= 0, "RADIATION: thermally inactive surface node ", node);
            local_temperature(i) = temperature(ids[i]);
        }

        DynamicVector local_heat;
        DynamicMatrix local_tangent;
        surface.integrate_scalar_nonlinear(*data.positions_reference, local_temperature,
            [&](Precision t) -> std::pair<Precision, Precision> {
                if (t < 0) physical = false;
                t = std::max(t, Precision(0));
                // Factored difference avoids cancellation near equilibrium.
                return {c * (t - ambient) * (t + ambient) * (t*t + ambient*ambient),
                        4 * c * t*t*t};
            }, local_heat, local_tangent);
        logging::error(local_heat.allFinite() && local_tangent.allFinite(),
            "RADIATION: nonfinite surface contribution");
        for (Index i = 0; i < surface.n_nodes; ++i) {
            heat(ids[i]) += local_heat(i);
            for (Index j = 0; j < surface.n_nodes; ++j) {
                if (local_tangent(i,j) != 0)
                    tangent.emplace_back(ids[i], ids[j], local_tangent(i,j));
            }
        }
    }
}

void Radiation::apply(model::ModelData& data, model::Field& load, TripletList* load_tangent,
                      constraint::Equations&, const model::SystemDofs& dofs,
                      TripletList&, Precision scale) {
    logging::error(data.temperature_target != nullptr && load.components == 1
                && load.domain == model::FieldDomain::NODE && load.rows == dofs.nodes(),
        "RADIATION: requires a scalar thermal state and load field");
    DynamicVector heat = DynamicVector::Zero(dofs.size());
    TripletList tangent;
    bool physical = true;
    assemble(data, dofs, dofs.reduce(*data.temperature_target), heat, tangent, scale, physical);
    logging::error(physical, "RADIATION: temperature must be nonnegative Kelvin");
    // Its external heat input is minus the outward heat flow.
    for (Index node = 0; node < dofs.nodes(); ++node) {
        const Index i = dofs(node, 0);
        if (i >= 0) load(node, 0) -= heat(i);
    }
    if (load_tangent) {
        for (const auto& entry : tangent)
            load_tangent->emplace_back(entry.row(), entry.col(), -entry.value());
    }
}

std::string Radiation::str() const {
    std::ostringstream os;
    os << "RADIATION: target=SFSET " << (region_ ? region_->name : "?")
       << ", emissivity=" << emissivity_ << ", ambient=" << ambient_temperature_
       << ", sigma=" << stefan_boltzmann_;
    if (amplitude_) os << ", amplitude=" << amplitude_->name;
    return os.str();
}

} // namespace fem::bc
