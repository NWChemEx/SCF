/*
 * Copyright 2026 NWChemEx-Project
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 * http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include "../libxc/libxc.hpp"
#include "../xc.hpp"
#include "native.hpp"
#include <scf/property_types/quadrature.hpp>
#include <simde/simde.hpp>
#include <tensorwrapper/utilities/floating_point_conversion.hpp>

namespace scf::xc::native {
namespace {

const auto desc = R"(
SVWN3 Exchange-Correlation Potential Quadrature
===============================================

Evaluates the AO matrix of the SVWN3 (Slater exchange plus VWN3 correlation)
exchange-correlation potential by quadrature on the provided grid. The
functional is implemented natively, so this module works with any of the
floating-point types supported by the grid, AOs-on-a-grid, and
density-on-a-grid submodules (including the UQ types). For a spin-unpolarized
density SVWN3 is identical to LibXC's XC_LDA_X plus XC_LDA_C_VWN_3. Unlike
LibXC, no density threshold is applied.
)";

} // namespace

using pt            = scf::property_types::xc_potential_quadrature;
using ao_on_grid_pt = simde::AOCollocationMatrix;
using rho2grid_pt   = simde::EDensityCollocationMatrix;

MODULE_CTOR(SVWN3PotentialQuadrature) {
    satisfies_property_type<pt>();
    description(desc);
    add_submodule<ao_on_grid_pt>("AOs on a grid");
    add_submodule<rho2grid_pt>("Density on a grid");
}

MODULE_RUN(SVWN3PotentialQuadrature) {
    const auto& [braket, grid] = pt::unwrap_inputs(inputs);

    const auto& bra_aos = braket.bra();
    const auto& xc_op   = braket.op();
    const auto& ket_aos = braket.ket();

    if(bra_aos != ket_aos)
        throw std::runtime_error("Expected the same basis set!");

    if(xc_op.get_functional_name() !=
       chemist::qm_operator::xc_functional::SVWN3)
        throw std::runtime_error("SVWN3 Potential only supports SVWN3");

    const auto& P   = xc_op.get_rhs_particle();
    const auto& aos = bra_aos.ao_basis_set();

    // Get density on grid
    auto& rho_mod   = submods.at("Density on a grid");
    const auto& rho = rho_mod.run_as<rho2grid_pt>(grid, P);

    // Get AOs on the grid, as the type of the density, e.g., an uncertain type
    // N.B. as_type_of holds the converted copy, so it must outlive aos_on_grid
    auto& aos_on_grid_mod = submods.at("AOs on a grid");
    const auto ao_values  = aos_on_grid_mod.run_as<ao_on_grid_pt>(grid, aos);
    const tensorwrapper::utilities::AsTypeOf as_type_of(ao_values, rho);
    const auto& aos_on_grid = as_type_of.get();

    auto v_xc    = svwn3_potential(rho);
    auto weights = tensorify_weights(grid, rho);

    simde::type::tensor vxc, x;
    x("i") = v_xc("i") * weights("i");

    auto temp  = libxc::weight_a_matrix(x, aos_on_grid);
    vxc("m,n") = temp("m,i") * aos_on_grid("n,i");

    auto rv = results();
    return pt::wrap_results(rv, vxc);
}

} // namespace scf::xc::native
