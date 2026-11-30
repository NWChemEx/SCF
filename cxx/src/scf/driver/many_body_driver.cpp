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

#include "driver.hpp"

namespace scf::driver {
namespace {

const auto desc = R"(
Many-Body Driver
----------------

Computes the energy of a chemical system: "Hamiltonian" builds the Hamiltonian
of the chemical system and "SCF" solves the SCF equations of that Hamiltonian
in the given AOs. The result is the SCF energy.

At present the SCF is the whole calculation. Steps which compute the
correlation energy from the converged SCF wavefunction will be added later.
)";

} // namespace

using simde::type::hamiltonian;

using pt     = simde::AOEnergy;
using ham_pt = simde::Convert<hamiltonian, simde::type::chemical_system>;
using scf_pt = scf::property_types::restricted_scf;

MODULE_CTOR(ManyBodyDriver) {
    description(desc);
    satisfies_property_type<pt>();
    add_submodule<ham_pt>("Hamiltonian");
    add_submodule<scf_pt>("SCF");
}

MODULE_RUN(ManyBodyDriver) {
    const auto& [ao_params, sys] = pt::unwrap_inputs(inputs);
    simde::type::aos aos(ao_params);

    auto& ham_mod = submods.at("Hamiltonian");
    const auto& H = ham_mod.run_as<ham_pt>(sys);

    auto& scf_mod         = submods.at("SCF");
    const auto&& [e, Psi] = scf_mod.run_as<scf_pt>(H, aos);

    auto rv = results();
    return pt::wrap_results(rv, e);
}

} // namespace scf::driver
