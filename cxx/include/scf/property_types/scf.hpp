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

#pragma once
#include <pluginplay/pluginplay.hpp>
#include <simde/types.hpp>

namespace scf::property_types {

/** @brief Solves the SCF equations of an electronic Hamiltonian in a set of
 *         AOs.
 *
 *  Modules satisfying this property type run a complete SCF calculation,
 *  *i.e.*, they guess a wavefunction and optimize it, and return both the
 *  energy and the converged wavefunction. The inputs are those of
 *  simde::InitialGuess, so that an SCF may also be used as a guess.
 *
 *  The Hamiltonian is the electronic Hamiltonian, so the energy is the
 *  electronic energy, *i.e.*, it does not include the nuclear-nuclear
 *  repulsion.
 *
 *  @tparam WfType The type of the converged wavefunction, *e.g.*,
 *                 simde::type::rscf_wf for restricted SCF.
 */
template<typename WfType>
DECLARE_TEMPLATED_PROPERTY_TYPE(SCF, WfType);

template<typename WfType>
TEMPLATED_PROPERTY_TYPE_INPUTS(SCF, WfType) {
    using hamiltonian_type = const simde::type::electronic_hamiltonian&;
    using aos_type         = const simde::type::aos&;
    auto rv                = pluginplay::declare_input()
                .template add_field<hamiltonian_type>("Hamiltonian")
                .template add_field<aos_type>("AOs");
    rv["Hamiltonian"].set_description(
      "The electronic Hamiltonian of the system");
    rv["AOs"].set_description("The atomic orbitals the MOs are expanded in");
    return rv;
}

template<typename WfType>
TEMPLATED_PROPERTY_TYPE_RESULTS(SCF, WfType) {
    auto rv = pluginplay::declare_result()
                .template add_field<simde::type::tensor>("Energy")
                .template add_field<WfType>("Wavefunction");
    rv["Energy"].set_description("The converged electronic energy");
    rv["Wavefunction"].set_description("The converged wavefunction");
    return rv;
}

/// Property type for restricted SCF calculations
using restricted_scf = SCF<simde::type::rscf_wf>;

} // namespace scf::property_types
