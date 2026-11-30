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
of the chemical system, "SCF" solves the SCF equations of its electronic part
in the given AOs, and "Charge-charge" computes the nuclear-nuclear repulsion.
The result is the SCF energy, i.e., the electronic energy plus the
nuclear-nuclear repulsion.

At present the SCF is the whole calculation. Steps which compute the
correlation energy from the converged SCF wavefunction will be added later.
)";

// Pull out nuclear-nuclear interaction term, if there is one.
struct GrabNuclear : chemist::qm_operator::OperatorVisitor {
    using V_nn_type = simde::type::V_nn_type;

    GrabNuclear() : chemist::qm_operator::OperatorVisitor(false) {}

    void run(const V_nn_type& V_nn) { m_pv = &V_nn; }

    const V_nn_type* m_pv = nullptr;
};

struct ChangeTypeVisitor {
    double m_val;
    explicit ChangeTypeVisitor(double val) : m_val(val) {}

    template<typename FloatType>
    void operator()(std::span<FloatType> out) {
        if constexpr(std::is_const_v<FloatType>) {
            throw std::runtime_error(
              "ChangeTypeVisitor: Cannot write to const buffer");
        } else {
            out[0] = std::decay_t<FloatType>(m_val);
        }
    }
};

// corr_type is only non-const so underlying type has correct cv-qualifiers
auto convert_e_nuclear(simde::type::tensor& corr_type,
                       const simde::type::tensor& e_nuc) {
    using tensorwrapper::buffer::make_contiguous;
    const auto& nuc_buffer = make_contiguous(e_nuc.buffer());
    auto val = wtf::fp::float_cast<double>(nuc_buffer.get_elem({}));
    tensorwrapper::shape::Smooth shape{};
    ChangeTypeVisitor visitor(val);
    auto temp_buffer = make_contiguous(corr_type.buffer(), shape);
    tensorwrapper::buffer::visit_contiguous_buffer(visitor, temp_buffer);
    return simde::type::tensor(shape, std::move(temp_buffer));
}

/// The point charges of the nuclei in @p nuclei
auto nuclear_charges(const auto& nuclei) {
    simde::type::charges qs;
    for(const auto q_i : nuclei.charges()) qs.push_back(q_i.as_point_charge());
    return qs;
}

} // namespace

using simde::type::hamiltonian;
using simde::type::tensor;

using pt      = simde::AOEnergy;
using ham_pt  = simde::Convert<hamiltonian, simde::type::chemical_system>;
using scf_pt  = scf::property_types::restricted_scf;
using v_nn_pt = simde::charge_charge_interaction;

MODULE_CTOR(ManyBodyDriver) {
    description(desc);
    satisfies_property_type<pt>();
    add_submodule<ham_pt>("Hamiltonian");
    add_submodule<scf_pt>("SCF");
    add_submodule<v_nn_pt>("Charge-charge")
      .set_description("Computes the nuclear-nuclear repulsion");
}

MODULE_RUN(ManyBodyDriver) {
    const auto& [ao_params, sys] = pt::unwrap_inputs(inputs);
    simde::type::aos aos(ao_params);

    auto& ham_mod = submods.at("Hamiltonian");
    const auto& H = ham_mod.run_as<ham_pt>(sys);

    auto& scf_mod = submods.at("SCF");
    const auto&& [e, Psi] =
      scf_mod.run_as<scf_pt>(H.electronic_hamiltonian(), aos);

    // The nuclear-nuclear repulsion, if H has it
    GrabNuclear visitor;
    H.visit(visitor);
    tensor e_nuclear(0.0);
    if(visitor.m_pv != nullptr) {
        const auto& V_nn = *visitor.m_pv;
        const auto qs_lhs =
          nuclear_charges(V_nn.get_lhs_particle().as_nuclei());
        const auto qs_rhs =
          nuclear_charges(V_nn.get_rhs_particle().as_nuclei());
        auto& V_nn_mod = submods.at("Charge-charge");
        e_nuclear      = V_nn_mod.run_as<v_nn_pt>(qs_lhs, qs_rhs);
    }

    // This is a hack because WTF doesn't do auto-conversions yet
    auto e_elec = e;
    e_nuclear   = convert_e_nuclear(e_elec, e_nuclear);

    tensor e_total;
    e_total("") = e_elec("") + e_nuclear("");

    auto rv = results();
    return pt::wrap_results(rv, e_total);
}

} // namespace scf::driver
