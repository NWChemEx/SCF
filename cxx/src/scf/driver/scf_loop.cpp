/*
 * Copyright 2024 NWChemEx-Project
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
#include <scf/driver/commutator.hpp>

namespace scf::driver {
namespace {

// Comparison between convergence metrics based on floating point type
struct Kernel {
    double m_tol;

    explicit Kernel(double tol) : m_tol(tol) {}

    template<typename FloatType>
    auto operator()(const std::span<FloatType>& a) {
        using tensorwrapper::types::uq_center;
        /// For UQ, the center/median of the difference is our best estimate
        /// for the uncertainty caused by incomplete convergence. It plus/minus
        // the radius/standard deviation is the total range of uncertainty.
        // Convergence happens when the center/median is within the tolerance,
        // regardless of the radius/standard deviation.
        auto abs_val = std::fabs(uq_center(a[0]));
        return abs_val < m_tol;
    }
};

auto check_tolerance(const tensorwrapper::buffer::BufferBase& v, double tol) {
    Kernel kernel(tol);
    const auto& buffer = tensorwrapper::buffer::make_contiguous(v);
    return tensorwrapper::buffer::visit_contiguous_buffer(kernel, buffer);
}

const auto desc = R"(
SCF Loop
--------

Iterates the SCF equations of an electronic Hamiltonian, starting from the
given wavefunction, until the energy, the density, and the orbital gradient
are converged. The results are the converged electronic energy and
wavefunction. The energy does not include the nuclear-nuclear repulsion.
)";

} // namespace

using tensor_t        = simde::type::tensor;
using cmos_t          = simde::type::cmos;
using diis_t          = tensorwrapper::diis::DIIS;
using density_t       = simde::type::decomposable_e_density;
using fock_pt         = simde::FockOperator<density_t>;
using density_pt      = simde::aos_rho_e_aos<cmos_t>;
using fock_matrix_pt  = simde::aos_f_e_aos;
using diagonalizer_pt = simde::GeneralizedEigenSolve;
using s_pt            = simde::aos_s_e_aos;
using mo_uq_pt        = scf::property_types::MOUncertainty;
using conv_uq_pt      = scf::property_types::ConvergenceUncertainty;
using simde::type::electronic_hamiltonian;

template<typename WfType>
using egy_pt = simde::eval_braket<WfType, electronic_hamiltonian, WfType>;

template<typename WfType>
using pt = simde::Optimize<egy_pt<WfType>, WfType>;

template<typename WfType>
using update_pt = simde::UpdateGuess<WfType>;

MODULE_CTOR(SCFLoop) {
    using wf_type = simde::type::rscf_wf;
    description(desc);
    satisfies_property_type<pt<wf_type>>();

    const unsigned int max_itr = 20;
    add_input<unsigned int>("max iterations").set_default(max_itr);
    add_input<double>("energy tolerance").set_default(1.0E-6);
    add_input<double>("density tolerance").set_default(1.0E-6);
    add_input<double>("gradient tolerance").set_default(1.0E-6);

    const std::size_t diis_sample_default = 5;
    add_input<bool>("DIIS").set_default(true);
    add_input<std::size_t>("DIIS max samples").set_default(diis_sample_default);

    add_submodule<egy_pt<wf_type>>("Electronic energy");
    add_submodule<density_pt>("Density matrix");
    add_submodule<s_pt>("Overlap matrix builder");
    add_submodule<fock_matrix_pt>("Fock matrix builder");
    add_submodule<diagonalizer_pt>("Diagonalizer");
    add_submodule<fock_pt>("One-electron Fock operator");
    add_submodule<fock_pt>("Fock operator");
    add_submodule<mo_uq_pt>("MO uncertainty")
      .set_description("Attaches uncertainty to the converged orbitals");
    add_submodule<conv_uq_pt>("Convergence uncertainty")
      .set_description("Attaches the uncertainty from incomplete convergence "
                       "to the converged energy");
}

MODULE_RUN(SCFLoop) {
    using wf_type         = simde::type::rscf_wf;
    using density_op_type = simde::type::rho_e<cmos_t>;

    const auto&& [braket, psi0] = pt<wf_type>::unwrap_inputs(inputs);
    const auto max_iter = inputs.at("max iterations").value<unsigned int>();
    const auto e_tol    = inputs.at("energy tolerance").value<double>();
    const auto dp_tol   = inputs.at("density tolerance").value<double>();
    const auto g_tol    = inputs.at("gradient tolerance").value<double>();

    auto& egy_mod          = submods.at("Electronic energy");
    auto& density_mod      = submods.at("Density matrix");
    auto& diagonalizer_mod = submods.at("Diagonalizer");
    auto& fock_mod         = submods.at("One-electron Fock operator");
    auto& Fock_mod         = submods.at("Fock operator");
    auto& F_mod            = submods.at("Fock matrix builder");
    auto& S_mod            = submods.at("Overlap matrix builder");
    auto& mo_uq_mod        = submods.at("MO uncertainty");
    auto& conv_uq_mod      = submods.at("Convergence uncertainty");

    // Unwrap Braket and trial wavefunction
    // TODO: Assert bra == ket == psi0
    const auto& H      = braket.op();
    const auto& H_core = H.core_hamiltonian();
    const auto& aos    = psi0.orbitals().from_space();

    // DIIS settings
    const auto diis_on = inputs.at("DIIS").value<bool>();
    const auto diis_max_samples =
      inputs.at("DIIS max samples").value<std::size_t>();
    diis_t diis(diis_max_samples);

    // Compute S
    chemist::braket::BraKet s_mn(aos, simde::type::s_e_type{}, aos);
    const auto& S = S_mod.run_as<s_pt>(s_mn);

    // For convergence checking
    wf_type psi_old;
    density_t rho_old;
    tensor_t e_old;
    tensor_t F_old;

    // Converged-iteration residuals, captured for the uncertainty attached
    // after convergence: de is the final change in energy, dp the final change
    // in the density matrix.
    tensor_t de;
    tensor_t dp;

    // Initialize loop
    unsigned int iter = 0;
    auto& logger      = get_runtime().logger();
    while(iter < max_iter) {
        // Step 1: Generate trial wavefunction
        wf_type psi;
        if(iter > 0) {
            // Diagonalize the Fock matrix
            const auto&& [evalues, evectors] =
              diagonalizer_mod.run_as<diagonalizer_pt>(F_old, S);

            // Construct new trial wavefunction
            cmos_t cmos(evalues, aos, evectors);
            psi = wf_type(psi_old.orbital_indices(), cmos);
        } else {
            // Use trial wavefunction provided from initial guess
            psi = psi0;
        }

        // Step 2: Construct electronic density
        density_op_type rho_hat(psi.orbitals(), psi.occupations());
        chemist::braket::BraKet P_mn(aos, rho_hat, aos);
        const auto& P = density_mod.run_as<density_pt>(P_mn);
        density_t rho(P, psi.orbitals());

        // Step 3: Construct new Fock matrix
        const auto& f_hat = fock_mod.run_as<fock_pt>(H, rho);
        chemist::braket::BraKet f_mn(aos, f_hat, aos);
        auto F = F_mod.run_as<fock_matrix_pt>(f_mn);

        // Step 4: New electronic energy
        // Step 4a: New Fock operator to new electronic Hamiltonian
        // TODO: Should just be H_core + F_hat;
        const auto& F_hat = Fock_mod.run_as<fock_pt>(H, rho);
        electronic_hamiltonian H_new;
        for(std::size_t i = 0; i < H_core.size(); ++i)
            H_new.emplace_back(H_core.coefficient(i),
                               H_core.get_operator(i).clone());
        for(std::size_t i = 0; i < F_hat.size(); ++i)
            H_new.emplace_back(F_hat.coefficient(i),
                               F_hat.get_operator(i).clone());

        // Step 4b: New electronic hamiltonian to new electronic energy
        chemist::braket::BraKet H_00(psi, H_new, psi);
        auto e = egy_mod.run_as<egy_pt<wf_type>>(H_00);

        auto e_msg = "SCF iteration = " + std::to_string(iter) + ":";
        e_msg += "  Electronic Energy = " + e.to_string();
        logger.log(e_msg);

        // Step 5: Converged?
        bool converged = false;
        if(iter > 0) {
            // Change in the energy
            de("") = e("") - e_old("");

            // Change in the density
            const auto& P_old = rho_old.value();
            dp("m,n")         = rho.value()("m,n") - P_old("m,n");
            auto dp_norm      = tensorwrapper::operations::infinity_norm(dp);

            // Orbital gradient: FPS-SPF
            auto grad = commutator(F, P, S);
            tensor_t grad_norm;
            grad_norm("") = grad("m,n") * grad("n,m");

            // Log convergence metrics
            logger.log("  dE = " + de.to_string());
            logger.log("  dP = " + dp_norm.to_string());
            logger.log("  dG = " + grad_norm.to_string());

            // Check for convergence
            auto e_conv  = check_tolerance(de.buffer(), e_tol);
            auto g_conv  = check_tolerance(grad_norm.buffer(), g_tol);
            auto dp_conv = check_tolerance(dp_norm.buffer(), dp_tol);
            if(e_conv && g_conv && dp_conv) converged = true;

            // If using DIIS and not converged, extrapolate new Fock matrix
            if(diis_on && !converged) { F = diis.extrapolate(F, grad); }
        } else if(diis_on) {
            // For DIIS, still need to the orbital gradient
            auto grad = commutator(F, P, S);

            // If using DIIS, extrapolate new Fock matrix
            F = diis.extrapolate(F, grad);
        }

        // Step 6: Not converged so reset
        e_old   = e;
        psi_old = psi;
        rho_old = rho;
        F_old   = F;
        if(converged) break;
        ++iter;
    }
    if(iter == max_iter) throw std::runtime_error("SCF failed to converge");

    // Attach uncertainty to the converged orbitals. This is done once, here.
    // The orbitals are not fed back through the density, where their
    // uncertainty would compound. The uncertainty models need the eigenpairs of
    // the converged Fock matrix, so it is diagonalized once more.
    const auto&& [evalues, evectors] =
      diagonalizer_mod.run_as<diagonalizer_pt>(F_old, S);
    const auto& C = mo_uq_mod.run_as<mo_uq_pt>(F_old, S, evalues, evectors, dp);
    cmos_t cmos(evalues, aos, C);
    psi_old = wf_type(psi_old.orbital_indices(), cmos);

    // Attach the uncertainty from incomplete convergence to the energy
    const auto& e_total = conv_uq_mod.run_as<conv_uq_pt>(e_old, de);

    auto rv = results();
    return pt<wf_type>::wrap_results(rv, e_total, psi_old);
}

} // namespace scf::driver
