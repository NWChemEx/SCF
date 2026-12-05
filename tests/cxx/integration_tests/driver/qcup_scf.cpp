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

#include "../integration_tests.hpp"
#include <algorithm>
#include <cmath>
#include <string>
#include <tuple>
#include <vector>

#ifdef ENABLE_SIGMA

using pt       = simde::AOEnergy;
using scf_pt   = scf::property_types::restricted_scf;
using tensor_t = simde::type::tensor;
using Catch::Matchers::WithinAbs;

namespace {

/// The center and radius of the scalar @p e, whose type is FloatType
template<typename FloatType>
std::pair<double, double> center_and_radius(const tensor_t& e) {
    using tensorwrapper::buffer::get_raw_data;
    using tensorwrapper::buffer::make_contiguous;
    using tensorwrapper::types::uq_center;
    using tensorwrapper::types::uq_upper;
    const auto x = get_raw_data<FloatType>(make_contiguous(e.buffer()))[0];
    return {double(uq_center(x)), double(uq_upper(x) - uq_center(x))};
}

/// The centers and radii of the elements of the tensor @p t of FloatType
template<typename FloatType>
auto centers_and_radii(const tensor_t& t) {
    using tensorwrapper::buffer::get_raw_data;
    using tensorwrapper::buffer::make_contiguous;
    using tensorwrapper::types::uq_center;
    using tensorwrapper::types::uq_upper;
    std::vector<double> centers, radii;
    for(const auto& x : get_raw_data<FloatType>(make_contiguous(t.buffer()))) {
        centers.push_back(double(uq_center(x)));
        radii.push_back(double(uq_upper(x) - uq_center(x)));
    }
    return std::pair{centers, radii};
}

/// Water, so that both screening and incomplete convergence matter
simde::type::molecule make_water() {
    using atom_t      = simde::type::atom;
    const auto a2b    = 1.8897259886; // Angstroms to bohrs
    const auto H_mass = 1822.877;     // Hydrogen mass in atomic units
    const auto O_mass = 29166.037;    // Oxygen mass in atomic units
    atom_t H0("H", 1ul, H_mass, -1.958940 * a2b, -0.032063 * a2b,
              0.725554 * a2b);
    atom_t H1("H", 1ul, H_mass, -0.607485 * a2b, 0.010955 * a2b,
              0.056172 * a2b);
    atom_t O0("O", 8ul, O_mass, -1.538963 * a2b, 0.004548 * a2b,
              -0.117331 * a2b);
    return simde::type::molecule{H0, H1, O0};
}

/// True if any inactive setting of the call graph of @p key mentions @p what
bool reports(const pluginplay::ModuleManager& mm, const std::string& key,
             const std::string& what) {
    const auto inactive = mm.resolve(key).inactive_settings();
    return std::any_of(inactive.begin(), inactive.end(), [&](const auto& msg) {
        return msg.find(what) != std::string::npos;
    });
}

} // namespace

TEST_CASE("QCUP SCF") {
    using idouble  = tensorwrapper::types::idouble;
    using tadouble = tensorwrapper::types::tadouble;
    using ham_pt =
      simde::Convert<simde::type::hamiltonian, simde::type::chemical_system>;

    auto mm = test_scf::load_modules<double>();

    const auto water = make_water();
    auto aos         = mm.run_as<simde::MolecularBasisSet>("STO-3G", water);
    simde::type::chemical_system h2o(water);
    const simde::type::aos ao_space(aos);
    const auto H   = mm.run_as<ham_pt>("Born-Oppenheimer approximation", h2o);
    const auto H_e = H.electronic_hamiltonian();

    // Runs the QCUP SCF module @p key, returning the electronic energy and
    // the wavefunction
    auto run_scf = [&](const std::string& key) {
        return mm.run_as<scf_pt>(key, H_e, ao_space);
    };

    // Runs the QCUP SCF module @p key as the "SCF" of a copy of
    // "Many-Body Driver", returning the total energy
    auto run_energy = [&](const std::string& key) {
        const auto driver = "Many-Body Driver for " + key;
        if(mm.count(driver) == 0) {
            mm.copy_module("Many-Body Driver", driver);
            mm.change_submod(driver, "SCF", key);
        }
        return mm.run_as<pt>(driver, aos, h2o);
    };

    // Correct energy, without screening, is validated against Psi4
    const double corr = -74.9602586404361944;

    // The energy of an ordinary SCF which screens the ERIs as QCUP SCF does
    // by default
    const double screened = -74.9602557626054;

    // The uncertainty must account for screening: [c - r, c + r] contains corr
    auto check = [&](double c, double radius) {
        REQUIRE_THAT(c, WithinAbs(screened, 1.0E-9));
        REQUIRE(std::fabs(c - corr) <= radius);
    };

    SECTION("Defaults: intervals and the analytic error model") {
        const auto e           = run_energy("QCUP SCF");
        const auto [c, radius] = center_and_radius<idouble>(e);
        check(c, radius);

        // The primitive error model is not in the call graph, so its
        // setting has no effect
        REQUIRE(reports(mm, "QCUP SCF", "Primitive Error Model"));
    }

    SECTION("As the SCF of Many-Body Driver") {
        mm.change_submod("Many-Body Driver", "SCF", "QCUP SCF");
        const auto e           = mm.run_as<pt>("Many-Body Driver", aos, h2o);
        const auto [c, radius] = center_and_radius<idouble>(e);
        check(c, radius);
    }

    SECTION("Ordinary SCF is unaffected") {
        run_scf("QCUP SCF");

        // The ModuleManager's modules are not changed...
        const auto& uq_type = mm.at("UQ Initializer").inputs().at("UQ Type");
        REQUIRE(uq_type.value<std::string>() == "none");
        const auto& eri =
          mm.at("Four center J builder").submods().at("Four-center ERI");
        REQUIRE(&eri.value() == &mm.at("ERI4"));

        // ... so the ordinary SCF still runs with doubles, without screening
        const auto e = mm.run_as<pt>("Many-Body Driver", aos, h2o);
        using tensorwrapper::buffer::get_raw_data;
        using tensorwrapper::buffer::make_contiguous;
        const auto x = get_raw_data<double>(make_contiguous(e.buffer()))[0];
        REQUIRE_THAT(x, WithinAbs(corr, 1.0E-6));
    }

    SECTION("The screened reference energy") {
        mm.change_input("ERI4", "Threshold", 1.0E-6);
        const auto e = mm.run_as<pt>("Many-Body Driver", aos, h2o);
        using tensorwrapper::buffer::get_raw_data;
        using tensorwrapper::buffer::make_contiguous;
        const auto x = get_raw_data<double>(make_contiguous(e.buffer()))[0];
        REQUIRE_THAT(x, WithinAbs(screened, 1.0E-9));
    }

    SECTION("Primitive error model") {
        mm.change_submod("QCUP SCF", "ERI Error Model",
                         "Primitive Error Model");
        const auto e           = run_energy("QCUP SCF");
        const auto [c, radius] = center_and_radius<idouble>(e);
        check(c, radius);

        // The benchmark ERIs are only used by the analytic error model
        REQUIRE(reports(mm, "QCUP SCF", "Analytic Error"));
    }

    SECTION("A copy with another uncertain type") {
        mm.copy_module("QCUP SCF", "QCUP SCF taffine");
        mm.change_input("QCUP SCF taffine", "UQ Type",
                        std::string("thresholded affine"));

        const auto e_ta        = run_energy("QCUP SCF taffine");
        const auto [c, radius] = center_and_radius<tadouble>(e_ta);
        check(c, radius);

        // The original still uses intervals
        const auto e = run_energy("QCUP SCF");
        REQUIRE_NOTHROW(center_and_radius<idouble>(e));
    }

    SECTION("Uncertainty attached after convergence") {
        mm.copy_module("QCUP SCF", "QCUP SCF no post");
        mm.change_submod("QCUP SCF no post", "MO Uncertainty Model",
                         "No MO uncertainty");
        mm.change_submod("QCUP SCF no post", "Convergence Uncertainty Model",
                         "No convergence uncertainty");

        SECTION("Energy") {
            // Converge loosely, so that incomplete convergence matters
            for(const auto* tol :
                {"energy tolerance", "density tolerance", "gradient tolerance"})
                mm.change_input("Loop", tol, 1.0E-3);

            const auto e            = run_energy("QCUP SCF");
            const auto e_no         = run_energy("QCUP SCF no post");
            const auto [c, r]       = center_and_radius<idouble>(e);
            const auto [c_no, r_no] = center_and_radius<idouble>(e_no);
            REQUIRE(c == c_no);
            REQUIRE(r > r_no);
        }

        SECTION("Orbitals") {
            const auto psi    = std::get<1>(run_scf("QCUP SCF"));
            const auto psi_no = std::get<1>(run_scf("QCUP SCF no post"));

            const auto [c, r] =
              centers_and_radii<idouble>(psi.orbitals().transform());
            const auto [c_no, r_no] =
              centers_and_radii<idouble>(psi_no.orbitals().transform());

            // The orbitals diagonalize the center of the Fock matrix, so the
            // couplings, and thus the correction, are centered at zero. The
            // centers are unchanged and every radius grows.
            REQUIRE(c.size() == c_no.size());
            for(std::size_t i = 0; i < c.size(); ++i) {
                REQUIRE_THAT(c[i], WithinAbs(c_no[i], 1.0E-10));
                REQUIRE(r[i] > r_no[i]);
            }
        }
    }

    SECTION("DFT") {
        using tensorwrapper::buffer::get_raw_data;
        using tensorwrapper::buffer::make_contiguous;
        auto to_double = [](const tensor_t& t) {
            return get_raw_data<double>(make_contiguous(t.buffer()))[0];
        };

        // Running a module locks the grid, so each grid gets its own
        // ModuleManager
        const auto grid_key = "Grid From IntegratorXX";
        const auto svwn3    = std::string("SVWN3");
        auto set_grid       = [&](auto& mm_i, std::size_t radial,
                            std::size_t angular) {
            mm_i.change_input(grid_key, "Radial Size", radial);
            mm_i.change_input(grid_key, "Angular Size", angular);
        };

        // The SVWN3 energy on the reference grid, without screening
        auto mm_fine = test_scf::load_modules<double>();
        mm_fine.change_input("SCF Driver", "DFT Functional", svwn3);
        set_grid(mm_fine, 30, 110);
        const auto fine =
          to_double(mm_fine.run_as<pt>("Many-Body Driver", aos, h2o));

        // Coarse grids, so that the reference grid, 30 x 110, is cheap
        set_grid(mm, 20, 50);

        // QCUP SCF forwards the functional to "SCF Driver" and attaches the
        // error of the grid, so the bound contains the reference grid energy
        mm.copy_module("QCUP SCF", "QCUP SVWN3");
        mm.change_input("QCUP SVWN3", "DFT Functional", svwn3);
        const auto e           = run_energy("QCUP SVWN3");
        const auto [c, radius] = center_and_radius<idouble>(e);
        REQUIRE(std::fabs(c - fine) <= radius);

        // Hartree-Fock would be within a few microhartree of "screened"
        REQUIRE(std::fabs(c - screened) > 1.0E-3);

        // Without its "DFT Functional", QCUP SCF still runs the functional
        // "SCF Driver" was given, but the bound misses the grid error
        mm.change_input("SCF Driver", "DFT Functional", svwn3);
        const auto e_no         = run_energy("QCUP SCF");
        const auto [c_no, r_no] = center_and_radius<idouble>(e_no);
        REQUIRE(std::fabs(c_no - screened) > 1.0E-3);
        REQUIRE(std::fabs(c_no - fine) > r_no);
        REQUIRE(radius > r_no);

        // The ModuleManager's XC modules are not changed
        const auto& v_xc =
          mm.at("SCF integral driver").submods().at("XC Potential");
        REQUIRE(&v_xc.value() == &mm.at("XC Potential Dispatcher"));
        const auto& e_xc = mm.at("Electronic energy").submods().at("XC Energy");
        REQUIRE(&e_xc.value() == &mm.at("XC Energy Dispatcher"));
    }
}

#endif
