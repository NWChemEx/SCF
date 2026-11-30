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

#include "../test_scf.hpp"
#include <array>
#include <scf/scf.hpp>
#include <simde/simde.hpp>
#include <string>
#include <vector>

namespace {

// Stands in for a module from another plugin. It only needs to satisfy the
// property type; wiring never runs it.
template<typename PropertyType>
struct StubProvider : pluginplay::ModuleBase {
    StubProvider() : pluginplay::ModuleBase(this) {
        satisfies_property_type<PropertyType>();
    }

private:
    result_map_type run_(input_map_type, submodule_map_type) const override {
        return results();
    }
};

using ham_pt =
  simde::Convert<simde::type::hamiltonian, simde::type::chemical_system>;

// Stand-ins for the plugins SCF gets default submodules from
class FakeNUX : public pluginplay::Plugin {
public:
    FakeNUX() {
        set_name("nux");
        add_module<StubProvider<ham_pt>>("Born-Oppenheimer approximation");
    }
};

class FakeIntegrals : public pluginplay::Plugin {
public:
    FakeIntegrals() {
        set_name("integrals");
        add_module<StubProvider<simde::aos_op_base_aos>>("AO integral driver");
        add_module<StubProvider<simde::aos_s_e_aos>>("Overlap");
        add_module<StubProvider<simde::ERI4>>("UQ Atom Symm Blocked Driver");
        add_module<StubProvider<simde::Uncertainty<simde::ERI4>>>(
          "Analytic Error");
        add_module<StubProvider<simde::ERI4>>("Analytic Benchmark ERI4");
        add_module<StubProvider<simde::UQInitializer>>("UQ Initializer");
    }
};

class FakeChemCache : public pluginplay::Plugin {
public:
    FakeChemCache() {
        set_name("chemcache");
        add_module<StubProvider<simde::InitialDensity>>("sto-3g SAD density");
    }
};

// (module, submodule, provider plugin, provider) for every default SCF records
const std::vector<std::array<std::string, 4>> wiring{
  {"Many-Body Driver", "Hamiltonian", "nux", "Born-Oppenheimer approximation"},
  {"SCF integral driver", "Fundamental matrices", "integrals",
   "AO integral driver"},
  {"Diagonalization Fock update", "Overlap matrix builder", "integrals",
   "Overlap"},
  {"Loop", "Overlap matrix builder", "integrals", "Overlap"},
  {"SAD guess", "SAD Density", "chemcache", "sto-3g SAD density"},
  {"QCUP SCF", "ERIs", "integrals", "UQ Atom Symm Blocked Driver"},
  {"QCUP SCF", "ERI Error Model", "integrals", "Analytic Error"},
  {"QCUP SCF", "Benchmark ERIs", "integrals", "Analytic Benchmark ERI4"},
  {"Reference Grid XC Energy Error", "UQ Initializer", "integrals",
   "UQ Initializer"},
  {"Reference Grid XC Potential Error", "UQ Initializer", "integrals",
   "UQ Initializer"}};

} // namespace

TEST_CASE("SCF plugin") {
    scf::SCF plugin;
    const auto& modules = plugin.get_modules();

    SECTION("Identity") {
        REQUIRE(plugin.name() == "scf");
        using provider_list = scf::SCF::provider_list_type;
        provider_list corr{"nux", "integrals", "chemcache"};
        REQUIRE(plugin.preferred_providers() == corr);
    }

    SECTION("Defaults set across subdirectories") {
        REQUIRE(modules.has_submod("Many-Body Driver", "SCF"));
        REQUIRE(modules.has_submod("SCF Driver", "Optimizer"));
        REQUIRE(modules.has_submod("Generalized eigensolve", "Eigen Solve"));
        REQUIRE(modules.has_submod("Density2Grid", "AOs on a grid"));
        for(std::string backend : {"SVWN3", "LibXC"}) {
            const auto e_key = backend + " Energy";
            const auto v_key = backend + " Potential";
            REQUIRE(modules.has_submod(e_key, "Integration grid"));
            REQUIRE(modules.has_submod(e_key, "Quadrature"));
            REQUIRE(modules.has_submod(v_key, "Integration grid"));
            REQUIRE(modules.has_submod(v_key, "Quadrature"));
            REQUIRE(
              modules.has_submod(e_key + " Quadrature", "Density on a grid"));
            REQUIRE(
              modules.has_submod(v_key + " Quadrature", "Density on a grid"));
            REQUIRE(modules.has_submod(v_key + " Quadrature", "AOs on a grid"));
        }
        REQUIRE(modules.has_submod("UQ XC Energy", "Integration grid"));
        REQUIRE(modules.has_submod("UQ XC Energy", "XC Energy"));
        REQUIRE(modules.has_submod("UQ XC Potential", "Integration grid"));
        REQUIRE(modules.has_submod("UQ XC Potential", "XC Potential"));
        for(std::string q : {"Energy", "Potential"}) {
            const auto error_key = "Reference Grid XC " + q + " Error";
            REQUIRE(
              modules.has_submod("UQ XC " + q, "Incompleteness Error Model"));
            REQUIRE(modules.has_submod(error_key, "Reference grid"));
            REQUIRE(modules.has_submod(error_key, "Reference XC Module"));
        }
        REQUIRE(modules.has_submod("Many-Body Driver", "Charge-charge"));
    }

    SECTION("XC modules are picked by the functional") {
        auto submod = [&](const std::string& mod, const std::string& key) {
            return modules.at(mod)->submods().at(key).value();
        };
        const auto v_key = "XC Potential Dispatcher";
        const auto e_key = "XC Energy Dispatcher";
        REQUIRE(submod("SCF integral driver", "XC Potential") ==
                *modules.at(v_key));
        REQUIRE(submod("Electronic energy", "XC Energy") == *modules.at(e_key));
        REQUIRE(submod(v_key, "SVWN3") == *modules.at("SVWN3 Potential"));
        REQUIRE(submod(e_key, "SVWN3") == *modules.at("SVWN3 Energy"));
    }

    SECTION("Ordinary SCF attaches no uncertainty") {
        const auto& loop = *modules.at("Loop");
        REQUIRE(loop.submods().at("MO uncertainty").value() ==
                *modules.at("No MO uncertainty"));
        REQUIRE(loop.submods().at("Convergence uncertainty").value() ==
                *modules.at("No convergence uncertainty"));
    }

    SECTION("Reference grid error models refine the integration grid") {
        const auto& grid = *modules.at("Grid From IntegratorXX");
        for(std::string q : {"Energy", "Potential"}) {
            const auto& error =
              *modules.at("Reference Grid XC " + q + " Error");
            const auto& uq = *modules.at("UQ XC " + q);
            REQUIRE(error.submods().at("Reference grid").value() == grid);
            REQUIRE(uq.submods().at("Integration grid").value() == grid);
        }
    }

    SECTION("QCUP SCF is a driver") {
        REQUIRE(modules.at("QCUP SCF")->is_driver());
    }

    SECTION("Many-Body Driver runs SCF Driver") {
        const auto& mbd = *modules.at("Many-Body Driver");
        REQUIRE_FALSE(mbd.is_driver());
        REQUIRE(mbd.submods().at("SCF").value() == *modules.at("SCF Driver"));
    }

    SECTION("SCF Driver is a driver which chooses the DFT functional") {
        const auto& driver = *modules.at("SCF Driver");
        REQUIRE(driver.is_driver());
        const auto& func = driver.inputs().at("DFT Functional");
        REQUIRE(func.value<std::string>() == "None");
        REQUIRE(func.is_valid(std::string("SVWN3")));
        REQUIRE_FALSE(func.is_valid(std::string("Not a functional")));
    }

    pluginplay::ModuleManager mm;
    mm.load_plugin<scf::SCF>();

    SECTION("No providers loaded") {
        mm.wire_defaults();
        for(const auto& [module, submod, plugin_name, provider] : wiring) {
            REQUIRE_FALSE(mm.at(module).submods().at(submod).has_module());
        }
    }

    SECTION("All providers loaded") {
        mm.load_plugin<FakeNUX>();
        mm.load_plugin<FakeIntegrals>();
        mm.load_plugin<FakeChemCache>();
        mm.wire_defaults();
        for(const auto& [module, submod, plugin_name, provider] : wiring) {
            const auto& request = mm.at(module).submods().at(submod);
            REQUIRE(request.has_module());
            REQUIRE(request.uuid() == mm.at({plugin_name, provider}).uuid());
        }
    }
}
