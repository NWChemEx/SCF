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

#pragma once
#include <scf/property_types/property_types.hpp>
#include <simde/simde.hpp>

namespace scf::driver {

DECLARE_MODULE(ManyBodyDriver);
DECLARE_DRIVER(SCFDriver);
DECLARE_MODULE(SCFLoop);
DECLARE_DRIVER(QCUPSCF);

inline void load_modules(pluginplay::ModuleMap& modules) {
    modules.add_module<ManyBodyDriver>("Many-Body Driver");
    modules.add_module<SCFDriver>("SCF Driver");
    modules.add_module<SCFLoop>("Loop");
    modules.add_module<QCUPSCF>("QCUP SCF");
}

inline void set_defaults(pluginplay::ModuleMap& modules) {
    modules.change_submod("Loop", "Electronic energy", "Electronic energy");
    modules.change_submod("Loop", "Density matrix", "Density matrix builder");
    modules.change_submod("Loop", "Diagonalizer",
                          "Generalized eigensolve via Eigen");
    modules.change_submod("Loop", "Fock matrix builder", "Fock matrix builder");
    modules.change_submod("Loop", "One-electron Fock operator",
                          "Restricted One-Electron Fock op");
    modules.change_submod("Loop", "Fock operator", "Restricted Fock Op");
    modules.change_submod("Loop", "Fock matrix builder", "Fock matrix builder");
    modules.change_submod("Loop", "MO uncertainty", "No MO uncertainty");
    modules.change_submod("Loop", "Convergence uncertainty",
                          "No convergence uncertainty");

    modules.change_submod("Many-Body Driver", "SCF", "SCF Driver");
    modules.change_submod("Many-Body Driver", "Charge-charge", "Coulomb's Law");
    modules.change_submod("SCF Driver", "Guess", "Core guess");
    modules.change_submod("SCF Driver", "Optimizer", "Loop");
}

} // namespace scf::driver
