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

#include "export_scf.hpp"
#include <pluginplay/plugin/plugin.hpp>
#include <scf/scf.hpp>

namespace scf {

EXPORT_PLUGIN(scf, SCF, m) {
    pybind11::module::import("parallelzone");
    m.def("initialize", [](pybind11::list py_args) {
        std::vector<std::string> args;
        for(const auto& arg : py_args) args.push_back(arg.cast<std::string>());

        std::vector<char*> argv;
        for(const auto& arg : args)
            argv.push_back(const_cast<char*>(arg.c_str()));

        int argc = static_cast<int>(argv.size());
        return scf::initialize(argc, argv.data());
    });
    m.def("finalize", []() { scf::finalize(); });

    // Whether SCF was built with Sigma, i.e., whether the uncertain floating
    // point types (and so QCUP SCF) are available
#ifdef ENABLE_SIGMA
    m.attr("sigma_enabled") = true;
#else
    m.attr("sigma_enabled") = false;
#endif

    using namespace scf::property_types;
    EXPORT_PROPERTY_TYPE(MOUncertainty, m);
    EXPORT_PROPERTY_TYPE(ConvergenceUncertainty, m);
    EXPORT_PROPERTY_TYPE(xc_energy_quadrature, m);
    EXPORT_PROPERTY_TYPE(xc_potential_quadrature, m);
    EXPORT_PROPERTY_TYPE(xc_energy_uncertainty, m);
    EXPORT_PROPERTY_TYPE(xc_potential_uncertainty, m);
    EXPORT_PROPERTY_TYPE(restricted_scf, m);
}

} // namespace scf
