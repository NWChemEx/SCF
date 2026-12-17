# Copyright 2025 NWChemEx-Project
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import unittest

import chemcache
import chemist
import integrals
import numpy as np
import nux
import parallelzone as pz
import pluginplay as pp
import scf
import simde


class TestSCFDriver(unittest.TestCase):
    def test_scf_driver(self):
        self.mm.change_input("Loop", "DIIS", False)
        egy = self.mm.run_as(
            self.ao_energy, "Many-Body Driver", self.aos, self.sys
        )
        self.assertAlmostEqual(np.array(egy), -74.94208027122616, places=6)

    def test_scf_driver_diis(self):
        egy = self.mm.run_as(
            self.ao_energy, "Many-Body Driver", self.aos, self.sys
        )
        self.assertAlmostEqual(np.array(egy), -74.94208027122616, places=6)

    def test_scf_driver_returns_wavefunction(self):
        H = self.mm.run_as(
            simde.HamiltonianFromChemicalSystem(),
            "Born-Oppenheimer approximation",
            self.sys,
        )
        H_e = H.electronic_hamiltonian()
        aos = chemist.wavefunction.AOs(self.aos)
        egy, psi = self.mm.run_as(
            simde.restricted_scf(), "SCF Driver", H_e, aos
        )
        # The electronic energy, i.e., the SCF energy, -74.94208027122616,
        # minus the nuclear repulsion, 8.002366974166195
        self.assertAlmostEqual(np.array(egy), -82.94444724539235, places=6)
        # Water has 10 electrons, i.e., 5 doubly occupied orbitals
        self.assertEqual(psi.orbital_indices, [0, 1, 2, 3, 4])

    def test_dft_driver(self):
        if self.mm.count("GauXC XC Potential") == 0:
            self.skipTest("SCF was built without GauXC; PBE is unavailable")

        self.mm.change_input("SCF Driver", "DFT Functional", "PBE")
        egy = self.mm.run_as(
            self.ao_energy, "Many-Body Driver", self.aos, self.sys
        )
        self.assertAlmostEqual(np.array(egy), -75.22989870343218, places=6)

    def setUp(self):
        # Setup Module Manager
        self.mm = pp.ModuleManager(pz.runtime.RuntimeView())
        self.mm.load_plugin(scf.SCF())
        self.mm.load_plugin(integrals.Integrals())
        self.mm.load_plugin(chemcache.ChemCache())
        self.mm.load_plugin(nux.NUX())
        self.mm.wire_defaults()

        # Property Types
        self.mol = simde.MoleculeFromString()
        self.basis_set = simde.MolecularBasisSet()
        self.ao_energy = simde.AOEnergy()

        # Inputs
        self.water = self.mm.at("NWX Molecules").run_as(self.mol, "water")
        self.aos = self.mm.at("STO-3G").run_as(self.basis_set, self.water)
        self.sys = chemist.ChemicalSystem(self.water)
