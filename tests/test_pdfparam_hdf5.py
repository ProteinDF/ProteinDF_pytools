#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os
import tempfile
import unittest
from unittest import mock

try:
    import h5py
    import numpy as np

    HAVE_H5PY = True
except ImportError:
    HAVE_H5PY = False

import proteindf_bridge as bridge
from proteindf_tools.basisset import BasisSet, ContractedGTO, PrimitiveGTO
from proteindf_tools.matrix import Matrix, SymmetricMatrix
from proteindf_tools.pdfcommon import load_pdfparam
from proteindf_tools.pdfparam_hdf5 import PdfParam_H5, export_pdfparam_mpac
from proteindf_tools.vector import Vector


@unittest.skipUnless(HAVE_H5PY, "h5py or numpy not available")
class TestPdfParamH5(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.h5_path = os.path.join(self.tmpdir.name, "test.h5")

    def tearDown(self):
        self.tmpdir.cleanup()

    # -------------------------------------------------------------------------
    # 1. save_model -> load_model roundtrip
    # -------------------------------------------------------------------------
    def test_save_load_model_control_parameters(self):
        """Verify that control parameters are preserved across save_model and load_model."""
        p = PdfParam_H5()
        p.open(self.h5_path)

        p.step_control = "scf"
        p.comment = "test comment"
        p.num_of_atoms = 10
        p.num_of_AOs = 20
        p.num_of_MOs = 20
        p.method = "rks"
        p.cut_value = 1.0e-10
        p.CDAM_tau = 1.0e-5
        p.CD_epsilon = 1.0e-4
        p.guess = "core"
        p.xc_functional = "b3lyp"
        p.iterations = 0
        p.max_iterations = 50
        p.orbital_independence_threshold = 1.0e-6
        p.orbital_independence_threshold_canonical = 1.0e-7
        p.orbital_independence_threshold_lowdin = 1.0e-8
        p.scf_acceleration = "damping"

        p.save_model()
        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)

        self.assertEqual(p2.step_control, "scf")
        self.assertEqual(p2.comment, "test comment")
        self.assertEqual(p2.num_of_atoms, 10)
        self.assertEqual(p2.num_of_AOs, 20)
        self.assertEqual(p2.num_of_MOs, 20)
        self.assertEqual(p2.method, "rks")
        self.assertAlmostEqual(p2.cut_value, 1.0e-10)
        self.assertAlmostEqual(p2.CDAM_tau, 1.0e-5)
        self.assertAlmostEqual(p2.CD_epsilon, 1.0e-4)
        self.assertEqual(p2.guess, "core")
        self.assertEqual(p2.xc_functional, "b3lyp")
        self.assertEqual(p2.iterations, 0)
        self.assertEqual(p2.max_iterations, 50)
        self.assertAlmostEqual(p2.orbital_independence_threshold, 1.0e-6)
        self.assertAlmostEqual(p2.orbital_independence_threshold_canonical, 1.0e-7)
        self.assertAlmostEqual(p2.orbital_independence_threshold_lowdin, 1.0e-8)
        self.assertEqual(p2.scf_acceleration, "damping")
        p2._close()

    def test_save_load_model_molecule(self):
        """Verify that molecule structure is preserved across save_model and load_model."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 2
        p.num_of_AOs = 1
        p.num_of_MOs = 1

        mol = bridge.AtomGroup()
        atom_o = bridge.Atom()
        atom_o.symbol = "O"
        atom_o.name = "1"
        atom_o.xyz = bridge.Position(0.0, 0.5, 1.0)
        atom_o.charge = 8.0
        mol.set_atom("1", atom_o)

        atom_h = bridge.Atom()
        atom_h.symbol = "H"
        atom_h.name = "2"
        atom_h.xyz = bridge.Position(0.0, -0.5, 2.0)
        atom_h.charge = 1.0
        mol.set_atom("2", atom_h)
        p.molecule = mol

        p.save_model()
        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        self.assertEqual(p2.molecule.get_number_of_atoms(), 2)

        atom1 = p2.molecule.get_atom("1")
        self.assertIsNotNone(atom1)
        self.assertEqual(atom1.symbol, "O")
        self.assertEqual(atom1.name, "1")
        self.assertAlmostEqual(atom1.xyz.x, 0.0)
        self.assertAlmostEqual(atom1.xyz.y, 0.5)
        self.assertAlmostEqual(atom1.xyz.z, 1.0)
        self.assertAlmostEqual(atom1.charge, 8.0)

        atom2 = p2.molecule.get_atom("2")
        self.assertIsNotNone(atom2)
        self.assertEqual(atom2.symbol, "H")
        self.assertEqual(atom2.name, "2")
        self.assertAlmostEqual(atom2.xyz.x, 0.0)
        self.assertAlmostEqual(atom2.xyz.y, -0.5)
        self.assertAlmostEqual(atom2.xyz.z, 2.0)
        self.assertAlmostEqual(atom2.charge, 1.0)
        p2._close()

    def test_save_load_model_basisset(self):
        """Verify that basis sets are preserved across save_model and load_model."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 2
        p.num_of_AOs = 1
        p.num_of_MOs = 1

        bs_o = BasisSet()
        bs_o.name = "sto-3g-O"
        cgto_o_s = ContractedGTO("s", 2)
        cgto_o_s.scale_factor = 1.1
        cgto_o_s[0] = PrimitiveGTO(130.70932, 0.154328)
        cgto_o_s[1] = PrimitiveGTO(23.80886, 0.535328)
        bs_o.append(cgto_o_s)

        cgto_o_p = ContractedGTO("p", 2)
        cgto_o_p.scale_factor = 1.2
        cgto_o_p[0] = PrimitiveGTO(5.03315, 0.444635)
        cgto_o_p[1] = PrimitiveGTO(1.16959, 0.612101)
        bs_o.append(cgto_o_p)
        p.set_basisset("O@1", bs_o)

        bs_h = BasisSet()
        bs_h.name = "sto-3g-H"
        cgto_h_s = ContractedGTO("s", 2)
        cgto_h_s.scale_factor = 0.95
        cgto_h_s[0] = PrimitiveGTO(3.42525, 0.15433)
        cgto_h_s[1] = PrimitiveGTO(0.62391, 0.53533)
        bs_h.append(cgto_h_s)
        p.set_basisset("H@2", bs_h)

        p.save_model()
        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        labels = p2.get_basisset_atomlabels()
        self.assertIn("O@1", labels)
        self.assertIn("H@2", labels)

        bs_o_loaded = p2.get_basisset("O@1")
        self.assertEqual(bs_o_loaded.name, "sto-3g-O")
        self.assertEqual(len(bs_o_loaded), 2)

        cgto0 = bs_o_loaded[0]
        self.assertEqual(cgto0.shell_type, "s")
        self.assertAlmostEqual(cgto0.scale_factor, 1.1)
        self.assertEqual(len(cgto0), 2)
        self.assertAlmostEqual(cgto0[0].exp, 130.70932)
        self.assertAlmostEqual(cgto0[0].coef, 0.154328)
        self.assertAlmostEqual(cgto0[1].exp, 23.80886)
        self.assertAlmostEqual(cgto0[1].coef, 0.535328)

        cgto1 = bs_o_loaded[1]
        self.assertEqual(cgto1.shell_type, "p")
        self.assertAlmostEqual(cgto1.scale_factor, 1.2)
        self.assertEqual(len(cgto1), 2)
        self.assertAlmostEqual(cgto1[0].exp, 5.03315)
        self.assertAlmostEqual(cgto1[0].coef, 0.444635)
        self.assertAlmostEqual(cgto1[1].exp, 1.16959)
        self.assertAlmostEqual(cgto1[1].coef, 0.612101)

        bs_h_loaded = p2.get_basisset("H@2")
        self.assertEqual(bs_h_loaded.name, "sto-3g-H")
        self.assertEqual(len(bs_h_loaded), 1)

        cgto_h = bs_h_loaded[0]
        self.assertEqual(cgto_h.shell_type, "s")
        self.assertAlmostEqual(cgto_h.scale_factor, 0.95)
        self.assertEqual(len(cgto_h), 2)
        self.assertAlmostEqual(cgto_h[0].exp, 3.42525)
        self.assertAlmostEqual(cgto_h[0].coef, 0.15433)
        self.assertAlmostEqual(cgto_h[1].exp, 0.62391)
        self.assertAlmostEqual(cgto_h[1].coef, 0.53533)
        p2._close()

    # -------------------------------------------------------------------------
    # 2. occ and energy_level roundtrip
    # -------------------------------------------------------------------------
    def test_occ_vector_and_homo_level_roundtrip(self):
        """Verify save_occ, get_occ_vector, and get_HOMO_level roundtrip."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 1
        p.num_of_AOs = 5
        p.num_of_MOs = 5
        p.save_model()

        occ = Vector([2.0, 2.0, 1.0, 0.0, 0.0])
        p.save_occ("rks", occ)
        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        occ_loaded = p2.get_occ_vector("rks")
        self.assertIsInstance(occ_loaded, Vector)
        self.assertEqual(len(occ_loaded), 5)
        for i in range(len(occ)):
            self.assertAlmostEqual(occ[i], occ_loaded[i])

        # HOMO level is 0-indexed; last orbital with occ > 0 is index 2
        self.assertEqual(p2.get_HOMO_level("rks"), 2)
        p2._close()

    def test_energy_level_roundtrip(self):
        """Verify save_energy_level and get_energy_level roundtrip."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 1
        p.num_of_AOs = 5
        p.num_of_MOs = 5
        p.save_model()

        ene = Vector([-10.5, -1.2, -0.5, 0.2, 0.8])
        p.save_energy_level("rks", 1, ene)
        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        ene_loaded = p2.get_energy_level("rks", 1)
        self.assertIsInstance(ene_loaded, Vector)
        self.assertEqual(len(ene_loaded), 5)
        for i in range(len(ene)):
            self.assertAlmostEqual(ene[i], ene_loaded[i])
        p2._close()

    def test_homo_level_single_occ(self):
        """Verify get_HOMO_level returns 0 when only index 0 is occupied ([2.0, 0.0])."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 1
        p.num_of_AOs = 2
        p.num_of_MOs = 2
        p.save_model()

        occ = Vector([2.0, 0.0])
        p.save_occ("rks", occ)
        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        self.assertEqual(p2.get_HOMO_level("rks"), 0)
        p2._close()

    def test_pop_mulliken_atom_roundtrip(self):
        """Verify get_pop_mulliken_atom reads back pop/mulliken/<run_type>_<iteration>."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 1
        p.num_of_atoms = 2
        p.num_of_AOs = 4
        p.num_of_MOs = 4
        p.save_model()
        p.save_TEs(Vector([-100.0]))

        pop = Vector([0.45, -0.45])
        h5path = p._get_h5path_pop_mulliken_atom("rks", 1)
        p._write_vector(p._h5root, h5path, pop)
        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        pop_loaded = p2.get_pop_mulliken_atom("rks", 1)
        self.assertIsInstance(pop_loaded, Vector)
        self.assertEqual(len(pop_loaded), 2)
        for i in range(len(pop)):
            self.assertAlmostEqual(pop[i], pop_loaded[i])
        p2._close()

    def test_save_pop_mulliken_atom_api(self):
        """Verify save_pop_mulliken_atom writes population vector directly."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 1
        p.num_of_atoms = 2
        p.num_of_AOs = 4
        p.num_of_MOs = 4
        p.save_model()
        p.save_TEs(Vector([-100.0]))

        pop = Vector([0.60, -0.60])
        p.save_pop_mulliken_atom("rks", 1, pop)
        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        pop_loaded = p2.get_pop_mulliken_atom("rks", 1)
        self.assertIsInstance(pop_loaded, Vector)
        self.assertEqual(len(pop_loaded), 2)
        for i in range(len(pop)):
            self.assertAlmostEqual(pop[i], pop_loaded[i])
        p2._close()

    # -------------------------------------------------------------------------
    # 3. matrix roundtrip
    # -------------------------------------------------------------------------
    def test_symmetric_matrices_roundtrip(self):
        """Verify save and get for symmetric matrices (S, h, h2, P, F)."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 1
        p.num_of_AOs = 2
        p.num_of_MOs = 2
        p.save_model()

        arr_s = np.array([[1.0, 0.2], [0.2, 1.0]], dtype=float)
        mat_s = SymmetricMatrix(arr_s)
        p.save_s_matrix(mat_s)

        arr_h = np.array([[2.0, 0.5], [0.5, 2.0]], dtype=float)
        mat_h = SymmetricMatrix(arr_h)
        p.save_h_matrix(mat_h)

        arr_h2 = np.array([[3.0, 0.1], [0.1, 3.0]], dtype=float)
        mat_h2 = SymmetricMatrix(arr_h2)
        p.save_h2_matrix(mat_h2)

        arr_p = np.array([[0.4, 0.3], [0.3, 0.4]], dtype=float)
        mat_p = SymmetricMatrix(arr_p)
        p.save_density_matrix("rks", 1, mat_p)

        arr_p_in = np.array([[0.5, 0.2], [0.2, 0.5]], dtype=float)
        mat_p_in = SymmetricMatrix(arr_p_in)
        p.save_input_density_matrix("rks", 1, mat_p_in)

        arr_f = np.array([[-1.5, -0.2], [-0.2, -1.5]], dtype=float)
        mat_f = SymmetricMatrix(arr_f)
        p.save_f_matrix("rks", 1, mat_f)

        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)

        for name, original, loaded in [
            ("s", mat_s, p2.get_s_matrix()),
            ("h", mat_h, p2.get_h_matrix()),
            ("h2", mat_h2, p2.get_h2_matrix()),
            ("density", mat_p, p2.get_density_matrix("rks", 1)),
            ("input_density", mat_p_in, p2.get_input_density_matrix("rks", 1)),
            ("f", mat_f, p2.get_f_matrix("rks", 1)),
        ]:
            self.assertIsInstance(loaded, SymmetricMatrix, msg=f"{name} should be SymmetricMatrix")
            self.assertEqual(loaded.rows, original.rows)
            self.assertEqual(loaded.cols, original.cols)
            self.assertEqual(loaded.type, "SY")
            self.assertTrue(np.allclose(original.data, loaded.data), msg=f"{name} data mismatch")
        p2._close()

    def test_general_matrix_roundtrip(self):
        """Verify save and get for general matrix (C matrix)."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 1
        p.num_of_AOs = 2
        p.num_of_MOs = 2
        p.save_model()

        arr_c = np.array([[0.8, 0.6], [-0.6, 0.8]], dtype=float)
        mat_c = Matrix(arr_c)
        p.save_c_matrix("rks", 1, mat_c)
        p._close()

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        loaded_c = p2.get_c_matrix("rks", 1)

        self.assertIsInstance(loaded_c, Matrix)
        self.assertNotIsInstance(loaded_c, SymmetricMatrix)
        self.assertEqual(loaded_c.rows, mat_c.rows)
        self.assertEqual(loaded_c.cols, mat_c.cols)
        self.assertEqual(loaded_c.type, "GE")
        self.assertTrue(np.allclose(mat_c.data, loaded_c.data))
        p2._close()

    def test_gradient_roundtrip(self):
        """Verify save_gradient and get_gradient roundtrip and None when missing."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 3
        p.num_of_AOs = 3
        p.num_of_MOs = 3
        p.save_model()

        self.assertIsNone(p.get_gradient())

        arr_grad = np.array(
            [[0.01, -0.02, 0.03], [-0.04, 0.05, -0.06], [0.03, -0.03, 0.03]],
            dtype=float,
        )
        mat_grad = Matrix(arr_grad)
        p.save_gradient(mat_grad)
        p._close()

        with h5py.File(self.h5_path, "r") as h5:
            self.assertIn("gradient", h5)
            self.assertEqual(h5["gradient"].shape, (3, 3))
            self.assertTrue(np.allclose(h5["gradient"][:], arr_grad))

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        loaded_grad = p2.get_gradient()
        self.assertIsInstance(loaded_grad, Matrix)
        self.assertEqual(loaded_grad.rows, 3)
        self.assertEqual(loaded_grad.cols, 3)
        self.assertTrue(np.allclose(loaded_grad.data, arr_grad))
        p2._close()

    # -------------------------------------------------------------------------
    # 4. Nonexistent files and unsaved items behavior
    # -------------------------------------------------------------------------
    def test_open_nonexistent_filepath(self):
        """Verify open() behavior for nonexistent paths."""
        p = PdfParam_H5()

        # Empty path raises ValueError
        with self.assertRaises(ValueError):
            p.open("")

        # Path in non-existent directory raises OSError
        nonexistent_dir_path = os.path.join(self.tmpdir.name, "no_such_dir", "file.h5")
        with self.assertRaises(OSError):
            p.open(nonexistent_dir_path)

        # Non-existent file in existing directory is created and opened in mode 'a'
        new_file_path = os.path.join(self.tmpdir.name, "new_file.h5")
        p.open(new_file_path)
        self.assertTrue(os.path.exists(new_file_path))
        self.assertEqual(p.filepath, new_file_path)
        p._close()

    def test_read_unsaved_items(self):
        """Verify behavior when reading unsaved items from an open HDF5 file."""
        p = PdfParam_H5()
        p.open(self.h5_path)

        # Unsaved vectors return None
        self.assertIsNone(p.get_occ_vector("rks"))
        self.assertIsNone(p.get_energy_level("rks", 1))
        self.assertIsNone(p.get_TEs())

        # get_HOMO_level raises TypeError when occ vector is not saved
        with self.assertRaises(TypeError):
            p.get_HOMO_level("rks")

        # Unsaved matrices raise AttributeError because dataset is None
        with self.assertRaises(AttributeError):
            p.get_s_matrix()
        with self.assertRaises(AttributeError):
            p.get_h_matrix()
        with self.assertRaises(AttributeError):
            p.get_c_matrix("rks", 1)
        with self.assertRaises(AttributeError):
            p.get_density_matrix("rks", 1)
        with self.assertRaises(AttributeError):
            p.get_f_matrix("rks", 1)
        p._close()

    def test_open_file_without_saved_model(self):
        """Verify that opening an existing HDF5 file without model attributes raises TypeError."""
        with h5py.File(self.h5_path, "w") as f:
            f.attrs["unrelated"] = 1

        p = PdfParam_H5()
        # _load_model attempts int(None) for num_of_atoms, raising TypeError
        with self.assertRaises(TypeError):
            p.open(self.h5_path)

    def test_open_file_with_iterations_but_unsaved_tes(self):
        """Verify that opening a file with iterations > 0 but unsaved TEs raises TypeError."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.num_of_atoms = 1
        p.num_of_AOs = 1
        p.num_of_MOs = 1
        p.iterations = 2
        p.save_model()
        p._close()

        p2 = PdfParam_H5()
        # open() attempts TEs[itr] where TEs is None, raising TypeError
        with self.assertRaises(TypeError):
            p2.open(self.h5_path)

    # -------------------------------------------------------------------------
    # 5. save_basic / save_standard Mulliken population archive
    # -------------------------------------------------------------------------
    def test_save_basic_archive_pop_mulliken_with_vtr(self):
        """Verify save_basic writes pop/mulliken/<run_type>_<iteration> when vtr exists."""
        workdir = os.path.join(self.tmpdir.name, "fl_Work")
        os.makedirs(workdir, exist_ok=True)
        vtr_path = os.path.join(workdir, "pop.mulliken.rks2.vtr")
        vtr_data = [0.15, -0.45, 0.30]
        vtr = Vector(vtr_data)
        vtr.save(vtr_path)

        p = PdfParam_H5()
        p.work_path = workdir
        p.iterations = 2
        p.num_of_atoms = 3
        p.num_of_AOs = 3
        p.num_of_MOs = 3
        p.scf_converged = True
        p.save_basic("rks", self.h5_path)

        # Verify HDF5 dataset directly
        with h5py.File(self.h5_path, "r") as h5:
            self.assertIn("pop/mulliken/rks_2", h5)
            self.assertEqual(len(h5["pop/mulliken/rks_2"]), len(vtr_data))
            for i, val in enumerate(vtr_data):
                self.assertAlmostEqual(h5["pop/mulliken/rks_2"][i], val)

        # Verify reading via get_pop_mulliken_atom (requires TEs for open)
        with h5py.File(self.h5_path, "a") as h5:
            p._set_vector(h5, "TEs", Vector([-10.0, -10.5]))

        p2 = PdfParam_H5()
        p2.open(self.h5_path)
        loaded = p2.get_pop_mulliken_atom("rks", 2)
        self.assertIsInstance(loaded, Vector)
        self.assertEqual(len(loaded), len(vtr_data))
        for i, val in enumerate(vtr_data):
            self.assertAlmostEqual(loaded[i], val)
        p2._close()

    def test_save_basic_without_vtr_calls_run_pdf(self):
        """Verify save_basic invokes run_pdf when vtr is missing but C matrix exists."""
        workdir = os.path.join(self.tmpdir.name, "fl_Work")
        os.makedirs(workdir, exist_ok=True)

        p = PdfParam_H5()
        p.work_path = workdir
        p.iterations = 2
        p.num_of_atoms = 3
        p.num_of_AOs = 3
        p.num_of_MOs = 3
        p.scf_converged = True
        p._data.setdefault("control", {})["file_base_name"] = {"C_matrix": "c.%s.mat"}
        c_path = p.get_c_mat_path("rks", 2)
        with open(c_path, "w") as f:
            f.write("dummy")

        with mock.patch("proteindf_tools.pdfparam_hdf5.run_pdf") as mock_run_pdf:
            p.save_basic("rks", self.h5_path)
            mock_run_pdf.assert_called_once_with("pop-mulliken -i 2")

        # Key should not be created if vtr still does not exist, but no error raised
        with h5py.File(self.h5_path, "r") as h5:
            self.assertNotIn("pop/mulliken/rks_2", h5)

    def test_write_sp_pop_mulliken_atom_unconverged(self):
        """Verify _write_sp_pop_mulliken_atom with previous iteration for unconverged SCF."""
        workdir = os.path.join(self.tmpdir.name, "fl_Work")
        os.makedirs(workdir, exist_ok=True)
        # For unconverged SCF with iterations=2, iteration 1 is used
        vtr_path = os.path.join(workdir, "pop.mulliken.rks1.vtr")
        vtr_data = [0.10, -0.20, 0.10]
        vtr = Vector(vtr_data)
        vtr.save(vtr_path)

        p = PdfParam_H5()
        p.work_path = workdir
        p.iterations = 2
        p.num_of_atoms = 3
        p.num_of_AOs = 3
        p.num_of_MOs = 3
        p.scf_converged = False

        with h5py.File(self.h5_path, "w") as h5:
            p._save_model(h5)
            # Replicate save_standard branch for unconverged SCF
            iteration = p.iterations - 1
            if iteration > 0:
                p._write_sp_pop_mulliken_atom(h5, "rks", iteration)

        with h5py.File(self.h5_path, "r") as h5:
            self.assertIn("pop/mulliken/rks_1", h5)
            self.assertNotIn("pop/mulliken/rks_2", h5)
            for i, val in enumerate(vtr_data):
                self.assertAlmostEqual(h5["pop/mulliken/rks_1"][i], val)

    def test_save_input_density_matrix_structure(self):
        """Verify save_input_density_matrix writes dataset to P_in/<run_type>_<N> with SY type."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 1
        p.num_of_AOs = 2
        p.num_of_MOs = 2
        p.save_model()

        arr = np.array([[1.0, 0.5], [0.5, 2.0]], dtype=float)
        mat = SymmetricMatrix(arr)
        p.save_input_density_matrix("rks", 1, mat)
        p._close()

        with h5py.File(self.h5_path, "r") as h5:
            self.assertIn("P_in/rks_1", h5)
            ds = h5["P_in/rks_1"]
            self.assertEqual(ds.attrs["type"], "SY")
            self.assertEqual(ds.attrs["row"], 2)
            self.assertEqual(ds.attrs["col"], 2)
            self.assertEqual(ds.attrs["iteration"], 1)
            self.assertTrue(np.allclose(ds[:], mat.data))

    def test_export_pdfparam_mpac_from_h5(self):
        """Verify export_pdfparam_mpac exports valid mpac matching h5 molecule and basis set."""
        p = PdfParam_H5()
        p.open(self.h5_path)
        p.iterations = 0
        p.num_of_atoms = 2
        p.num_of_AOs = 1
        p.num_of_MOs = 1

        mol = bridge.AtomGroup()
        atom_o = bridge.Atom()
        atom_o.symbol = "O"
        atom_o.name = "1"
        atom_o.xyz = bridge.Position(0.0, 0.5, 1.0)
        atom_o.charge = 8.0
        mol.set_atom("1", atom_o)

        atom_h = bridge.Atom()
        atom_h.symbol = "H"
        atom_h.name = "2"
        atom_h.xyz = bridge.Position(0.0, -0.5, 2.0)
        atom_h.charge = 1.0
        mol.set_atom("2", atom_h)
        p.molecule = mol

        bs_o = BasisSet()
        bs_o.name = "sto-3g-O"
        cgto_o = ContractedGTO("s", 2)
        cgto_o.scale_factor = 1.1
        cgto_o[0] = PrimitiveGTO(130.70932, 0.154328)
        cgto_o[1] = PrimitiveGTO(23.80886, 0.535328)
        bs_o.append(cgto_o)
        p.set_basisset("O@1", bs_o)

        bs_h = BasisSet()
        bs_h.name = "sto-3g-H"
        cgto_h = ContractedGTO("s", 1)
        cgto_h.scale_factor = 1.0
        cgto_h[0] = PrimitiveGTO(3.42525, 1.0)
        bs_h.append(cgto_h)
        p.set_basisset("H@2", bs_h)

        p.save_model()
        p._close()

        # Reopen from h5 and export via method
        p2 = PdfParam_H5(self.h5_path)
        mpac_path = os.path.join(self.tmpdir.name, "exported.mpac")
        p2.export_pdfparam_mpac(mpac_path)
        p2._close()

        self.assertTrue(os.path.exists(mpac_path))

        # Load exported mpac and verify
        loaded = load_pdfparam(mpac_path)
        self.assertEqual(loaded.molecule.get_number_of_atoms(), 2)

        atoms = loaded.molecule.get_atom_list()
        self.assertEqual(len(atoms), 2)
        a1, a2 = atoms[0], atoms[1]

        self.assertEqual(a1.symbol, "O")
        self.assertEqual(a1.name, "1")
        self.assertAlmostEqual(a1.xyz.x, 0.0)
        self.assertAlmostEqual(a1.xyz.y, 0.5)
        self.assertAlmostEqual(a1.xyz.z, 1.0)
        self.assertAlmostEqual(a1.charge, 8.0)

        self.assertEqual(a2.symbol, "H")
        self.assertEqual(a2.name, "2")
        self.assertAlmostEqual(a2.xyz.x, 0.0)
        self.assertAlmostEqual(a2.xyz.y, -0.5)
        self.assertAlmostEqual(a2.xyz.z, 2.0)
        self.assertAlmostEqual(a2.charge, 1.0)

        bs_loaded_o = loaded.get_basisset("O@1")
        self.assertEqual(len(bs_loaded_o), 1)
        self.assertEqual(bs_loaded_o[0].shell_type, "s")
        self.assertAlmostEqual(bs_loaded_o[0].scale_factor, 1.1)
        self.assertEqual(len(bs_loaded_o[0]), 2)
        self.assertAlmostEqual(bs_loaded_o[0][0].exp, 130.70932)
        self.assertAlmostEqual(bs_loaded_o[0][0].coef, 0.154328)
        self.assertAlmostEqual(bs_loaded_o[0][1].exp, 23.80886)
        self.assertAlmostEqual(bs_loaded_o[0][1].coef, 0.535328)

        bs_loaded_h = loaded.get_basisset("H@2")
        self.assertEqual(len(bs_loaded_h), 1)
        self.assertEqual(bs_loaded_h[0].shell_type, "s")
        self.assertAlmostEqual(bs_loaded_h[0].scale_factor, 1.0)
        self.assertEqual(len(bs_loaded_h[0]), 1)
        self.assertAlmostEqual(bs_loaded_h[0][0].exp, 3.42525)
        self.assertAlmostEqual(bs_loaded_h[0][0].coef, 1.0)

        # Test module-level export_pdfparam_mpac function
        p3 = PdfParam_H5(self.h5_path)
        mpac_path2 = os.path.join(self.tmpdir.name, "exported2.mpac")
        export_pdfparam_mpac(p3, mpac_path2)
        p3._close()

        self.assertTrue(os.path.exists(mpac_path2))
        loaded2 = load_pdfparam(mpac_path2)
        self.assertEqual(loaded2.molecule.get_number_of_atoms(), 2)

    # -------------------------------------------------------------------------
    # 6. save_standard / save_full / save_debug
    # -------------------------------------------------------------------------
    def _setup_synthetic_param(self, iterations=2, scf_converged=True):
        workdir = os.path.join(self.tmpdir.name, "fl_Work")
        os.makedirs(workdir, exist_ok=True)

        p = PdfParam_H5()
        p.work_path = workdir
        p.iterations = iterations
        p.num_of_atoms = 1
        p.num_of_AOs = 2
        p.num_of_MOs = 2
        p.scf_converged = scf_converged
        p._data.setdefault("control", {})["file_base_name"] = {
            "eigenvalues": "eigenvalues.%s.vtr",
            "occupation_vtr": "occupation.%s.vtr",
            "Spq_matrix": "Spq.mat",
            "Hpq_matrix": "Hpq.mat",
            "Hpq2_matrix": "Hpq2.mat",
            "Fpq_matrix": "Fpq.%s.mat",
            "C_matrix": "C.%s.mat",
            "Ppq_matrix": "Ppq.%s.mat",
        }

        # molecule & basisset
        mol = bridge.AtomGroup()
        atom = bridge.Atom()
        atom.symbol = "O"
        atom.name = "1"
        atom.xyz = bridge.Position(0.0, 0.0, 0.0)
        atom.charge = 8.0
        mol.set_atom("1", atom)
        p.molecule = mol

        bs = BasisSet()
        bs.name = "sto-3g-O"
        cgto = ContractedGTO("s", 1)
        cgto.scale_factor = 1.0
        cgto[0] = PrimitiveGTO(1.0, 1.0)
        bs.append(cgto)
        p.set_basisset("O@1", bs)

        # S, h, h2
        s_mat = SymmetricMatrix(np.array([[1.0, 0.2], [0.2, 1.0]], dtype=float))
        s_mat.save(p.get_s_mat_path())

        h_mat = SymmetricMatrix(np.array([[-2.0, 0.1], [0.1, -1.5]], dtype=float))
        h_mat.save(p.get_h_mat_path())

        h2_mat = SymmetricMatrix(np.array([[-0.1, 0.0], [0.0, -0.1]], dtype=float))
        h2_mat.save(p.get_h2_mat_path())

        # iteration data (C, P, energy_level)
        for itr in range(1, iterations + 1):
            c_mat = Matrix(np.array([[0.8, -0.6], [0.6, 0.8]], dtype=float) * itr)
            c_mat.save(p.get_c_mat_path("rks", itr))

            p_mat = SymmetricMatrix(np.array([[1.2, 0.3], [0.3, 0.8]], dtype=float) * itr)
            p_mat.save(p.get_density_matrix_path("rks", itr))

            el = Vector([-0.5 * itr, 0.2 * itr])
            el.save(p.get_energy_level_path("rks", itr))

        return p

    def test_save_standard_with_synthetic_data(self):
        """Verify save_standard saves model, S, h, h2, C, P, energy_level, and Mulliken pop."""
        p = self._setup_synthetic_param(iterations=2, scf_converged=True)
        dummy_output = (
            " Gross atom population\n"
            "  index Atom    gross         net\n"
            "      0   O       7.800000     0.200000\n"
        )

        def fake_subprocess_run(cmd, capture_output=True, text=True):
            self.assertEqual(cmd[0], "pdf")
            self.assertEqual(cmd[1], "pop-mulliken")
            self.assertIn("-p", cmd)
            self.assertIn("-P", cmd)
            self.assertIn("-S", cmd)
            self.assertNotIn("-i", cmd)
            p_file = cmd[cmd.index("-P") + 1]
            s_file = cmd[cmd.index("-S") + 1]
            mpac_file = cmd[cmd.index("-p") + 1]
            self.assertTrue(os.path.exists(p_file))
            self.assertTrue(os.path.exists(s_file))
            self.assertTrue(os.path.exists(mpac_file))
            p_loaded = SymmetricMatrix()
            self.assertTrue(p_loaded.load(p_file))
            expected_p2 = np.array([[1.2, 0.0], [0.3, 0.8]], dtype=float) * 2
            self.assertTrue(np.allclose(p_loaded.data, expected_p2))
            return mock.Mock(returncode=0, stdout=dummy_output, stderr="")

        with mock.patch(
            "proteindf_tools.poputils.subprocess.run", side_effect=fake_subprocess_run
        ) as mock_run:
            p.save_standard("rks", self.h5_path)
            self.assertEqual(mock_run.call_count, 1)

        with h5py.File(self.h5_path, "r") as h5:
            # Model data from save_basic must be retained (no overwrite deletion)
            self.assertIn("molecule/xyzc", h5)
            self.assertIn("basisset/name", h5)
            self.assertIn("control/file_base_name", h5)
            self.assertEqual(h5.attrs["num_of_atoms"], 1)

            # s, h, h2 matrices
            self.assertIn("s", h5)
            self.assertEqual(h5["s"].attrs["type"], "SY")
            self.assertEqual(h5["s"].attrs["row"], 2)
            self.assertEqual(h5["s"].attrs["col"], 2)
            self.assertTrue(np.allclose(h5["s"][:], [[1.0, 0.0], [0.2, 1.0]]))

            self.assertIn("h", h5)
            self.assertEqual(h5["h"].attrs["type"], "SY")
            self.assertTrue(np.allclose(h5["h"][:], [[-2.0, 0.0], [0.1, -1.5]]))

            self.assertIn("h2", h5)
            self.assertEqual(h5["h2"].attrs["type"], "SY")
            self.assertTrue(np.allclose(h5["h2"][:], [[-0.1, 0.0], [0.0, -0.1]]))

            # Iteration matrices C, P and vector energy_level
            for itr in (1, 2):
                c_key = f"C/rks_{itr}"
                self.assertIn(c_key, h5)
                self.assertEqual(h5[c_key].attrs["type"], "GE")
                self.assertEqual(h5[c_key].attrs["iteration"], itr)
                expected_c = np.array([[0.8, -0.6], [0.6, 0.8]], dtype=float) * itr
                self.assertTrue(np.allclose(h5[c_key][:], expected_c))

                p_key = f"P/rks_{itr}"
                self.assertIn(p_key, h5)
                self.assertEqual(h5[p_key].attrs["type"], "SY")
                self.assertEqual(h5[p_key].attrs["iteration"], itr)
                expected_p = np.array([[1.2, 0.0], [0.3, 0.8]], dtype=float) * itr
                self.assertTrue(np.allclose(h5[p_key][:], expected_p))

                e_key = f"energy_level/rks_{itr}"
                self.assertIn(e_key, h5)
                self.assertEqual(h5[e_key].attrs["dim"], 2)
                expected_e = [-0.5 * itr, 0.2 * itr]
                self.assertTrue(np.allclose(h5[e_key][:], expected_e))

            # Converged Mulliken population uses last iteration (2)
            self.assertNotIn("pop/mulliken/rks_1", h5)
            self.assertIn("pop/mulliken/rks_2", h5)
            self.assertTrue(np.allclose(h5["pop/mulliken/rks_2"][:], [0.2]))

    def test_save_standard_unconverged(self):
        """Verify save_standard archives previous-iteration Mulliken pop when unconverged."""
        p = self._setup_synthetic_param(iterations=2, scf_converged=False)
        dummy_output = (
            " Gross atom population\n"
            "  index Atom    gross         net\n"
            "      0   O       7.800000     0.200000\n"
        )

        def fake_subprocess_run(cmd, capture_output=True, text=True):
            p_loaded = SymmetricMatrix()
            self.assertTrue(p_loaded.load(cmd[cmd.index("-P") + 1]))
            expected_p1 = np.array([[1.2, 0.0], [0.3, 0.8]], dtype=float)
            self.assertTrue(np.allclose(p_loaded.data, expected_p1))
            return mock.Mock(returncode=0, stdout=dummy_output, stderr="")

        with mock.patch(
            "proteindf_tools.poputils.subprocess.run", side_effect=fake_subprocess_run
        ) as mock_run:
            p.save_standard("rks", self.h5_path)
            self.assertEqual(mock_run.call_count, 1)

        with h5py.File(self.h5_path, "r") as h5:
            # Model preserved
            self.assertIn("molecule/xyzc", h5)
            self.assertIn("basisset/name", h5)
            # Matrices preserved
            self.assertIn("s", h5)
            self.assertIn("C/rks_1", h5)
            self.assertIn("C/rks_2", h5)
            # Mulliken: previous iteration (1) saved when unconverged
            self.assertIn("pop/mulliken/rks_1", h5)
            self.assertTrue(np.allclose(h5["pop/mulliken/rks_1"][:], [0.2]))
            self.assertNotIn("pop/mulliken/rks_2", h5)

    def test_save_full_and_save_debug_same_as_save_standard(self):
        """Verify save_full and save_debug produce identical datasets to save_standard."""
        p = self._setup_synthetic_param(iterations=2, scf_converged=True)
        std_path = os.path.join(self.tmpdir.name, "std.h5")
        full_path = os.path.join(self.tmpdir.name, "full.h5")
        debug_path = os.path.join(self.tmpdir.name, "debug.h5")

        dummy_output = (
            " Gross atom population\n"
            "  index Atom    gross         net\n"
            "      0   O       7.800000     0.200000\n"
        )
        with mock.patch(
            "proteindf_tools.poputils.subprocess.run",
            return_value=mock.Mock(returncode=0, stdout=dummy_output, stderr=""),
        ):
            p.save_standard("rks", std_path)
            p.save_full("rks", full_path)
            p.save_debug("rks", debug_path)

        def get_all_dataset_keys(path):
            keys = []
            with h5py.File(path, "r") as h:
                def visitor(name, obj):
                    if isinstance(obj, h5py.Dataset):
                        keys.append(name)
                h.visititems(visitor)
            return sorted(keys)

        std_keys = get_all_dataset_keys(std_path)
        full_keys = get_all_dataset_keys(full_path)
        debug_keys = get_all_dataset_keys(debug_path)

        self.assertEqual(std_keys, full_keys)
        self.assertEqual(std_keys, debug_keys)

        with h5py.File(std_path, "r") as h_std, \
             h5py.File(full_path, "r") as h_full, \
             h5py.File(debug_path, "r") as h_dbg:
            for k in std_keys:
                d_std = h_std[k][:]
                d_full = h_full[k][:]
                d_dbg = h_dbg[k][:]
                if d_std.dtype.kind in ("f", "c"):
                    self.assertTrue(np.allclose(d_std, d_full))
                    self.assertTrue(np.allclose(d_std, d_dbg))
                else:
                    self.assertTrue(np.array_equal(d_std, d_full))
                    self.assertTrue(np.array_equal(d_std, d_dbg))


if __name__ == "__main__":
    unittest.main()
