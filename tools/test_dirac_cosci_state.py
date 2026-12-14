# Copyright (C) 2026 Eric Brown
"""Exercise the native COSCI matrix check independently of WFX state labels."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from dirac_cosci_state import verify_cosci_state_matrix

try:
    import h5py
    import numpy as np
except ImportError:
    h5py = None


@unittest.skipIf(h5py is None, "HDF5 dependencies are not installed")
class CosciStateMatrixTest(unittest.TestCase):
    @staticmethod
    def write_wfx(path, matrix):
        real = " ".join(str(x) for x in matrix.real.ravel())
        imag = " ".join(str(x) for x in matrix.imag.ravel())
        path.write_text(f"""<Kramers State Specific Spinor 1-RDMs>
<KRDM Block>
1 COSCI_GOSCIP_UNRELAXED 4
<Real Part>{real}</Real Part>
<Imag Part>{imag}</Imag Part>
</KRDM Block>
</Kramers State Specific Spinor 1-RDMs>
""", encoding="utf-8")

    def test_same_header_and_electron_count_do_not_hide_a_swapped_matrix(self):
        with TemporaryDirectory() as directory:
            checkpoint = Path(directory) / "native.h5"
            wfx_path = Path(directory) / "selected.wfx"
            active_matrices = np.asarray([
                [[1, 0], [0, 0]],
                [[0.5, 0.25j], [-0.25j, 0.5]],
            ])
            with h5py.File(checkpoint, "w") as native:
                source = native.create_group("result/cosci_trdm")
                source["active_to_spinor"] = [4, 3]
                source["kp_class"] = [-1, 1]
                symmetry = source.create_group("symmetry_results/17")
                symmetry["state_root"] = [1, 2]
                symmetry["dm1_re"] = active_matrices.real.ravel()
                symmetry["dm1_im"] = active_matrices.imag.ravel()

            root1 = np.diag([1, 1, 0, 1]).astype(complex)
            root2 = np.diag([1, 1, 0.5, 0.5]).astype(complex)
            root2[2, 3] = -0.25j
            root2[3, 2] = 0.25j
            for root, matrix in enumerate((root1, root2), start=1):
                with self.subTest(root=root):
                    self.write_wfx(wfx_path, matrix)
                    comparison = verify_cosci_state_matrix(checkpoint, wfx_path, 17, root)
                    self.assertEqual(comparison["wfx_ordinal"], 1)
                    self.assertEqual(comparison["max_abs_difference"], 0)
                    with self.assertRaisesRegex(ValueError, "native root.*spinor 1-RDM differ"):
                        verify_cosci_state_matrix(checkpoint, wfx_path, 17, 3 - root)


if __name__ == "__main__":
    unittest.main()
