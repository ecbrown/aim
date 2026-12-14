# Copyright (C) 2026 Eric Brown
"""Small numerical and provenance regressions for the optional SCF verifier."""

from __future__ import annotations

import contextlib
import hashlib
import io
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
try:
    import verify_dirac_scf_reference as verifier
except ImportError:
    verifier = None


@unittest.skipIf(verifier is None, "optional NumPy/h5py verifier dependencies are unavailable")
class DiracScfVerifierTests(unittest.TestCase):
    def test_pair_phase_gauge_preserves_spin_summed_density_matrix(self) -> None:
        import numpy as np

        generator = np.random.default_rng(177)
        coefficients = generator.normal(size=(5, 7, 4))
        occupations = np.array([2.0, 2.0, 1.0, 0.75, 0.0])
        phases = generator.uniform(-np.pi, np.pi, size=5)
        original = verifier.density_matrix(coefficients, occupations)
        rotated = verifier.density_matrix(
            verifier.phase_rotate_quaternion_pairs(coefficients, phases), occupations)
        np.testing.assert_allclose(rotated, original, rtol=2.0e-15, atol=2.0e-14)

    def test_receipt_names_and_hashes_the_verifier_code(self) -> None:
        record = verifier.verifier_record()
        path = Path(verifier.__file__).resolve(strict=True)
        self.assertEqual(record["schema"], "aim.dirac-scf-native-wfx-verifier.v1")
        self.assertEqual(record["basename"], "verify_dirac_scf_reference.py")
        self.assertEqual(record["sha256"], hashlib.sha256(path.read_bytes()).hexdigest())

    def test_cli_requires_an_explicit_basis_helper(self) -> None:
        argv = ["verify_dirac_scf_reference.py", "--checkpoint", "checkpoint.h5",
                "--wfx", "state.wfx", "--input", "dhf.inp", "--molecule", "molecule.mol",
                "--output", "receipt.json"]
        stderr = io.StringIO()
        with patch.object(sys, "argv", argv), contextlib.redirect_stderr(stderr):
            with self.assertRaises(SystemExit) as raised:
                verifier.main()
        self.assertEqual(raised.exception.code, 2)
        self.assertIn("--basis-helper", stderr.getvalue())


if __name__ == "__main__":
    unittest.main()
