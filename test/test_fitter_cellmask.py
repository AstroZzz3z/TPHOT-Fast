"""Run with python test/test_fitter_cellmask.py after building tphot_fitter."""

import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
from astropy.io import fits


class CellMaskTest(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        local = Path(__file__).resolve().parents[1] / "lib" / "tphot_fitter"
        self.fitter = os.getenv("TPHOT_FITTER") or (local if local.is_file() else shutil.which("tphot_fitter"))
        if not self.fitter:
            self.fail("Build tphot_fitter or set TPHOT_FITTER to its path")
        self.fitter = Path(self.fitter).resolve()
        self.image = np.zeros((64, 64))
        self.errors = np.ones_like(self.image)
        self.sources = []
        self.write_image("seg.fits", self.image.astype(np.int32))

    def write_image(self, name, data):
        fits.writeto(self.root / name, data, overwrite=True)

    def add_source(self, source_id, x, y, template, data):
        height, width = template.shape
        self.image[y:y + height, x:x + width] += data
        self.write_image(f"mod-{source_id}.fits", template)
        # Image bounds and source centers in the fitter catalog are one-based.
        self.sources.append(
            f"{source_id} {x + (width + 1) / 2} {y + (height + 1) / 2} "
            f"{x + 1} {y + 1} {x + width} {y + height} 0 50 0 0 1\n"
        )

    def run_fit(self, cell, mask, error_type="RMS", expect_failure=False):
        self.write_image("image.fits", self.image)
        self.write_image("errors.fits", self.errors)
        (self.root / "sources.cat").write_text("".join(self.sources))
        args = [
            self.fitter, "image.fits", "sources.cat", ".", "output.cat", "cells.cat",
            "seg.fits", error_type, "errors.fits", "1", str(mask), "0", "False",
            "None", "0", "False", "0", "False", "cov.cat", str(cell), str(cell),
            "0", "0", "LU", "False", "1", "0", "0", "sources.cat", "1",
        ]
        result = subprocess.run(args, cwd=self.root, capture_output=True, text=True, timeout=10)
        catalog = self.root / "output.cat_1"
        if expect_failure:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("No usable fit pixels", result.stderr)
            self.assertFalse(any(line.strip() and not line.startswith("#")
                                 for line in catalog.read_text().splitlines()))
            return
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return np.loadtxt(catalog, ndmin=2)

    def test_signed_flux_and_zero_pixels(self):
        template = np.full((3, 3), 1 / 9)
        data = np.array([[-8., -2., 0.], [3., 0., 0.], [1., 0., 0.]])
        self.add_source(34, 11, 17, template, data)
        for cell in (0, -1, 32):
            for mask in (True, False):
                with self.subTest(cell=cell, mask=mask):
                    rows = self.run_fit(cell, mask)
                    np.testing.assert_array_equal(rows[:, 0], [34])
                    np.testing.assert_allclose(rows[0, 7:9], [data.sum(), 3.0], rtol=1e-6)

    def test_invalid_data_and_weights_at_image_edge(self):
        template = np.full((3, 3), 1 / 9)
        data = np.array([[np.nan, 100., -3.], [2., 0., -1.], [0., 1., 0.]])
        self.add_source(34, 61, 61, template, data)
        weights = np.array([[1., 0., 2.], [4., 1., 1.], [1., 1., 1.]])
        self.errors[61:, 61:] = weights
        valid = np.isfinite(data) & (weights > 0)
        info = (weights[valid] * template[valid] ** 2).sum()
        flux = (weights[valid] * data[valid] * template[valid]).sum() / info
        for cell in (0, -1, 32):
            with self.subTest(cell=cell):
                rows = self.run_fit(cell, False, "WEIGHT")
                np.testing.assert_allclose(rows[0, 7:9], [flux, info ** -0.5], rtol=1e-6)

    def test_two_overlapping_templates(self):
        template = np.array([[1., 2., 1.], [2., 4., 2.], [1., 2., 1.]]) / 16
        self.add_source(34, 12, 17, template, 12 * template)
        self.add_source(70, 14, 17, template, -7 * template)
        for cell in (0, -1, 32):
            for mask in (True, False):
                with self.subTest(cell=cell, mask=mask):
                    rows = self.run_fit(cell, mask)
                    rows = rows[np.argsort(rows[:, 0])]
                    np.testing.assert_array_equal(rows[:, 0], [34, 70])
                    np.testing.assert_allclose(rows[:, 7], [12., -7.], rtol=1e-6)

    def test_no_usable_pixels(self):
        self.add_source(34, 11, 17, np.ones((3, 3)) / 9, 0.)
        self.errors.fill(0.)
        for cell in (0, -1, 32):
            with self.subTest(cell=cell):
                self.run_fit(cell, False, "WEIGHT", expect_failure=True)


if __name__ == "__main__":
    unittest.main()
