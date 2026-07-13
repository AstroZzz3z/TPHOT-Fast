#!/usr/bin/env python3

"""Remove generated TPHOT-Fast build and Python cache artifacts."""

from pathlib import Path
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
BUILD_DIRS = (
    ROOT / "lib" / "src" / "fitter_src",
    ROOT / "lib" / "src" / "c_srcs",
)
GENERATED_BINARIES = (
    "tphot_fitter",
    "tphot_cutout",
    "tphot_convolve",
    "tphot_dance",
    "tphot_psf",
    "tphot_make_bkgd_templates",
)


def main() -> int:
    try:
        for directory in BUILD_DIRS:
            subprocess.run(["make", "clean"], cwd=directory, check=True)
        for name in GENERATED_BINARIES:
            path = ROOT / "lib" / name
            if path.exists() or path.is_symlink():
                path.unlink()
        for cache_dir in ROOT.rglob("__pycache__"):
            if cache_dir.is_dir():
                shutil.rmtree(cache_dir)
        bin_dir = ROOT / "bin"
        if bin_dir.exists():
            shutil.rmtree(bin_dir)
    except (OSError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: TPHOT-Fast cleanup failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
