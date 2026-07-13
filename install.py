#!/usr/bin/env python3

"""Build TPHOT-Fast and create repository-local command links."""

from pathlib import Path
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
FITTER_SRC = ROOT / "lib" / "src" / "fitter_src"
C_SRC = ROOT / "lib" / "src" / "c_srcs"
BIN_DIR = ROOT / "bin"

LINKS = (
    ("../lib/tphot.py", "tphot"),
    ("../lib/set_covar_info.py", "set_covar_info"),
    ("../lib/galfit2tphot.py", "galfit2tphot"),
    ("../lib/tphot_cutout", "tphot_cutout"),
    ("../lib/tphot_convolve", "tphot_convolve"),
    ("../lib/tphot_fitter", "tphot_fitter"),
    ("../lib/tphot_dance", "tphot_dance"),
    ("../lib/tphot_psf", "tphot_psf"),
    ("../lib/tphot_make_bkgd_templates", "tphot_make_bkgd_templates"),
    ("../lib/tphot_fakesources.py", "tphot_fakesources.py"),
)


def build(source_dir: Path) -> None:
    subprocess.run(["make", "clean"], cwd=source_dir, check=True)
    subprocess.run(["make"], cwd=source_dir, check=True)


def create_links() -> None:
    if BIN_DIR.exists() or BIN_DIR.is_symlink():
        if BIN_DIR.is_dir() and not BIN_DIR.is_symlink():
            shutil.rmtree(BIN_DIR)
        else:
            BIN_DIR.unlink()
    BIN_DIR.mkdir()

    for source, name in LINKS:
        target = BIN_DIR / name
        if (BIN_DIR / source).resolve().exists():
            target.symlink_to(source)


def main() -> int:
    try:
        build(FITTER_SRC)
        build(C_SRC)
        create_links()
    except (OSError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: TPHOT-Fast installation failed: {exc}", file=sys.stderr)
        return 1

    print()
    print("TPHOT-Fast successfully installed.")
    print(f"Add {BIN_DIR} to PATH and {ROOT / 'lib'} to PYTHONPATH.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
