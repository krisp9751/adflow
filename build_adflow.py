#!/usr/bin/env python3
"""Clean build wrapper for commercial-clean ADflow (strips broken BASH_FUNC_* env vars and points to commercial PETSc)."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

SLIP = Path(os.environ.get("HANGAR_SLIPSTREAM_PREFIX", "/home/krisp/.miniforge/envs/slipstream"))
ADFLOW = Path(__file__).resolve().parent

def _resolve_petsc() -> Path:
    for cand in (
        os.environ.get("HANGAR_PETSC_DIR"),
        os.environ.get("PETSC_DIR"),
        str(ADFLOW / "deps" / "petsc-install"),
        "/home/krisp/Projects/CFD/ADflow/deps/petsc-install",
    ):
        if cand and (Path(cand) / "lib").is_dir():
            return Path(cand)
    return ADFLOW / "deps" / "petsc-install"

PETSC = _resolve_petsc()

env = {k: v for k, v in os.environ.items() if not k.startswith("BASH_FUNC_")}
for bad in ("PETSC_ARCH", "CFLAGS", "CXXFLAGS", "FFLAGS", "CPPFLAGS", "LDFLAGS"):
    env.pop(bad, None)

env["CONDA_PREFIX"] = str(SLIP)
env["PETSC_DIR"] = str(PETSC)
env["PATH"] = f"{SLIP}/bin:" + env.get("PATH", "/usr/bin:/bin")
env["LD_LIBRARY_PATH"] = f"{PETSC}/lib:{SLIP}/lib"
env["OMPI_CC"] = str(SLIP / "bin/x86_64-conda-linux-gnu-cc")
env["OMPI_CXX"] = str(SLIP / "bin/x86_64-conda-linux-gnu-c++")
env["OMPI_FC"] = str(SLIP / "bin/x86_64-conda-linux-gnu-gfortran")

cmd = ["make"] + sys.argv[1:]
res = subprocess.run(cmd, cwd=ADFLOW, env=env)
sys.exit(res.returncode)
