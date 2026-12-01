"""Verify that the Windows pyqpp wheel bundles LLVM OpenMP."""

from pathlib import Path

import pefile
import pyqpp._pyqpp as extension

pyd = Path(extension.__file__).resolve()

with pefile.PE(str(pyd)) as pe:
    imports = [entry.dll.decode().lower() for entry in pe.DIRECTORY_ENTRY_IMPORT]

print(f"Extension: {pyd}")
print(f"DLL imports: {imports}")

openmp_dlls = [
    dll for dll in imports if dll.startswith("libomp") and dll.endswith(".dll")
]

assert openmp_dlls, "_pyqpp is not linked against LLVM OpenMP"

libs_dir = pyd.parent.parent / "pyqpp.libs"

for dll in openmp_dlls:
    assert (libs_dir / dll).is_file(), f"{dll} not bundled"

print("OpenMP verification passed")
