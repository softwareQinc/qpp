import glob
import os
import sysconfig

import pefile

plat = sysconfig.get_paths()["platlib"]
print("platlib:", plat)

for pyd in glob.glob(os.path.join(plat, "**", "*.pyd"), recursive=True):
    pe = pefile.PE(pyd)
    deps = sorted(e.dll.decode() for e in pe.DIRECTORY_ENTRY_IMPORT)
    print(pyd, "imports:", deps)

libs = glob.glob(os.path.join(plat, "pyqpp.libs", "*"))
print("pyqpp.libs:", libs)

assert any(
    "libomp" in os.path.basename(p).lower() for p in libs
), "libomp.dll not bundled"

import pyqpp

print(pyqpp.__file__)
