import glob
from pathlib import Path
from setuptools import Extension, setup
import numpy
from Cython.Build import cythonize

pyx_files = sorted(glob.glob("kd_syri/pyxFiles/*.pyx"))
assert len(pyx_files) == 6, f"Expected 6 Cython .pyx sources, found {pyx_files}"

ext_modules = []
for pyx in pyx_files:
    mod_name = f"kd_syri.{Path(pyx).stem}"
    ext_modules.append(
        Extension(
            mod_name,
            [pyx],
            include_dirs=[numpy.get_include()],
            define_macros=[("NPY_NO_DEPRECATED_API", "NPY_1_7_API_VERSION")],
            extra_compile_args=["-O3"],
        )
    )

setup(
    name="kd-syri",
    ext_modules=cythonize(ext_modules, compiler_directives={"language_level": "3"}),
    packages=["kd_syri", "kd_syri.scripts"],
    include_dirs=[numpy.get_include()],
)
