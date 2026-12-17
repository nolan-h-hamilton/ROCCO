import os

from Cython.Build import cythonize
from setuptools import Extension, setup

BASE_COMPILE_ARGS = [
    "-O3",
    "-fno-trapping-math",
    "-fno-math-errno",
    "-mtune=generic",
]
POSIX_MATH_LIBS = ["m"] if os.name != "nt" else []


extensions = [
    Extension(
        "rocco._cChecking",
        sources=["rocco/_cChecking.pyx"],
        extra_compile_args=BASE_COMPILE_ARGS,
    ),
    Extension(
        "rocco._cOrderStats",
        sources=["rocco/_cOrderStats_cy.pyx", "rocco/_cOrderStats.c"],
        include_dirs=["rocco"],
        libraries=POSIX_MATH_LIBS,
        extra_compile_args=BASE_COMPILE_ARGS,
    ),
    Extension(
        "rocco._chain_dp",
        sources=["rocco/_chain_dp_cy.pyx", "rocco/_chain_dp.c"],
        include_dirs=["rocco"],
        extra_compile_args=BASE_COMPILE_ARGS,
    ),
    Extension(
        "rocco._gls",
        sources=["rocco/_gls.pyx", "rocco/_cOrderStats.c", "rocco/_cDeadLoci.c"],
        include_dirs=["rocco"],
        libraries=POSIX_MATH_LIBS,
        extra_compile_args=BASE_COMPILE_ARGS,
    ),
    Extension(
        "rocco._budget",
        sources=["rocco/_budget.pyx", "rocco/_cOrderStats.c", "rocco/_cDeadLoci.c"],
        include_dirs=["rocco"],
        libraries=POSIX_MATH_LIBS,
        extra_compile_args=BASE_COMPILE_ARGS,
    ),
]


setup(
    ext_modules=cythonize(
        extensions,
        compiler_directives={"language_level": "3"},
    ),
    zip_safe=False,
)
