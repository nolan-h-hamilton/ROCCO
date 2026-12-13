import os

from Cython.Build import cythonize
from setuptools import Extension, find_packages, setup

ROOT_DIR = os.path.dirname(os.path.abspath(__file__))
VERSION_PY_PATH = os.path.join(ROOT_DIR, "rocco", "_version.py")
README_PYPI_PATH = os.path.join(ROOT_DIR, "README_PYPI.md")
BASE_COMPILE_ARGS = [
    "-O3",
    "-fno-trapping-math",
    "-fno-math-errno",
    "-mtune=generic",
]
POSIX_MATH_LIBS = ["m"] if os.name != "nt" else []


def get_rocco_version() -> str:
    with open(VERSION_PY_PATH, "r", encoding="utf-8") as handle:
        for line in handle:
            line_ = line.strip()
            if line_.startswith("__version__"):
                _, value = line_.split("=", 1)
                return value.strip().strip('"').strip("'")
    raise RuntimeError("Could not determine ROCCO version.")


with open(README_PYPI_PATH, "r", encoding="utf-8") as readme_file:
    long_description = readme_file.read()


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
    name="rocco",
    version=get_rocco_version(),
    author="Nolan Holt Hamilton",
    author_email="nolan.hamilton@unc.edu",
    description="Multisample Consensus Peak Calling via Convex Optimization",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/nolan-h-hamilton/rocco",
    packages=find_packages(),
    license="MIT",
    license_files=[],
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3 :: Only",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: Python :: 3.13",
        "Programming Language :: Python :: 3.14",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
    ],
    keywords=[
        "genomics",
        "functional genomics",
        "epigenomics",
        "epigenetics",
        "peak calling",
        "chromatin accessibility",
        "chromatin",
        "consensus peak",
        "DNase",
        "ATAC",
        "ChIP-seq",
    ],
    python_requires=">=3.10, <4",
    ext_modules=cythonize(
        extensions,
        compiler_directives={"language_level": "3"},
    ),
    install_requires=[
        "ccounts>=0.7.0b0",
        "numpy>=2.1",
        "scipy>=1.11",
        "pandas>=2.0",
        "PyYAML>=6.0",
    ],
    extras_require={
        "pytest": [
            "pytest>=6.0.1",
            "pysam>=0.22",
            "anndata>=0.10",
        ],
    },
    entry_points={"console_scripts": ["rocco = rocco.rocco:main"]},
    include_package_data=True,
    zip_safe=False,
)
