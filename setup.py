from setuptools import setup, find_packages
from pathlib import Path

README = Path(__file__).parent / "README.md"

setup(
    name="fit-abundance",
    version="0.1.0",
    description="A Python package for fitting oxygen abundance gradients in galaxies",
    long_description=README.read_text(encoding="utf-8"),
    long_description_content_type="text/markdown",
    author="André Felipe de Siqueira Cardoso",
    url="https://github.com/Andre-FS-Cardoso/fit-abundance",
    license="MIT",
    packages=find_packages(),
    install_requires=[
        "numpy",
        "pandas",
        "matplotlib",
        "statsmodels",
        "piecewise-regression",
    ],
    python_requires=">=3.10",
    classifiers=[
        "Development Status :: 3 - Alpha",
        "Intended Audience :: Science/Research",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: Python :: 3.13",
        "Topic :: Scientific/Engineering :: Astronomy",
    ],
    keywords=[
        "astronomy",
        "astrophysics",
        "galaxies",
        "chemical abundances",
        "abundance gradients",
        "HII regions",
    ],
)
