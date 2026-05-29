"""
setup.py — Package dna-mutation-copilot as an installable CLI tool.

Install:   pip install .
Command:   dna-analyze <ab1_file> <reference.fasta>
"""

from setuptools import setup

setup(
    name="dna-mutation-copilot",
    version="0.1.0",
    description="Analyze Sanger sequencing (.ab1) files for mutations against a reference genome",
    py_modules=[
        "ab1_parser",
        "alignment",
        "mutation_analysis",
        "visualization",
        "main",
    ],
    install_requires=[
        "biopython>=1.80",
        "matplotlib>=3.5",
        "numpy>=1.20",
        "openpyxl>=3.0",
    ],
    entry_points={
        "console_scripts": [
            "dna-analyze = main:main",
        ],
    },
)
