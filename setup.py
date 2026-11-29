#!/usr/bin/env python3
import sys
import glob
from setuptools import setup, find_packages

# Check Python version: support 3.8 to 3.11
if sys.version_info < (3, 8) or sys.version_info >= (3, 12):
    sys.exit("This package requires Python >=3.8 and <3.12")

# Read long description safely
def read_long_description():
    try:
        with open("README.md", encoding="utf-8") as f:
            return f.read()
    except FileNotFoundError:
        return "ViOTUcluster: A high-speed pipeline for viromic analysis"

setup(
    name="viotucluster",
    version="0.7.4",
    packages=find_packages(),
    include_package_data=True,
    exclude_package_data={
        "": ["*.py[cod]", "__pycache__/*", "*/__pycache__/*"],
    },
    # Exclude the old Bash entry points to avoid conflict with new Python entry_points
    scripts=[f for f in glob.glob("Modules/*") if not f.endswith("ViOTUcluster") and not f.endswith("ViOTUcluster_AllinOne")]
    + ["ViOTUcluster/DRAM-setup.py", "ViOTUcluster/iPhop-setup.py"],
    data_files=[
        ("ViTest/Raw/CleanReads", glob.glob("test/*.fastq.gz")),
    ],
    entry_points={
        'console_scripts': [
            'ViOTUcluster=ViOTUcluster.viotucluster_cli:main',
            'ViOTUcluster_AllinOne=ViOTUcluster.viotucluster_allinone_cli:main',
            'ViOTUcluster_Capsid=ViOTUcluster.capsid_cli:main',
            'ViOTUcluster_Hallmark=ViOTUcluster.hallmark:main',
            'ViOTUcluster_Discover=ViOTUcluster.discovery:main',
            'ViOTUcluster_Downstream=ViOTUcluster.downstream:main',
        ],
    },
    license="GPL-2.0",
    license_files=["LICENSE"],
    python_requires=">=3.8, <3.12",
    install_requires=[
        "biopython>=1.79",
        "pandas>=1.3.0",
        "packaging",
    ],
    extras_require={
        "discovery": ["pyhmmer==0.10.14", "pyrodigal-gv==0.3.2", "pyrodigal==3.6.3"],
        "capsid": [
            "esmcapsid-inference @ git+https://github.com/liusihang/ESMCapsid.git@e0faccffb052cfa9edc98d12dcacd5c5144ff4fb#subdirectory=Inference",
            "peft>=0.14,<0.18",
        ],
    },
    author="Sihang Liu",
    author_email="liusihang@tongji.edu.cn",
    description="ViOTUcluster: A high-speed, all-in-one solution for viromic analysis",
    long_description=read_long_description(),
    long_description_content_type="text/markdown",
    package_data={'ViOTUcluster._vendor.virsorter': ['*.json', 'LICENSE'], '': ['Modules/*', 'ViOTUcluster/*']},
    url="https://github.com/liusihang/ViOTUcluster",
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "License :: OSI Approved :: GNU General Public License v2 (GPLv2)",
        "Operating System :: POSIX :: Linux",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
    ],
    keywords="viromics, metagenomics, viral genomics, bioinformatics, vOTU",
)
