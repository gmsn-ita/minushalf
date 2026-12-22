"""
Configuration setup for python project
"""
import os
import glob
import shutil
from os import path
import sys
import setuptools
from setuptools import Extension
from setuptools.command.build_ext import build_ext


this_directory = path.abspath(path.dirname(__file__))
ATOMIC_DIR = path.join(this_directory, "minushalf", "atomic_program")

with open(path.join(this_directory, 'README.rst'), encoding='utf-8') as f:
    long_description = f.read()

class f2py_Extension(Extension):
    def __init__(self, name, sourcedir):
        Extension.__init__(self, name, sources=[])
        self.sourcedir = path.abspath(sourcedir)


class f2py_Build(build_ext):
    def run(self):
        for ext in self.extensions:
            self.build_extension(ext)

    def build_extension(self, ext):
        print("Building atomic_program")
        status = os.system(
            f"cd {ext.sourcedir} && {sys.executable} -m numpy.f2py"
            f" -c atm_cGuima3.f atm_cGuima3.pyf"
            f" --include-paths={ext.sourcedir} -m atomic_program"
        )
        if status != 0:
            raise RuntimeError("f2py failed to build atomic_program")
        # f2py builds the .so in the source folder; copy it so it gets packaged
        built = glob.glob(path.join(ext.sourcedir, "atomic_program*.so"))
        if not built:
            raise RuntimeError("atomic_program .so not found after f2py")
        dest = self.get_ext_fullpath(ext.name)
        os.makedirs(path.dirname(dest), exist_ok=True)
        if path.abspath(built[0]) != path.abspath(dest):
            shutil.copyfile(built[0], dest)

setuptools.setup(
    name="minushalf",
    version="1.9",
    packages=setuptools.find_packages(),
    include_package_data=True,
    package_data={
        "minushalf.atomic_program": ["*.so"],   
    },
    author="Henrique Fernandes",
    author_email="dftminushalf@gmail.com",
    description=
    "CLI to provides Pre processing tools for DFT -1/2 calculations",
    long_description=long_description,
    license="GPL",
    install_requires=[
        "pandas==3.0.3",
        "fortranformat==2.0.3",
        "click==8.1.0",
        "pyfiglet==1.0.4",
        "loguru==0.7.3",
        "tabulate==0.9.0",
        "numpy==2.4.6",
        "pyyaml==6.0.1",
        "scipy==1.17.1",
        "aenum==3.1.17",
    ],
    entry_points="""
        [console_scripts]
        minushalf=minushalf.minushalf:minushalf
    """,
    ext_modules=[f2py_Extension('minushalf.atomic_program.atomic_program', ATOMIC_DIR)],
    cmdclass=dict(build_ext=f2py_Build),
)
