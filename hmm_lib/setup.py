from setuptools import setup, Extension
from setuptools.command.build_ext import build_ext
import sys

hmm_module = Extension(
    name='_hmm',
    sources=['hmm_wrap.cxx', 'hmm.cpp'],
    language='c++',
)

class BuildExt(build_ext):
    def build_extensions(self):
        ct = self.compiler.compiler_type
        for ext in self.extensions:
            ext.extra_compile_args = ['-std=c++11']
        super().build_extensions()

setup(
    name='hmm',
    version='0.1',
    ext_modules=[hmm_module],
    cmdclass={'build_ext': BuildExt},
)
