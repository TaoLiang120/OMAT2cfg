#!/usr/bin/env python

import os

from setuptools import setup, find_packages

module_dir = os.path.dirname(os.path.abspath(__file__))

setup(name='omat2cfg',
      version='1.0.0',
      description='Data preparation for fitting moment tensor potentials',
      author='Tao Liang',
      author_email='tliang7@utk.edu',
      license='MIT',
      packages=find_packages(),
      package_data={"omat2cfg.cfgs": ["*.json", "*.csv"],
                    "omat2cfg.process": ["*.JOB", "*.tmp"],
                    },
      install_requires=["numpy>=1.10.3",
                        "pymatgen>=4.4.0",
                        "pandas>=0.20.3"],
      )
