from setuptools import setup, find_packages

about = {}
with open("o3seespy/__about__.py") as fp:
    exec(fp.read(), about)

with open('README.rst') as readme_file:
    readme = readme_file.read()

# with open('HISTORY.rst') as history_file:
#     history = history_file.read()

setup(name='o3seespy',
      version=about['__version__'],
      description='Object-oriented native Python version of OpenSees',
      long_description=readme,  # + '\n\n' + history,
      long_description_content_type='text/x-rst',
      url='https://github.com/o3seespy/o3seespy',
      author=about['__author__'],
      author_email='mmi46@uclive.ac.nz',
      license=about['__license__'],
      package_data={
            'o3seespy': ['command/mat_recorder_options.csv'],
        },
      include_package_data=True,
      classifiers=[
          'Development Status :: 3 - Alpha',
          'Intended Audience :: Science/Research',
          'Topic :: Scientific/Engineering',
          'Programming Language :: Python :: 3',
          'Programming Language :: Python :: 3.10',
          'Programming Language :: Python :: 3.12',
      ],
      packages=find_packages(exclude=['contrib', 'docs', 'tests', 'tests.*', 'examples',
                                      '_auto_build', '.github']),
      install_requires=[
        "numpy",  # now it is optional
        'openseespy>=3.1.5.12 ; sys_platform!="darwin"',
        # 'openseespy==3.1.5.12 ; sys_platform=="darwin"',

      ],
      # List additional groups of dependencies here (e.g. development
      # dependencies). You can install these using the following syntax,
      # for example:
      # $ pip install -e .[dev,test]
      extras_require={
          'test': ['pytest'],
      },
      python_requires='>=3.10',
      zip_safe=False)


# From python packaging guides
# versioning is a 3-part MAJOR.MINOR.MAINTENANCE numbering scheme,
# where the project author increments:

# MAJOR version when they make incompatible API changes,
# MINOR version when they add functionality in a backwards-compatible manner, and
# MAINTENANCE version when they make backwards-compatible bug fixes.