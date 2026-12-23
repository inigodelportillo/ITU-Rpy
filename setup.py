"""A setuptools based setup module for ITUR-py."""

# Always prefer setuptools over distutils
from setuptools import setup, find_packages

# To use a consistent encoding
from codecs import open as open_codecs
from os import path

here = path.abspath(path.dirname(__file__))

# Read __version__ without importing itur (avoids requiring runtime deps at build time)
about = {}
with open_codecs(path.join(here, "itur", "__version__.py"), encoding="utf-8") as f:
    exec(f.read(), about)

# Get the long description from the README file
with open_codecs(path.join(here, "README.md"), encoding="utf-8") as f:
    long_description = f.read()

# Arguments marked as "Required" below must be included for upload to PyPI.
# Fields marked as "Optional" may be commented out.

setup(
    # This is the name of your project. The first time you publish this
    # package, this name will be registered for you. It will determine how
    # users can install this project, e.g.:
    #
    # $ pip install sampleproject
    #
    # And where it will live on PyPI: https://pypi.org/project/sampleproject/
    #
    # There are some restrictions on what makes a valid project name
    # specification here:
    # https://packaging.python.org/specifications/core-metadata/#name
    name="itur",
    # Versions should comply with PEP 440:
    # https://www.python.org/dev/peps/pep-0440/
    #
    # For a discussion on single-sourcing the version across setup.py and the
    # project code, see
    # https://packaging.python.org/en/latest/single_source_version.html
    version=about["__version__"],
    # This is a one-line description or tagline of what your project does. This
    # corresponds to the "Summary" metadata field:
    # https://packaging.python.org/specifications/core-metadata/#summary
    description="A python implementation of the ITU-R P. Recommendations",
    # This is an optional longer description of your project that represents
    # the body of text which users will see when they visit PyPI.
    #
    # Often, this is the same as your README, so you can just read it in from
    # that file directly (as we have already done above)
    #
    # This field corresponds to the "Description" metadata field:
    # https://packaging.python.org/specifications/core-metadata/#description-optional
    long_description=long_description,  # Optional
    long_description_content_type="text/markdown",
    # This should be a valid link to your project's main homepage.
    #
    # This field corresponds to the "Home-Page" metadata field:
    # https://packaging.python.org/specifications/core-metadata/#home-page-optional
    url="https://github.com/inigodelportillo/ITU-Rpy",
    # This should be your name or the name of the organization which owns the
    # project.
    author="Inigo del Portillo",
    # This should be a valid email address corresponding to the author listed
    # above.
    author_email="inigo.del.portillo@gmail.com",
    license="MIT",
    # Classifiers help users find your project by categorizing it.
    #
    # For a list of valid classifiers, see
    # https://pypi.python.org/pypi?%3Aaction=list_classifiers
    classifiers=[  # Optional
        # How mature is this project? Common values are
        #   3 - Alpha
        #   4 - Beta
        #   5 - Production/Stable
        "Development Status :: 3 - Alpha",
        # Indicate who your project is intended for
        "Intended Audience :: Telecommunications Industry",
        "Topic :: Scientific/Engineering :: Physics",
        # Pick your license as you wish
        "License :: OSI Approved :: MIT License",
        # Specify the Python versions you support here. In particular, ensure
        # that you indicate whether you support Python 2, Python 3 or both.
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: Python :: 3.13",
        "Programming Language :: Python :: 3.14",
    ],
    # This field adds keywords for your project which will appear on the
    # project page. What does your project relate to?
    #
    # Note that this is a string of words separated by whitespace, not a list.
    keywords="atmospheric-propagation attenuation communications",
    # You can just specify package directories manually here if your project is
    # simple. Or you can use find_packages().
    #
    # Alternatively, if you just want to distribute a single Python file, use
    # the `py_modules` argument instead as follows, which will expect a file
    # called `my_module.py` to exist:
    #
    #   py_modules=["my_module"],
    #
    packages=find_packages(exclude=["contrib", "docs", "test", "tests"]),
    python_requires=">=3.10",
    # This field lists other packages that your project depends on to run.
    # Any package you put here will be installed by pip when your project is
    # installed, so they must be valid existing projects.
    #
    # For an analysis of "install_requires" vs pip's requirements files see:
    # https://packaging.python.org/en/latest/requirements.html
    install_requires=["astropy", "scipy", "numpy", "pyproj", "pooch"],  # Optional
    # If there are data files included in your packages that need to be
    # installed, specify them here.
    #
    # Only bundle small datasets (< 1.2 MB combined) directly in the wheel.
    # Large digital map datasets (453, 836, 837, 840, 1510, 1511, etc.) remain
    # checked into git as the canonical source for GitHub Release archives
    # (`data-*`) and are downloaded on first use via `itur.data_manager`.
    package_data={  # Optional
        "itur": [
            "LICENSE.txt",
            "README.md",
            "data/530/*.npz",
            "data/676/*.txt",
            "data/678/*.npz",
            "data/839/*.npz",
        ]
    },
    project_urls={  # Optional
        "Bug Reports": "https://github.com/inigodelportillo/ITU-Rpy/issues",
        "Source": "https://github.com/inigodelportillo/ITU-Rpy/",
    },
)
