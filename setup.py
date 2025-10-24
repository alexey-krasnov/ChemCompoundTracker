from setuptools import setup, find_packages
import re

# Read the contents of README.md
with open("README.md", "r", encoding="utf-8") as fh:
    long_description = fh.read()

# Read the version from __init__.py
with open("chemcompound_tracker/__init__.py", "r", encoding="utf-8") as fh:
    content = fh.read()
    version_match = re.search(r"^__version__\s*=\s*['\"]([^'\"]*)['\"]", content, re.MULTILINE)
    if version_match:
        __version__ = version_match.group(1)
    else:
        raise RuntimeError("Unable to find version string.")

# Read the contents of requirements.txt
with open("requirements.txt", "r", encoding="utf-8") as fh:
    requirements = fh.read().splitlines()

setup(
    name='ChemCompoundTracker',
    version=__version__,
    description='Chemical compound validation and tracking toolkit',
    long_description=long_description,
    long_description_content_type="text/markdown",
    author='Dr. Aleksei Krasnov',
    author_email='a.krasnov@digital-science.com',
    python_requires='>=3.9',
    url='https://github.com/alexey-krasnov/ChemCompoundTracker',
    classifiers=[
        "Topic :: Software Development :: Build Tools",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
    ],
    packages=find_packages(exclude=["tests", "tests.*"]),
    package_dir={'chemcompound_tracker': 'chemcompound_tracker'},
    install_requires=requirements,
)