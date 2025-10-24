from setuptools import setup, find_packages

setup(
    name='chemcompound_tracker',
    version='0.0.1',
    description='Chemical compound validation and tracking toolkit',
    author='Dr. Aleksei Krasov',
    author_email='a.krasnov@digital-science.com',
    packages=find_packages(),
    install_requires=[
        'pandas',
        'rdkit',
    ],
    python_requires='>=3.12',
    include_package_data=True,
    url='',
    classifiers=[
        'Programming Language :: Python :: 3',
        'Programming Language :: Python :: 3.12',
        'License :: OSI Approved :: MIT License',
        'Operating System :: OS Independent',
    ],
)

