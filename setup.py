### setup.py
### MIT LICENSE 2024 Alex Dowling

import setuptools

with open("README.md", "r", encoding="utf-8") as fh:
    long_description = fh.read()

setuptools.setup(
    name="DSGRN_sheaves",
    version="0.1.0",
    author="Alex Dowling",
    author_email="alex@dowlinghome.com",
    description="Implementation of a sheaf data structure for DSGRN.",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/bernardorivas/DSGRN_sheaves",
    package_dir={'':'src'},
    packages=setuptools.find_packages(where='src'),
    install_requires=["DSGRN>=1.10.0", "pychomp2", "numpy", "matplotlib",
                      "galois", "multiprocess"],
    extras_require={"test": ["pytest"]},
    classifiers=[
        "Programming Language :: Python :: 3.7",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
    ],
    python_requires='>=3.7',
)
