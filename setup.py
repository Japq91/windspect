from setuptools import setup, find_packages

setup(
    name="windspect",
    version="0.1.0",
    author="Jonathan PB",
    author_email="your_email@example.com",
    description="Spectral analysis and visualization of wind and oceanographic data",
    long_description=open("README.md", encoding="utf-8").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/Japq91/windspect",
    packages=find_packages(where="scr"),
    package_dir={"": "scr"},
    include_package_data=True,
    install_requires=[
        "numpy",
        "pandas",
        "matplotlib",
        "scipy"
    ],
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
    ],
    python_requires=">=3.9",
    entry_points={
        "console_scripts": [
            "plot-espectro=windspect.plot_espectro:main",
            "plot-station=windspect.plot_station:main",
        ],
    },
)

#python -m venv .venv
#source .venv/bin/activate
#pip install -e .

