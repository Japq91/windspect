# WindSpect 

Spectral analysis and visualization of wind and oceanographic data.  
This package provides Python functions and scripts for reading **.epta** and **.dat** files, performing wind spectral analysis, computing bulk fluxes, and generating time series and spectral plots.

---

## 📂 Project structure

```

windspect/
├── data/            # Input data files (.epta, .dat, .csv)
├── outs/            # Generated figures
├── scr/             # Source code
│   ├── **init**.py
│   ├── espectro\_vento.py     # Spectral analysis (theoretical & empirical)
│   ├── fluxes.py             # Bulk fluxes (Fairall et al. 1996, COARE v2.0)
│   ├── read\_file.py          # Utilities to read .epta files
│   ├── plot\_espectro.py      # Plot theoretical vs experimental spectra
│   ├── plot\_analisis\_epta.py # Amplitude spectrum from EPTA data
│   ├── plot\_station.py       # Multi-panel plots of wind & met. variables
│   ├── plot\_bulk.py          # Histogram of stability parameter (z/L)
│   ├── plot\_input\_station.py # Time series of oceanographic & met. data
│   └── test\_plot\_bulk.ipynb  # Example Jupyter notebook

````

---

## ⚙️ Installation

Clone the repository:

```bash
git clone https://github.com/<your-user>/windspect.git
cd windspect
````

Install with `pip`:

```bash
pip install .
```

Or install in editable mode for development:

```bash
pip install -e .
```

Dependencies:

* numpy
* pandas
* matplotlib
* scipy

---

## ▶️ Usage

After installation you can run scripts directly:

```bash
python scr/plot_espectro.py
```

Or, if you enabled `console_scripts` in `setup.py`, you can call them as commands:

```bash
plot-espectro
plot-station
```

---

## 📊 Main features

* **Spectral analysis**

  * Empirical/theoretical spectra: NPD, Ochi, API, Kaimal, Harris, Hrovat
  * Amplitude and power spectral density (PSD)
  * Confidence intervals for PSD

* **Flux computation**

  * Bulk aerodynamic fluxes following COARE v2.0
  * Stability parameter (`z/L`) distribution

* **Visualization**

  * Wind spectrum plots (measured vs theoretical)
  * Time series of wind & meteorological variables
  * Multi-panel station plots (wind speed, direction, pressure, temperature, humidity)

---

## 📜 Examples

1. **Plot spectrum from EPTA data**

```bash
python scr/plot_analisis_epta.py
```

2. **Compare measured vs theoretical wind spectra**

```bash
python scr/plot_espectro.py
```

3. **Generate time series for all EPTA variables**

```bash
python scr/plot_station.py
```

4. **Bulk fluxes & stability distribution**

```bash
python scr/plot_bulk.py
```

---

## 🧪 Testing

Check that figures are saved in the `outs/` folder:

```bash
ls outs/
```

---

## 📄 License

MIT License (or specify another license here).

