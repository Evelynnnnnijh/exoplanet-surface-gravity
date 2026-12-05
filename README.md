# Exoplanet surface gravity by discovery method

Evelyn Zhou

This repository accompanies *How Sensitive Are Exoplanet Surface-Gravity Comparisons to the Archive’s Mass–Radius Relation?* It compares median surface gravity across discovery methods before and after excluding records within 0.5%, 1%, and 2% of the archive’s mass–radius relation. Proximity to the relation is a sensitivity filter and does not identify which values were calculated by the archive.

## Run the analysis

Use Python 3.10 or newer. Place the five UW–Madison CS 220 (Fall 2024) course files, `planets_1.csv` through `planets_5.csv`, in a local `data/` directory in the repository. The original course snapshot is required to reproduce the reported numbers.

```sh
python -m pip install numpy pandas matplotlib
python analysis.py
```

The script prints the cleaning log, cutoff counts and median-gravity table, and saves `figure1.png`. The course snapshot has 5,536 planets after cleaning, of which 4,241 lie within 1% of the relation.

## Sources

- UW–Madison CS 220, Fall 2024 course data, derived from NASA’s Planetary Systems Composite Parameters table.
- [NASA Exoplanet Archive documentation for calculated values](https://exoplanetarchive.ipac.caltech.edu/docs/pscp_calc.html)
- [Chen and Kipping (2017), *Probabilistic Forecasting of the Masses and Radii of Other Worlds*](https://doi.org/10.3847/1538-4357/834/1/17)
