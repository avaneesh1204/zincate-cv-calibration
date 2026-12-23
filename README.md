# Measuring dissolved zinc by cyclic voltammetry

Zinc anodes slowly dissolve in the alkaline electrolyte of nickel-zinc batteries. The dissolved zinc is called zincate. This project turns a cyclic voltammetry (CV) scan into a zincate concentration, so corrosion can be followed over time. It also calibrates a mass spectrometer for the hydrogen that corrosion releases.

I led this work in a 4-person team at the University of Oregon in 2026, in partnership with Enzinc. The data was collected by the team.

## Results

### Zincate calibration

![CVs at nine zincate concentrations and the calibration line](figures/zincate_calibration.png)

The deposition peak grows in a straight line with zincate concentration from 0.02 to 0.18 M.

- Slope: -14.67 ± 0.54 mA per M at 20 mV/s
- R² = 0.991, with 9 concentrations and one scan of each

The line doesn't pass through zero, so low concentrations are less certain. At 0.18 M the zinc oxide was close to its solubility limit.

### Scan rate check

![CVs at five scan rates and peak height against the square root of scan rate](figures/scan_rate_check.png)

If diffusion alone limits the peak, its height is proportional to the square root of scan rate. The points do fall near a straight line (R² = 0.990). However, the line misses zero by 0.16 mA, and the height grows as scan rate to the power 0.31, where pure diffusion gives 0.50. Something besides diffusion affects the peak. Hydrogen evolution at the same potentials and uncorrected solution resistance are two possible causes, and this data can't separate them. For that reason, a calibration line should only be used at the scan rate it was measured at.

### Hydrogen calibration

![Mass spectrometer signal against hydrogen produced](figures/hydrogen_calibration.png)

A platinum wire made hydrogen at known currents from 2 to 10 mA, and Faraday's law gives the mass produced. The mass spectrometer signal follows that mass in a straight line (R² = 0.999, 6 steps). This assumes all of the current makes hydrogen. The 1 mA step is left out because it had no rest period before it to use as a baseline.

## How it works

`analyze.py` does everything in three functions, one for each result:

1. Read the CSV files in `data`.
2. Find the peak, which is the most negative current while the potential goes down.
3. Fit a straight line by least squares and work out the error of the slope.

## Run it

You need Python 3.9 or newer.

```
pip install -r requirements.txt
python analyze.py
```

It prints the numbers above and writes the plots to `figures` and the tables to `results`.

## Data

- `zincate_*M.csv`: first cycle of each CV at 20 mV/s, named by zincate concentration
- `scanrate_*mVs.csv`: CVs at 20 to 320 mV/s
- `hydrogen_steps.csv`: average mass 2 signal for each current step, with the rest signal before it

All CVs used a glassy carbon working electrode, a Hg/HgO reference electrode and a graphite counter electrode in a concentrated KOH and LiOH electrolyte, at about 25 °C.
