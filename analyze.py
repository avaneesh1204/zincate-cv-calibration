"""Measure dissolved zinc (zincate) from cyclic voltammetry, and check the method.

Run with:  python analyze.py
Reads the CSV files in data/, prints the results, and writes results/ and figures/.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # save plots to files instead of opening windows
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).parent
DATA, FIGURES, RESULTS = HERE / "data", HERE / "figures", HERE / "results"

FARADAY = 96485.0   # C per mol of electrons
H2_MOLAR_MASS = 2.016  # g/mol
CELL_VOLUME = 0.020  # L of electrolyte in each corrosion test


def cathodic_peak(cv):
    """Return (current in mA, potential in V) of the zinc deposition peak.

    Zinc plates onto the electrode while the potential goes down, so only the
    downward sweep is searched. The peak is the most negative current there.
    """
    turning_point = cv["potential_V"].idxmin()
    downward = cv.loc[:turning_point]
    peak = downward["current_mA"].idxmin()
    return downward.loc[peak, "current_mA"], downward.loc[peak, "potential_V"]


def fit_line(x, y):
    """Least squares line. Returns slope, its standard error, intercept, its standard error and R2."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    slope, intercept = np.polyfit(x, y, 1)
    residuals = y - (slope * x + intercept)
    spread_x = np.sum((x - x.mean()) ** 2)
    variance = np.sum(residuals ** 2) / (len(x) - 2)
    slope_error = np.sqrt(variance / spread_x)
    intercept_error = np.sqrt(variance * (1 / len(x) + x.mean() ** 2 / spread_x))
    r2 = 1 - np.sum(residuals ** 2) / np.sum((y - y.mean()) ** 2)
    return slope, slope_error, intercept, intercept_error, r2


def read_cvs(prefix, unit):
    """Load every CV whose name starts with prefix. The number in the name is the key."""
    cvs = {}
    for path in DATA.glob(f"{prefix}_*.csv"):
        value = float(path.stem.removeprefix(prefix + "_").removesuffix(unit))
        cvs[value] = pd.read_csv(path)
    return dict(sorted(cvs.items()))


def plot_cvs(ax, cvs, unit):
    colors = plt.cm.viridis(np.linspace(0, 0.9, len(cvs)))
    for color, (value, cv) in zip(colors, cvs.items()):
        shown = cv[cv["potential_V"] <= -0.7]
        ax.plot(shown["potential_V"], shown["current_mA"], color=color, lw=1.2, label=f"{value:g} {unit}")
    ax.set(xlabel="Potential (V vs Hg/HgO)", ylabel="Current (mA)")
    ax.legend(fontsize=7, frameon=False)


def plot_fit(ax, x, y, fit, xlabel, ylabel):
    line = np.linspace(0, max(x) * 1.05, 50)
    ax.plot(line, fit[0] * line + fit[2], color="0.4", lw=1.2)
    ax.plot(x, y, "o", color="tab:blue", ms=5)
    ax.set(xlabel=xlabel, ylabel=ylabel)


def zincate_calibration():
    """Peak current against known zincate concentration."""
    cvs = read_cvs("zincate", "M")
    # The blank has no zinc, so it has no deposition peak and is left out of the fit.
    rows = [(c, *cathodic_peak(cv)) for c, cv in cvs.items() if c > 0]
    table = pd.DataFrame(rows, columns=["zincate_M", "peak_current_mA", "peak_potential_V"])
    fit = fit_line(table["zincate_M"], table["peak_current_mA"])

    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    plot_cvs(left, cvs, "M")
    plot_fit(right, table["zincate_M"], table["peak_current_mA"], fit, "Zincate concentration (M)", "Peak current (mA)")
    fig.savefig(FIGURES / "zincate_calibration.png", dpi=200)
    plt.close(fig)

    table.to_csv(RESULTS / "zincate_peaks.csv", index=False, float_format="%.4f")
    print("Zincate calibration (20 mV/s)")
    print(f"  slope     {fit[0]:.2f} +/- {fit[1]:.2f} mA per M")
    print(f"  intercept {fit[2]:.3f} +/- {fit[3]:.3f} mA")
    print(f"  R2        {fit[4]:.4f}, n = {len(table)}")


def scan_rate_check():
    """Peak current against scan rate, which shows what limits the peak."""
    cvs = read_cvs("scanrate", "mVs")
    rows = [(v, *cathodic_peak(cv)) for v, cv in cvs.items()]
    table = pd.DataFrame(rows, columns=["scan_rate_mV_per_s", "peak_current_mA", "peak_potential_V"])
    root_rate = np.sqrt(table["scan_rate_mV_per_s"] / 1000)
    height = table["peak_current_mA"].abs()
    fit = fit_line(root_rate, height)
    # For a purely diffusion-limited peak, height is proportional to rate ** 0.5.
    power = fit_line(np.log10(table["scan_rate_mV_per_s"]), np.log10(height))

    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    plot_cvs(left, cvs, "mV/s")
    plot_fit(right, root_rate, height, fit, "Square root of scan rate (V/s)$^{1/2}$", "Peak height (mA)")
    fig.savefig(FIGURES / "scan_rate_check.png", dpi=200)
    plt.close(fig)

    table.to_csv(RESULTS / "scan_rate_peaks.csv", index=False, float_format="%.4f")
    print("Scan rate check")
    print(f"  line against sqrt(rate): R2 {fit[4]:.4f}, intercept {fit[2]:.3f} +/- {fit[3]:.3f} mA")
    print(f"  power of scan rate       {power[0]:.2f} +/- {power[1]:.2f} (0.50 if only diffusion limits the peak)")


def hydrogen_calibration():
    """Mass spectrometer signal against hydrogen made at known currents."""
    steps = pd.read_csv(DATA / "hydrogen_steps.csv")
    # The first step had no rest period before it, so it has no baseline to subtract.
    steps = steps.dropna(subset=["rest_signal_before"]).copy()
    charge = steps["current_mA"] / 1000 * steps["duration_min"] * 60  # coulombs
    steps["hydrogen_mg"] = charge / (2 * FARADAY) * H2_MOLAR_MASS * 1000  # 2 electrons per H2
    steps["signal_rise"] = steps["mean_signal"] - steps["rest_signal_before"]
    fit = fit_line(steps["hydrogen_mg"], steps["signal_rise"])

    fig, ax = plt.subplots(figsize=(5, 4), layout="constrained")
    plot_fit(ax, steps["hydrogen_mg"], steps["signal_rise"], fit, "Hydrogen produced (mg)", "Rise in mass 2 signal (instrument units)")
    fig.savefig(FIGURES / "hydrogen_calibration.png", dpi=200)
    plt.close(fig)

    steps.to_csv(RESULTS / "hydrogen_steps.csv", index=False, float_format="%.4g")
    print("Hydrogen calibration")
    print(f"  slope {fit[0]:.3g} +/- {fit[1]:.1g} per mg, R2 {fit[4]:.4f}, n = {len(steps)}")


def dissolution_rates():
    """How fast zinc oxide leaves the anode under argon, air and oxygen."""
    trials = pd.read_csv(DATA / "dissolution_trials.csv")
    # (mA per hour) / (mA per M) gives M per hour. Volume and mass turn that into mol per gram per hour.
    concentration_rate = trials["peak_slope_mA_per_hr"] / trials["calibration_slope_mA_per_M"]
    trials["rate_mol_per_g_hr"] = concentration_rate * CELL_VOLUME / trials["anode_mass_g"]
    groups = trials.groupby("atmosphere", sort=False)["rate_mol_per_g_hr"]
    summary = groups.agg(["mean", "std"])
    # One-way ANOVA asks whether the three averages differ by more than the scatter between trials.
    f_value, p_value = stats.f_oneway(*[values for _, values in groups])

    fig, ax = plt.subplots(figsize=(5, 4), layout="constrained")
    ax.bar(summary.index, summary["mean"] * 1e4, yerr=summary["std"] * 1e4, color="lightsteelblue", capsize=5, width=0.6)
    ax.plot(trials["atmosphere"], trials["rate_mol_per_g_hr"] * 1e4, "o", color="tab:blue", ms=5)
    ax.set(ylabel="Dissolution rate (10$^{-4}$ mol/g/hr)")
    fig.savefig(FIGURES / "dissolution_rates.png", dpi=200)
    plt.close(fig)

    trials.to_csv(RESULTS / "dissolution_rates.csv", index=False, float_format="%.4g")
    print("Dissolution rates (10^-4 mol/g/hr, average and standard deviation of 3 trials)")
    for name, row in summary.iterrows():
        print(f"  {name:<7} {row['mean'] * 1e4:.2f} +/- {row['std'] * 1e4:.2f}")
    print(f"  ANOVA: F {f_value:.2f}, p {p_value:.2f}")


if __name__ == "__main__":
    FIGURES.mkdir(exist_ok=True)
    RESULTS.mkdir(exist_ok=True)
    zincate_calibration()
    scan_rate_check()
    hydrogen_calibration()
    dissolution_rates()
