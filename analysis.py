# Surface gravity of known exoplanets by discovery method, and how much of each
# summary depends on mass-radius pairs near the archive's Chen & Kipping relation.
# Data: CS 220 (Fall 2024) planets_1-5.csv, NASA Exoplanet Archive composite table.
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

files = [Path("data") / f"planets_{i}.csv" for i in range(1, 6)]
missing = [str(path) for path in files if not path.is_file()]
if missing:
    raise FileNotFoundError("Missing course files: " + ", ".join(missing))
df = pd.concat([pd.read_csv(f, dtype=str) for f in files], ignore_index=True)
df = df.rename(columns={"Planet Name": "name", "Discovery Method": "method",
    "Controversial Flag": "controversial", "Planet Mass [Earth Mass]": "mass",
    "Planet Radius [Earth Radius]": "radius"})
log = [("rows read", len(df))]

# Return a copy of the rows where mask is True and add (reason, -rows dropped)
# to log, so every cleaning step appears in the printed summary.
def keep(df, mask, reason, log):
    log.append((reason, -int((~mask).sum())))
    return df.loc[mask].copy()

df = keep(df, df["name"] != "Planet Name", "repeated header line", log)
methods = set(df["method"][df["method"].str.fullmatch(r"[A-Za-z ]+")])
repaired = []
for i in df.index[~df["method"].isin(methods)]:
    cols = [c for c in df.columns if df.at[i, c] in methods]
    if len(cols) == 1:
        df.loc[i, ["method", cols[0]]] = df.loc[i, [cols[0], "method"]].to_numpy()
        repaired.append(df.at[i, "name"])
df = keep(df, df["method"].isin(methods), "shifted row (61 Vir b)", log)
df = keep(df, ~df.duplicated(), "exact duplicate after repair", log)
assert df["name"].is_unique
assert set(df["controversial"]) <= {"0", "1"}
df[["mass", "radius"]] = df[["mass", "radius"]].apply(pd.to_numeric)
df["controversial"] = df["controversial"].eq("1")
df = keep(df, df[["mass", "radius"]].notna().all(axis=1), "mass or radius missing", log)
df = keep(df, ~df["controversial"], "flagged as controversial", log)
vals = df[["mass", "radius"]].to_numpy()
assert np.isfinite(vals).all() and (vals > 0).all()
df["method"] = df["method"].astype("category")
df["gravity"] = df["mass"] / df["radius"] ** 2
log.append(("planets kept", len(df)))
print(pd.Series(dict(log)).to_string())
print("repaired:", ", ".join(repaired))


# Chen & Kipping (2017) radius, in Earth radii, for a mass in Earth masses.
# The archive uses this relation to fill a missing mass or radius. It has four
# power-law segments split at 2.04, 132 and 26600 Earth masses: searchsorted
# finds each mass's segment, then R = 10 ** (C + S * log10 M) with that
# segment's coefficients from
# https://exoplanetarchive.ipac.caltech.edu/docs/pscp_calc.html
def ck_radius(mass):
    mass = np.asarray(mass, dtype=float)
    seg = np.searchsorted([2.04, 132, 26600], mass, side="right")
    C = np.array([0.00346, -0.0925, 1.25, -2.85])[seg]
    S = np.array([0.279, 0.589, -0.044, 0.881])[seg]
    return 10 ** (C + S * np.log10(mass))


df["resid"] = (df["radius"] / ck_radius(df["mass"]) - 1).abs()
tols = [0.005, 0.01, 0.02]
print("within tolerance:", {f"{t:.1%}": int((df["resid"] < t).sum()) for t in tols})

# Planet count and median gravity by discovery method, using only planets whose
# distance from the relation is at least tol. tol = 0 keeps every planet.
# observed=False keeps a method that has no planets left as a row with n = 0,
# so the columns line up across cutoffs.
def outside(df, tol):
    rest = df[df["resid"] >= tol]
    by_method = rest.groupby("method", observed=False)["gravity"]
    return by_method.agg(n="size", median="median")

table = pd.concat([outside(df, t) for t in [0] + tols], axis=1,
                  keys=["all"] + [f"outside {t:.1%}" for t in tols])
table = table.sort_values(("all", "n"), ascending=False).head(4).round(2)
print(table.to_string(na_rep="-"))


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 2.3), layout="constrained")
ax1.hist(df["resid"], bins=np.logspace(-6, 1, 71), color="#2c6db3")
for t in tols:
    ax1.axvline(t, color="0.3", ls=":", lw=0.8)
ax1.set(xscale="log", yscale="log", xlabel="|radius / relation radius - 1|",
        ylabel="planets", title="Distance from relation (cutoffs dotted)")
m = np.logspace(np.log10(df["mass"].min()), np.log10(df["mass"].max()), 500)
ax2.plot(m, m / ck_radius(m) ** 2, color="black", lw=0.7, label="relation")
near = df["resid"] < 0.01
groups = [(near, "0.7", "within 1%"), (~near, "#2c6db3", "outside 1%")]
for rows, color, label in groups:
    ax2.scatter(df.loc[rows, "mass"], df.loc[rows, "gravity"], s=5, color=color,
                alpha=0.6, linewidths=0, label=f"{label} ({rows.sum():,})")
ax2.set(xscale="log", yscale="log", xlabel="Planet mass (Earth masses)",
        ylabel="Surface gravity (Earth = 1)", title="Gravity vs. mass")
ax2.legend(frameon=False, fontsize=7, loc="upper left", markerscale=2)
fig.savefig("figure1.png", dpi=200, bbox_inches="tight")
