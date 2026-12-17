"""
Stage 1 reuslts plot.
"""
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

label = r"$\Phi$"

profile = pd.read_csv("build/profiles.csv")
profile["t"] = profile["t"].round(6)
error = pd.read_csv("build/errors.csv")
error = error[error["t"] > 0]

fig1, ax1 = plt.subplots()

times = sorted(profile["t"].unique())
colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(times)))
for t, c in zip(times, colors):
    d = profile[profile["t"] == t]
    ax1.plot(d["r"], d["phi_exact"], "--", color=c, lw=1.5)
    ax1.plot(d["r"][::3], d["phi_num"][::3], "o", color=c, ms=3.5, label=f"$t = {t:g}$")

handles, labels = ax1.get_legend_handles_labels()
handles += [
    Line2D([0], [0], color="gray", ls="--", lw=1.5),
    Line2D([0], [0], color="gray", marker="o", ls="", ms=3.5),
]
labels += ["Exact", "Simulation"]
ax1.legend(handles, labels, frameon=False, fontsize=9)
ax1.set_xlabel(r"$r$")
ax1.set_ylabel(label)
ax1.grid(alpha=0.3)


fig2, ax2 = plt.subplots()
# (b) error relativo L2 en el tiempo
ax2.semilogy(error["t"], error["l2_relative"], "o-", ms=4)
ax2.set_xlabel(r"$t$")
ax2.set_ylabel(r"Relative error $L^2$")
ax2.grid(alpha=0.3, which="both")

fig1.tight_layout()
fig1.savefig("results/radius_evolution.pdf")
fig1.savefig("results/radius_evolution.svg")

fig2.tight_layout()
fig2.savefig("results/phi_error.pdf")
fig2.savefig("results/phi_error.svg")

print("Escritos validacion_etapa1.png y validacion_etapa1.pdf")