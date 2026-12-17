"""
Stage 2 results plot: growth rate of the ice, adot(t), against the exact value.

Reads build/adot.csv (columns: t, adot_gradient, adot_flux, adot_exact,
area_num, area_exact) and writes two figures in results/.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

adot = pd.read_csv("build/adot.csv")
# The first time step is left out: the boundary value jumps from 1 to 1+T in a
# single step and the residual-based flux is not meaningful for that step alone.
adot = adot[adot["t"] > 1.5 * adot["t"].min()]

# Markers every 5th step (as in the profile figure); lines use every step
step = 5

# ---------------------------------------------------------------- adot(t)
fig1, ax1 = plt.subplots()
ax1.plot(adot["t"], adot["adot_exact"], "--", color="gray", lw=1.5, label="Exact")
ax1.plot(
    adot["t"][::step],
    adot["adot_flux"][::step],
    "o",
    color="tab:blue",
    ms=3.5,
    label="Simulation",
)
ax1.set_xlabel(r"$t$")
ax1.set_ylabel(r"$\dot{a}$")
ax1.set_xlim(0, adot["t"].max() * 1.02)
ax1.legend(frameon=False, fontsize=9)
ax1.grid(alpha=0.3)

# ------------------------------------------------------- relative error
fig2, ax2 = plt.subplots()
err_flux = (adot["adot_flux"] - adot["adot_exact"]).abs() / adot["adot_exact"]
err_grad = (adot["adot_gradient"] - adot["adot_exact"]).abs() / adot["adot_exact"]
ax2.semilogy(adot["t"], err_flux, "o-", ms=3, label="Flux from the residual")
ax2.semilogy(adot["t"], err_grad, "s-", ms=3, label="Gradient at the surface")
ax2.set_xlabel(r"$t$")
ax2.set_ylabel(r"Relative error of $\dot{a}$")
ax2.legend(frameon=False, fontsize=9)
ax2.grid(alpha=0.3, which="both")

fig1.tight_layout()
fig1.savefig("results/adot_evolution.pdf")
fig1.savefig("results/adot_evolution.svg")
fig2.tight_layout()
fig2.savefig("results/adot_error.pdf")
fig2.savefig("results/adot_error.svg")

# Geometry check: area of the octant of the ice surface
area_err = ((adot["area_num"] - adot["area_exact"]).abs() / adot["area_exact"]).max()
print(f"Largest relative error of the ice surface area: {area_err:.2e}")
print("Written results/adot_evolution.pdf and results/adot_error.pdf")
