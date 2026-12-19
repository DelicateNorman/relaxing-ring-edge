"""Plot steady overshoot and independent low-frequency diagnostics."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from audit import steady
from pathlib import Path

navy, teal, ochre = "#162f4c", "#056457", "#ad4713"
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.edgecolor": "#9aabb5",
        "xtick.color": navy,
        "ytick.color": navy,
        "font.size": 11,
    }
)
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.1), layout="constrained")
for panel, title in [
    (ax, "Steady surface density"),
    (bx, "Linear displacement  ·  absolute residual"),
]:
    panel.set_title(title, loc="left", pad=15, color=navy, fontweight="bold")
    panel.grid(axis="y", alpha=0.24)
    panel.set_axisbelow(True)
s = steady()
x = np.linspace(1, 3.5, 1000)
m = 8**0.2
ax.axvspan(0.6, 1, color="#eef3f6")
ax.axhline(s(4000)[0], color=ochre, ls="--")
ax.plot([0.6, 1], [0, 0], lw=2.5, color=teal)
ax.plot([1, 1], [0, 2], lw=1.6, color=teal, ls=":")
ax.plot(x, s(x)[0], lw=2.5, color=teal)
ax.scatter([1, m], [2, s(m)[0]], color=teal, s=36, zorder=3)
ax.text(1.09, 1.98, "jump to 2", va="center", color=teal)
ax.text(0.8, 0.2, "vacuum", rotation=90, ha="center")
ax.text(3.4, 0.9, r"$R_\infty \simeq 0.8201$", ha="right", color=ochre)
ax.annotate(
    "minimum",
    xy=(m, s(m)[0] - 0.03),
    xytext=(1.9, 0.32),
    arrowprops=dict(arrowstyle="-", color=navy),
)
ax.set(
    xlim=(0.6, 3.5), ylim=(-0.07, 2.16), xlabel=r"Distance $x$ from the moon's orbit"
)
rows = Path("audit_output.txt").read_text().splitlines()
k, d, a, b = np.array([r.split()[:4] for r in rows if "cutoff shift" in r], float).T
c = float(next(r for r in rows if r.startswith("direct")).split()[-1])
for values, label, color, marker in [
    (d + c, "Mass one", teal, "o"),
    (b, "Flux only", ochre, "^"),
    (a, "Redistribution", navy, "s"),
]:
    bx.semilogy(k, abs(values), marker=marker, color=color, label=label, lw=1.8)
bx.legend(loc="upper right", frameon=False)
bx.set(
    xticks=k,
    xlabel=r"$-\log_{10} z$   (smaller frequency to the right)",
    ylim=(4e-9, 0.11),
)
fig.savefig("edge.png", dpi=175)
