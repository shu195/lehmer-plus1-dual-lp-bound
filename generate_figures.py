"""Generate 2 publication-quality figures (PDF + 300-DPI PNG) for the Lehmer +1 (M >= 4) amsart paper."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = r"C:\Users\Admin\.gemini\antigravity\scratch\lehmer_plus1_paper\figures"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.3,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})

# Figure 1: Scaling of Branch B (bottleneck 3 nmid n, M >= 4) across X in [50k, 20M]
X_vals = np.array([0.05, 5.0, 10.0, 20.0])
k_vals = np.array([0.021076, 1.506095, 2.814385, 5.227738])  # millions
d_vals = np.array([0.098207, 10.021782, 19.561287, 37.903172])  # millions

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.5))

ax1.plot(X_vals, k_vals, marker="o", ms=5, lw=2.2, color="#1f4e79", label="Branch B ($3$ does not divide $n$)")
ax1.annotate("5,227,738 primes", xy=(20.0, 5.228), xytext=(10.5, 5.45),
             arrowprops=dict(arrowstyle="->", color="#1f4e79", lw=1.0),
             fontweight="bold", color="#1f4e79")
ax1.set_title("(a) Certified Prime Factors $\\omega(n)$ vs. $X$")
ax1.set_xlabel("DAG Cutoff $X$ (millions)")
ax1.set_ylabel("Certified $\\omega(n)$ (millions)")
ax1.set_ylim(0, 6.2)
ax1.grid(alpha=0.25)
ax1.legend(loc="lower right", frameon=True)

ax2.plot(X_vals, d_vals, marker="s", ms=5, lw=2.2, color="#1b6b3a", label="Branch B ($3$ does not divide $n$)")
ax2.annotate("37,903,172 digits", xy=(20.0, 37.903), xytext=(9.5, 39.5),
             arrowprops=dict(arrowstyle="->", color="#1b6b3a", lw=1.0),
             fontweight="bold", color="#1b6b3a")
ax2.set_title("(b) Certified Decimal Digits $\\log_{10}(n)$ vs. $X$")
ax2.set_xlabel("DAG Cutoff $X$ (millions)")
ax2.set_ylabel("Certified Digits (millions)")
ax2.set_ylim(0, 45)
ax2.grid(alpha=0.25)
ax2.legend(loc="lower right", frameon=True)

fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig1_plus1_scaling.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "fig1_plus1_scaling.png"), bbox_inches="tight")
plt.close(fig)

# Figure 2: Branch A (3 | n, M >= 5) vs Branch B (3 nmid n, M >= 4) at X = 20M
labels = ["Branch B\n(3 does not divide n, M >= 4)\n[Unconditional Bottleneck]", "Branch A\n(3 | n, M >= 5)\n[p = 2 mod 3 DAG]"]
d_bars = [37.903172, 75.296786]
colors = ["#1d4ed8", "#15803d"]

fig, ax = plt.subplots(figsize=(7.4, 3.4))
bars = ax.bar(labels, d_bars, color=colors, width=0.45, edgecolor="#1e293b", linewidth=0.7)
for bar, v, txt in zip(bars, d_bars, ["37,903,172 digits\n(5,227,738 primes)", "75,296,786 digits\n(10,330,708 primes)"]):
    ax.text(bar.get_x() + bar.get_width()/2, v + 2.0, txt,
            ha="center", va="bottom", fontsize=9, fontweight="bold")
ax.set_ylabel("Certified Decimal Digits (millions)")
ax.set_title("Certified Lower Bounds for $n + 1 = M\\varphi(n)$ ($M \\geq 4$) at $X = 20,000,000$")
ax.set_ylim(0, 92)
ax.grid(axis="y", alpha=0.25)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig2_plus1_branches.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "fig2_plus1_branches.png"), bbox_inches="tight")
plt.close(fig)
print("LEHMER PLUS1 37M FIGURES GENERATED OK")
