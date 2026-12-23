"""Formula-level panels of the glucuronide benchmark (moved to the SI). Run from this folder."""
src = open("figure3.py").read()
exec(src.split("# MSMLS alone")[0])
fig = plt.figure(figsize=(7.0, 2.3))
g = fig.add_gridspec(1, 2, left=0.08, right=0.99, top=0.74, bottom=0.13, wspace=0.25, width_ratios=[1, 1.35])
sets = [("Positive", gpos), ("Negative", gneg)]
formula = [(n, d.assign(app=d.app_formula.astype(bool), top=d.top_formula.astype(bool))) for n, d in sets]
ax = [fig.add_subplot(g[0]), fig.add_subplot(g[1])]
overall(ax[0], formula); by_class(ax[1], formula)
ax[0].set_title("Correct formula", pad=3); ax[1].set_title("Correct formula by label", pad=3)
letters(fig, ax)
fig.savefig("R1_Figure_glucuronide_formula_SI.svg"); fig.savefig("R1_Figure_glucuronide_formula_SI.png", dpi=600)
