import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Numbers from genes/TATDN2P1/blind-check/RESULT.md, row 1 (gnomAD v4.1).
# Test: loss-of-function observed/expected, upper 95 % limit under 0.35.
rows = [("Dead chrX pseudogenes", 5, 250),
        ("Living chrX genes", 136, 182)]
fig, ax = plt.subplots(figsize=(7, 3.2))
names = [r[0] for r in rows]
share = [100 * r[1] / r[2] for r in rows]
ax.barh(names, share, color=["#9a9a9a", "#3b7dd8"])
for i, (n, k, t) in enumerate(rows):
    ax.text(share[i] + 1.5, i, f"{k} of {t} ({share[i]:.0f} %)",
            va="center", fontsize=10)
ax.set_xlim(0, 115)
ax.set_xlabel("% passing the loss-of-function test in gnomAD")
ax.set_title("TATDN2P1 passes: 0 loss-of-function variants, "
             "24.2 expected", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig("/Users/user/agent-scratch/bio-claude/figs/fig-tatdn2p1/"
            "tatdn2p1_lof.png", dpi=160)
