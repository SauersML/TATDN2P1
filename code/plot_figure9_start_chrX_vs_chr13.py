import pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
t = pd.read_csv("data/tatdn2p3_chr13_rna_riboseq_audit.tsv", sep="\t")
keep = {"PRJEB28810_D1-D3": "Ribosome profiling\n(3 donors)", "ENCSR693GGB_ENCFF160LHN": "RNA-seq, polyA\n(adult, 44 y)", "ENCSR344MQK_ENCFF620AGE": "RNA-seq, total\n(adult, 54 y)", "ENCSR029KNZ_ENCFF254YHN": "RNA-seq, total\n(adult, 37 y)"}
t = t[t.dataset_id.isin(keep)].set_index("dataset_id").loc[list(keep)]
x_ = t["tatdn2p1_chrX_nterm46_diag_sense_plus"].astype(int).values; c_ = t["tatdn2p3_chr13_nterm46_diag_sense_plus"].astype(int).values
plt.rcParams.update({"font.family": "Arial", "font.size": 14, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 1.2})
fig, ax = plt.subplots(figsize=(10.24, 5.6), dpi=200); fig.subplots_adjust(left=.09, right=.98, top=.95, bottom=.2)
i = np.arange(len(keep)); w = .36
b1 = ax.bar(i - w / 2, x_, w, color="#3f7f32", label="chrX copy (TATDN2P1)"); b2 = ax.bar(i + w / 2, c_, w, color="#c8743a", label="chr13 copy (TATDN2P3)")
for b, v in list(zip(b1, x_)) + list(zip(b2, c_)): ax.text(b.get_x() + b.get_width() / 2, v + .8, str(v), ha="center", va="bottom", fontsize=13)
ax.set_xticks(i); ax.set_xticklabels(list(keep.values())); ax.set_ylabel("adult testis reads over codons 1–46\nthat can only come from one copy")
ax.legend(frameon=False, loc="upper left", fontsize=13)
fig.savefig("figures/tatdn2p1_start_chrX_vs_chr13.png")
