"""Per-epoch good/mua/noise counts, before vs after, for the README tables.

    python docs/count_labels_per_epoch.py AFTER_DIR BEFORE_DIR

AFTER_DIR holds spike_times.npy, spike_clusters.npy, cluster_group.tsv and
epochs.tsv. BEFORE_DIR holds the older spike_clusters.npy and cluster_group.tsv
of the same sort (spike_times are shared). A cluster is present in an epoch with
>= 10 spikes there and >= 1% of its spikes, as in the plugin's epoch column.
To compare against Kilosort's labels, give BEFORE_DIR a cluster_group.tsv
made from cluster_KSLabel.tsv.
"""
import sys, numpy as np, pandas as pd
new_dir, old_dir = sys.argv[1], sys.argv[2]
st = np.load(f"{new_dir}/spike_times.npy").ravel() / 30000.0
ep = pd.read_csv(f"{new_dir}/epochs.tsv", sep="\t")
eidx = np.searchsorted(ep.end_s.values, st, side="right").clip(0, len(ep)-1)
def counts(d):
    sc = np.load(f"{d}/spike_clusters.npy").ravel()
    g = pd.read_csv(f"{d}/cluster_group.tsv", sep="\t").set_index("cluster_id")["group"]
    ids, inv = np.unique(sc, return_inverse=True)
    tot = np.bincount(inv)
    M = np.zeros((len(ids), len(ep)), int)
    np.add.at(M, (inv, eidx), 1)
    pres = (M >= 10) & (M >= 0.01 * tot[:, None])
    lab = pd.Series(ids).map(g).fillna("unsorted").values
    out = {}
    for k in range(len(ep)):
        s = pd.Series(lab[pres[:, k]]).value_counts()
        out[f"e{k}"] = s
    out["whole"] = pd.Series(lab).value_counts()
    return pd.DataFrame(out).fillna(0).astype(int)
o, n = counts(old_dir), counts(new_dir)
for lab in ["good", "mua", "noise"]:
    print(lab.ljust(6), "  ".join(f"{c}: {o.loc[lab,c] if lab in o.index else 0:>4} -> {n.loc[lab,c] if lab in n.index else 0:>4}" for c in n.columns))
print("old other labels:", [x for x in o.index if x not in ("good","mua","noise")], "new:", [x for x in n.index if x not in ("good","mua","noise")])
