"""Split every cluster of a sort by drift epoch, from the command line, with phy closed.

The result is what Edit > Split off epoch eK (or Split by epoch) gives in the GUI, applied to
each cluster in turn:
- every piece gets a new cluster id, and the parent id disappears;
- the pieces inherit the parent's labels (group, KSLabel, ...), as phy does;
- the epochs are the same as the plugin's (epochs.tsv, else ops.npy drift steps).
- spikes outside every epoch (when epochs.tsv leaves gaps) stay with the rest under --epoch,
  and become one more piece under --all-epochs.

The files are written the way phy's own Save writes them: spike_clusters.npy and one
cluster_<field>.tsv per label. phy's cache (.phy/spikes_per_cluster.pkl, new_cluster_id.json)
is updated too, so phy opens on the new clustering without --clear-cache.
cluster_info.tsv is not rewritten; phy rewrites it on its next save.

Usage (phy3 env, phy closed on this sort):
    python split_cli.py KS_DIR --epoch 1              # dry run: what would be split
    python split_cli.py KS_DIR --epoch 1 --write      # back up, then split
    python split_cli.py KS_DIR --all-epochs --write   # one piece per epoch
    python split_cli.py KS_DIR --restore BACKUP_DIR   # put the backed-up files back

An epoch counts for a cluster when it holds at least MIN_SPIKES spikes and EPOCH_SHARE of
the cluster (the rule behind the `epoch` column). A cluster is split only when at least two
of its pieces count; otherwise it is left alone, so no split makes a near-empty cluster.
"""
import argparse
import csv
import datetime
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from epoch_drift import EPOCH_SHARE, MIN_SPIKES, epoch_index, load_epochs  # noqa: E402

BACKUP_ROOT = Path.home() / "Documents" / "phy_backups"


def _backup_files(ks):
    files = [ks / "spike_clusters.npy"] + sorted(ks.glob("cluster_*.tsv"))
    files += [p for p in (ks / ".phy" / "spikes_per_cluster.pkl",
                          ks / ".phy" / "new_cluster_id.json") if p.exists()]
    return files


def backup(ks, dest):
    dest.mkdir(parents=True)
    for f in _backup_files(ks):
        rel = f.relative_to(ks)
        (dest / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, dest / rel)
    (dest / "source.txt").write_text(str(ks) + "\n")
    return dest


def restore(ks, src):
    for f in sorted(p for p in src.rglob("*") if p.is_file() and p.name not in
                    ("source.txt", "splits.tsv")):
        rel = f.relative_to(src)
        shutil.copy2(f, ks / rel)
        print(f"restored {rel}")
    # A cluster_<field>.tsv that the split added would otherwise be left behind.
    kept = {p.name for p in src.glob("cluster_*.tsv")}
    for p in ks.glob("cluster_*.tsv"):
        if p.name not in kept and p.name != "cluster_info.tsv":
            print(f"note: {p.name} was not in the backup; left as is")


def plan_splits(spike_clusters, spike_epoch, n_epochs, epoch=None):
    """-> {cluster: rel} where rel labels each of the cluster's spikes (sorted spike order)
    with its piece: epoch==K vs the rest, or the epoch itself with --all-epochs."""
    order = np.argsort(spike_clusters, kind="stable")
    sc = spike_clusters[order]
    bounds = np.flatnonzero(np.diff(sc)) + 1
    plans, skipped = {}, {}
    for idx in np.split(order, bounds):
        c = int(spike_clusters[idx[0]])
        ep = spike_epoch[idx]
        rel = (ep == epoch).astype(np.int64) if epoch is not None else ep.astype(np.int64)
        counts = np.bincount(rel[rel >= 0], minlength=2 if epoch is not None else n_epochs)
        counted = (counts >= MIN_SPIKES) & (counts >= EPOCH_SHARE * len(idx))
        if counted.sum() >= 2:
            plans[c] = (idx, rel)
        else:
            skipped[c] = counts
    return plans, skipped


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("ks_dir", type=Path)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--epoch", type=int, help="split off this epoch (0-based, as e0, e1, ...)")
    g.add_argument("--all-epochs", action="store_true", help="one piece per epoch")
    g.add_argument("--restore", type=Path, help="copy a backup made by --write back")
    ap.add_argument("--groups", nargs="*", default=None,
                    help="only clusters with these labels (default: every cluster)")
    ap.add_argument("--write", action="store_true", help="back up, then write the split")
    ap.add_argument("--backup-root", type=Path, default=BACKUP_ROOT)
    a = ap.parse_args()
    ks = a.ks_dir

    if a.restore:
        restore(ks, a.restore)
        print("Open phy with --clear-cache if it shows stale clusters.")
        return

    from phylib.io.model import load_model
    from phy.cluster.clustering import Clustering
    from phy.cluster._utils import create_cluster_meta
    from phy.utils.context import Context

    model = load_model(ks / "params.py")
    duration = float(model.duration)
    epochs, source = load_epochs(ks, duration)
    print(f"{len(epochs)} epochs ({source}): " +
          ", ".join(f"e{k} {s:.0f}-{e:.0f} s" for k, (s, e) in enumerate(epochs)))
    if a.epoch is not None and not 0 <= a.epoch < len(epochs):
        sys.exit(f"--epoch {a.epoch}: this sort has epochs e0..e{len(epochs) - 1}")

    spike_clusters = np.asarray(model.spike_clusters, dtype=np.int64)
    spike_epoch = epoch_index(model.spike_times, epochs, duration)
    groups = model.metadata.get("group", {})
    plans, skipped = plan_splits(spike_clusters, spike_epoch, len(epochs), a.epoch)
    if a.groups is not None:
        want = set(a.groups)
        plans = {c: p for c, p in plans.items() if groups.get(c, "unsorted") in want}

    by_group = {}
    for c in plans:
        by_group[groups.get(c, "unsorted")] = by_group.get(groups.get(c, "unsorted"), 0) + 1
    n_clu = len(np.unique(spike_clusters))
    what = f"e{a.epoch} vs the rest" if a.epoch is not None else "every epoch"
    print(f"{n_clu} clusters; {len(plans)} would be split ({what}): " +
          ", ".join(f"{n} {g}" for g, n in sorted(by_group.items())))
    print(f"{len(skipped)} left alone: fewer than two pieces with >= {MIN_SPIKES} spikes "
          f"and >= {EPOCH_SHARE:.0%} of the cluster")
    if not a.write:
        print("Dry run; add --write to split.")
        return

    ctx = Context(ks / ".phy")
    new_id = ctx.load("new_cluster_id").get("new_cluster_id", None)
    clustering = Clustering(spike_clusters, new_cluster_id=new_id)
    meta = create_cluster_meta(groups)
    for field, values in model.metadata.items():
        if field == "group":
            continue
        meta.add_field(field)
        for cl, v in values.items():
            meta.set(field, [cl], v, add_to_stack=False)

    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    dest = backup(ks, a.backup_root / f"{ks.parent.name}_{ks.name}_{stamp}")
    print(f"backed up to {dest}")

    rows = []
    for c, (idx, rel) in sorted(plans.items()):
        # --epoch: spikes outside every epoch stay with the rest. --all-epochs: they become
        # a piece of their own, as Split by epoch does in the GUI.
        r = rel if a.epoch is not None else rel + 1
        up = clustering.split(idx, r)
        meta.set_from_descendants(up.descendants, largest_old_cluster=up.largest_old_cluster)
        for new in up.added:
            ep = spike_epoch[clustering.spikes_per_cluster[new]]
            present = [k for k in range(len(epochs))
                       if (ep == k).sum() >= MIN_SPIKES and (ep == k).mean() >= EPOCH_SHARE]
            rows.append((c, new, "+".join(f"e{k}" for k in present) or "-",
                         len(clustering.spikes_per_cluster[new]), meta.get("group", new)))

    model.save_spike_clusters(clustering.spike_clusters)
    for field in meta.fields:
        if field == "next_cluster":
            continue
        model.save_metadata(field, {cl: meta.get(field, cl) for cl in clustering.cluster_ids})
    ctx.save("spikes_per_cluster", clustering.spikes_per_cluster, kind="pickle")
    ctx.save("new_cluster_id", dict(new_cluster_id=clustering.new_cluster_id()))

    with open(dest / "splits.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["parent", "cluster", "epochs", "n_spikes", "group"])
        w.writerows(rows)
    print(f"split {len(plans)} clusters into {len(rows)}; "
          f"{len(clustering.cluster_ids)} clusters now. Log: {dest / 'splits.tsv'}")
    print(f"Undo: python split_cli.py {ks} --restore {dest}")


if __name__ == "__main__":
    main()
