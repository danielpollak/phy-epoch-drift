"""Why the plugin chose the epochs it did: a one-page diagnostic for a Kilosort4 sort.

Panels, all on the concatenated-recording time axis:
1. Kilosort's drift estimate (ops.npy dshift, averaged over blocks): what the plugin cuts on.
2. The batch-to-batch step of that trace, with the STEP_UM threshold. A step at or above
   the line starts a new epoch, and epochs shorter than MIN_EPOCH_S are merged away.
3. Spike depth over time (spike_positions.npy, before drift correction), from a random
   subsample. This shows a probe move that the rigid drift estimate fails to register.

Dashed grey lines mark the recording boundaries when --metadata is given. That is the
Stage 1 metadata.csv in the subject's data_agg folder, whose `nframes` are AP samples.
Coloured bands are the epochs the plugin uses.

Usage (phy3 env):
    python drift_diagnostic.py KS_DIR [--metadata metadata.csv] [-o out.png]
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from epoch_drift import EPOCH_COLORS, MIN_EPOCH_S, STEP_UM, load_epochs  # noqa: E402


def recording_bounds(metadata, fs):
    rows = list(csv.DictReader(open(metadata, newline="")))
    edges = np.cumsum([0] + [int(r["nframes"]) for r in rows]) / fs
    names = [r["recname"].rstrip("/\\") for r in rows]
    return edges, names


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("ks_dir", type=Path)
    ap.add_argument("--metadata", type=Path, help="Stage 1 metadata.csv (recording boundaries)")
    ap.add_argument("-o", "--out", type=Path)
    ap.add_argument("--n-spikes", type=int, default=300_000)
    a = ap.parse_args()
    ks = a.ks_dir

    ops = np.load(ks / "ops.npy", allow_pickle=True).item()
    fs = float(ops["fs"])
    batch_s = float(ops["batch_size"]) / fs
    d = np.asarray(ops["dshift"], float).mean(axis=1)
    t = np.arange(len(d)) * batch_s
    st = np.load(ks / "spike_times.npy").ravel() / fs
    duration = max(len(d) * batch_s, float(st[-1]))
    epochs, source = load_epochs(ks, duration)
    step = np.diff(d)

    fig, ax = plt.subplots(3, 1, figsize=(14, 10), sharex=True,
                           gridspec_kw=dict(height_ratios=[1, 1, 2.2]))
    ax[0].plot(t, d, "k", lw=.8)
    ax[0].set_ylabel("drift estimate (um)")
    ax[1].plot(t[1:], np.abs(step), "k", lw=.8)
    ax[1].axhline(STEP_UM, color="r", ls="--", lw=1)
    ax[1].text(t[-1], STEP_UM, f" STEP_UM = {STEP_UM:g} um", color="r", va="bottom", ha="right")
    ax[1].set_ylabel("|step| between\nbatches (um)")
    ax[1].set_ylim(0, max(STEP_UM * 1.5, np.abs(step).max() * 1.1))

    if (ks / "spike_positions.npy").exists():
        y = np.load(ks / "spike_positions.npy", mmap_mode="r")
        rng = np.random.default_rng(0)
        idx = np.sort(rng.choice(len(st), min(a.n_spikes, len(st)), replace=False))
        amp = np.load(ks / "amplitudes.npy", mmap_mode="r")[idx].ravel()
        ax[2].scatter(st[idx], np.asarray(y[idx, 1]), s=.3, c=np.log(np.maximum(amp, 1e-3)),
                      cmap="Greys", vmin=np.log(np.percentile(amp, 5)),
                      vmax=np.log(np.percentile(amp, 99.5)), rasterized=True, lw=0)
        ax[2].invert_yaxis()
        ax[2].set_ylabel("spike depth (um)\nbefore drift correction")
    ax[2].set_xlabel("time in concatenated recording (s)")

    for k, (s, e) in enumerate(epochs):
        for x in ax:
            x.axvspan(s, e, color=EPOCH_COLORS[k % len(EPOCH_COLORS)], alpha=.12, lw=0)
        ax[0].text((s + e) / 2, 1.02, f"e{k}", transform=ax[0].get_xaxis_transform(),
                   ha="center", va="bottom", color=EPOCH_COLORS[k % len(EPOCH_COLORS)],
                   fontweight="bold")
    if a.metadata:
        edges, names = recording_bounds(a.metadata, fs)
        for x in ax:
            for e in edges[1:-1]:
                x.axvline(e, color="0.5", ls=":", lw=.8)
        for s, e, n in zip(edges[:-1], edges[1:], names):
            ax[2].text((s + e) / 2, 0, n.split("_", 2)[-1][:28], rotation=90, fontsize=6.5,
                       transform=ax[2].get_xaxis_transform(), ha="center", va="bottom",
                       color="0.3")

    top = np.argsort(np.abs(step))[::-1][:3]
    biggest = ", ".join(f"{abs(step[i]):.1f} um at {t[i + 1]:.0f} s" for i in top)
    fig.suptitle(
        f"{ks}\n{len(epochs)} epoch(s) from {source}; cut at steps >= {STEP_UM:g} um, "
        f"epochs < {MIN_EPOCH_S:g} s merged. {d.shape[0]} batches of {batch_s:g} s, "
        f"{np.asarray(ops['dshift']).shape[1]} block(s). Largest steps: {biggest}",
        fontsize=9)
    fig.tight_layout()
    out = a.out or Path.cwd() / f"{ks.parent.name}_drift_epochs.png"  # never into the sort
    fig.savefig(out, dpi=130)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
