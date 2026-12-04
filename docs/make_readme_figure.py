"""Draw the README's exemplar: one unit's raw waveforms, whole session vs per epoch.

    python docs/make_readme_figure.py KS_DIR CLUSTER [CLUSTER ...] --out docs/fig.png

CLUSTER is one or more cluster ids in KS_DIR's current spike_clusters.npy whose spikes
together make up the unit (for an epoch-split unit, all of its pieces). Waveforms are
read from the raw .dat named in params.py and high-passed as phy does by default
(3rd-order Butterworth, 150 Hz). Epochs come from epoch_drift's own detection, so the
figure shows the same epochs phy does. Read-only: nothing in KS_DIR is written.
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, sosfiltfilt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import epoch_drift as E  # noqa: E402

N_SPIKES = 100          # per panel, as EpochWaveformView
HALF = 41               # samples either side of the spike (82, phy's default window)
PAD = 600               # extra samples so the filter has no edge effect on the window
N_CH = 10               # channels shown, nearest the unit's peak
UV_PER_BIT = 0.195      # Open Ephys NP1.0 AP band
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]


def read_params(ks_dir):
    p = {}
    exec((ks_dir / "params.py").read_text(), {}, p)
    return p


def snippets(raw, times, chans, sos):
    out = np.empty((len(times), 2 * HALF, len(chans)), np.float32)
    for i, t in enumerate(times):
        chunk = raw[t - HALF - PAD:t + HALF + PAD].astype(np.float32)
        chunk = sosfiltfilt(sos, chunk, axis=0)[PAD:PAD + 2 * HALF]
        out[i] = chunk[:, chans]
    return out * UV_PER_BIT


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ks_dir", type=Path)
    ap.add_argument("clusters", type=int, nargs="+")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--title", default="")
    a = ap.parse_args()

    prm = read_params(a.ks_dir)
    fs, nch = float(prm["sample_rate"]), int(prm["n_channels_dat"])
    raw = np.memmap(prm["dat_path"], np.int16, "r").reshape(-1, nch)
    st = np.load(a.ks_dir / "spike_times.npy").ravel().astype(np.int64)
    sc = np.load(a.ks_dir / "spike_clusters.npy").ravel()
    pos = np.load(a.ks_dir / "channel_positions.npy")
    sos = butter(3, 150, "highpass", fs=fs, output="sos")

    bounds, source = E.load_epochs(a.ks_dir, len(raw) / fs)
    t = st[np.isin(sc, a.clusters)]
    t = t[(t > HALF + PAD) & (t < len(raw) - HALF - PAD)]
    ep = E.epoch_index(t / fs, bounds)
    rng = np.random.default_rng(0)
    pick = lambda x: np.sort(rng.choice(x, min(N_SPIKES, len(x)), replace=False))

    # Read every channel, then show the rows spanning all the epochs' peaks (+-1 row).
    allch = np.arange(nch)
    sess = snippets(raw, pick(t), allch, sos)
    per = [snippets(raw, pick(t[ep == k]), allch, sos) for k in range(len(bounds))]
    peaks = [int(np.ptp(w.mean(0), 0).argmax()) for w in [sess, *per]]
    py = pos[peaks, 1]
    chans = np.where((pos[:, 1] >= py.min() - 20) & (pos[:, 1] <= py.max() + 20))[0]
    if len(chans) < N_CH:
        order = np.argsort(np.abs(pos[:, 1] - py.mean()))
        chans = np.sort(order[:N_CH])
    sess, per = sess[:, :, chans], [w[:, :, chans] for w in per]
    ptp = [float(np.ptp(w.mean(0), 0).max()) for w in [sess, *per]]
    scale = 1.1 * max(ptp)

    n = 1 + len(bounds)
    fig, axes = plt.subplots(1, n, figsize=(2.6 * n, 1.5 + 0.45 * len(np.unique(pos[chans, 1]))), sharey=True)
    tt = np.arange(2 * HALF)
    xs, ys = pos[chans, 0], pos[chans, 1]
    xoff = (xs - xs.min()) / max(np.ptp(xs), 1) * 1.15 * len(tt)
    yoff = (ys - ys.min()) / 20.0 * scale * 0.9       # 20 um rows

    def draw(ax, w, color, label, means=()):
        for j in range(len(chans)):
            ax.plot(tt + xoff[j], w[:, :, j].T + yoff[j], color=color, lw=0.3, alpha=0.12)
            for k, m in means:
                ax.plot(tt + xoff[j], m[:, j] + yoff[j], color=COLORS[k], lw=0.9)
            ax.plot(tt + xoff[j], w.mean(0)[:, j] + yoff[j], color="k", lw=1.4)
        ax.set_title(label, fontsize=9)
        ax.axis("off")

    draw(axes[0], sess, "0.6", f"whole session, as Phy samples it\npeak {ptp[0]:.0f} µV (colour: epoch means)",
         means=[(k, w.mean(0)) for k, w in enumerate(per)])
    for k, (s0, s1) in enumerate(bounds):
        draw(axes[k + 1], per[k], COLORS[k % len(COLORS)],
             f"e{k}: {s0:.0f}-{s1:.0f} s, {(ep == k).sum()} spikes\npeak {ptp[k + 1]:.0f} µV")
    # scale bar: 100 uV, 1 ms
    ax = axes[-1]
    x0, y0 = len(tt) * 2.2, yoff.min()
    ax.plot([x0, x0], [y0, y0 + 100], "k", lw=1.5)
    ax.plot([x0, x0 + fs / 1000], [y0, y0], "k", lw=1.5)
    ax.text(x0 + 3, y0 + 50, "100 µV", fontsize=7, va="center")
    ax.text(x0, y0 - 0.06 * scale, "1 ms", fontsize=7, va="top")
    if a.title:
        fig.suptitle(a.title, fontsize=10)
    fig.tight_layout()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=150)
    print("wrote", a.out, "| epochs", [(round(b[0]), round(b[1])) for b in bounds], source,
          "| channels", chans.tolist(), "| peak y, session then e0..:", py.tolist(),
          "| peak uV:", [round(x) for x in ptp])


if __name__ == "__main__":
    main()
