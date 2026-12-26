"""epoch_drift: look at each unit separately in each drift epoch of a Kilosort run.

A long recording sorted as one Kilosort run is often several "epochs" separated by
probe movements (days, re-insertions, settling). A unit can be clean for most of the
session and degrade in one epoch, and phy's whole-session views hide that. This plugin
cuts the session at the steps in Kilosort's own drift estimate (``ops.npy['dshift']``)
and adds:

* per-epoch columns in the cluster view: ``epoch`` (which epochs the cluster has spikes in:
  ``all``, ``e1``, ``e0+e2``), ``fr_eK`` (Hz), ``amp_eK`` (median template
  amplitude), ``dy_eK`` (median spike depth in that epoch minus the unit's whole-session
  median, um) and ``fr_minmax`` (min/max of the per-epoch rates: sort by it to find units
  that vanish somewhere);
* ``EpochWaveformView``: the selected unit's waveforms in each epoch, coloured by epoch, side
  by side (``o`` overlays the epochs; ``w``/``m`` switch individual spikes <-> means);
* ``EpochTable``: one row per (selected unit, epoch), always grouped, with n_spikes, fr,
  amp, ptp (peak-to-peak of that epoch's mean waveform on the best channel), dy and wfcorr
  (that epoch's mean waveform correlated with the mean over all epochs: shape, not size);
* Edit-menu actions "Split by epoch" and "Split off epoch K" (undoable with Ctrl+Z).

Epochs come from ``epochs.tsv`` beside the sort if it exists (columns start_s, end_s,
label, and optionally start_sample, end_sample, which are exact and preferred), otherwise
from drift steps of at least ``STEP_UM``. The epochs in ``epochs.tsv`` need not cover the
whole recording: spikes outside every epoch are left out of the per-epoch columns, views and
table (phy's own views still show them). Nothing is written to the sort folder unless you
run Edit > "Write epochs.tsv".

Enable in ~/.phy/phy_config.py:
    c.Plugins.dirs += [r'/path/to/this/folder']
    c.TemplateGUI.plugins = ['EpochDriftPlugin']
"""
import csv
import json
import logging
import os
from pathlib import Path

import numpy as np

from phy import IPlugin, connect
from phy.cluster.views import WaveformView
from phy.gui.qt import QApplication, QEvent, QObject, Qt
from phy.gui.widgets import Table
from phy.utils.color import selected_cluster_color
from phylib.utils import Bunch

logger = logging.getLogger("phy")

STEP_UM = 10.0          # a drift step at least this big (um, block-averaged) starts a new epoch
MIN_EPOCH_S = 60.0      # shorter epochs are merged into their neighbour
N_WAVE = 100            # spikes per epoch averaged in the waveform view
MIN_SPIKES = 10         # fewer spikes than this in an epoch: drawn flat, wfcorr blank
SCALE_RANGE = (0.05, 50.)  # EpochWaveformView zoom factors outside this reset to 1
EPOCH_SHARE = 0.01     # an epoch counts in the `epoch` column with >= this share of spikes
# Add the per-epoch columns (epoch, fr_eK, amp_eK, dy_eK, fr_minmax) to the cluster view.
# False leaves phy's own columns only; EpochWaveformView, EpochTable and the split actions
# are unaffected. Takes effect the next time phy is opened. EPOCH_DRIFT_COLUMNS=1 in the
# environment turns them on without editing this file (the GUI check in tests/ does this).
CLUSTER_COLUMNS = os.environ.get("EPOCH_DRIFT_COLUMNS", "0") == "1"
# Epoch colours (RGB 0-1): blue, orange, green, red, purple, brown, pink, grey.
EPOCH_COLORS = np.array([
    (0.12, 0.47, 0.71), (1.00, 0.50, 0.05), (0.17, 0.63, 0.17), (0.84, 0.15, 0.16),
    (0.58, 0.40, 0.74), (0.55, 0.34, 0.29), (0.89, 0.47, 0.76), (0.50, 0.50, 0.50)])


# --------------------------------------------------------------------------- #
# Epochs (no phy dependency: testable on their own)
# --------------------------------------------------------------------------- #
def detect_epochs(dshift, batch_s, duration, step_um=STEP_UM, min_epoch_s=MIN_EPOCH_S):
    """Cut [0, duration] at every batch-to-batch jump of the block-averaged drift of at
    least `step_um`. Returns a list of (start_s, end_s)."""
    d = np.asarray(dshift, float)
    d = d.mean(axis=1) if d.ndim == 2 else d
    jumps = np.abs(np.diff(d))
    cuts = [(k + 1) * batch_s for k in np.where(jumps >= step_um)[0]]
    edges = [0.0] + [c for c in cuts if 0 < c < duration] + [float(duration)]
    # Merge short epochs: drop the interior edge that bounds the shortest too-short epoch.
    while len(edges) > 2:
        lens = np.diff(edges)
        i = int(np.argmin(lens))
        if lens[i] >= min_epoch_s:
            break
        # Remove the edge shared with the shorter neighbour (keep the outer bounds).
        if i == 0:
            del edges[1]
        elif i == len(lens) - 1:
            del edges[-2]
        else:
            del edges[i if lens[i - 1] <= lens[i + 1] else i + 1]
    return list(zip(edges[:-1], edges[1:]))


def read_sample_rate(dir_path):
    """sample_rate from the sort's params.py, or None if it can't be read."""
    p = Path(dir_path) / "params.py"
    if not p.exists():
        return None
    ns = {}
    try:
        exec(p.read_text(), {}, ns)     # phy reads params.py the same way
        return float(ns["sample_rate"])
    except Exception:                   # noqa: BLE001 -- a broken params.py: fall back to seconds
        return None


def read_epochs_tsv(path, sample_rate=None):
    """Epochs from an epochs.tsv, as a sorted list of (start_s, end_s).

    Each row is one epoch, [start, end): the start is in it, the end is not. Boundaries come
    from start_sample/end_sample when the file has them and sample_rate is known (exact, and
    converted the way phy converts spike samples to seconds), otherwise from start_s/end_s.
    The epochs need not cover the recording: time outside every epoch belongs to none.
    Raises ValueError on an empty, reversed or overlapping epoch."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    exact = sample_rate is not None and all(
        (r.get("start_sample") or "").strip() and (r.get("end_sample") or "").strip()
        for r in rows)
    if exact:
        epochs = [(int(r["start_sample"]) / sample_rate, int(r["end_sample"]) / sample_rate)
                  for r in rows]
    else:
        epochs = [(float(r["start_s"]), float(r["end_s"])) for r in rows]
    if not epochs:
        raise ValueError(f"{path}: no epochs")
    epochs.sort()
    for a, b in epochs:
        if not b > a:
            raise ValueError(f"{path}: epoch {a:g}-{b:g} s ends before it starts")
    for (a0, b0), (a1, b1) in zip(epochs, epochs[1:]):
        if a1 < b0:
            raise ValueError(f"{path}: epochs {a0:g}-{b0:g} s and {a1:g}-{b1:g} s overlap")
    return epochs


def write_epochs_tsv(path, epochs, sample_rate=None, labels=None):
    """Write epochs as epochs.tsv. With sample_rate, also write start_sample/end_sample,
    which read_epochs_tsv then prefers."""
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["start_s", "end_s", "label"]
                   + (["start_sample", "end_sample"] if sample_rate else []))
        for k, (a, b) in enumerate(epochs):
            row = [f"{a:.6f}", f"{b:.6f}", labels[k] if labels else f"e{k}"]
            if sample_rate:
                row += [int(round(a * sample_rate)), int(round(b * sample_rate))]
            w.writerow(row)


def load_epochs(dir_path, duration, step_um=STEP_UM, sample_rate=None):
    """-> (epochs, source). epochs.tsv if present, else drift steps from ops.npy, else one
    epoch covering the whole recording. sample_rate defaults to the one in params.py."""
    d = Path(dir_path)
    if (d / "epochs.tsv").exists():
        if sample_rate is None:
            sample_rate = read_sample_rate(d)
        return read_epochs_tsv(d / "epochs.tsv", sample_rate), "epochs.tsv"
    if (d / "ops.npy").exists():
        ops = np.load(d / "ops.npy", allow_pickle=True).item()
        if "dshift" in ops and ops.get("dshift") is not None:
            batch_s = float(ops["batch_size"]) / float(ops["fs"])
            return detect_epochs(ops["dshift"], batch_s, duration, step_um), \
                f"ops.npy drift steps >= {step_um:g} um"
    return [(0.0, float(duration))], "no drift estimate: one epoch"


def uncovered_s(epochs, duration):
    """Seconds of [0, duration] that lie in no epoch."""
    covered = sum(max(0.0, min(b, duration) - max(a, 0.0)) for a, b in epochs)
    return max(0.0, float(duration) - covered)


def epoch_index(times, epochs, duration=None):
    """Epoch number of each time (-1 outside every epoch). Epochs are [start, end).

    A time exactly at the last epoch's end counts in that epoch when that end is the end of
    the recording (phy sets the duration to the last spike's time when the raw data is
    missing). Pass duration so that a gap after the last epoch stays a gap; without it, the
    last epoch is assumed to run to the end."""
    t = np.asarray(times, float)
    out = np.full(t.shape, -1, int)
    for k, (a, b) in enumerate(epochs):
        out[(t >= a) & (t < b)] = k
    end = epochs[-1][1]
    if duration is None or end >= duration:
        out[t == end] = len(epochs) - 1
    return out


def epoch_stats(times, amps, ys, epochs, duration=None):
    """Per-epoch n, rate (Hz), median amplitude, median depth shift (um) for one unit.
    Spikes outside every epoch are not counted (depth shifts are still relative to the
    median of all the unit's spikes)."""
    k = epoch_index(times, epochs, duration)
    y0 = float(np.median(ys)) if ys is not None and len(ys) else np.nan
    out = []
    for e, (a, b) in enumerate(epochs):
        m = k == e
        n = int(m.sum())
        out.append(Bunch(
            n=n, fr=n / (b - a) if b > a else np.nan,
            amp=float(np.median(amps[m])) if n and amps is not None else np.nan,
            dy=float(np.median(ys[m]) - y0) if n and ys is not None else np.nan))
    return out


def _r(x, nd):
    return None if x is None or not np.isfinite(x) else round(float(x), nd)


# --------------------------------------------------------------------------- #
# Views
# --------------------------------------------------------------------------- #
def _inside(widget, ancestor):
    while widget is not None:
        if widget is ancestor:
            return True
        widget = widget.parentWidget()
    return False


class _ClickClaims(QObject):
    """Qt event filter: a mouse press on a waveform canvas hands that view the keys."""

    def __init__(self, claim, view):
        super().__init__()
        self._claim, self._view = claim, view

    def eventFilter(self, obj, event):
        if event.type() == QEvent.MouseButtonPress:
            self._claim(self._view)
        return False                    # never consume the event


class EpochWaveformView(WaveformView):
    """Waveforms of each selected unit in each drift epoch, coloured by epoch.

    Two waveform types, cycled with `w` (or `m`): individual spikes (up to N_WAVE per
    epoch, the default) and the per-epoch means.
    """

    def __init__(self, epoch_waveforms=None, **kwargs):
        self._epoch_waveforms = epoch_waveforms
        self._filters = []
        super().__init__(waveforms={"waveforms": lambda cid: None,
                                    "mean_waveforms": lambda cid: None},
                         waveforms_type="waveforms", **kwargs)

    def get_clusters_data(self):
        """Overlap off (default): every (unit, epoch) gets its own slot, coloured by epoch.
        Overlap on (`o`): one slot per epoch, and the selected units are overlaid inside it,
        coloured by unit as in phy's WaveformView. Epochs never collapse onto one slot."""
        spikes = self.waveforms_type == "waveforms"
        bunchs, n_epochs = [], 0
        for ci, cid in enumerate(self.cluster_ids):
            epochs = self._epoch_waveforms(cid).epochs
            n_epochs = max(n_epochs, len(epochs))
            for e, b in enumerate(epochs):
                b = Bunch(b)        # copy: plotting attaches offsets/colours
                if spikes and b.spikes is not None:
                    b.data, alpha = b.spikes, .5
                else:
                    alpha = 1.
                if self._overlap:
                    b.color = selected_cluster_color(ci, alpha)
                else:
                    b.color = tuple(EPOCH_COLORS[e % len(EPOCH_COLORS)]) + (alpha,)
                b.epoch = e
                bunchs.append(b)
        if not bunchs:
            return
        if self._overlap:
            offsets, n = [b.epoch for b in bunchs], n_epochs
        else:
            # Lay epochs (and units) out side by side on shared channels.
            from phy.cluster.views.waveform import _get_clu_offsets
            offsets = _get_clu_offsets(bunchs)
            n = max(offsets) + 1
        for i, (b, off) in enumerate(zip(bunchs, offsets)):
            b.index, b.offset, b.n_clu = i, off, n
        return bunchs

    def _plot_cluster(self, bunch):
        # phy's _overlap_transform puts every bunch in one slot when overlap is on. The
        # slots above already encode the overlap, so draw as if it were off. (_overlap, not
        # the overlap property, whose setter replots.)
        overlap, self._overlap = self._overlap, False
        try:
            super()._plot_cluster(bunch)
        finally:
            self._overlap = overlap

    def plot(self, **kwargs):
        self.data_bounds = None         # rescale per selection (empty epochs are flat)
        self._sane_scaling()
        super().plot(**kwargs)

    def _sane_scaling(self):
        """Undo runaway zoom. Each shift/ctrl+arrow press scales by 1.1, and the result is
        saved in .phy/state.json. A held or auto-repeated key (seen over VNC) can drive the
        probe's horizontal scaling to ~1e-9, which stacks both probe columns on top of each
        other. Any factor outside SCALE_RANGE goes back to 1."""
        lo, hi = SCALE_RANGE
        fix = lambda s: tuple(float(x) if lo <= x <= hi else 1. for x in s)  # noqa: E731
        self.boxed._box_scaling = fix(self.boxed._box_scaling)
        self.boxed._layout_scaling = fix(self.boxed._layout_scaling)

    def reset_scaling(self):
        """Reset box and probe scaling to phy's defaults."""
        self.boxed._box_scaling = (1., 1.)
        self.boxed._layout_scaling = (1., 1.)
        self.boxed.update()

    def attach(self, gui):
        """Share the waveform keyboard shortcuts with phy's WaveformView.

        phy registers every view's actions on the main window, so this view's `o`, `w`,
        ctrl+arrows ... are the same key sequences as WaveformView's. Qt treats two enabled
        actions with one shortcut as ambiguous and fires neither. So only one waveform view
        has its actions enabled at a time: the one last clicked (a mouse press on its
        canvas, its dock, or keyboard focus moving into it). WaveformView starts with them.
        """
        super().attach(gui)
        self._gui = gui
        self.actions.separator()
        self.actions.add(self.reset_scaling)
        self.actions.disable()
        self.dock.widget().setFocusPolicy(Qt.StrongFocus)
        # The canvases are QWindows embedded in the docks: a click on one does not always
        # move widget focus, so watch mouse presses on every waveform canvas directly.
        self._watched = set()
        for v in [self] + self._waveform_views():
            self._watch(v)

        @connect
        def on_view_attached(view, gui_):      # waveform views opened later
            if gui_ is gui and isinstance(view, WaveformView):
                self._watch(view)
        QApplication.instance().focusChanged.connect(self._on_focus_changed)
        QApplication.instance().focusWindowChanged.connect(self._on_focus_window)

    def _watch(self, v):
        if id(v) in self._watched:
            return
        self._watched.add(id(v))
        f = _ClickClaims(self._claim, v)
        v.canvas.installEventFilter(f)
        self._filters.append(f)             # keep a reference: Qt does not

    def _waveform_views(self):
        return [v for v in self._gui.list_views(WaveformView)]

    def _claim(self, owner):
        if self._closed:
            return
        for v in set(self._waveform_views()) | {self, owner}:
            (v.actions.enable if v is owner else v.actions.disable)()

    def _on_focus_window(self, window):
        for v in self._waveform_views():
            if window is v.canvas:
                self._claim(v)

    def _on_focus_changed(self, old, new):
        for v in self._waveform_views():
            if _inside(new, getattr(v, "dock", None)):
                self._claim(v)


class EpochTable(Table):
    """One row per (selected unit, epoch)."""
    COLUMNS = ["unit", "epoch", "n_spikes", "fr", "amp", "ptp", "dy", "wfcorr"]

    def __init__(self, *args, **kwargs):
        self._pending = None
        super().__init__(*args, columns=self.COLUMNS,
                         value_names=self.COLUMNS + ["id", {"data": ["ep"]}],
                         data=[], sort=None, title="EpochTable", **kwargs)
        connect(event="ready", sender=self, func=lambda *a: self._on_ready(), last=True)

    def _on_ready(self):
        # tablejs selects a row by looking up the integer in its first cell, which here is
        # the unit id, not the row id, so a click raised "Cannot read property 'values' of
        # undefined". Rows are read-only: swallow clicks on the body (header sorting and
        # the filter box still work).
        self.eval_js("document.getElementById('table').addEventListener('click', "
                     "function (e) { if (e.target.closest('tbody')) e.stopPropagation(); }, "
                     "true);")
        self._flush()

    def _init_table(self, **kwargs):
        # Epoch colours on the epoch cell, keyed on a data-ep row attribute (a data attribute
        # cannot share its name with a column). Must be added before the page is built.
        self.builder.add_style("\n".join(
            f'#table tr[data-ep="e{k}"] td.epoch {{ background-color: rgb({r * 255:.0f},'
            f'{g * 255:.0f},{b * 255:.0f}); color: #000 !important; }}'
            for k, (r, g, b) in enumerate(EPOCH_COLORS)))
        super()._init_table(**kwargs)

    def show_rows(self, rows):
        self._pending = rows
        if self.is_ready():
            self._flush()

    def _flush(self):
        # tablejs keys rows on the integer in their first cell, which repeats here (one unit,
        # several epochs), so its removeAll() leaves rows behind. ListJS's clear() does not.
        if self._pending is not None:
            self.eval_js(f"table.clear(); table.add_({json.dumps(self._pending)});")
            self._pending = None


# --------------------------------------------------------------------------- #
# Plugin
# --------------------------------------------------------------------------- #
class EpochDriftPlugin(IPlugin):
    def attach_to_controller(self, controller):
        model = controller.model
        dir_path = Path(controller.dir_path)
        duration = float(model.duration)
        epochs, source = load_epochs(dir_path, duration, sample_rate=float(model.sample_rate))
        n_ep = len(epochs)
        gap_s = uncovered_s(epochs, duration)
        if gap_s > 0:
            source += f"; {gap_s:.0f} s outside any epoch"
        logger.info("epoch_drift: %d epochs from %s: %s", n_ep, source,
                    ", ".join(f"e{k} {a:.1f}-{b:.1f} s" for k, (a, b) in enumerate(epochs)))
        self.controller, self.epochs = controller, epochs
        controller.epoch_drift = self          # for tests and the IPython view
        times = model.spike_times
        amps = model.amplitudes
        pos = getattr(model, "spike_attributes", {}).get("positions")
        ys = None if pos is None else np.asarray(pos)[:, 1]

        def spikes(cid):
            return controller.supervisor.clustering.spikes_per_cluster[cid]

        # Cluster ids are never reused by phy (merges/splits make new ids), so caching by id
        # is safe.
        stats_cache = {}

        def stats(cid):
            if cid not in stats_cache:
                s = spikes(cid)
                stats_cache[cid] = epoch_stats(
                    times[s], None if amps is None else amps[s],
                    None if ys is None else ys[s], epochs, duration)
            return stats_cache[cid]

        if n_ep > 1 and CLUSTER_COLUMNS:
            for e in range(n_ep):
                controller.cluster_metrics[f"fr_e{e}"] = lambda c, e=e: _r(stats(c)[e].fr, 2)
            for e in range(n_ep):
                controller.cluster_metrics[f"amp_e{e}"] = lambda c, e=e: _r(stats(c)[e].amp, 1)
            if ys is not None:
                for e in range(n_ep):
                    controller.cluster_metrics[f"dy_e{e}"] = lambda c, e=e: _r(stats(c)[e].dy, 1)

            def fr_minmax(c):
                fr = [s.fr for s in stats(c)]
                return _r(min(fr) / max(fr), 3) if max(fr) > 0 else None
            controller.cluster_metrics["fr_minmax"] = fr_minmax

            def epoch_label(c):
                """Epochs holding a real share of the cluster's spikes: 'all', 'e1', 'e0+e2'.
                Stray spikes do not count (fewer than MIN_SPIKES, or under EPOCH_SHARE of
                the cluster), so an epoch piece from Split by epoch reads as its epoch."""
                st = stats(c)
                total = sum(x.n for x in st)
                on = [e for e, x in enumerate(st)
                      if x.n >= MIN_SPIKES and total and x.n / total >= EPOCH_SHARE]
                if len(on) == n_ep:
                    return "all"
                return "+".join(f"e{e}" for e in on) or "-"
            controller.cluster_metrics["epoch"] = epoch_label

        # Per-epoch mean waveforms (raw data reads; cached per cluster and filter).
        wave_cache = {}

        def epoch_waveforms(cid):
            key = (cid, controller.raw_data_filter.current)
            if key in wave_cache:
                return wave_cache[key]
            s = spikes(cid)
            k = epoch_index(times[s], epochs, duration)
            channel_ids = controller.get_best_channels(cid)
            rng = np.random.default_rng(cid)
            bunchs, means, ns = [], [], []
            for e in range(n_ep):
                se = s[k == e]
                if len(se) > N_WAVE:
                    se = np.sort(rng.choice(se, N_WAVE, replace=False))
                data = None
                if len(se) >= MIN_SPIKES:
                    # The padded_waveforms plugin, if enabled, filters with context around
                    # the snippet. phy's own way flares at the edges on wideband (NP2.0) data.
                    padded = getattr(controller, "filtered_waveforms", None)
                    if padded is not None:
                        data = padded(se, channel_ids)
                    else:
                        data = model.get_waveforms(se, channel_ids)
                        if data is not None and data.size:
                            data = data - np.median(data, axis=1)[:, np.newaxis, :]
                            data = controller.raw_data_filter.apply(data, axis=1)
                if data is not None and data.size:
                    mean = data.mean(axis=0)
                else:
                    data = mean = None
                means.append(mean)
                ns.append(int((k == e).sum()))
                bunchs.append(Bunch(
                    data=(np.zeros((1, model.n_samples_waveforms, len(channel_ids)))
                          if mean is None else mean[np.newaxis]),
                    channel_ids=channel_ids,
                    channel_labels=controller._get_channel_labels(channel_ids),
                    channel_positions=model.channel_positions[channel_ids],
                    spikes=data,            # (n_spikes, n_samples, n_channels) or None
                    alpha=1.))
            ok = [i for i, m in enumerate(means) if m is not None]
            corr = [None] * n_ep
            # Peak-to-peak of the epoch mean on the unit's best channel (raw data units): the
            # amplitude change that wfcorr, being scale-free, does not see.
            ptp = [None if m is None else _r(float(np.ptp(m[:, 0])), 0) for m in means]
            if len(ok) >= 1:
                w = np.array([ns[i] for i in ok], float)
                grand = np.tensordot(w / w.sum(), np.stack([means[i] for i in ok]), axes=1)
                for i in ok:
                    corr[i] = _r(np.corrcoef(means[i].ravel(), grand.ravel())[0, 1], 3)
            out = Bunch(epochs=bunchs, corr=corr, ptp=ptp)
            wave_cache[key] = out
            return out

        self.stats, self.epoch_waveforms = stats, epoch_waveforms

        def create_epoch_waveform_view():
            v = EpochWaveformView(epoch_waveforms=epoch_waveforms,
                                  sample_rate=model.sample_rate)
            v.ex_status = f"{n_ep} epochs ({source})"
            return v

        controller.view_creator["EpochWaveformView"] = create_epoch_waveform_view
        controller.at_least_one_view("EpochWaveformView")

        def table_rows(cluster_ids):
            rows = []
            for cid in cluster_ids[:4]:
                st, wf = stats(cid), epoch_waveforms(cid)
                for e, s in enumerate(st):
                    rows.append(dict(id=cid * 100 + e, unit=int(cid), epoch=f"e{e}", ep=f"e{e}",
                                     n_spikes=s.n, fr=_r(s.fr, 2), amp=_r(s.amp, 1),
                                     ptp=wf.ptp[e], dy=_r(s.dy, 1), wfcorr=wf.corr[e]))
            return rows

        @connect
        def on_gui_ready(sender, gui):
            if sender is not controller:
                return
            table = EpochTable()
            gui.add_view(table, position="left")
            self.table = table

            @connect(sender=controller.supervisor)
            def on_select(sender, cluster_ids, **kwargs):
                if cluster_ids:
                    table.show_rows(table_rows(list(cluster_ids)))

            sup = controller.supervisor
            sup.actions.separator()

            def split_and_select(spike_ids, rel):
                # Go through phy's task queue, as its own split action does, so that phy
                # selects the new clusters afterwards (highlighted in the cluster view, all
                # views showing them) and the split sits in the undo history like any other.
                # Calling sup.split() directly skipped that, leaving nothing selected.
                before = set(sup.clustering.cluster_ids)
                sup.task_logger.enqueue(sup, "split", spike_ids, rel)
                sup.task_logger.process()
                # Selecting does not scroll the cluster view; bring the pieces into sight.
                for cid in sorted(set(sup.clustering.cluster_ids) - before):
                    sup.cluster_view.scroll_to(cid)

            @sup.actions.add(menu="&Edit", name="split_by_epoch")
            def split_by_epoch():
                """Split the selected unit into one cluster per drift epoch (spikes outside
                every epoch, if any, become one more cluster)."""
                cids = sup.selected
                if len(cids) != 1:
                    logger.warning("Split by epoch: select exactly one cluster.")
                    return
                s = spikes(cids[0])
                k = epoch_index(times[s], epochs, duration)
                if len(np.unique(k)) < 2:
                    logger.warning("Split by epoch: all spikes are in one epoch.")
                    return
                split_and_select(s.astype(np.int64), k + 1)

            def make_split_off(e):
                def split_off():
                    cids = sup.selected
                    if len(cids) != 1:
                        logger.warning("Split off epoch: select exactly one cluster.")
                        return
                    s = spikes(cids[0])
                    se = s[epoch_index(times[s], epochs, duration) == e]
                    if len(se) == 0 or len(se) == len(s):
                        logger.warning("Split off e%d: nothing to split.", e)
                        return
                    split_and_select(se.astype(np.int64), 0)
                split_off.__doc__ = f"Split epoch e{e} of the selected unit off into its own cluster."
                return split_off

            for e in range(n_ep):
                sup.actions.add(make_split_off(e), menu="&Edit", name=f"split_off_epoch_e{e}")

            @sup.actions.add(menu="&Edit", name="write_epochs_tsv")
            def write_epochs():
                """Write the current epochs to epochs.tsv beside the sort (edit it, then reopen phy)."""
                p = dir_path / "epochs.tsv"
                write_epochs_tsv(p, epochs, sample_rate=float(model.sample_rate))
                logger.info("epoch_drift: wrote %s", p)
