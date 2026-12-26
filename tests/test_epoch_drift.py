"""Tests for epoch_drift.

    python tests/test_epoch_drift.py                  # unit tests only
    python tests/test_epoch_drift.py --gui KS_DIR      # + GUI check on a sort (SC81's epochs)
    python tests/test_epoch_drift.py --gui-gaps KS_DIR # + GUI check of an epochs.tsv with gaps

The GUI check opens phy on KS_DIR, exercises the views and the split actions, undoes them,
and closes without saving. It opens a real phy window (QtWebEngine crashes offscreen). Point it at a COPY of a sort: phy writes its .phy/ cache and
state.json into the folder it opens. Screenshots go to a temp dir.
"""
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
os.environ["EPOCH_DRIFT_COLUMNS"] = "1"   # the GUI check asserts the per-epoch columns exist
import epoch_drift as E  # noqa: E402


def test_detect_synthetic():
    d = np.r_[np.zeros(100), np.full(50, -60.0), np.full(80, -78.0)] + np.random.default_rng(0).normal(0, 1, 230)
    ep = E.detect_epochs(d[:, None], batch_s=2.0, duration=460.0)
    assert ep == [(0.0, 200.0), (200.0, 300.0), (300.0, 460.0)], ep


def test_short_epoch_merged():
    d = np.r_[np.zeros(100), np.full(10, -30.0), np.full(100, -60.0)]   # 20 s middle epoch
    ep = E.detect_epochs(d, batch_s=2.0, duration=420.0)
    assert len(ep) == 2 and ep[0][0] == 0 and ep[-1][1] == 420.0, ep


def test_no_steps_one_epoch():
    assert E.detect_epochs(np.zeros(50), 2.0, 100.0) == [(0.0, 100.0)]


def test_tsv_roundtrip_and_override():
    with tempfile.TemporaryDirectory() as t:
        E.write_epochs_tsv(Path(t) / "epochs.tsv", [(0, 10.5), (10.5, 30)])
        ep, src = E.load_epochs(t, duration=30)
        assert src == "epochs.tsv" and ep == [(0.0, 10.5), (10.5, 30.0)]


def test_tsv_sample_columns_are_exact_and_preferred():
    fs = 30000.0
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / "epochs.tsv"
        # start_s is deliberately wrong: the sample columns must win when fs is known.
        p.write_text("start_s\tend_s\tlabel\tstart_sample\tend_sample\n"
                     "0\t1.000\ta\t0\t30017\n9\t2.000\tb\t30017\t60000\n")
        assert E.read_epochs_tsv(p, fs) == [(0.0, 30017 / fs), (30017 / fs, 2.0)]
        # Without a rate, start_s/end_s are read, and here they overlap: rejected.
        try:
            E.read_epochs_tsv(p)
            raise AssertionError("overlapping start_s/end_s accepted")
        except ValueError:
            pass
        # params.py supplies the rate when load_epochs is not given one.
        (Path(t) / "params.py").write_text("sample_rate = 30000.\nn_channels_dat = 4\n")
        ep, _ = E.load_epochs(t, duration=2.0)
        assert ep[0][1] == 30017 / fs
        # A spike on the boundary sample belongs to the second epoch, one before it to the first.
        assert E.epoch_index([30016 / fs, 30017 / fs], ep).tolist() == [0, 1]
        E.write_epochs_tsv(p, ep, sample_rate=fs, labels=["a", "b"])
        assert E.read_epochs_tsv(p, fs) == ep
        assert "30017" in p.read_text()


def test_tsv_gaps_allowed_overlaps_rejected():
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / "epochs.tsv"
        E.write_epochs_tsv(p, [(10, 20), (30, 40)])
        ep = E.read_epochs_tsv(p)
        assert ep == [(10.0, 20.0), (30.0, 40.0)]
        assert E.uncovered_s(ep, 50.0) == 30.0
        idx = E.epoch_index([5, 15, 25, 35, 40, 45], ep, duration=50.0).tolist()
        assert idx == [-1, 0, -1, 1, -1, -1], idx     # 40 is the start of the trailing gap
        st = E.epoch_stats(np.array([5., 15, 25, 35]), None, None, ep, duration=50.0)
        assert [s.n for s in st] == [1, 1]
        for bad in ([(0, 20), (15, 40)], [(5, 5)]):
            E.write_epochs_tsv(p, bad)
            try:
                E.read_epochs_tsv(p)
            except ValueError:
                continue
            raise AssertionError(f"{bad} was accepted")


def test_epoch_stats_match_histogram():
    rng = np.random.default_rng(1)
    t = np.sort(rng.uniform(0, 300, 5000))
    epochs = [(0, 100), (100, 250), (250, 300)]
    st = E.epoch_stats(t, rng.uniform(5, 15, t.size), rng.normal(1000, 5, t.size), epochs)
    counts = np.histogram(t, bins=[0, 100, 250, 300])[0]
    assert [s.n for s in st] == counts.tolist()
    assert np.allclose([s.fr for s in st], counts / np.array([100, 150, 50]))
    assert E.epoch_index([300.0], epochs)[0] == 2


def test_sc81_ops(ks_dir):
    ops = np.load(Path(ks_dir) / "ops.npy", allow_pickle=True).item()
    dur = len(ops["dshift"]) * ops["batch_size"] / ops["fs"]
    ep, src = E.load_epochs(ks_dir, dur)
    cuts = [b for _, b in ep[:-1]]
    print("SC81 epochs:", [(round(a), round(b)) for a, b in ep], src)
    assert len(cuts) == 2 and abs(cuts[0] - 1630) <= 2 and abs(cuts[1] - 3120) <= 2, cuts


def render(bunchs, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ch = bunchs[0].channel_ids[:6]
    fig, axes = plt.subplots(len(ch), 1, figsize=(4, 1.2 * len(ch)), sharex=True)
    for i, a in enumerate(axes):
        for e, b in enumerate(bunchs):
            a.plot(b.data[:, :, i].T, color=b.color[:3], alpha=.15, lw=.5)
            a.plot(b.data[:, :, i].mean(0), color=b.color[:3], label=f"e{e}")
        a.set_ylabel(f"ch {ch[i]}", fontsize=7)
    axes[0].legend(fontsize=7, ncol=len(bunchs))
    fig.suptitle(title)
    fig.savefig(path, dpi=90)
    plt.close(fig)


def gui_check(ks_dir):
    from phy.gui.widgets import Barrier
    # Not offscreen: phy's cluster view is a QtWebEngine page, which crashes under Qt's
    # offscreen platform. A phy window opens for the duration of the check.
    from phy.apps.template import TemplateController
    from phy.gui.qt import create_app, run_app  # noqa: F401
    from phy.gui.qt import QApplication
    from phylib.io.model import load_model  # noqa: F401

    out = Path(tempfile.mkdtemp(prefix="epoch_drift_"))
    ks = Path(ks_dir)
    stamp = {f: (ks / f).stat().st_mtime for f in ("cluster_group.tsv", "spike_clusters.npy")}
    create_app()
    from phylib.io.model import load_model as _load
    c = TemplateController(model=_load(ks / "params.py"), dir_path=ks, plugins=["EpochDriftPlugin"], plugin_dirs=[str(HERE.parent)],
                           clear_state=True)
    gui = c.create_gui()
    gui.show()
    app = QApplication.instance()
    for _ in range(50):
        app.processEvents()
    import time
    t0 = time.time()
    while not (c.supervisor.cluster_view.is_ready() and gui.views[-1] is not None) and time.time() - t0 < 120:
        app.processEvents()
    print(f"  cluster view ready={c.supervisor.cluster_view.is_ready()} after {time.time() - t0:.1f}s")
    assert "fr_e0" in c.cluster_metrics and "fr_minmax" in c.cluster_metrics
    sup = c.supervisor

    def select(cid, timeout=60):
        sup.select([cid])
        t1 = time.time()
        while sup.selected != [cid] and time.time() - t1 < timeout:
            app.processEvents()
        for _ in range(300):        # let the views and the epoch table draw
            app.processEvents()
        assert sup.selected == [cid], sup.selected
    good = [cid for cid in sup.clustering.cluster_ids if sup.cluster_meta.get("group", cid) == "good"]
    # The good unit with the most lopsided epoch rates, and one present in every epoch.
    mm = {cid: c.cluster_metrics["fr_minmax"](cid) or 0 for cid in good}
    lop = min(mm, key=lambda k: mm[k])
    even = max(mm, key=lambda k: mm[k])
    print(f"most lopsided good unit {lop}: fr {[c.cluster_metrics[f'fr_e{e}'](lop) for e in range(3)]};"
          f" most even {even}: fr {[c.cluster_metrics[f'fr_e{e}'](even) for e in range(3)]}")
    for cid, name in ((lop, "lopsided"), (even, "even")):
        select(cid)
        wf = c.epoch_drift.epoch_waveforms(cid)
        print(f"  unit {cid} wfcorr per epoch: {wf.corr}")
        assert gui.grab().save(str(out / f"gui_{name}_{cid}.png")), "screenshot failed"
        # The view's data, as it would draw it: one bunch per epoch, epoch colours, and real
        # waveforms exactly in the epochs that have spikes. (OpenGL views cannot be grabbed
        # reliably from a scripted session, so the check is on the data, plus a matplotlib
        # rendering of the same bunches for eyeballing.)
        v = next(v for v in gui.views if v.__class__.__name__ == "EpochWaveformView")
        v.cluster_ids = [cid]
        bunchs = v.get_clusters_data()
        n_ep = len(c.epoch_drift.epochs)
        assert len(bunchs) == n_ep and len({b.color for b in bunchs}) == n_ep
        st = c.epoch_drift.stats(cid)
        for e, b in enumerate(bunchs):
            has = st[e].n >= E.MIN_SPIKES
            assert (np.abs(b.data).max() > 0) == has, (cid, e, st[e].n)
            if has:     # individual spikes by default, up to N_WAVE of them
                assert b.data.shape[0] == min(st[e].n, E.N_WAVE), (cid, e, b.data.shape)
        render(bunchs, out / f"EpochWaveformView_{name}_{cid}.png", f"unit {cid}")
        tab = c.epoch_drift.table
        b = Barrier()
        tab.eval_js("table.items.map(i => i.values().id)", b("ids"))
        b.wait()
        ids = b.result("ids")[0][0]
        assert sorted(ids) == [cid * 100 + e for e in range(3)], ids
        print(f"  epoch table rows for {cid}: {sorted(ids)}")
        b = Barrier()
        tab.eval_js("Array.from(document.querySelectorAll('#table tbody tr')).map(r => "
                    "[r.dataset.ep, getComputedStyle(r.querySelector('td.epoch')).backgroundColor])",
                    b("css"))
        b.wait()
        css = b.result('css')[0][0]
        print(f"  epoch cell colours: {css}")
        assert len({bg for _, bg in css}) == len(css) and all(bg != "rgba(0, 0, 0, 0)" for _, bg in css)
        print(f"  ptp per epoch: {c.epoch_drift.epoch_waveforms(cid).ptp}")
    views = [v.__class__.__name__ for v in gui.views]
    assert "EpochWaveformView" in views and "EpochTable" in views, views

    # Clicking a row in the epoch table must not reach tablejs (it raised a JS TypeError).
    tab = c.epoch_drift.table
    b = Barrier()
    tab.eval_js("(function () { var td = document.querySelector('#table tbody td'); "
                "td.click(); return table.selected().length; })()", b("click"))
    b.wait()
    assert b.result("click")[0][0] == 0
    print("  epoch table: row click swallowed, nothing selected")

    # Keyboard shortcuts: exactly one waveform view owns them, chosen by focus.
    from phy.cluster.views import WaveformView
    from PyQt5.QtTest import QTest
    from phy.gui.qt import Qt
    ev = next(v for v in gui.views if v.__class__.__name__ == "EpochWaveformView")
    wv = next(v for v in gui.views if type(v) is WaveformView)

    def enabled(v):
        return v.actions.get("toggle_waveform_overlap").isEnabled()
    assert enabled(wv) and not enabled(ev), "WaveformView should own the keys at start"
    from phy.gui.qt import QPoint

    def click(v):       # a real mouse press on the view's OpenGL canvas
        gui.activateWindow()
        QTest.mouseClick(v.canvas, Qt.LeftButton, Qt.NoModifier, QPoint(20, 20))
        for _ in range(50):
            app.processEvents()

    def key(v, k):
        QTest.keyClick(v.canvas, k)
        for _ in range(50):
            app.processEvents()

    click(ev)
    assert enabled(ev) and not enabled(wv), "a click on EpochWaveformView should hand it the keys"
    o0, t0 = ev.overlap, ev.waveforms_type
    key(ev, Qt.Key_O)
    key(ev, Qt.Key_W)
    print(f"  click + 'o': overlap {o0} -> {ev.overlap}; 'w': {t0} -> {ev.waveforms_type}")
    assert ev.overlap != o0, "'o' did not reach EpochWaveformView"
    assert ev.waveforms_type != t0, "'w' did not reach EpochWaveformView"
    click(wv)
    assert enabled(wv) and not enabled(ev), "a click on WaveformView should take the keys back"
    w0 = wv.overlap
    key(wv, Qt.Key_O)
    assert wv.overlap != w0 and ev.overlap != o0, "'o' after clicking WaveformView went astray"
    print("  click on WaveformView takes the keys back; 'o' toggles WaveformView only")

    # Split by epoch, then undo.
    before = set(sup.clustering.cluster_ids)
    select(even)
    print("  selected before split:", sup.selected, "| action registered:",
          "split_by_epoch" in sup.actions._actions_dict)
    sup.actions.run("split_by_epoch")
    for _ in range(200):
        app.processEvents()
    sup.block()
    new = set(sup.clustering.cluster_ids) - before
    assert len(new) == 3 and even not in sup.clustering.cluster_ids, new
    # The pieces are selected (highlighted in the cluster view) and labelled by epoch.
    t1 = time.time()
    while set(sup.selected) != new and time.time() - t1 < 30:
        app.processEvents()
    b = Barrier()
    sup.cluster_view.get_selected(b("sel"))
    b.wait()
    highlighted = b.result("sel")[0][0]
    labels = {cid: c.cluster_metrics["epoch"](cid) for cid in sorted(new)}
    print(f"split by epoch: {even} ('{c.cluster_metrics['epoch'](even)}') -> {labels};"
          f" selected {sup.selected}, highlighted in cluster view {highlighted}")
    assert set(sup.selected) == new and set(highlighted) == new
    b = Barrier()
    sup.cluster_view.eval_js(f"table._elementIsVisible(table._getRow({max(new)}))", b("vis"))
    b.wait()
    print(f"  pieces scrolled into view: {b.result('vis')[0][0]}")
    assert b.result("vis")[0][0]
    assert sorted(labels.values()) == ["e0", "e1", "e2"]
    assert c.cluster_metrics["epoch"](even) == "all" and c.cluster_metrics["epoch"](lop) == "e1"
    sup.undo()
    sup.block()
    assert set(sup.clustering.cluster_ids) == before
    print("  undo restored it")

    # Close without saving. The undone split still counts as history, so tell phy there is
    # nothing to save; otherwise close() opens a modal "Save?" dialog and the check hangs.
    sup._is_dirty = False
    gui.close()
    for f, t in stamp.items():
        assert (ks / f).stat().st_mtime == t, f"{f} was modified"
    print("closed without saving; cluster files untouched. screenshots:", out)


def _open_phy(ks):
    """Open phy on ks with only this plugin; -> (controller, gui, app, select)."""
    import time
    from phy.apps.template import TemplateController
    from phy.gui.qt import QApplication, create_app
    from phylib.io.model import load_model
    create_app()
    c = TemplateController(model=load_model(ks / "params.py"), dir_path=ks,
                           plugins=["EpochDriftPlugin"], plugin_dirs=[str(HERE.parent)],
                           clear_state=True)
    gui = c.create_gui()
    gui.show()
    app = QApplication.instance()
    t0 = time.time()
    while not c.supervisor.cluster_view.is_ready() and time.time() - t0 < 120:
        app.processEvents()

    def select(cid, timeout=60):
        c.supervisor.select([cid])
        t1 = time.time()
        while c.supervisor.selected != [cid] and time.time() - t1 < timeout:
            app.processEvents()
        for _ in range(300):
            app.processEvents()
        assert c.supervisor.selected == [cid], c.supervisor.selected
    return c, gui, app, select


def gui_gap_check(ks_dir):
    """On a sort whose epochs.tsv has sample columns and leaves gaps: every spike's epoch
    matches an integer comparison of its sample with the boundaries, the views and table
    show only the epochs, and Split by epoch gives the gap spikes a cluster of their own.
    Closes without saving."""
    import csv
    from phy.gui.widgets import Barrier
    ks = Path(ks_dir)
    out = Path(tempfile.mkdtemp(prefix="epoch_drift_gaps_"))
    stamp = {f: (ks / f).stat().st_mtime for f in ("cluster_group.tsv", "spike_clusters.npy")}
    with open(ks / "epochs.tsv", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    bounds = [(int(r["start_sample"]), int(r["end_sample"])) for r in rows]

    c, gui, app, select = _open_phy(ks)
    m, ed, sup = c.model, c.epoch_drift, c.supervisor
    fs, duration = float(m.sample_rate), float(m.duration)
    assert ed.epochs == [(a / fs, b / fs) for a, b in bounds], ed.epochs
    print(f"  epochs from epochs.tsv, exact: {bounds}")

    # Every spike, by integer sample comparison vs the plugin's epoch_index on seconds.
    ss = np.asarray(m.spike_samples, np.int64)
    want = np.full(ss.shape, -1)
    for k, (a, b) in enumerate(bounds):
        want[(ss >= a) & (ss < b)] = k
    got = E.epoch_index(m.spike_times, ed.epochs, duration)
    assert np.array_equal(got, want), int((got != want).sum())
    print(f"  {ss.size} spikes: epoch_index == integer sample test; "
          f"{int((want < 0).sum())} spikes outside every epoch")
    v = next(v for v in gui.views if v.__class__.__name__ == "EpochWaveformView")
    assert "outside any epoch" in v.ex_status, v.ex_status
    print(f"  status bar: {v.ex_status}")

    # A good unit with spikes in a gap and in at least two epochs.
    spc = sup.clustering.spikes_per_cluster
    good = [cid for cid in sup.clustering.cluster_ids
            if sup.cluster_meta.get("group", cid) == "good"]

    def score(cid):
        k = want[spc[cid]]
        n_in = [(k == e).sum() for e in range(len(bounds))]
        ok = sum(n >= E.MIN_SPIKES for n in n_in) >= 2 and (k < 0).sum() >= E.MIN_SPIKES
        return (k < 0).sum() if ok else -1
    # The unit with the most gap spikes, among those small enough to split quickly (phy
    # redraws every view for the new pieces, reading their waveforms from the raw data).
    small = [cid for cid in good if len(spc[cid]) <= 20000] or good
    cid = max(small, key=score)
    assert score(cid) > 0, "no good unit with spikes in a gap and in two epochs"
    k = want[spc[cid]]
    select(cid)
    st = ed.stats(cid)
    assert [s.n for s in st] == [int((k == e).sum()) for e in range(len(bounds))]
    v.cluster_ids = [cid]
    assert len(v.get_clusters_data()) == len(bounds)
    tab = ed.table
    b = Barrier()
    tab.eval_js("table.items.map(i => i.values().id)", b("ids"))
    b.wait()
    assert sorted(b.result("ids")[0][0]) == [cid * 100 + e for e in range(len(bounds))]
    print(f"  unit {cid}: per epoch n {[s.n for s in st]}, {int((k < 0).sum())} in gaps "
          f"(left out of stats, waveforms and table)")
    assert gui.grab().save(str(out / f"gui_unit{cid}.png"))
    render(v.get_clusters_data(), out / f"EpochWaveformView_unit{cid}.png", f"unit {cid}")

    before = set(sup.clustering.cluster_ids)
    sup.actions.run("split_by_epoch")
    import time
    t0 = time.time()
    while set(sup.clustering.cluster_ids) == before and time.time() - t0 < 300:
        app.processEvents()
    new = sorted(set(sup.clustering.cluster_ids) - before)
    # Let phy select the pieces and finish redrawing every view before undoing: an undo
    # while the views are still loading the pieces' waveforms crashed Qt (0xC0000409).
    t0 = time.time()
    while sorted(sup.selected) != new and time.time() - t0 < 60:
        app.processEvents()
    sup.block()
    for _ in range(1000):
        app.processEvents()
    pieces = {n: set(np.unique(want[spc[n]]).tolist()) for n in new}
    assert len(new) == len(np.unique(k)) and all(len(p) == 1 for p in pieces.values()), pieces
    assert {-1} in pieces.values()
    print(f"  split by epoch: {cid} -> {len(new)} clusters, one per epoch plus one for the gaps")
    sup.undo()
    sup.block()
    assert set(sup.clustering.cluster_ids) == before
    print("  undo restored it", flush=True)
    sup._is_dirty = False
    gui.close()
    for f, t in stamp.items():
        assert (ks / f).stat().st_mtime == t, f"{f} was modified"
    print("closed without saving; cluster files untouched. screenshots:", out)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and fn.__code__.co_argcount == 0:
            fn()
            print("ok ", name)
    if "--gui" in sys.argv:
        ks_dir = sys.argv[sys.argv.index("--gui") + 1]
        test_sc81_ops(ks_dir)
        print("ok  test_sc81_ops")
        gui_check(ks_dir)
    if "--gui-gaps" in sys.argv:
        gui_gap_check(sys.argv[sys.argv.index("--gui-gaps") + 1])
