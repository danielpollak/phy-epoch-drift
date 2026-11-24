# epoch_drift: a phy plugin for curating units epoch by epoch

A long recording sorted as one Kilosort run is often several drift epochs, separated by probe movements such as a new day or a re-insertion. A unit can be clean for most of the session and fall apart in one epoch. Phy's whole-session waveform hides that, so the unit gets labelled MUA or noise, or labelled good with a bad stretch included.

This plugin splits the session at the steps in Kilosort's own drift estimate and shows every unit per epoch.

## What it adds

**ClusterView columns** (one row per unit, as usual; all sortable):

| column | meaning |
|---|---|
| `epoch` | which epochs the cluster has spikes in: `all`, `e1`, `e0+e2`. Stray spikes don't count (fewer than 10, or under 1% of the cluster). Pieces from Split by epoch read as their epoch |
| `fr_e0`, `fr_e1`, ... | firing rate (Hz) in each epoch |
| `amp_e0`, ... | median Kilosort template amplitude in each epoch |
| `dy_e0`, ... | median spike depth in that epoch minus the unit's whole-session median (µm, from `spike_positions.npy`) |
| `fr_minmax` | min / max of the per-epoch rates. Sort ascending to find units that vanish in some epoch |

**EpochWaveformView** (a dock; open more from View > Add view) shows the selected unit's waveforms in each epoch, coloured by epoch:
- **Layout:** epochs sit side by side; `o` overlays them.
- **Waveform type:** individual spikes by default; `w` or `m` switches to the per-epoch means and back.
- **Data:** up to 100 spikes per epoch, read from the raw data with phy's current filter.

**Keyboard shortcuts.** EpochWaveformView uses the same keys as WaveformView (`o`, `w`, `m`, ctrl+arrows, ...). Qt cannot give two views one key, so the keys go to whichever of the two you clicked in last. WaveformView has them when phy opens. Clicking a waveform view hands it the keys: plain clicks pass through to phy as usual.

**EpochTable** (a dock) has one row per (selected unit, epoch), always grouped by unit whatever the ClusterView sort. It shows up to 4 selected units. Columns:

| column | meaning |
|---|---|
| `n_spikes`, `fr`, `amp`, `dy` | as in the ClusterView columns above |
| `ptp` | peak-to-peak of that epoch's mean waveform on the unit's best channel (raw units) |
| `wfcorr` | that epoch's mean waveform correlated with the whole-session mean. It measures shape only, so read it next to `ptp` |

**Edit menu actions** (undoable with Ctrl+Z):
- **Split by epoch:** one cluster per epoch.
- **Split off epoch eK:** detach one epoch into its own cluster.
- **Write epochs.tsv:** see Epochs below.

After a split, the new pieces are selected, so they're highlighted in ClusterView, scrolled into view, and shown in every view. Label them good, MUA or noise as usual (one at a time, or several selected together), and merge pieces back with `g` if they belong together.

## Epochs

1. **If the sort folder has `epochs.tsv`** (tab-separated `start_s`, `end_s`, `label`), those epochs are used.
2. **Otherwise**, the plugin reads `ops.npy`, averages `dshift` over blocks, and cuts wherever the drift jumps by at least `STEP_UM` (10 µm) between consecutive batches.
   - Epochs shorter than `MIN_EPOCH_S` (60 s) are merged into a neighbour.
   - Both constants are at the top of `epoch_drift.py`.
3. **With no drift estimate**, the whole recording is one epoch.

Phy's status bar for EpochWaveformView names the source of the epochs. The epochs are also logged to the console.

**Example (SC81):** 3 epochs, 0–1632 s, 1632–3122 s and 3122–3630 s. They come from drift steps of 60 µm and 18 µm, which are the recording-day boundaries. The next-largest steps are 4 µm.

**Nothing is written into the sort folder** unless you choose Edit > Write epochs.tsv. That action writes the current epochs there, so you can edit the boundaries and reopen phy.

## Install

Requires phy 2.0b6 (the `phy3` env); nothing extra is installed. Add these two lines to `~/.phy/phy_config.py`:

```python
c.Plugins.dirs += [r'C:\Users\dan\Documents\phy_plugins']
c.TemplateGUI.plugins = ['EpochDriftPlugin']
```

Phy scans plugin folders recursively and skips folders with `test` in the name, which is why the tests live in `tests/`.

## Tests

```bash
conda activate phy3
python tests/test_epoch_drift.py                 # epoch detection, stats, epochs.tsv
python tests/test_epoch_drift.py --gui COPY_OF_KS_DIR
```

**What `--gui` does:**
- Opens phy on the sort and checks the columns, the views' per-epoch data, the EpochTable rows and colours, and Split by epoch with undo.
- Closes without saving, and checks that `cluster_group.tsv` and `spike_clusters.npy` were not touched.

**Before running it:**
- **Point it at a copy of the sort.** Phy writes its `.phy/` cache into whatever folder it opens. You can leave out `pc_features.npy` when copying.
- **Expect a real phy window.** The check opens one for about a minute, because phy's cluster view (QtWebEngine) crashes under Qt's offscreen platform.
