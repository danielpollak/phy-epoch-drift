# epoch_drift: a phy plugin for curating units epoch by epoch

A long recording sorted as one Kilosort run is often several drift epochs, separated by probe movements such as a new day or a re-insertion. A unit can be clean for most of the session and fall apart in one epoch. Phy's whole-session waveform hides that, so the unit gets labelled MUA or noise, or labelled good with a bad stretch included.

This plugin splits the session at the steps in Kilosort's own drift estimate and shows every unit per epoch.

## What it adds

**ClusterView columns** (one row per unit, as usual; all sortable). **Off by default** since 2026-11-28: set `CLUSTER_COLUMNS = True` at the top of `epoch_drift.py`, or start phy with `EPOCH_DRIFT_COLUMNS=1` in the environment, to show them. The views below are not affected.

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
  - On wideband recordings (Neuropixels 2.0), phy's filtering makes the snippet edges flare. Enable the `padded_waveforms` plugin alongside this one, and these waveforms use its filtering instead.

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

## Does it help? Four recordings, before and after

Four Kilosort 4 sorts were curated again from the raw Kilosort output with this plugin, splitting units by epoch where needed. Each is compared with the labels the same sort had before.

All the tables count clusters of each label among those present in each epoch. Present uses the same rule as the `epoch` column: at least 10 spikes in the epoch, and at least 1% of the cluster's spikes.

**Good units per epoch, before -> after:**

| recording | before was | e0 | e1 | e2 | e3 |
|---|---|---|---|---|---|
| SC80 | Kilosort's own labels (never curated) | 114 -> 228 (2.0x) | 102 -> 230 (2.3x) | 119 -> 200 (1.7x) | 156 -> 271 (1.7x) |
| SC81 | phy alone | 65 -> 124 (1.9x) | 52 -> 103 (2.0x) | 34 -> 74 (2.2x) | |
| SC83 | phy alone, unknown curator | 94 -> 160 (1.7x) | 38 -> 115 (3.0x) | 49 -> 131 (2.7x) | |
| SC84 | phy alone | 27 -> 41 (1.5x) | 31 -> 61 (2.0x) | 34 -> 66 (1.9x) | |

In every epoch of every recording, the count of good units went up, by 1.5x to 3.0x. The SC80 gain is against a weaker baseline than the other three: Kilosort labels clusters only good or mua, never noise.

**Why the before labels differ in kind:**
- **SC80:** the NAS copy had an empty `cluster_group.tsv`, so the analysis pipeline fell back to Kilosort's `KSLabel`. Its session data used all 182 Kilosort-good clusters in every epoch, including ones that barely fire there.
- **SC81:** curated in phy without the plugin (saved 2026-11-24).
- **SC83:** a curation of unknown origin, found on the NAS (saved 2026-11-29) and overwritten by the new one. A backup copy is kept. The pipeline's SC83 session data predates it; it used 88 good units, from an earlier curation.
- **SC84:** curated in phy without the plugin (saved 2026-03-09).

**The epochs used to count:**
- **SC80 and SC83:** the subject YAML's `drift_epochs`, converted to seconds by `mouse-hunt/pipeline/processing/drift_epochs.py`.
  - SC80 was also curated on these epochs.
  - SC83 was curated on the epochs the plugin found in Kilosort's drift estimate, because it had no `epochs.tsv` yet.
- **SC81:** the drift steps Kilosort found. They are also what it was curated on.
- **SC84:** a hand-made `epochs.tsv`, which it was also curated on.

The counts come from `python docs/count_labels_per_epoch.py AFTER_DIR BEFORE_DIR`.

### SC80 (Kilosort labels -> curated, 2026-12-07)

| epoch | label | before | after | change |
|---|---|---|---|---|
| e0 (0-856 s) | good | 114 | 228 | **+114** |
| | mua | 313 | 66 | -247 |
| | noise | 0 | 169 | +169 |
| e1 (856-2657 s) | good | 102 | 230 | **+128** |
| | mua | 280 | 53 | -227 |
| | noise | 0 | 135 | +135 |
| e2 (2657-3990 s) | good | 119 | 200 | **+81** |
| | mua | 298 | 57 | -241 |
| | noise | 0 | 313 | +313 |
| e3 (3990-9511 s) | good | 156 | 271 | **+115** |
| | mua | 345 | 72 | -273 |
| | noise | 0 | 243 | +243 |

Whole session: 182 good before, 293 after. 6 clusters are unlabelled after.

### SC83 (unknown curation -> curated, 2026-12-03)

| epoch | label | before | after | change |
|---|---|---|---|---|
| e0 (0-1414 s) | good | 94 | 160 | **+66** |
| | mua | 95 | 63 | -32 |
| | noise | 329 | 140 | -189 |
| e1 (1414-2642 s) | good | 38 | 115 | **+77** |
| | mua | 53 | 60 | +7 |
| | noise | 178 | 103 | -75 |
| e2 (2642-4538 s) | good | 49 | 131 | **+82** |
| | mua | 63 | 65 | +2 |
| | noise | 196 | 123 | -73 |

Whole session: 108 good before, 180 after. 13 clusters were unlabelled before; none are after.

### SC84 (phy alone -> curated, 2026-12-04)

| epoch | label | before | after | change |
|---|---|---|---|---|
| e0 (0-70 s) | good | 27 | 41 | **+14** |
| | mua | 24 | 14 | -10 |
| | noise | 70 | 58 | -12 |
| e1 (70-963 s) | good | 31 | 61 | **+30** |
| | mua | 49 | 21 | -28 |
| | noise | 160 | 149 | -11 |
| e2 (963-2843 s) | good | 34 | 66 | **+32** |
| | mua | 61 | 26 | -35 |
| | noise | 191 | 177 | -14 |

Whole session: 48 good before, 87 after. Unlike SC81 and SC83, most of the gain came from clusters previously labelled mua, not noise.

### SC81 (phy alone -> curated, 2026-11-29)

| epoch | label | before | after | change |
|---|---|---|---|---|
| e0 (0-1632 s) | good | 65 | 124 | **+59** |
| | mua | 42 | 73 | +31 |
| | noise | 182 | 94 | -88 |
| e1 (1632-3122 s) | good | 52 | 103 | **+51** |
| | mua | 42 | 80 | +38 |
| | noise | 170 | 85 | -85 |
| e2 (3122-3630 s) | good | 34 | 74 | **+40** |
| | mua | 38 | 81 | +43 |
| | noise | 161 | 83 | -78 |

Good units per epoch roughly doubled (1.9x, 2.0x, 2.2x), and most of the gain came from clusters previously labelled noise. 4 clusters were left unlabelled before; none are after.

**Compare per epoch, not across the whole session.** Split by epoch turns one neuron into one cluster per epoch, so whole-session cluster counts overstate how many neurons there are: 74 good before, 142 after. Within a single epoch, an epoch-split neuron counts once. An ordinary split that leaves both halves good still counts twice.

**Example unit.** Kilosort cluster 130 was labelled noise before. After, it was split into its three epochs, and each piece was labelled good.

![SC81 cluster 130: whole-session vs per-epoch waveforms](docs/sc81_unit130.png)

**What the figure shows:**
- **Per-epoch panels:** 100 random spikes from each epoch, read from the raw data and high-passed at 150 Hz as phy does. Each epoch has a clean, consistent waveform.
- **The unit moves:** its peak sits at 1380 µm in e0, then 1460 µm in e1 and 1480 µm in e2. That is about 100 µm across the two drift steps.
- **Whole-session panel:** this is what phy's WaveformView samples. Three quarters of the spikes come from e0, so the mean looks like e0's waveform, blurred over 8 channel rows.
- **Peak amplitude:** the whole-session mean peaks at 79 µV, below every epoch's own peak (94, 108 and 113 µV). The coloured lines are the per-epoch means.
- **Likely why it was labelled noise:** the reason wasn't recorded. A waveform spread over many rows with a weak peak is the probable one. Amplitude and feature views that jump at each epoch boundary may also have contributed.

To draw the figure:

```bash
python docs/make_readme_figure.py KS_DIR 373 374 375 --out docs/sc81_unit130.png
```

Pass the cluster ids of the unit's pieces in the curated sort.

## Install

Requires phy 2.0b6; nothing else is installed. Add these two lines to `~/.phy/phy_config.py`:

```python
c.Plugins.dirs += [r'C:\path\to\phy-epoch-drift']      # this folder, or the folder holding it
c.TemplateGUI.plugins = ['EpochDriftPlugin']
```

Phy scans plugin folders recursively and skips folders with `test` in the name, which is why the tests live in `tests/`.

## Tests

```bash
python tests/test_epoch_drift.py                 # epoch detection, stats, epochs.tsv
python tests/test_epoch_drift.py --gui COPY_OF_KS_DIR
```

**What `--gui` does:**
- Opens phy on the sort and checks the columns, the views' per-epoch data, the EpochTable rows and colours, and Split by epoch with undo.
- Closes without saving, and checks that `cluster_group.tsv` and `spike_clusters.npy` were not touched.

**Before running it:**
- **Point it at a copy of the sort.** Phy writes its `.phy/` cache into whatever folder it opens. You can leave out `pc_features.npy` when copying.
- **Expect a real phy window.** The check opens one for about a minute, because phy's cluster view (QtWebEngine) crashes under Qt's offscreen platform.

## License

[MIT](LICENSE)
