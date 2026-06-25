"""
step3_extract_pulse.py
======================
Extract the average digi pulse shape from the CaloSamplesAnalyzer TTree
(debugcalosamples.root produced by step2_digi_cfg.py) and compare it to
shape 207 from hcal_pulse_shapes.py.

Produces:
  ../pulse_shape_fitting/outputs/avg_digi_vs_207.pdf
  ../pulse_shape_fitting/outputs/avg_digi_vs_207.png
  ../pulse_shape_fitting/outputs/avg_digi_pulse.npy  (saved array for further use)

Usage:
  cd /afs/cern.ch/work/p/ptiwari/public/hcal/CMSSW_17_0_0_pre2/src/digi_pulse_extraction
  python3 step3_extract_pulse.py

Requires: uproot, numpy, matplotlib (available in the CMSSW python environment
or via: pip install --user uproot numpy matplotlib)
"""

import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# --- locate hcal_pulse_shapes.py ---
SCRIPT_DIR   = os.path.dirname(os.path.abspath(__file__))
STUDY_DIR    = os.path.join(SCRIPT_DIR, '..', 'pulse_shape_fitting')
OUTPUT_DIR   = os.path.join(STUDY_DIR, 'outputs')
INPUT_ROOT   = os.path.join(OUTPUT_DIR, 'debugcalosamples.root')

sys.path.insert(0, STUDY_DIR)
from hcal_pulse_shapes import (
    _LUT_207, interpolate_to_grid, _normalise, _shape_to_ts, _shift_to_soi,
    t, N_TS, SOI_IDX, TS_WIDTH,
)

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Load CaloSamples TTree
# ---------------------------------------------------------------------------
try:
    import uproot
except ImportError:
    sys.exit("uproot not found. Install with: pip install --user uproot")

print(f"Reading {INPUT_ROOT} ...")
with uproot.open(INPUT_ROOT) as f:
    tree = f["CaloSamplesAnalyzer/tree"]
    # signalTot is a vector<double> branch — read as awkward/jagged then convert
    sig      = tree["signalTot"].array(library="ak")
    ieta     = tree["ieta"].array(library="np")
    depth    = tree["depth"].array(library="np")
    subdet   = tree["subdet"].array(library="np")   # 1=HB, 2=HE
    fCtoGeV  = tree["fCtoGeV"].array(library="np")  # fC -> GeV conversion per channel

print(f"  Entries read: {len(sig)}")

# keep only HB (subdet=1) and HE (subdet=2)
mask = (subdet == 1) | (subdet == 2)
sig     = sig[mask]
ieta    = ieta[mask]
depth   = depth[mask]
subdet  = subdet[mask]
fCtoGeV = fCtoGeV[mask]
print(f"  HB+HE entries: {len(sig)}")

# Convert jagged array to regular numpy 2D array — pad/clip to 10 TS
import awkward as ak
sig_np = ak.to_numpy(ak.pad_none(sig, 10, clip=True))
sig_np = np.where(sig_np is None, 0.0, sig_np).astype(float)

# ---------------------------------------------------------------------------
# 2. Apply 4 GeV energy cut and normalise
# ---------------------------------------------------------------------------
# Convert total fC to GeV: E_GeV = sum(signalTot_fC) * fCtoGeV
# The 4 GeV cut matches the isotrack-based data pulse shape measurement.
row_sum  = sig_np.sum(axis=1)
E_GeV    = row_sum * fCtoGeV

# 4 GeV cut matches the isotrack-based data pulse shape measurement.
# With the current QCD MC sample, very few channels reach 4 GeV per depth cell;
# lower to 0.5 GeV to get sufficient statistics while still rejecting noise.
# TODO: rerun with a higher-statistics or single-particle sample to apply 4 GeV.
ECUT_GEV = 0.5
energy_mask = E_GeV > ECUT_GEV
sig_np  = sig_np[energy_mask]
ieta    = ieta[energy_mask]
depth   = depth[energy_mask]
subdet  = subdet[energy_mask]
row_sum = row_sum[energy_mask]
print(f"  Entries with E > {ECUT_GEV} GeV: {len(sig_np)}")

sig_norm = sig_np / row_sum[:, np.newaxis]
avg_digi = sig_norm.mean(axis=0)   # shape (10,) — global average TS fractions

print("\nAverage digi TS fractions (HB+HE global):")
for i, v in enumerate(avg_digi):
    soi = " <- SOI" if i == SOI_IDX else ""
    print(f"  TS{i}: {v*100:6.2f}%{soi}")

# save for use in fitting step
out_npy = os.path.join(OUTPUT_DIR, 'avg_digi_pulse.npy')
np.save(out_npy, avg_digi)
print(f"\nSaved average digi pulse to {out_npy}")

# ---------------------------------------------------------------------------
# 3. Compute shape 207 TS fractions for comparison
# ---------------------------------------------------------------------------
# Shape 207 must be shifted to SOI before computing TS fractions,
# same as hcal_pulse_shapes.py does in plot_default().
lut207    = _normalise(_LUT_207.copy())
c207_fine = _shift_to_soi(interpolate_to_grid(lut207, 1.0, t))
ts_207    = _shape_to_ts(c207_fine)

print("\nShape 207 TS fractions:")
for i, v in enumerate(ts_207):
    soi = " <- SOI" if i == SOI_IDX else ""
    print(f"  TS{i}: {v*100:6.2f}%{soi}")

# ---------------------------------------------------------------------------
# 4. Per-(|ieta|, depth) averages
# ---------------------------------------------------------------------------
ieta_abs = np.abs(ieta)
cells    = sorted(set(zip(ieta_abs.tolist(), depth.tolist())))
cell_avg = {}
for (ie, d) in cells:
    m = (ieta_abs == ie) & (depth == d)
    if m.sum() < 5:
        continue
    cell_avg[(ie, d)] = sig_norm[m].mean(axis=0)

# ---------------------------------------------------------------------------
# 5. Plot: global average digi vs shape 207
# ---------------------------------------------------------------------------
ts_idx = np.arange(N_TS)
fig, axes = plt.subplots(1, 2, figsize=(14, 5))
fig.suptitle(
    'Average MC digi pulse vs shape 207\n'
    '(shape 206 + full digitizer chain vs data LUT)',
    fontsize=12, fontweight='bold'
)

# Left: bar chart comparison
ax = axes[0]
w  = 0.35
ax.bar(ts_idx - w/2, avg_digi * 100, width=w, label='Avg MC digi (shape 206 + detector)',
       color='steelblue', edgecolor='navy', alpha=0.82)
ax.bar(ts_idx + w/2, ts_207   * 100, width=w, label='Shape 207 (data LUT)',
       color='darkorange', edgecolor='saddlebrown', alpha=0.82)
ax.axvline(SOI_IDX - 0.5, color='red', lw=1.5, ls='--')
ax.axvline(SOI_IDX + 0.5, color='red', lw=1.5, ls='--', label=f'SOI = TS{SOI_IDX}')
ax.set_xlabel('Time Slice (TS)', fontsize=11)
ax.set_ylabel('Charge fraction (%)', fontsize=11)
ax.set_title('Global average: MC digi vs shape 207', fontsize=10)
ax.set_xticks(ts_idx)
ax.set_xticklabels([f'TS{i}' for i in ts_idx])
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='y')

# Right: difference (avg_digi - shape207) per TS
ax2   = axes[1]
diff  = (avg_digi - ts_207) * 100
colors = ['firebrick' if d > 0 else 'steelblue' for d in diff]
ax2.bar(ts_idx, diff, color=colors, edgecolor='k', alpha=0.85)
ax2.axhline(0, color='k', lw=1)
ax2.axvline(SOI_IDX - 0.5, color='red', lw=1.5, ls='--')
ax2.axvline(SOI_IDX + 0.5, color='red', lw=1.5, ls='--')
ax2.set_xlabel('Time Slice (TS)', fontsize=11)
ax2.set_ylabel('Δ charge fraction (MC digi − shape207) [%]', fontsize=11)
ax2.set_title('Difference: MC digi − shape 207', fontsize=10)
ax2.set_xticks(ts_idx)
ax2.set_xticklabels([f'TS{i}' for i in ts_idx])
ax2.grid(True, alpha=0.3, axis='y')

# annotate key ratios
for ax_i, arr in [(axes[0], avg_digi), (axes[0], ts_207)]:
    pass  # bar labels handled by legend

ts3, ts4, ts5 = avg_digi[3], avg_digi[4], avg_digi[5]
ts3_207, ts4_207, ts5_207 = ts_207[3], ts_207[4], ts_207[5]
print(f"\nKey ratios — MC digi:   TS5/TS4={ts5/ts4:.4f}  TS3/TS4={ts3/ts4:.4f}")
print(f"Key ratios — shape 207: TS5/TS4={ts5_207/ts4_207:.4f}  TS3/TS4={ts3_207/ts4_207:.4f}")

plt.tight_layout()
out_pdf = os.path.join(OUTPUT_DIR, 'avg_digi_vs_207.pdf')
plt.savefig(out_pdf, bbox_inches='tight', dpi=150)
plt.savefig(out_pdf.replace('.pdf', '.png'), bbox_inches='tight', dpi=150)
plt.close()
print(f"\nSaved -> {out_pdf}")
print("Done. Use outputs/avg_digi_pulse.npy in the fitting step.")
