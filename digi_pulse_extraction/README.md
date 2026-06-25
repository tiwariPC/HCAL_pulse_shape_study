# Digitizer — Average Digi Pulse Extraction

Extracts the average MC digi pulse shape from the HCAL digitizer chain and
compares it to shape 207 (the data LUT). This is Phase 1, Step 1 of the MC
pulse shape tuning plan described in `../pulse_shape_fitting/task.md`.

## Goal

```
mean( digitizer( shape_206 ) )  ←→  shape_207
```

The difference between the two tells us how much shape 206 needs to be
modified so that the average digi output matches the data.

## Files

| File | Purpose |
|---|---|
| `step1_find_input.sh` | Query DAS for a GEN-SIM RelVal input file |
| `step2_digi_cfg.py` | Run HCAL digitizer + save CaloSamples TTree |
| `step3_extract_pulse.py` | Average the TTree output and compare to shape 207 |

## How to run

All steps are run from the `digi_pulse_extraction` directory inside `cmsenv`:

```bash
cd /afs/cern.ch/work/p/ptiwari/public/hcal/CMSSW_17_0_0_pre2/src/digi_pulse_extraction
cmsenv
```

### Step 1 — Find a GEN-SIM input file

```bash
bash step1_find_input.sh
```

Copy one of the returned file paths into `step2_digi_cfg.py` as the
`fileNames` value (replace `'REPLACE_WITH_GENSIM_FILE'`).

### Step 2 — Run the digitizer

```bash
cmsRun step2_digi_cfg.py 2>&1 | tee step2_digi.log
```

This runs the full HCAL digitizer chain (shape 206 → SiPM → TimeSlew → QIE)
with `debugCaloSamples=True`, which saves the pre-QIE `CaloSamples` collection.
The `CaloSamplesAnalyzer` reads that collection and writes:

```
../pulse_shape_fitting/outputs/debugcalosamples.root
    └── tree/
        ├── ieta, iphi, depth, subdet
        ├── signalTot[10]         — TS charge fractions (25 ns bins)
        └── signalTotPrecise[500] — fine-grained pulse (0.5 ns bins)
```

Runtime: ~5 min for 1000 NuGun events on lxplus.

### Step 3 — Extract and compare the average pulse

```bash
python3 step3_extract_pulse.py
```

Outputs written to `pulse_shape_fitting/outputs/`:
- `avg_digi_pulse.npy` — numpy array of global average TS fractions (10 values)
- `avg_digi_vs_207.pdf/png` — comparison plot: avg MC digi vs shape 207

The TS5/TS4 and TS3/TS4 ratios printed to stdout quantify the mismatch
between the current shape 206 digi output and shape 207. This drives the
next step: tuning M1, S1, M2, S2 in `hcal_pulse_shapes.py`.

## What comes next

Once `avg_digi_pulse.npy` is produced, the fitting step (Phase 1, Step 3 in
`task.md`) runs `scipy.optimize.minimize` over (M1, S1, M2, S2) to find the
shape 206 parameters that make the average digi output match shape 207.
