# HCAL Pulse Shape Study — Task Plan

## Context

CMSSW currently uses a single global analytical pulse shape (shape 206,
`analyticPulseShapeSiPMHE`) for all HB and HE SiPM channels. In reality the
pulse shape varies by (ieta, depth) due to absorber thickness and track angle
effects. Using a wrong single template in MAHI biases the per-channel energy
estimate, especially in the out-of-time tail (TS5).

PR #49556 (`cms-sw/cmssw`) provides the infrastructure to store and use
per-channel pulse shapes from the CMS conditions database:
- New conditions objects: `HcalInterpolatedPulseMap`, `HcalPulseDelays`
- New EventSetup producer: `HcalPulseShapesEP`
- Extended `MahiFit` and `SimpleHBHEPhase1Algo` to consume per-channel shapes
- Two new flags in `HBHEPhase1Reconstructor`: `useChannelShapes` and
  `useChannelPulseShapesForMC`

The DB does not yet contain any per-channel shape data. The PR note states:
"db-based pulse shapes are not enabled yet (they are not in the CMS database),
so no changes in validation expected at the moment."

---

## Current state of hcal_pulse_shapes.py

The script already:
- Reproduces shape 206 analytically and validates against shapes 207 and 208
- Implements placeholder (ieta, depth) scaling via `_DELTA_*` constants
- Produces three sets of output plots (default shape, ieta/depth heatmaps,
  LogNormal parameter evolution)

The `_DELTA_*` scaling constants are order-of-magnitude physics estimates and
must be replaced with data-driven values from isotrack fits (see below).

---

## Key physical understanding

Shape 206 is an **ideal pre-detector optical PDF** — it encodes scintillator
emission + Y11 WLS fiber response measured on a test bench. It does not
include any detector effects.

The actual MC digi pulse is the result of passing shape 206 through the full
digitizer chain:

```
shape 206 (input PDF, photon arrival times sampled stochastically)
    + SiPM pixel recovery + crosstalk (HcalSiPM::hitCells)
    + SiPM pulse smearing (sipmPulseShape per fired pixel)
    + TimeSlew (HcalTimeSlewSim::delay, acts on TS-level signal)
    ─────────────────────────────────────────────────────────────
    = average digi pulse  (what MAHI actually uses as its template)
```

Shape 207 is the **measured detector-level response** from a 2017 phase scan
— it already encodes all of the above detector effects.

**Therefore:**
- Fitting shape 206 directly to shape 207 would be wrong: the digitizer would
  then apply detector effects on top of an already-detector-corrected shape,
  making the average digi pulse doubly distorted.
- The correct target is: tune shape 206 parameters so that the **average
  output of the full digitizer chain** matches shape 207.

```
Goal:  mean( digitizer( shape_206(M1, S1, M2, S2) ) )  ≈  shape_207
```

---

## Plan

### What is already settled

```
When DB shapes are enabled (CMS HCAL group's work):
    Data reco → uses per-channel 207 LUTs from DB  (automatic, nothing for us to do)

Our work:
    Tune shape 206 such that average digi output matches shape 207 (globally first,
    then per ieta/depth using per-channel 207 LUTs from the DB)
```

No action is required from this study for data reconstruction.
Our sole responsibility is the MC side.

---

### Track A — Data reconstruction (CMS HCAL group, not our work)

The CMS HCAL group will:
1. Measure TS5/TS4 and TS3/TS4 ratios per (ieta, depth) from isotrack events
   in Run 3 data using `HcalIsoTrkAnalyzer`
2. Derive per-channel LUT shapes from those measurements
3. Upload to the CMS conditions DB as `HcalInterpolatedPulseMap` +
   `HcalPulseDelays` records
4. Enable per-channel shapes in data reco:
   `useChannelShapes = True` in `HBHEPhase1Reconstructor_cfi.py`

When this is done, MAHI automatically uses the correct per-channel shape for
data. Nothing required from this study.

---

### Track B — MC update (our work)

#### Phase 1 — Global tuning (immediate, no DB required)

Make the average MC digi pulse match the single global shape 207.

**Step 1 — Extract the average digi pulse from MC**

Run the digitizer on a simple sample (single pion or MinBias). Extract the
average TS pulse shape per channel, then average globally over all HB/HE
channels. This gives the current baseline: mean( digitizer( shape_206_default ) ).

**Step 2 — Compare to shape 207**

Compare the extracted average digi pulse to shape 207 (`siPMShapeData2018_`).
Quantify the difference in TS fractions, especially TS5/TS4 and TS3/TS4.

**Step 3 — Tune shape 206 parameters**

Run `scipy.optimize.minimize` over (M1, S1, M2, S2) with the objective:

```
χ² = Σ_TS [ mean( digitizer( shape_206(M1,S1,M2,S2) ) )[TS]  −  shape_207[TS] ]²
```

Each function evaluation requires running the digitizer (or a fast toy
approximation of it). The fitted parameters replace the current default
values in `hcal_pulse_shapes.py` and eventually in `HcalPulseShapes.cc`.

**Step 4 — Validate**

Confirm that with the tuned parameters:
```
mean( digitizer( shape_206_tuned ) )  ≈  shape_207
```
Rerun the output plots in `hcal_pulse_shapes.py` with the tuned parameters.

---

#### Phase 2 — Per-(ieta, depth) tuning (requires DB shapes from Track A)

Once the per-channel 207 LUTs are live in the DB, extend the tuning to each
(ieta, depth) cell.

**Step 5 — Extract per-channel 207 LUTs from the DB**

```bash
# inside cmsenv (CMSSW_17_0_0_pre2)
format_HcalInterpolatedPulseMap -a -t archive.bbin shapes_from_db.txt
```

Load `shapes_from_db.txt` into `hcal_pulse_shapes.py`. Each cell's LUT
becomes the target for that cell's tuning.

**Step 6 — Per-cell tuning**

For each (ieta, depth) cell, repeat the optimisation from Step 3 but targeting
the cell's own 207 LUT. Replace the placeholder `_DELTA_*` constants with the
per-cell fitted (M1, S1, M2, S2) values.

**Step 7 — Inject into CMSSW**

Update `analyticPulseShapeSiPMHE()` in
`CalibCalorimetry/HcalAlgos/src/HcalPulseShapes.cc` to accept (ieta, depth)
arguments and return the per-cell fitted LogNormal parameters. Also set
`useChannelPulseShapesForMC = True` so the reco template matches.

**Step 8 — Final validation**

Run modified MC (TTbar or MinBias) and compare per (ieta, depth):
- Average digi pulse vs per-channel 207 LUT
- Digi TS5/TS4 and TS3/TS4: tuned shape vs current single global shape 206
- Reconstructed energy resolution vs ieta and depth

---

## File map

| File | Purpose |
|---|---|
| `hcal_pulse_shapes.py` | Main analysis script — shape reproduction, placeholder scaling, plots |
| `glossary.md` | Definitions of parameters and conventions |
| `dump_shape206.cc` | C++ tool to dump the CMSSW HcalSiPMShape(206) nt_ array |
| `dump_shape206_run.sh` | Shell wrapper to compile and run dump_shape206.cc |
| `outputs/` | Current plots (placeholder scaling) |
| `outputs_v1/` | Previous version plots |

---

## Key CMSSW locations

| What | Where |
|---|---|
| Shape 206 analytical formula | `CalibCalorimetry/HcalAlgos/src/HcalPulseShapes.cc` — `analyticPulseShapeSiPMHE()` |
| Shape 207 LUT (single global) | same file — `computeSiPMShapeData2018()` |
| Per-channel LUT conditions object | `CondFormats/HcalObjects/interface/HcalInterpolatedPulseMap.h` |
| Per-channel delay/label map | `CondFormats/HcalObjects/interface/HcalPulseDelays.h` |
| ES producer (DB → lookup) | `RecoLocalCalo/HcalRecAlgos/plugins/HcalPulseShapesEP.cc` |
| Reco flags | `RecoLocalCalo/HcalRecProducers/python/HBHEPhase1Reconstructor_cfi.py` |
| MAHI shape selection logic | `RecoLocalCalo/HcalRecAlgos/src/SimpleHBHEPhase1Algo.cc` lines 85, 115 |
| DB tools (PR #49556) | `CondTools/Hcal/test/` — `format_HcalInterpolatedPulseMap.cc`, `HcalInterpolatedPulseMapDBWriter_cfg.py` |
