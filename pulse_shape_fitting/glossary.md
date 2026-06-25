# HCAL Pulse Shape Study — Glossary

---

## Detector geometry

**ieta** — integer η index. HCAL is segmented in pseudorapidity η; ieta is the discrete bin number.
HB: ieta 1–16, HE: ieta 16–29. Higher ieta = more forward = steeper angle from beamline.

**iphi** — integer azimuthal angle index. 72 bins covering 0–360°, each 5°.

**Depth** — radial layer index within a given ieta/iphi tower. HB has up to 4 depths, HE has up to 7
depths (ieta=29). Depth 1 = innermost (closest to interaction point), higher depth = further out into
the calorimeter.

**HB** — Hadron Barrel. Covers |η| < 1.4. Brass absorber + SCSN-81 scintillator tiles + SiPM readout
(Phase-1).

**HE** — Hadron Endcap. Covers 1.3 < |η| < 3.0. Brass absorber + scintillator + SiPM readout
(Phase-1).

**HO** — Hadron Outer. Sits outside the solenoid magnet, |η| < 1.26. Acts as tail catcher for HB.

**HF** — Hadron Forward. Covers 2.9 < |η| < 5.2. Steel absorber + quartz fibers, PMT readout.
Very high radiation environment.

**η (pseudorapidity)** — Lorentz-invariant angular coordinate, η = −ln(tan(θ/2)) where θ is polar
angle from beamline. η=0 is perpendicular to beam, η→∞ is along beam.

**Δieta** — difference in ieta from a reference point. In the code: Δieta = ieta − 16, measuring how
far into HE a cell is.

---

## Photodetectors

**SiPM** — Silicon Photomultiplier. Solid-state photodetector made of many avalanche photodiode pixels
operated in Geiger mode. Output charge proportional to number of fired pixels. Replaced HPDs in HB/HE
for Phase-1 upgrade.

**HPD** — Hybrid Photodiode. Previous HB/HE photodetector (Run 1/2). Vacuum tube device. Replaced by
SiPMs.

**PMT** — Photomultiplier Tube. Used in HF. Vacuum tube, standard photomultiplier.

**p.e.** — photoelectron. One quantum of detected light. SiPM output is counted in p.e.

**Pixel** — individual avalanche photodiode cell within a SiPM. D=2.8 mm SiPM has 27370 pixels,
D=3.3 mm has 38018 pixels.

**Cross-talk** — when one fired SiPM pixel optically or electrically triggers a neighbouring pixel,
artificially inflating the signal.

**Dark current (DC)** — thermal emission of photoelectrons in SiPM even with no light. Expressed in μA.
Increases with temperature and radiation damage.

---

## Scintillator + fiber

**SCSN-81** — brand name of the polystyrene-based plastic scintillator tiles used in HB/HE.

**WLS fiber** — Wavelength-Shifting fiber. Absorbs UV/blue scintillation photons and re-emits at longer
(green) wavelength better matched to SiPM sensitivity. Runs through grooves in scintillator tiles.

**Y11** — specific WLS fiber type used in CMS HCAL. Dye name. Fluorescence decay time ~2.7 ns but
effective τ_WLS after propagation ~9 ns.

**τ_rise** — scintillator rise time constant. Time for signal to build up after particle hits. ~1 ns
for SCSN-81.

**τ_decay** — scintillator decay time constant. Exponential fall-off of light emission after excitation.
~6 ns effective in HCAL.

**τ_WLS** — WLS fiber re-emission decay time. Time constant for fiber to re-emit absorbed photons.
~9 ns default.

**τ_SiPM** — SiPM pixel recovery time constant. Controls how long a fired pixel takes to recharge.
Set to **15 ns** by default in CMSSW (`HcalSiPM(int nCells = 1, double tau = 15.)` in
`SimCalorimetry/HcalSimAlgos/interface/HcalSiPM.h`).

---

## Electronics / digitisation

**QIE** — Charge Integrator and Encoder. ASIC that integrates charge from the photodetector over fixed
time windows and encodes to ADC counts. HB and HE use QIE11; HF uses QIE10.

**QIE11** — version of QIE used in Phase-1 HB/HE. Has 6-bit TDC per TS in addition to ADC.

**ADC** — Analog-to-Digital Converter. Converts integrated charge to a digital count. Non-linear
encoding in QIE (4 ranges × 4 sub-ranges).

**TDC** — Time-to-Digital Converter. Measures arrival time of signal within a TS. In CMSSW,
`HcalTDCParameters` defines: **6 bits, 50 bins**, giving 25 ns / 50 = **0.5 ns resolution**. Special
codes: 60=invalid, 61=unlocked, 62=already-transitioned, 63=no-transition.
Source: `SimCalorimetry/HcalSimAlgos/interface/HcalTDCParameters.h`.

**fC** — femtocoulomb. Unit of charge. Typical HCAL signal: tens to thousands of fC.

**μA** — microampere. Unit for dark current and TDC threshold cuts (`threshold_currentTDC_` parameter
in `HcalSimParameters`).

**TS** — Time Slice. One 25 ns integration window of the QIE. Each digi readout contains multiple TS.

**SOI** — Sample Of Interest. The TS that contains the signal from the bunch crossing of interest.
Convention: TS4 (0-indexed, i.e. the 5th TS). Set by `binOfMaximum = 5` (1-based) in
`HcalSimParameterMap` for HB and HE. MahiFit hardcodes `delta = 4 − tsOffset` (line 310,
`RecoLocalCalo/HcalRecAlgos/src/MahiFit.cc`) anchored to this TS4 assumption.

**SOI+1** — the TS immediately after SOI (TS5). Contains OOT tail from slow scintillator/WLS decay.

**OOT** — Out-Of-Time. Signal from a different bunch crossing contaminating the SOI, or signal from
SOI leaking into adjacent TS.

**binOfMaximum** — 1-based index of the TS that contains the signal peak. Default `= 5` for HB and
HE (set in `HcalSimParameterMap.cc`), corresponding to TS4 (0-based). Controls the `tzero` formula in
simulation (`HcalSiPMHitResponse`) and the pulse template alignment in reconstruction (MahiFit). For
6-TS readout (`readoutFrameSize = 6`), `binOfMaximum` is reset to 4.

**timePhase** — ns offset added to `tzero` in simulation to fine-tune the in-time arrival of photons
relative to the readout window. Default `= 5 ns` for HB and HE (`HcalSimParameterMap.cc`). Part of
the formula: `tzero = timePhase − (hit_time − tof) − BUNCHSPACE × (binOfMaximum − phaseShift)`.

**tzero** — the time offset (in ns) applied in `HcalSiPMHitResponse::add(PCaloHit)` to place each
photon into the correct fine-bin of the photon arrival histogram. Formula:
`tzero = timePhase − (hit_time − tof) − BUNCHSPACE × (binOfMaximum − phaseShift)`.
For an on-time HB/HE hit with defaults: `tzero = 5 − 0 − 25 × (5 − 1) = −95 ns`.
The shape peak (~3 ns) lands at fine-bin 196 = absolute time 98 ns, just before the TS4 start (100 ns).

**BUNCHSPACE** — LHC bunch spacing = 25 ns. Defined as `static constexpr int BUNCHSPACE = 25` in
`CaloHitResponse.h`. One TS width equals one BUNCHSPACE.

**Digi** — digitised detector output. The raw ADC+TDC counts per TS, before any reconstruction.
Phase-1 HB/HE use **`QIE11DataFrame`**; HF uses `QIE10DataFrame`.
Source: `SimCalorimetry/HcalSimAlgos/interface/HcalElectronicsSim.h`,
`SimCalorimetry/HcalSimAlgos/interface/HcalTDC.h`.

**preciseData** — internal 0.5 ns binned representation used during CMSSW digitisation simulation.
Stored as the "precise" part of a `CaloSamples` object (`setPreciseSize`, `preciseAtMod` in
`HcalSiPMHitResponse`), representing sub-TS charge before integration into 25 ns bins.

**photonTimeBins** — fine-grained photon arrival histogram inside `HcalSiPMHitResponse`. Size =
`nbins × readoutFrameSize = 50 × 10 = 500` entries at `dt = 0.5 ns`. Each entry counts photons
arriving in that 0.5 ns sub-bin. The `tzero_bin` formula places an on-time hit's photon peak near
bin 196 (absolute time 98 ns = just before TS4 start at 100 ns).

**CaloSamples** — CMSSW object holding the simulated analogue charge per TS (and optionally per 0.5 ns
sub-bin). Intermediate between SimHits and Digis.

---

## Simulation objects

**SimHit / PCaloHit** — simulated energy deposit from GEANT4. Contains: DetId
(subdetector+ieta+iphi+depth), deposited energy in scintillator, time. Multiple SimHits per cell per
event.

**GEANT4** — full detector simulation toolkit. Tracks every particle through CMS geometry and
materials. Produces SimHits.

**GEN** — generator level. Particle-level truth from the physics event generator (Pythia, etc.) before
detector simulation.

**SIM** — simulation step. GEANT4 tracking → SimHits.

**DIGI** — digitisation step. SimHits → CaloSamples → Digis (ADC+TDC counts) via electronics
simulation.

**samplingFactor** — ratio of total deposited energy (absorber + scintillator) to visible energy
(scintillator only). Per-ieta values read via `HcalSimParameters::samplingFactor()`. Typical values:
~120 for HB, ~190 for HE, ~230–360 for HO (exact per-ring values come from config).

**Pileup (PU)** — multiple pp collisions in the same or adjacent bunch crossings. Adds OOT signal on
top of the hard-scatter signal.

**Premixing** — CMSSW technique for adding PU to simulated events. Pre-simulated PU digi libraries are
mixed with the hard-scatter digis. In `HcalSiPMHitResponse`, the `PreMixDigis` / `HighFidelityPreMix`
flags control whether precise (0.5 ns) timing is preserved.

---

## Reconstruction algorithms

**MAHI** — Method to Accurately measure Hcal Ionization. Current default HCAL pulse fitter.
Simultaneously fits multiple pulses (SOI + OOT bunch crossings) using a fixed pulse shape template.
Does not fit arrival time.

**M2** — simplified fitter, fits 1 pulse with a free arrival time parameter. Better than MAHI at high
arrival time offsets because it accounts for time shift directly.

**DLPHIN** — Deep Learning Pulse Height IN HCAL. Neural network-based energy reconstruction replacing
MAHI. Input: TS charges. Output: recHit energy. Better resolution than MAHI especially at high energy
and high |η|.

**MAHI bad time** — diagnostic metric. Fraction of channels where the SOI pulse energy < 90% of the
total pulse energy. Indicates mis-timing.

**recHit** — reconstructed hit. Output of the pulse fitter — energy and time per HCAL cell per event.

**respCorr** — response correction. Multiplicative factor applied per cell to correct for
non-uniformities in light yield, SiPM efficiency, etc.

---

## Pulse shape

**TS5/TS4 ratio** — primary observable for pulse-shape fitting. Ratio of charge in SOI+1 (TS5) to
charge in SOI (TS4). Encodes how much of the pulse tail leaks into the next TS. Varies with (ieta,
depth) because deeper/more-forward cells have a later, broader pulse. Goal of the isotrack calibration:
measure this ratio per cell from data and fit LogNormal parameters (m, σ) to reproduce it.

**TS3/TS4 ratio** — analogous to TS5/TS4 but measuring the rising edge. Useful secondary constraint
when fitting the fast-component median m₁. Less sensitive to depth than TS5/TS4.

**pulse_hist** — 256-bin, 1 ns/bin array used by the reconstruction (`PulseShapeFunctor.cc`).
Populated as `pulse_hist[i] = pulse.at(i)`, i.e. the shape value at integer ns `i`. Index `i`
represents time `(i − iniTimeShift)` ns relative to the SOI start. For LUT shapes 207/208 (already
1 ns/bin): `pulse_hist[i] = LUT[i]` directly.
Source: `RecoLocalCalo/HcalRecAlgos/src/PulseShapeFunctor.cc`, `interface/HcalConstants.h`.

**iniTimeShift** — `= 92.5 ns`. Offset in `PulseShapeFunctor` that defines the nominal hit-arrival
time within the 256-bin `pulse_hist` array. The reco treats bin `≈ 92.5` as the hit time (t₀); the
shape rises after that. For shape 207 (peak at LUT bin 18): peak in reco frame = 18 ns after the hit
= bin 110.5, which is 18 ns into the TS4 (SOI) window `[0, 25) ns` relative to SOI start → correct
alignment. Defined in `RecoLocalCalo/HcalRecAlgos/interface/HcalConstants.h`.

**maxPSshapeBin** — `= 256`. Number of bins in the reco pulse shape array (`pulse_hist`). Each bin
is 1 ns wide, so the array covers 256 ns. Defined in `HcalConstants.h`.

**nsPerBX** — `= 25`. Nanoseconds per bunch crossing = one TS width. Used throughout
`PulseShapeFunctor` to step through TS windows in the 256-bin shape array.

**Shape "206"** — the default HCAL HB/HE SiPM pulse shape in CMSSW. Formally named `HE2018` in
`HcalShapes` (`enum { ..., HE2018 = 206, ... }` in
`SimCalorimetry/HcalSimAlgos/interface/HcalShapes.h`). The number 206 is its integer shape-ID, not
a bin count.

It is a **sum of two Log-Normal functions** (not a tri-exponential, not a convolution), fitted from
laser data (Iouri M., Spring 2016). Implemented analytically in
`HcalPulseShapes::analyticPulseShapeSiPMHE`. The internal array uses `deltaTSiPM_ = 0.5 ns` bins,
with total size `nBinsSiPM_ * invDeltaTSiPM_`.

The Log-Normal parameters (from `HcalPulseShapes.cc` line 577–579):

| Component | A | σ | θ | m |
|-----------|---|---|---|---|
| 1 (fast)  | 5.204/6.94419 | 0.5387 | −0.3976 | 4.428 |
| 2 (slow)  | 1.855/6.94419 | 0.8132 |  7.025  | 12.29 |

**Shape "207"** (`siPMShapeData2018_`) — data-derived LUT from 2018 phase scan runs. 250 floats at
1 ns bins.

**Shape "208"** (`siPMShapeMCRecoRun3_`) — modified shape 206 with a 7.2 ns baked-in shift, used for
Run-3 MC reco. 250 floats at 1 ns bins.

**dQ/dt** — time derivative of charge. The continuous pulse shape function — instantaneous charge rate
as a function of time. Integrated over 25 ns gives the TS charge.

**SOI_START** — `= 100 ns`. Leading edge of the TS4 (SOI) window on the Python script's absolute
time axis (`t = [0, 250) ns`). The analytic shape peaks near t = 3 ns in its own frame; `build_shape()`
rolls it by 97 ns so the peak lands at `SOI_START = SOI_IDX × TS_WIDTH = 4 × 25 = 100 ns`.
Cross-check: CMSSW simulation places the peak at ~98 ns (2 ns before TS4 start); CMSSW reco via
`iniTimeShift = 92.5` places it 18 ns into the TS4 window. Both are within TS4; the 2 ns difference
vs. this script's 100 ns anchor is sub-TS and does not affect TS-fraction integrals.

**Log-Normal (ROOT convention)** — functional form used for shape 206. ROOT's `TMath::LogNormal(x,
sigma, theta, m)`:
- Zero for `x ≤ theta` (causal lower bound)
- `1 / ((x−θ) σ √(2π)) × exp(−(ln((x−θ)/m))² / (2σ²))` for `x > theta`
- `theta` = location (ns), `m` = scale = median of the distribution (ns), `σ` = log-space std dev.
The mode (peak) of the distribution = `theta + m × exp(−σ²)`.
Shape 206 sums two such kernels with parameters from `HcalPulseShapes.cc` lines 577–579.

**Bi-exponential** — functional form `exp(-t/τ_decay) - exp(-t/τ_rise)`. Standard conceptual model
for scintillator response (rise with τ_rise, decay with τ_decay). Not used for shape 206 in CMSSW,
which is a LogNormal sum.

**Convolution** — mathematical operation combining two functions. Conceptually, a full physical model
would convolve scintillator ⊗ WLS ⊗ SiPM responses. Shape 206 is **not** built this way — it is a
direct LogNormal fit to data.

**Causal kernel** — a function that is zero for t < 0. All physical response functions are causal.

**fftconvolve** — fast convolution using FFT (`scipy.signal.fftconvolve`). Relevant for external /
toy models; not used in the CMSSW shape 206 implementation.

---

## Calibration

**Isotrack** — isolated high-momentum track used for HCAL calibration. Single charged hadron (mostly
pions, protons) with no nearby activity. Clean probe of single-cell HCAL response. Used in
`Calibration/HcalCalibAlgos`.

**HcalIsoTrkAnalyzer** — EDAnalyzer that selects isolated tracks and writes a `CalibTree` ROOT ntuple
per matched HCAL cell. Plugin: `Calibration/HcalCalibAlgos/plugins/HcalIsoTrkAnalyzer.cc`.
Key selection parameters (from `fillDescriptions`):
- `minimumTrackP` — minimum track momentum (GeV) for any track to be considered
- `momentumLow` / `momentumHigh` — momentum window for the prescaled bands (GeV); default 40/60 GeV
- `prescaleLow` / `prescaleHigh` — prescale factors for each band
- `maxChi2` — maximum χ²/dof of the track fit
- `minLayerCrossed` — minimum number of tracker layers used in the momentum measurement
- `maxDxyPV` / `maxDzPV` — maximum transverse / longitudinal distance to primary vertex (cm)
- `trackQuality` — string track quality flag, default `"highPurity"`
- `maximumEcalEnergy` — ECAL MIP veto threshold (GeV); tracks depositing more than this are rejected
- `coneRadiusMIP` — cone radius (cm) for the ECAL MIP energy sum
- `isolationEnergyTight` / `isolationEnergyLoose` — HCAL isolation thresholds (GeV)
- `ignoreTriggers` — if true, bypass HLT matching (appropriate for ALCARECO input)
- `useRaw` — 0 = use calibrated RecHit energy (Method-2); 1 = use raw (Method-0)
- `collapseDepth` — if true, merge sub-depth cells into merged-depth DetIds
- `getCharge` — if true, divide each cell's energy by its gain factor to get ADC charge (scalar
  per cell, **not** per-timeslice; does not store TS0–TS9 amplitudes)

**CalibTree** — output TTree written by `HcalIsoTrkAnalyzer`. Key branches:
`t_p` (track momentum), `t_ieta`, `t_iphi`, `t_eHcal` (summed HCAL energy in cone), `t_HitEnergies`
(energy per matched DetId), `t_DetIds`, `t_eMipDR` (ECAL energy in MIP cone), `t_selectTk` /
`t_qltyFlag` / `t_qltyPVFlag` (track quality flags).

**per-TS charge** — individual timeslice amplitudes (TS0–TS9 in fC or ADC) per matched HCAL cell.
**Not available** from `HcalIsoTrkAnalyzer` via config: the analyzer stores only summed RecHit energy.
`getCharge=True` converts that sum to ADC units but does not decompose it by timeslice.
Obtaining per-TS data requires either extending `HcalIsoTrkAnalyzer` to consume
`HBHEDigiCollection` / `HcalDataFrameContainer`, or running a separate digi-matching analyzer.

**ALCARECO** — special reduced reconstruction data format used for calibration workflows. Contains
only the collections needed for a specific calibration stream (e.g. `HcalCalIsoTrkProducerFilter`).
Smaller than full RECO; produced during PromptReco. Dataset example:
`/EGamma0/Run2025D-HcalCalIsoTrkProducerFilter-PromptReco-v1/ALCARECO`.

**HcalCalIsoTrkProducerFilter** — the AlCa filter path that selects events with at least one
high-pT isolated track. Runs during PromptReco and writes the ALCARECO stream used as input for
`HcalIsoTrkAnalyzer`.

**E/p** — ratio of calorimeter energy deposit to track momentum. Expected ~1 after calibration. Used
to measure HCAL response.

**MIP** — Minimum Ionising Particle. Particle depositing the minimum possible energy in matter. Used
as a calibration reference signal in ECAL (for isotrack selection).

**CalibMonitor mode-0** — specific isotrack data collection mode that selects MIP-like signals in ECAL
to identify clean tracks for HCAL calibration.

**VarParsing** — CMSSW utility (`FWCore.ParameterSet.VarParsing`) for adding command-line arguments
to a `cmsRun` config. Supports `inputFiles=`, `outputFile=`, `maxEvents=` and custom parameters.
Allows the same config to be used interactively and on a batch system without editing the file.

**GlobalTag** — conditions database identifier specifying which set of calibration constants
(alignments, gains, pedestals, pulse shapes, etc.) to load. Set via
`from Configuration.AlCa.GlobalTag import GlobalTag` and
`process.GlobalTag = GlobalTag(process.GlobalTag, 'TAG', '')`.
For Run-3 PromptReco data: `auto:run3_data_prompt` (resolves to the appropriate prompt GT for the
era). Confirmed available in `autoCond.py` for CMSSW_15_1_0.

**Era** — CMSSW configuration modifier encoding run-period-specific geometry and condition changes.
For Run3 2025 data: `from Configuration.Eras.Era_Run3_2025_cff import Run3_2025`. Passed as the
second argument to `cms.Process("NAME", Run3_2025)`. Applied modifiers include updated ECAL
thresholds relevant for the MIP veto.

**hcalIsoTrkAnalyzer_cff** — CMSSW configuration fragment (`Calibration/HcalCalibAlgos/python/`)
that loads `hcalIsoTrkAnalyzer` with era-dependent ECAL threshold overrides (e.g. `EBHitEnergyThreshold`,
`EEHitEnergyThreshold*`) applied via `run2_ECAL_2017` and `run2_ECAL_2018` modifiers. Should be
loaded via `process.load('Calibration.HcalCalibAlgos.hcalIsoTrkAnalyzer_cff')` rather than the `_cfi`
directly so era modifiers are applied automatically.

---

## CMSSW packages relevant to pulse shapes

| Package | Role |
|---------|------|
| `SimCalorimetry/HcalSimAlgos` | `HcalSiPMShape`, `HcalSiPMHitResponse`, `HcalShapes`, `HcalSimParameterMap` — shape construction, SiPM hit response, and simulation parameters (`binOfMaximum`, `timePhase`) |
| `SimCalorimetry/CaloSimAlgos` | `CaloHitResponse`, `CaloSimParameters` — base classes defining `BUNCHSPACE=25`, `tzero` formula, `readoutFrameSize` |
| `CalibCalorimetry/HcalAlgos` | `HcalPulseShapes`, `HcalPulseShape` — analytic shape functions (`analyticPulseShapeSiPMHE`, LUTs for 207/208), `HcalPulseShape::at()` used to populate `pulse_hist` |
| `RecoLocalCalo/HcalRecAlgos` | `MahiFit`, `PulseShapeFunctor`, `HcalConstants` — pulse template fitting; defines `iniTimeShift=92.5`, `maxPSshapeBin=256`, `nsPerBX=25` |
| `RecoLocalCalo/HcalRecProducers` | MAHI and Phase-1 reconstruction producers, wire up pulse fitter with shape |
| `CondFormats/HcalObjects` | DB condition objects including `HcalPulseShapes`, `HcalMCParams`, `HcalRespCorrs` |
| `Calibration/HcalCalibAlgos` | `HcalIsoTrkAnalyzer` — isotrack ntuple producer for calibration; `hcalIsoTrkAnalyzer_cff.py` with era modifiers |
| `Configuration/AlCa` | `autoCond.py`, `GlobalTag` helper — maps symbolic GT names (e.g. `auto:run3_data_prompt`) to actual conditions tags |
| `Configuration/Eras` | Era modifier fragments (e.g. `Era_Run3_2025_cff`) — apply run-period-specific configuration changes |

---

## Output plots produced by hcal_pulse_shapes.py

The script produces three PDF files in the `outputs/` directory, one per plot function.

---

### Plot 1 — `outputs/default_pulse_shape.pdf`  (`plot_default`)

**Purpose:** validate that the analytical reproduction of shape 206 agrees with the data-derived LUTs 207 and 208, and show how the charge is distributed across time slices.

**Layout:** 1 row × 3 panels.

**Panel 1 (left) — "Shape 206 — two-LogNormal SiPM kernel (analytic 0.5 ns vs CMSSW reco 1 ns)"**
- X-axis: time in ns, 0–250 ns (the full 10-TS readout window).
- Y-axis: normalised dQ/dt (charge rate per bin, sums to 1 over the window).
- **Blue solid** — shape 206 evaluated analytically by `build_shape_206()` on the 0.5 ns grid, peak-shifted to SOI_START = 100 ns. This is what `HcalSiPMShape::computeShape()` fills into `nt_[]`.
- **Crimson dashed step** — the same shape sub-sampled to 1 ns (`nt_[2i]`), reproducing the `pulse_hist[]` array that `PulseShapeFunctor` / MAHI actually uses during reconstruction. The staircase artefact on the rising edge (~98–103 ns) is the discretisation introduced by the 1 ns sampling.
- Each of the 10 TS windows is shaded in a distinct colour (TS0–TS9 labelled at the bottom). Red dashed/dotted vertical lines mark the leading and trailing edges of the SOI (TS4).
- **Upper-left text box** — exact CMSSW parameter values (A, σ, θ, m for both components) from `HcalPulseShapes.cc` lines 577–579.
- **Legend** — placed in the bottom-left corner. Both the text box and legend occupy the pre-pulse region (t < 95 ns) which is identically zero, so neither overlaps the curve.
- **What to look for:** the two curves are nearly identical on the tail (TS5+) because 1 ns vs 0.5 ns sampling barely affects integrated TS fractions. The only visible difference is the staircase on the sharp rising edge. The bulk of the charge sits inside TS4; the tail into TS5 is the OOT leakage that motivates per-cell shape corrections.

**Panel 2 (centre) — "Shape 206 — charge per TS"**
- X-axis: TS index 0–9.
- Y-axis: charge fraction in percent (0–100%).
- A bar chart showing what fraction of the total signal charge falls in each 25 ns TS after the peak-alignment shift. The SOI bar (TS4) is highlighted by red dashed vertical lines on either side. Percentage labels are printed above each bar with > 0.3% charge.
- Expected values: TS3 ≈ 20–25%, TS4 (SOI) ≈ 65–70%, TS5 ≈ 6–10%. The exact numbers are also printed to stdout as a table alongside 207 and 208.
- **What to look for:** TS4 carrying ~67–70% confirms correct SOI alignment. Any significant charge in TS5+ is the tail that MAHI must model; if shape 206 underestimates this tail for deep/forward cells, it biases the energy estimate.

**Panel 3 (right) — "Validation: 206 (analytic & CMSSW reco) vs 207 vs 208"**
- X-axis: time in ns, zoomed to 50–200 ns (±3 TS around SOI) to resolve shape differences.
- Y-axis: normalised dQ/dt.
- Overlays four curves all peak-shifted to SOI_START = 100 ns:
  - **Blue solid** — shape 206 analytic 0.5 ns (this script / `nt_[]`).
  - **Crimson dashed step** — shape 206 CMSSW reco 1 ns (`pulse_hist[]`, what MAHI sees).
  - **Orange dashed** — shape 207 (`siPMShapeData2018_`), the 2017 data-derived LUT.
  - **Green dotted** — shape 208 (`siPMShapeMCRecoRun3_`), the Run-3 MC reco LUT (shape 206 + 7.2 ns internal shift).
- **What to look for:** the blue and crimson curves should sit on top of each other on the tail — confirming 1 ns sampling does not bias integrated TS fractions — while showing the staircase difference on the rising edge. Shape 207 reflects real detector data; agreement between 206 and 207 validates the analytical model. Shape 208 has a broader/later tail than 207 due to its baked-in 7.2 ns offset.

---

### Plot 2 — `outputs/ieta_depth_pulse_shapes.pdf`  (`plot_ieta_depth`)

**Purpose:** visualise how the pulse shape varies across the detector, encoded as TS charge fractions per (ieta, depth) cell, using linear-offset scaling coefficients (_DELTA_* constants) that will be updated with isotrack TS ratio fits.

**Layout:** 2 rows × 3 panels (row 1 = HB, row 2 = HE).

**Panels 1 & 4 — SOI (TS4) charge heatmap (HB / HE)**
- Colour map: RdYlGn (red = low, green = high).
- Each pixel is one (ieta, depth) cell; colour encodes the percentage of total charge in TS4. The numeric value is printed in each cell.
- X-axis: |ieta|; Y-axis: depth (1 = innermost).
- A uniform colour across all cells would mean the single global shape 206 is a perfect model. In reality (and more so after the isotrack fit), deeper and more-forward cells shift charge out of TS4 into the tail, causing this heatmap to show a gradient from green (shallow/central) to red (deep/forward).
- **What to look for:** if all cells are the same green, the placeholder deltas are too small. After the real isotrack fit the gradient should match the measured TS5/TS4 variation.

**Panels 2 & 5 — SOI+1 (TS5) charge heatmap (HB / HE)**
- Colour map: RdYlGn_r (reversed — red = high leakage, green = low leakage).
- Same layout as the SOI heatmaps but showing the out-of-time tail fraction in TS5. This is the most diagnostic panel: deeper and more-forward cells should show more red (higher tail leakage).
- Using a single global shape 206 for all cells means MAHI always uses the same TS5 template fraction regardless of cell position; cells shown in red here are mis-modelled and have their OOT subtraction underestimated.
- **What to look for:** the gradient should increase smoothly with depth and ieta. Jumps or discontinuities after the isotrack fit would indicate outlier cells needing special treatment.

**Panels 3 & 6 — Shape overlay (HB / HE)**
- X-axis: time in ns, zoomed to 50–200 ns.
- Y-axis: normalised dQ/dt.
- Overlays up to 8 representative (ieta, depth) cells selected uniformly across the subdetector, each drawn in a distinct plasma-colourmap colour. The grey dashed line is the global default shape 206.
- **What to look for:** coloured lines that deviate from the grey dashed reference on the tail side (after 125 ns = TS5) represent cells whose pulse is broader/later than the global template. The spread of lines around the grey reference quantifies the systematic error introduced by using a single shape.

---

### Plot 3 — `outputs/pulse_shape_params.pdf`  (`plot_params`)

**Purpose:** show explicitly how each of the four free LogNormal parameters (m₁, σ₁, m₂, σ₂) varies with depth and ieta, so one can assess how large the corrections are relative to the shape 206 baseline and whether the linear model is adequate once isotrack fits replace the current estimates.

**Layout:** 2 rows × 4 columns (row 1 = HB, row 2 = HE; columns = m₁, σ₁, m₂, σ₂).

**Each panel:**
- X-axis: depth index (1 = innermost).
- Y-axis: the LogNormal parameter value in its natural units (ns for m₁, m₂; dimensionless for σ₁, σ₂).
- One coloured line per ieta ring (every third ring plotted to avoid clutter; HB uses circle markers, HE uses square markers).
- A grey dashed horizontal line marks the single global default value from shape 206.

**Reading the eight panels:**

| Column | Parameter | Physical meaning |
|--------|-----------|-----------------|
| 1 | m₁ (fast-component median, ns) | Position of the pulse peak. Lines above the grey line → peak arrives later than shape 206 assumes. Slope with depth = `_DELTA_M1_DEPTH_HB/HE`. |
| 2 | σ₁ (fast-component width) | Width/skewness of the rising edge. Higher σ → broader peak, more charge in TS3 and TS5. Slope = `_DELTA_S1_DEPTH_HB/HE`. |
| 3 | m₂ (slow-component median, ns) | Position of the tail component. Most sensitive to depth; controls TS5/TS4 ratio directly. Slope = `_DELTA_M2_DEPTH_HB/HE`. |
| 4 | σ₂ (slow-component width) | Breadth of the tail. Higher σ → tail spreads into TS6+. Slope = `_DELTA_S2_DEPTH_HB/HE`. |

- In the HE row, lines for different ieta values are spread further apart than in HB because `params_HE` adds both a depth term and an ieta term (Δieta = ieta − 16); cells at ieta = 29, depth 7 sit furthest above the grey line.

**Why the lines are straight now, and why they will become curves after the isotrack fit:**
The current model is a simple linear function of depth (`DEFAULT + depth × _DELTA_*`), so every line is straight by construction — a fixed slope for every ieta ring, producing a fan of parallel lines. Once the `_DELTA_*` constants are replaced with values fitted from isotrack TS5/TS4 and TS3/TS4 ratios per (ieta, depth) cell, the lines will in general become curves because: (1) hadronic shower development follows a Gamma-function profile in shower depth — the pulse broadening per additional depth layer is not constant and tends to saturate at large depth; (2) the ieta and depth effects compound rather than simply add (a deep cell at high ieta accumulates both more absorber and a longer slant path), which may require a `depth × Δieta` cross-term; (3) the fitted values per cell may reveal non-monotonic behaviour at geometry boundaries (e.g. the HB/HE overlap at ieta=16–17).

- **What to look for:** if the fitted lines fan out with unequal slopes or curve noticeably, the linear model is inadequate and a 2-D polynomial or per-cell lookup table will be needed. If the lines remain nearly parallel and equally spaced after the fit, the linear model is adequate and only the slope constants need updating.
