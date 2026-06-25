"""
HCAL HB/HE SiPM Pulse Shape Study
====================================
Reproduces the CMSSW default HB/HE SiPM pulse shape (shape 206) exactly,
validates it against the data-derived shapes (207, 208), and provides a
framework for ieta/depth-dependent variants.

CMSSW shape model — what the code actually does
------------------------------------------------
Shape 206 is implemented in HcalPulseShapes::analyticPulseShapeSiPMHE()
(CalibCalorimetry/HcalAlgos/src/HcalPulseShapes.cc, CMSSW_15_1_0).

It is a weighted sum of two Log-Normal distributions using the ROOT
TMath::LogNormal(x, sigma, theta, m) convention:

    LN(x; sigma, theta, m) =  1 / ((x-theta) * sigma * sqrt(2*pi))
                             * exp( -(ln((x-theta)/m))^2 / (2*sigma^2) )
    for x > theta, else 0

where:
  theta  = location parameter — the hard lower bound of the distribution, in ns.
           The signal is identically zero for t <= theta.  Set by the earliest
           possible photon arrival time in each component.
  m      = scale parameter — the median of the distribution, in ns.
           Larger m = peak shifts to later time.
  sigma  = shape parameter — the log-space standard deviation (dimensionless).
           Larger sigma = broader, more skewed distribution.

The two-component sum is evaluated at 0.5 ns steps and normalised by its
positive sum — exactly as HcalSiPMShape::computeShape() does in
SimCalorimetry/HcalSimAlgos/src/HcalSiPMShape.cc.

Shape 207 (siPMShapeData2018_) and shape 208 (siPMShapeMCRecoRun3_) are
hardcoded 250-float lookup tables at 1 ns binning, stored directly in
HcalPulseShapes.cc. They serve as the ground-truth reference against which
the analytical shape 206 is validated here.

Current CMSSW limitation
--------------------------
A single global shape (206) is assigned to every HB and HE channel via the
conditions database (HcalMCParam::signalShape). The shape lookup happens in
HcalShapes::shape() → HcalSiPMShape::computeShape(), with no branching on
ieta or depth.

In reality the pulse shape varies across the detector because:
  - Higher depth → more brass absorber in front of the scintillator → hadronic
    shower arrives later → pulse peak shifts to later time (larger m) and
    the distribution broadens (larger sigma).
  - Higher |ieta| in HE → tracks traverse the detector at steeper angles →
    longer effective path through scintillator and fiber → later, broader pulse.

Using a single wrong template in MAHI/DLPHIN reconstruction biases the
per-channel energy estimate, especially in TS5 (the out-of-time tail).

What needs to be done next (open tasks)
-----------------------------------------
NEXT STEP 1 — Measure the actual ieta/depth dependence from data:
  Extract isolated-track (isotrack) events from Run 3 data.
  For each track matched to an HCAL cell, record the ratio TS5/TS4 (and
  TS3/TS4) from the raw digi. Bin these ratios by (ieta, depth).
  The variation of TS5/TS4 with (ieta, depth) directly encodes how the
  pulse tail grows — this is what the LogNormal parameters M and sigma
  must reproduce.
  Reference tool: HcalIsoTrkAnalyzer in
  Calibration/HcalCalibAlgos/plugins/HcalIsoTrkAnalyzer.cc

NEXT STEP 2 — Fit LogNormal parameters to isotrack TS ratios:
  For each (ieta, depth) bin, find M1, sigma1, M2, sigma2 such that the
  TS5/TS4 and TS3/TS4 ratios predicted by build_shape_206() match the
  measured ratios. A simple chi-squared minimisation (scipy.optimize.minimize)
  over the four free parameters per cell is sufficient as a starting point.
  The _DELTA_* constants in this file are the linear-approximation placeholders
  that will be replaced by the fitted values.

NEXT STEP 3 — Inject ieta/depth-dependent shapes into CMSSW:
  Option A (recommended for a first version): extend HcalSiPMShape to accept
    per-channel LogNormal parameters read from a new conditions object
    (HcalPulseShapeParameters in CondFormats/HcalObjects). The MC shape ID
    stays 206 but the parameters become channel-dependent.
  Option B: create new shape IDs (e.g. 209 = HB depth-2, 210 = HE ieta-25)
    and register them in HcalShapes.cc. Simpler but creates a combinatorial
    explosion of IDs.
  Either way, the mcShape field in HcalMCParam must be updated via the
  conditions database for each channel.

NEXT STEP 4 — Validate in full MC:
  Run the modified simulation on TTbar or MinBias MC. Compare the digi
  TS5/TS4 distribution per (ieta, depth) cell between the new depth-dependent
  shapes and the current single-shape baseline. The target is that the MC
  digi shape matches the isotrack data shape from NEXT STEP 1.

Output files produced by this script
--------------------------------------
  outputs/default_pulse_shape.pdf     — shape 206 (analytical) vs 207 and 208
                                        (data LUTs), plus TS fraction table
  outputs/ieta_depth_pulse_shapes.pdf — heatmaps and overlays with placeholder
                                        ieta/depth scaling (see NEXT STEP 1-2)
  outputs/pulse_shape_params.pdf      — how M and sigma vary with ieta/depth
                                        under the placeholder linear model
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")   # non-interactive backend — required on lxplus/batch (no display)
import matplotlib.pyplot as plt
import os

# np.trapezoid was added in NumPy 2.0; lxplus currently ships NumPy 1.x
# getattr falls back to the old np.trapz name transparently.
_trapz = getattr(np, 'trapezoid', np.trapz)


# ===========================================================================
# TIME AXIS
# ===========================================================================
# CMSSW represents the SiPM pulse shape internally at 0.5 ns resolution.
# The relevant constants live in:
#   CalibCalorimetry/HcalAlgos/interface/HcalPulseShapes.h
#     static constexpr float deltaTSiPM_    = 0.5;   // ns per bin
#     static constexpr float invDeltaTSiPM_ = 2.0;   // bins per ns  (= 1/deltaTSiPM_)
#     static constexpr int   nBinsSiPM_     = 250;   // bins in nBinsSiPM_ sense
#
# HcalSiPMShape (SimCalorimetry/HcalSimAlgos/src/HcalSiPMShape.cc) allocates:
#   nBins_ = nBinsSiPM_ * invDeltaTSiPM_ = 250 * 2 = 500 bins
# and fills them as:
#   nt_[j] = analyticPulseShape(j * deltaTSiPM_)   for j = 0..499
# i.e. it evaluates the analytic function at t = 0, 0.5, 1.0, ..., 249.5 ns.
# The origin t = 0 is the photon arrival time (the shape's own time zero); it
# carries NO absolute-time information about where the SOI sits.
#
# We match this 500-bin / 250 ns window here so the fine grid is identical to
# what CMSSW evaluates.  The full 10-TS × 25 ns = 250 ns readout window is
# covered, making OOT tail contributions to neighbouring TS visible.
#
# --- How the absolute-time offset (t0) is determined ---
#
# SIMULATION side (HcalSiPMHitResponse::add, src/HcalSiPMHitResponse.cc):
#   For each PCaloHit, CMSSW computes
#       tzero = timePhase − (hit_time − tof) − BUNCHSPACE × (binOfMaximum − phaseShift)
#   with defaults for HB/HE (HcalSimParameterMap.cc line 9):
#       timePhase    = 5 ns
#       binOfMaximum = 5   (1-based TS index of the SOI)
#       phaseShift   = 1   (CaloHitResponse default)
#       BUNCHSPACE   = 25  ns  (CaloHitResponse.h)
#   For an on-time hit (hit_time = tof):
#       tzero = 5 − 0 − 25 × (5 − 1) = −95 ns
#   Each photon is then placed at fine-bin:
#       t_bin = int(t_pe × invDeltaTSiPM_ + (−tzero × invDeltaTSiPM_) + 0.5)
#             = int(t_pe × 2 + 190 + 0.5)
#   where t_pe is drawn from the shape distribution (peak near 3 ns).
#   The shape peak (t_pe ≈ 3 ns) lands at t_bin ≈ 196 = absolute time 98 ns.
#   With 50 fine-bins per TS, TS4 spans fine-bins 200–249 (100–124.5 ns).
#   The bulk of the charge (49 %) falls in TS4 — the designated SOI — while
#   the fast-rising leading edge (45 %) spills into TS3 (75–100 ns).
#   binOfMaximum=5 (1-based) → SOI = TS4 (0-based) → confirmed consistent.
#
# RECONSTRUCTION side (PulseShapeFunctor.cc + HcalConstants.h):
#   The reco uses a 256-bin, 1 ns/bin array (pulse_hist, maxPSshapeBin=256).
#   pulse_hist[i] = pulse.at(i) — i.e. the shape value at integer ns i.
#   For LUT shapes 207/208 (already at 1 ns binning): pulse_hist[i] = LUT[i].
#   The reco treats bin i as corresponding to a time offset of
#       t_rel = (i − iniTimeShift)  ns  relative to the SOI start
#   with iniTimeShift = 92.5 ns  (HcalConstants.h).
#   Equivalently: the hit is assumed to arrive at bin ≈ 92.5 (the "t0" of the
#   reco shape array), and the shape rises and peaks ≈ 18 ns later (LUT 207
#   peak at bin 18), placing the peak at bin 18 − 0 + 92.5 = 110.5, i.e.
#   t_rel = 18 ns past the SOI start.  TS4 (SOI) covers [0, 25) ns relative
#   to its start, so 18 ns is well within the SOI window — correct alignment.
#
# --- Python script convention ---
#
# We choose a simpler but equivalent convention:
#   t = [0, 0.5, 1.0, ..., 249.5 ns]  (the shape's own time frame, origin at 0)
#   The analytic shape 206 peaks at t ≈ 3 ns on this axis.
#   build_shape() then applies a rigid integer-bin shift so the peak lands at
#       SOI_START = SOI_IDX × TS_WIDTH = 4 × 25 = 100 ns
#   which is the leading edge of the TS4 (SOI) window on our absolute axis.
#
# CMSSW cross-check:
#   CMSSW simulation:  shape peak at ~98 ns absolute (t_bin=196 × 0.5 ns),
#                      which is 2 ns before TS4 start (100 ns).
#                      The majority of charge (49 %) still falls in TS4.
#   This script:       shape peak shifted exactly to 100 ns (TS4 leading edge).
#   Discrepancy:       ~2 ns.  This is a sub-TS-width alignment difference
#                      caused by the +0.5 rounding in int(t_pe×2+190+0.5) and
#                      the continuous distribution around the peak.  It does not
#                      affect TS fraction integrals at the level relevant for
#                      pulse-shape fitting (TS4 still carries the majority in
#                      both conventions). No change to the shift logic is needed.
#   CMSSW reco:        iniTimeShift=92.5 places the on-time hit at bin 92.5;
#                      shape 207 rises 18 ns later → peak at bin 110.5 → 18 ns
#                      into the TS4 window.  Our 100 ns anchor is the TS4 start,
#                      so our aligned peak also falls inside TS4, matching CMSSW.
#
# SOI_IDX = 4 (0-based) matches the CMSSW default binOfMaximum = 5 (1-based),
# which is the HB/HE default in HcalSimParameterMap.cc and also the assumption
# hardcoded in MahiFit (line 310: delta = 4 - tsOffset, anchored to TS4).

DT        = 0.5                    # ns per fine bin  (= HcalPulseShapes::deltaTSiPM_)
TS_WIDTH  = 25.0                   # ns per Time Slice (= LHC bunch spacing)
N_TS      = 10                     # number of TS in the MC digi readout window
T_MAX     = N_TS * TS_WIDTH        # 250 ns — total time axis length
SOI_IDX   = 4                      # TS index (0-based) of the Sample Of Interest
                                   # binOfMaximum=5 (1-based CMSSW) → SOI=TS4 (0-based)
SOI_START = SOI_IDX * TS_WIDTH     # 100 ns — leading edge of the SOI window on t-axis
                                   # Shift target: build_shape() rolls shape peak here.

# Fine time axis: t[j] = j × DT = j × 0.5 ns, j = 0..499
# Origin (t=0): the shape's own time zero — the photon arrival / hit time.
# The analytic shape 206 peaks near t=3 ns on this raw axis.
# After the shift in build_shape(), the peak moves to SOI_START = 100 ns.
t = np.arange(0, T_MAX, DT)


# ===========================================================================
# SHAPE 206 — ANALYTICAL REPRODUCTION
# ===========================================================================
# Source: HcalPulseShapes::analyticPulseShapeSiPMHE()
#         CalibCalorimetry/HcalAlgos/src/HcalPulseShapes.cc  (CMSSW_15_1_0)
#         Lines 575-579 of that file.
#
# This function is the CMSSW default pulse shape for HB and HE SiPM channels
# (shape ID 206, also called HE2018 in the HcalShapes enum:
#   SimCalorimetry/HcalSimAlgos/interface/HcalShapes.h
#   enum { ..., HE2018 = 206, ... }).
#
# The function returns a weighted sum of two Log-Normal kernels:
#
#   f(t) = A1 * LN(t; S1, TH1, M1)  +  A2 * LN(t; S2, TH2, M2)
#
# where LN is ROOT TMath::LogNormal(x, sigma, theta, m):
#   for x > theta:  1/((x-theta)*sigma*sqrt(2*pi)) * exp(-(ln((x-theta)/m))^2/(2*sigma^2))
#   for x <= theta: 0
#
# Exact C++ code (HcalPulseShapes.cc lines 575-579):
#   double A1(5.204 / 6.94419), sigma1_shape(0.5387), theta1_loc(-0.3976), m1_scale(4.428);
#   double A2(1.855 / 6.94419), sigma2_shape(0.8132), theta2_loc(7.025),   m2_scale(12.29);
#   return onePulse(t, A1, sigma1_shape, theta1_loc, m1_scale)
#        + onePulse(t, A2, sigma2_shape, theta2_loc, m2_scale);
#
# onePulse wraps TMath::LogNormal with a (t < theta) ? 0 guard.
#
# This result is then normalised in HcalSiPMShape::computeShape() by dividing
# by the positive sum of all 500 evaluated bins:
#   for j in 0..499:  nt_[j] = analyticPulseShape(j * 0.5)
#   norm = sum(nt_[j] for j where nt_[j] > 0)
#   for j in 0..499:  nt_[j] /= norm

# ------------- exact parameter values from HcalPulseShapes.cc -------------
# Component 1 — "fast" LogNormal (dominates the rising edge and peak)
_LN_A1  = 5.204 / 6.94419   # amplitude = 0.749403
                              # Numerator 5.204 and denominator 6.94419 come from
                              # the original laser-data fit (Iouri M., Spring 2016).
                              # The ratio normalises the two components relative to
                              # the total integral of the two-LogNormal sum.
_LN_S1  = 0.5387             # sigma1_shape: log-space std dev of component 1.
                              # Controls how broad/skewed the fast peak is.
                              # Dimensionless.
_LN_TH1 = -0.3976            # theta1_loc: lower bound (location) of component 1 in ns.
                              # Signal is 0 for t <= theta1.  Slight negative value
                              # allows the distribution to start just before t=0.
_LN_M1  =  4.428             # m1_scale: median of component 1 in ns.
                              # This is the peak position of the fast component.

# Component 2 — "slow" LogNormal (dominates the out-of-time tail)
_LN_A2  = 1.855 / 6.94419   # amplitude = 0.267130  (much smaller than A1)
_LN_S2  = 0.8132             # sigma2_shape: broader than component 1 → longer tail
_LN_TH2 =  7.025             # theta2_loc: starts later (7 ns) → slow component
                              # only contributes after the fast peak
_LN_M2  = 12.29              # m2_scale: median of component 2 in ns (later than M1)

_SQRT2PI = np.sqrt(2.0 * np.pi)   # pre-computed constant for the LogNormal formula


def _lognormal_root(x, sigma, theta, m):
    """
    Vectorised implementation of ROOT TMath::LogNormal(x, sigma, theta, m).

    ROOT source: math/mathcore/src/TMath.cxx, TMath::LogNormal().
    Formula for x > theta:
        1 / ((x-theta) * sigma * sqrt(2*pi))
        * exp( -(ln((x-theta)/m))^2 / (2*sigma^2) )

    Parameters
    ----------
    x     : numpy array — time values in ns
    sigma : float — shape parameter (log-space std dev, dimensionless)
    theta : float — location parameter / lower bound (ns); output is 0 for x <= theta
    m     : float — scale parameter = median of the distribution (ns)

    Returns
    -------
    numpy array, same shape as x, with zeros where x <= theta.
    """
    out  = np.zeros_like(x, dtype=float)
    mask = x > theta          # causal: distribution is strictly zero below the lower bound
    xm   = x[mask] - theta   # shifted variable; must be > 0 for log to be defined
    out[mask] = (
        np.exp(-0.5 * (np.log(xm / m) / sigma) ** 2)
        / (xm * sigma * _SQRT2PI)
    )
    return out


def build_shape_206(tarr, A1=_LN_A1, S1=_LN_S1, TH1=_LN_TH1, M1=_LN_M1,
                          A2=_LN_A2, S2=_LN_S2, TH2=_LN_TH2, M2=_LN_M2,
                          A3=0.0,    S3=0.5,    TH3=-0.4,     M3=2.0):
    """
    Evaluate the CMSSW shape 206 kernel on time array tarr.

    Supports two (default) or three LogNormal components.
    The third component (A3=0 by default) is used during fitting to reproduce
    the pre-pulse shoulder (TS3) that the two-component model cannot capture.

    Normalisation: divide by positive sum, matching HcalSiPMShape::computeShape.
    """
    raw = (A1 * _lognormal_root(tarr, S1, TH1, M1)
         + A2 * _lognormal_root(tarr, S2, TH2, M2))
    if A3 != 0.0:
        raw += A3 * _lognormal_root(tarr, S3, TH3, M3)
    pos_sum = raw[raw > 0].sum()
    if pos_sum > 0:
        raw /= pos_sum
    return raw


# ===========================================================================
# SHAPE 206 — CMSSW SAMPLED FORMS
# ===========================================================================
# The Python function build_shape_206() evaluates the analytic formula on the
# continuous fine grid `t` (0.5 ns steps).  CMSSW produces two distinct
# discrete versions of the same formula that are worth comparing explicitly:
#
# (A) HcalSiPMShape::computeShape() — the simulation nt_ array
#     Source: SimCalorimetry/HcalSimAlgos/src/HcalSiPMShape.cc
#     Fills 500 bins as:
#       nt_[j] = analyticPulseShapeSiPMHE(j * deltaTSiPM_)   j = 0..499
#     then normalises by sum(nt_[j] > 0).
#     This is identical to build_shape_206(t) because both evaluate the same
#     formula at t = j * 0.5 ns.  No difference is expected at the precision
#     of double arithmetic.
#
# (B) PulseShapeFunctor — the reconstruction pulse_hist array
#     Source: RecoLocalCalo/HcalRecAlgos/src/PulseShapeFunctor.cc, line 27:
#       pulse_hist[i] = pulse(i)   i = 0..255
#     where pulse(i) calls HcalPulseShape::at(i) which does:
#       int jtime = int(i * invDeltaTSiPM_ + 0.5) = int(i * 2.0 + 0.5) = 2*i
#       return nt_[jtime]
#     So pulse_hist[i] = nt_[2*i] — the 500-bin array sub-sampled at every
#     other bin (1 ns steps).  The reco template is therefore the analytic
#     function evaluated at t = 0, 1, 2, ..., 249 ns (integer ns only).
#     This 1 ns sampling is coarser than the 0.5 ns nt_ array and introduces
#     visible step artefacts on the rapidly-rising leading edge of the pulse.


def build_shape_206_cmssw_nt():
    """
    Reproduce the CMSSW HcalSiPMShape nt_ array (500 bins, 0.5 ns/bin).

    Mimics HcalSiPMShape::computeShape(206):
      for j in 0..499: nt_[j] = analyticPulseShapeSiPMHE(j * 0.5)
      norm = sum(nt_[j] for j if nt_[j] > 0)
      for j in 0..499: nt_[j] /= norm

    This is numerically identical to build_shape_206(t) because both evaluate
    the same formula at the same 0.5 ns grid points.  Included for explicitness
    and to serve as the base for build_shape_206_cmssw_reco().

    Returns
    -------
    nt : numpy array shape (500,) — normalised nt_ values on the 0.5 ns grid
    """
    return build_shape_206(t)   # t is the global 0..249.5 ns array at 0.5 ns steps


def build_shape_206_cmssw_reco():
    """
    Reproduce the CMSSW pulse_hist array used by PulseShapeFunctor / MAHI (250 bins, 1 ns/bin).

    Source: RecoLocalCalo/HcalRecAlgos/src/PulseShapeFunctor.cc line 27:
      pulse_hist[i] = pulse(i)   i = 0..255
    where pulse(i) → HcalSiPMShape::operator()(i) → nt_[int(i * 2.0 + 0.5)] = nt_[2*i].

    The reco shape is therefore the nt_ array sub-sampled at even indices only:
      pulse_hist[i] = nt_[2*i]   i = 0..249
    — equivalently, the analytic function evaluated at integer ns: t = 0, 1, ..., 249.

    The 1 ns binning is coarser than the 0.5 ns nt_ array.  On the fast rising
    edge (t ≈ 0–5 ns in the raw frame, ≈ 97–102 ns after SOI shift) this introduces
    a visible staircase that is absent in the continuous 0.5 ns version.

    Returns
    -------
    t_1ns   : numpy array shape (250,) — integer ns time axis [0, 1, ..., 249]
    reco_nt : numpy array shape (250,) — normalised pulse_hist values
    """
    nt = build_shape_206_cmssw_nt()   # 500 bins at 0.5 ns
    reco_nt = nt[::2]                 # sub-sample: nt_[2*i] for i = 0..249
    t_1ns = t[::2]                    # matching time axis: 0, 1, ..., 249 ns
    return t_1ns, reco_nt


# ===========================================================================
# SHAPE 207 — DATA LUT (siPMShapeData2018_)
# ===========================================================================
# Source: HcalPulseShapes::computeSiPMShapeData2018()
#         CalibCalorimetry/HcalAlgos/src/HcalPulseShapes.cc  (CMSSW_15_1_0)
#
# This is a hardcoded lookup table derived from isolated-track phase scan runs
# recorded in 2017 at CMS:
#   Runs 294736-294740, 294929-294950 (May 2017)
#   Runs 298594-298598 (Jul 2017)
#   Runs 305744-305758 (Oct 2017)
#
# Each entry represents the average charge fraction in a 1 ns bin, integrated
# over the full detector response (scintillator + WLS fiber + SiPM + electronics).
# 250 values at 1 ns bins (bin j covers time [j, j+1) ns from the hit time),
# normalised so that sum(positive values) = 1.
#
# Shape 207 represents what the detector actually measured in 2017 data and
# is the primary reference for validating the analytical shape 206.

_LUT_207 = np.array([
    5.22174e-12, 7.04852e-10, 3.49584e-08, 7.78029e-07, 9.11847e-06, 6.39666e-05, 0.000297587, 0.000996661,
    0.00256618,  0.00535396,  0.00944073,  0.0145521,   0.020145,    0.0255936,   0.0303632,   0.0341078,
    0.0366849,   0.0381183,   0.0385392,   0.0381327,   0.0370956,   0.0356113,   0.0338366,   0.0318978,
    0.029891,    0.0278866,   0.0259336,   0.0240643,   0.0222981,   0.0206453,   0.0191097,   0.0176902,
    0.0163832,   0.0151829,   0.0140826,   0.0130752,   0.0121533,   0.01131,     0.0105382,   0.00983178,
    0.00918467,  0.00859143,  0.00804709,  0.0075471,   0.00708733,  0.00666406,  0.00627393,  0.00591389,
    0.00558122,  0.00527344,  0.00498834,  0.00472392,  0.00447837,  0.00425007,  0.00403754,  0.00383947,
    0.00365465,  0.00348199,  0.00332052,  0.00316934,  0.00302764,  0.0028947,   0.00276983,  0.00265242,
    0.00254193,  0.00243785,  0.00233971,  0.00224709,  0.0021596,   0.00207687,  0.0019986,   0.00192447,
    0.00185421,  0.00178756,  0.0017243,   0.00166419,  0.00160705,  0.00155268,  0.00150093,  0.00145162,
    0.00140461,  0.00135976,  0.00131696,  0.00127607,  0.00123699,  0.00119962,  0.00116386,  0.00112963,
    0.00109683,  0.0010654,   0.00103526,  0.00100634,  0.000978578, 0.000951917, 0.000926299, 0.000901672,
    0.000877987, 0.000855198, 0.00083326,  0.000812133, 0.000791778, 0.000772159, 0.000753242, 0.000734994,
    0.000717384, 0.000700385, 0.000683967, 0.000668107, 0.000652779, 0.00063796,  0.000623629, 0.000609764,
    0.000596346, 0.000583356, 0.000570777, 0.000558592, 0.000546785, 0.00053534,  0.000524243, 0.000513481,
    0.00050304,  0.000492907, 0.000483072, 0.000473523, 0.000464248, 0.000455238, 0.000446483, 0.000437974,
    0.0004297,   0.000421655, 0.00041383,  0.000406216, 0.000398807, 0.000391595, 0.000384574, 0.000377736,
    0.000371076, 0.000364588, 0.000358266, 0.000352104, 0.000346097, 0.00034024,  0.000334528, 0.000328956,
    0.00032352,  0.000318216, 0.000313039, 0.000307986, 0.000303052, 0.000298234, 0.000293528, 0.000288931,
    0.000284439, 0.00028005,  0.000275761, 0.000271567, 0.000267468, 0.000263459, 0.000259538, 0.000255703,
    0.000251951, 0.00024828,  0.000244688, 0.000241172, 0.00023773,  0.000234361, 0.000231061, 0.00022783,
    0.000224666, 0.000221566, 0.000218528, 0.000215553, 0.000212636, 0.000209778, 0.000206977, 0.00020423,
    0.000201537, 0.000198896, 0.000196307, 0.000193767, 0.000191275, 0.000188831, 0.000186432, 0.000184079,
    0.000181769, 0.000179502, 0.000177277, 0.000175092, 0.000172947, 0.000170841, 0.000168772, 0.000166741,
    0.000164745, 0.000162785, 0.000160859, 0.000158967, 0.000157108, 0.00015528,  0.000153484, 0.000151719,
    0.000149984, 0.000148278, 0.000146601, 0.000144951, 0.000143329, 0.000141734, 0.000140165, 0.000138622,
    0.000137104, 0.00013561,  0.000134141, 0.000132695, 0.000131272, 0.000129871, 0.000128493, 0.000127136,
    0.000125801, 0.000124486, 0.000123191, 0.000121917, 0.000120662, 0.000119426, 0.000118209, 0.00011701,
    0.000115829, 0.000114665, 0.000113519, 0.00011239,  0.000111278, 0.000110182, 0.000109102, 0.000108037,
    0.000106988, 0.000105954, 0.000104935, 0.00010393,  0.000102939, 0.000101963, 0.000101,    0.000100051,
    9.91146e-05, 9.81915e-05, 9.7281e-05,  9.63831e-05, 9.54975e-05, 9.46239e-05, 9.37621e-05, 9.2912e-05,
    9.20733e-05, 9.12458e-05,
], dtype=float)


# ===========================================================================
# SHAPE 208 — MC RECO RUN3 LUT (siPMShapeMCRecoRun3_)
# ===========================================================================
# Source: HcalPulseShapes::computeSiPMShapeMCRecoRun3()
#         CalibCalorimetry/HcalAlgos/src/HcalPulseShapes.cc  (CMSSW_15_1_0)
#
# The CMSSW comment reads: "modified shape 206 / 7.2 ns shift in 206".
# It is shape 206 (the LogNormal analytical function) evaluated with an
# additional 7.2 ns time offset baked in, then stored as a 1 ns LUT.
# This is the shape used for Run-3 MC reconstruction (recoShape=208 in
# HcalHardcodeCalibrations, CalibCalorimetry/HcalPlugins).
#
# The first 7 entries are zero because of the 7.2 ns shift:
# the pulse hasn't started yet for t < 7 ns in the shifted frame.
# 250 values at 1 ns bins.

_LUT_208 = np.array([
    0,           0,           0,           0,           0,           0,           0,           0.000117468,
    0.0031549,   0.0117368,   0.0219974,   0.0305776,   0.0365429,   0.0400524,   0.0415915,   0.0416765,
    0.0408111,   0.0394627,   0.0379353,   0.0363688,   0.0348152,   0.0332891,   0.0317923,   0.0303237,
    0.028883,    0.0274714,   0.0260914,   0.0247462,   0.0234392,   0.0221738,   0.0209531,   0.0197793,
    0.0186544,   0.0175796,   0.0165556,   0.0155823,   0.0146596,   0.0137866,   0.0129623,   0.0121853,
    0.0114539,   0.0107665,   0.0101213,   0.0095162,   0.00894934,  0.00841873,  0.0079224,   0.00745841,
    0.00702487,  0.00661995,  0.00624189,  0.00588898,  0.00555961,  0.00525223,  0.00496539,  0.0046977,
    0.00444786,  0.00421464,  0.00399689,  0.00379353,  0.00360355,  0.00342602,  0.00326004,  0.0031048,
    0.00295954,  0.00282355,  0.00269616,  0.00257676,  0.00246479,  0.00235972,  0.00226106,  0.00216834,
    0.00208117,  0.00199914,  0.00192189,  0.0018491,   0.00178044,  0.00171565,  0.00165445,  0.00159659,
    0.00154186,  0.00149003,  0.00144092,  0.00139435,  0.00135015,  0.00130816,  0.00126825,  0.00123027,
    0.00119412,  0.00115966,  0.0011268,   0.00109544,  0.00106548,  0.00103685,  0.00100946,  0.000983242,
    0.000958125, 0.000934047, 0.000910949, 0.000888775, 0.000867475, 0.000847,    0.000827306, 0.000808352,
    0.000790097, 0.000772506, 0.000755545, 0.000739182, 0.000723387, 0.000708132, 0.00069339,  0.000679138,
    0.000665352, 0.00065201,  0.000639091, 0.000626577, 0.00061445,  0.000602692, 0.000591287, 0.00058022,
    0.000569477, 0.000559044, 0.000548908, 0.000539058, 0.000529481, 0.000520167, 0.000511106, 0.000502288,
    0.000493704, 0.000485344, 0.000477201, 0.000469266, 0.000459912, 0.000448544, 0.000437961, 0.000428079,
    0.000418825, 0.000410133, 0.000401945, 0.00039421,  0.000386883, 0.000379924, 0.000373298, 0.000366973,
    0.000360922, 0.00035512,  0.000349545, 0.000344179, 0.000339003, 0.000334002, 0.000329163, 0.000324475,
    0.000319925, 0.000315504, 0.000311204, 0.000307017, 0.000302935, 0.000298954, 0.000295066, 0.000291267,
    0.000287553, 0.000283919, 0.000280361, 0.000276877, 0.000273462, 0.000270114, 0.000266831, 0.000263609,
    0.000260447, 0.000257343, 0.000254295, 0.0002513,   0.000248358, 0.000245467, 0.000242625, 0.000239831,
    0.000237083, 0.000234381, 0.000231723, 0.000229109, 0.000226536, 0.000224005, 0.000221514, 0.000219062,
    0.000216648, 0.000214272, 0.000211933, 0.00020963,  0.000207362, 0.000205129, 0.000202929, 0.000200763,
    0.000198629, 0.000196526, 0.000194455, 0.000192415, 0.000190405, 0.000188424, 0.000186472, 0.000184548,
    0.000182653, 0.000180784, 0.000178943, 0.000177127, 0.000175338, 0.000173574, 0.000171835, 0.00017012,
    0.000168429, 0.000166762, 0.000165119, 0.000163498, 0.000161899, 0.000160322, 0.000158767, 0.000157233,
    0.000155721, 0.000154228, 0.000152756, 0.000151304, 0.000149871, 0.000148457, 0.000147062, 0.000145686,
    0.000144327, 0.000142987, 0.000141664, 0.000140359, 0.000139071, 0.000137799, 0.000136544, 0.000135305,
    0.000134082, 0.000132874, 0.000131682, 0.000130505, 0.000129344, 0.000128196, 0.000127064, 0.000125945,
    0.00012484,  0.00012375,  0.000122672, 0.000121608, 0.000120558, 0.00011952,  0.000118495, 0.000117482,
    0.000116482, 0.000115493,
], dtype=float)


def load_shape_207():
    """
    Return a copy of the shape 207 LUT.

    Source: HcalPulseShapes::siPMShapeData2018_ (private member array)
            CalibCalorimetry/HcalAlgos/src/HcalPulseShapes.cc, CMSSW_15_1_0
            Filled by HcalPulseShapes::computeSiPMShapeData2018().

    Returns a fresh copy so callers can modify freely without corrupting _LUT_207.
    """
    return _LUT_207.copy()


def load_shape_208():
    """
    Return a copy of the shape 208 LUT.

    Source: HcalPulseShapes::siPMShapeMCRecoRun3_ (private member array)
            CalibCalorimetry/HcalAlgos/src/HcalPulseShapes.cc, CMSSW_15_1_0
            Filled by HcalPulseShapes::computeSiPMShapeMCRecoRun3().
    """
    return _LUT_208.copy()


def interpolate_to_grid(lut, lut_dt, tarr):
    """
    Resample a LUT onto an arbitrary time axis using linear interpolation.

    The LUT shapes 207 and 208 are stored at 1 ns binning in CMSSW, but our
    fine time axis `t` uses 0.5 ns bins.  This function bridges the two grids.
    Values outside the LUT time range are set to 0.

    Parameters
    ----------
    lut    : 1-D numpy array — the lookup table values
    lut_dt : float — bin width of the LUT in ns (1.0 for shapes 207/208)
    tarr   : 1-D numpy array — target time axis in ns (e.g. global `t`)

    Returns
    -------
    numpy array, same shape as tarr — LUT values interpolated onto tarr
    """
    t_lut = np.arange(len(lut)) * lut_dt   # time axis of the LUT
    return np.interp(tarr, t_lut, lut, left=0.0, right=0.0)


def _normalise(arr):
    """
    Divide arr by its positive sum.

    Matches the CMSSW normalisation convention used in both
    HcalSiPMShape::computeShape() and HcalPulseShapes::computeSiPMShapeData2018():
      norm = sum(val for val in arr if val > 0)
      arr[i] /= norm

    Negative values (never expected in a physical pulse shape) are left unchanged.
    """
    s = arr[arr > 0].sum()
    return arr / s if s > 0 else arr


# ===========================================================================
# DEFAULT PARAMETERS — shape 206 exact values
# ===========================================================================
# All values read directly from HcalPulseShapes.cc lines 577-578.
# Frozen — any ieta/depth dependence is expressed as offsets on top of these
# in params_HB() and params_HE().
#
# Keys mirror the C++ variable names for traceability:
#   shape_id  → the integer enum value HE2018 = 206 (HcalShapes.h)
#   ln_A1     → A1 in analyticPulseShapeSiPMHE
#   ln_S1     → sigma1_shape
#   ln_TH1    → theta1_loc
#   ln_M1     → m1_scale
#   (same pattern for component 2)

DEFAULT = dict(
    shape_id = 206,
    ln_A1    = 5.204 / 6.94419,  # 0.749403  fast-component amplitude
    ln_S1    = 0.5387,            # sigma1_shape: log-space std dev
    ln_TH1   = -0.3976,           # theta1_loc:   lower bound, ns
    ln_M1    =  4.428,            # m1_scale:     median (peak), ns
    ln_A2    = 1.855 / 6.94419,  # 0.267130  slow-component amplitude
    ln_S2    = 0.8132,            # sigma2_shape
    ln_TH2   =  7.025,            # theta2_loc, ns
    ln_M2    = 12.29,             # m2_scale, ns
)


# ===========================================================================
# SCALING COEFFICIENTS (linear offsets, to be updated with isotrack fits)
# ===========================================================================
# These linear offsets encode the expected physical trend: deeper layers /
# higher |ieta| → pulse peak shifts later (larger M) and broadens (larger S).
#
# Physical motivation for each constant:
#   _DELTA_M*_DEPTH_*  — each additional depth layer adds ~one brass absorber
#                        thickness, delaying the hadronic shower arrival by
#                        a few tenths of a ns.
#   _DELTA_S*_DEPTH_*  — more absorber also disperses the shower in time,
#                        broadening the pulse (sigma increases).
#   _DELTA_M*_DIETA_HE — at higher ieta the track angle increases; the
#                        longer slant path through scintillator + WLS fiber
#                        delays and smears the light collection (both M and S).
#
# Current values are order-of-magnitude estimates from the physical arguments
# above and serve as a sanity check for the (ieta, depth) variation.
# They will be replaced with values fitted from isotrack TS5/TS4 and TS3/TS4
# ratios binned by (ieta, depth).

_DELTA_M1_DEPTH_HB   = 0.25   # ns shift in fast-component median per depth layer above 1 (HB)
_DELTA_S1_DEPTH_HB   = 0.02   # broadening of fast-component sigma per depth layer (HB)
_DELTA_M2_DEPTH_HB   = 0.60   # ns shift in slow-component median per depth layer above 1 (HB)
_DELTA_S2_DEPTH_HB   = 0.03   # broadening of slow-component sigma per depth layer (HB)

_DELTA_M1_DEPTH_HE   = 0.30   # ns shift in fast-component median per depth layer (HE)
_DELTA_S1_DEPTH_HE   = 0.025  # broadening per depth layer (HE)
_DELTA_M2_DEPTH_HE   = 0.70   # ns shift in slow-component median per depth layer (HE)
_DELTA_S2_DEPTH_HE   = 0.035  # broadening per depth layer (HE)
_DELTA_M1_DIETA_HE   = 0.10   # ns shift in fast-component median per Δieta = (ieta - 16) (HE)
_DELTA_S1_DIETA_HE   = 0.015  # broadening per Δieta (HE)
_DELTA_M2_DIETA_HE   = 0.25   # ns shift in slow-component median per Δieta (HE)
_DELTA_S2_DIETA_HE   = 0.020  # broadening per Δieta (HE)


# ===========================================================================
# HCAL GEOMETRY
# ===========================================================================
# ieta and depth ranges for the Phase-1 Run-3 HB and HE detector.
# Source: HcalTopology::depthBinInformation() and HcalDDDSimConstants,
#         as read from the Run-3 geometry (CMSSW_15_1_0, scenario Run3).
#         Cross-checked against:
#           Geometry/CaloTopology/src/HcalTopology.cc
#
# HB: |ieta| = 1..16, uniformly 4 depths at every ring.
# HE: |ieta| = 16..29; the number of depth layers increases towards the
#     forward region because more absorber plates are instrumented there.
#     ieta=16 overlaps with HB at depth 1-3; ieta=29 is the most forward ring.
#
# HE_DMAX: maximum depth index for each HE ieta ring.
#   ieta 16      → 3 depths  (boundary ring, partial HE coverage)
#   ieta 17..24  → 4 depths
#   ieta 25..27  → 5 depths
#   ieta 28      → 6 depths
#   ieta 29      → 7 depths  (most forward, most absorber layers)

HB_IETA = (1,  16)   # (min_ieta, max_ieta) for HB
HE_IETA = (16, 29)   # (min_ieta, max_ieta) for HE

HB_DMAX = {i: 4 for i in range(1, 17)}   # all HB rings have 4 depths

HE_DMAX = {
    16: 3,
    17: 4, 18: 4, 19: 4, 20: 4, 21: 4, 22: 4, 23: 4, 24: 4,
    25: 5, 26: 5, 27: 5,
    28: 6,
    29: 7,
}


# ===========================================================================
# PARAMETER FUNCTIONS
# ===========================================================================
# Each function returns a dict with the eight LogNormal parameters for
# build_shape() / build_shape_206(), covering one specific (ieta, depth) cell.
#
# Design choices:
#   - Only M (median = peak position) and S (sigma = width) are varied.
#     theta (lower bound) is kept at the default because it represents the
#     physical minimum arrival time, which does not change with depth or angle.
#   - Amplitudes A1 and A2 are kept fixed; varying them would change the
#     relative weight of the fast/slow components, which is a second-order
#     effect not yet constrained by data.
#
# NEXT STEP 2: once the isotrack fit is done, replace _DELTA_* constants and
# remove the "PLACEHOLDER" labels in the docstrings.

def params_HB(ieta, depth):
    """
    LogNormal parameters for HB cell (ieta, depth).  [PLACEHOLDER SCALING]

    Depth effect only: deeper layers sit behind more brass absorber so the
    hadronic shower arrives later (M increases) and is more dispersed (S increases).
    The ieta effect in HB is negligible because barrel tracks are nearly normal
    to the tile plane across all ieta rings (θ ~ 90°, path length nearly constant).

    Parameters
    ----------
    ieta  : int — |ieta| of the HB cell, range 1..16
    depth : int — depth index of the HB cell, range 1..4

    Returns
    -------
    dict — keys ln_A1, ln_S1, ln_TH1, ln_M1, ln_A2, ln_S2, ln_TH2, ln_M2
    """
    dd = depth - 1   # offset from depth=1 (no correction applied at depth 1)
    return dict(
        ln_A1  = DEFAULT['ln_A1'],
        ln_S1  = DEFAULT['ln_S1'] + dd * _DELTA_S1_DEPTH_HB,   # PLACEHOLDER
        ln_TH1 = DEFAULT['ln_TH1'],
        ln_M1  = DEFAULT['ln_M1'] + dd * _DELTA_M1_DEPTH_HB,   # PLACEHOLDER
        ln_A2  = DEFAULT['ln_A2'],
        ln_S2  = DEFAULT['ln_S2'] + dd * _DELTA_S2_DEPTH_HB,   # PLACEHOLDER
        ln_TH2 = DEFAULT['ln_TH2'],
        ln_M2  = DEFAULT['ln_M2'] + dd * _DELTA_M2_DEPTH_HB,   # PLACEHOLDER
    )


def params_HE(ieta, depth):
    """
    LogNormal parameters for HE cell (ieta, depth).  [PLACEHOLDER SCALING]

    Two independent effects are combined linearly:

    Depth effect: same physical origin as HB but the HE absorber layers are
    thicker per plate, so the per-depth coefficient is larger.  Depth 1 here
    is not excluded from the correction (unlike HB) because HE depth 1 already
    sits after a significant amount of absorber.

    ieta effect: at higher |ieta|, tracks traverse the endcap at steeper angles
    (smaller θ from beam axis).  The longer effective slant path through the
    scintillator tile and WLS fiber delays light collection and broadens the
    pulse.  Δieta = ieta - 16 measures how far the ring is from the barrel
    boundary (Δieta = 0 at the HB/HE overlap, 13 at ieta=29).

    Parameters
    ----------
    ieta  : int — |ieta| of the HE cell, range 16..29
    depth : int — depth index, range 1..HE_DMAX[ieta]

    Returns
    -------
    dict — keys ln_A1, ln_S1, ln_TH1, ln_M1, ln_A2, ln_S2, ln_TH2, ln_M2
    """
    di = ieta - 16   # Δieta: 0 at HB/HE boundary, 13 at ieta=29
    return dict(
        ln_A1  = DEFAULT['ln_A1'],
        ln_S1  = DEFAULT['ln_S1'] + depth * _DELTA_S1_DEPTH_HE + di * _DELTA_S1_DIETA_HE,   # PLACEHOLDER
        ln_TH1 = DEFAULT['ln_TH1'],
        ln_M1  = DEFAULT['ln_M1'] + depth * _DELTA_M1_DEPTH_HE + di * _DELTA_M1_DIETA_HE,   # PLACEHOLDER
        ln_A2  = DEFAULT['ln_A2'],
        ln_S2  = DEFAULT['ln_S2'] + depth * _DELTA_S2_DEPTH_HE + di * _DELTA_S2_DIETA_HE,   # PLACEHOLDER
        ln_TH2 = DEFAULT['ln_TH2'],
        ln_M2  = DEFAULT['ln_M2'] + depth * _DELTA_M2_DEPTH_HE + di * _DELTA_M2_DIETA_HE,   # PLACEHOLDER
    )


# ===========================================================================
# BUILD SHAPE: EVALUATE → SHIFT TO SOI → INTEGRATE INTO TS BINS
# ===========================================================================

def build_shape(ln_A1=None, ln_S1=None, ln_TH1=None, ln_M1=None,
                ln_A2=None, ln_S2=None, ln_TH2=None, ln_M2=None,
                ln_A3=0.0,  ln_S3=0.5,  ln_TH3=-0.4,  ln_M3=2.0):
    """
    Full pipeline from LogNormal parameters to TS charge fractions.

    Steps:
      1. Evaluate build_shape_206() with given parameters (defaults → shape 206).
         The raw shape starts at t=0 (photon/hit time origin) and peaks near 3 ns.
      2. Apply a rigid integer-bin shift so the peak lands at
             SOI_START = 100 ns = SOI_IDX × TS_WIDTH = 4 × 25 ns.
         This places the peak at the leading edge of the TS4 (SOI) window on the
         absolute time axis t = [0, 250) ns.
         Origin of the 100 ns value: SOI is TS index 4 (0-based), matching CMSSW
         binOfMaximum=5 (1-based, default for HB/HE in HcalSimParameterMap.cc).
         In CMSSW simulation the tzero formula places the peak near 98 ns (2 ns
         before the TS4 leading edge); we anchor to 100 ns exactly.  The ~2 ns
         difference is sub-TS and does not affect integrated TS fractions at the
         precision needed for pulse-shape fitting.
         The shift is applied as an array roll at 0.5 ns resolution.
      3. Re-normalise after the shift (rolling discards a tiny far-tail fraction).
      4. Integrate the fine-grid shape over each 25 ns TS window using the
         trapezoidal rule to obtain the charge fraction per TS.
         → This gives the TS template vector used by MAHI/DLPHIN for fitting.

    Parameters
    ----------
    ln_A1, ln_S1, ln_TH1, ln_M1 : float or None — fast-component parameters.
        None → use DEFAULT values (reproduces shape 206 exactly).
    ln_A2, ln_S2, ln_TH2, ln_M2 : float or None — slow-component parameters.

    Returns
    -------
    ts_indices : numpy array shape (N_TS,) — [0, 1, ..., 9]
    ts_fracs   : numpy array shape (N_TS,) — charge fraction in each TS, sums to 1
    t_fine     : numpy array shape (500,)  — the 0.5 ns time axis (global `t`)
    shape_fine : numpy array shape (500,)  — normalised dQ/dt on t_fine
    """
    # Fill defaults for any parameter not explicitly supplied
    A1  = ln_A1  if ln_A1  is not None else DEFAULT['ln_A1']
    S1  = ln_S1  if ln_S1  is not None else DEFAULT['ln_S1']
    TH1 = ln_TH1 if ln_TH1 is not None else DEFAULT['ln_TH1']
    M1  = ln_M1  if ln_M1  is not None else DEFAULT['ln_M1']
    A2  = ln_A2  if ln_A2  is not None else DEFAULT['ln_A2']
    S2  = ln_S2  if ln_S2  is not None else DEFAULT['ln_S2']
    TH2 = ln_TH2 if ln_TH2 is not None else DEFAULT['ln_TH2']
    M2  = ln_M2  if ln_M2  is not None else DEFAULT['ln_M2']

    # Step 1 — evaluate the two- or three-LogNormal kernel
    c = build_shape_206(t, A1=A1, S1=S1, TH1=TH1, M1=M1,
                            A2=A2, S2=S2, TH2=TH2, M2=M2,
                            A3=ln_A3, S3=ln_S3, TH3=ln_TH3, M3=ln_M3)

    # Step 2 — shift peak to SOI_START (100 ns)
    # shift_bins > 0 → prepend zeros (peak was before SOI, move it later)
    # shift_bins < 0 → chop leading bins (peak was after SOI, move it earlier)
    peak_t     = t[np.argmax(c)]
    shift_bins = int(round((SOI_START - peak_t) / DT))
    if shift_bins > 0:
        c = np.concatenate([np.zeros(shift_bins), c[:-shift_bins]])
    elif shift_bins < 0:
        c = np.concatenate([c[-shift_bins:], np.zeros(-shift_bins)])

    # Step 3 — renormalise after the roll
    c = _normalise(c)

    # Step 4 — integrate into 25 ns TS windows
    # bpts = bins per TS = 25 ns / 0.5 ns = 50 fine bins per TS
    bpts = int(TS_WIDTH / DT)
    ts_f = np.array([
        _trapz(c[i*bpts:(i+1)*bpts], t[i*bpts:(i+1)*bpts])
        for i in range(N_TS)
    ])
    ts_f = np.maximum(ts_f, 0)   # guard against tiny negative rounding artefacts
    s = ts_f.sum()
    if s > 0:
        ts_f /= s   # normalise so TS fractions sum to 1

    return np.arange(N_TS), ts_f, t, c


def _shape_to_ts(shape_fine):
    """
    Integrate a fine-grid dQ/dt array into TS charge fractions.

    Equivalent to the last step of build_shape() but operates on an already-
    built fine-grid array (e.g. an interpolated LUT shape 207/208).
    Used to compute TS fractions for the validation comparison table.

    Parameters
    ----------
    shape_fine : numpy array shape (500,) — normalised dQ/dt on the global `t` axis

    Returns
    -------
    numpy array shape (N_TS,) — charge fraction per TS, sums to 1
    """
    bpts = int(TS_WIDTH / DT)   # 50 fine bins per 25 ns TS
    ts_f = np.array([
        _trapz(shape_fine[i*bpts:(i+1)*bpts], t[i*bpts:(i+1)*bpts])
        for i in range(N_TS)
    ])
    ts_f = np.maximum(ts_f, 0)
    s = ts_f.sum()
    if s > 0:
        ts_f /= s
    return ts_f


def _shift_to_soi(arr):
    """
    Shift a shape array so its peak aligns with SOI_START (100 ns).

    Used to align shapes 207 and 208 (which are in their own time frame)
    onto the same axis as shape 206 for visual comparison.

    Parameters
    ----------
    arr : numpy array shape (500,) — dQ/dt on the global `t` axis

    Returns
    -------
    numpy array shape (500,) — shifted and renormalised copy
    """
    pk = t[np.argmax(arr)]
    sb = int(round((SOI_START - pk) / DT))
    if sb > 0:
        arr = np.concatenate([np.zeros(sb), arr[:-sb]])
    elif sb < 0:
        arr = np.concatenate([arr[-sb:], np.zeros(-sb)])
    return _normalise(arr)


# ===========================================================================
# SCAN ALL (ieta, depth) CELLS
# ===========================================================================

def scan_all():
    """
    Compute shapes for every valid HB and HE (ieta, depth) cell.

    Iterates over all (ieta, depth) combinations defined by HB_IETA/HB_DMAX
    and HE_IETA/HE_DMAX, calls the appropriate param function, and builds
    the shape via build_shape().

    Returns
    -------
    hb : dict mapping (ieta, depth) → (ts_fracs, shape_fine) for HB cells
    he : dict mapping (ieta, depth) → (ts_fracs, shape_fine) for HE cells
    """
    hb, he = {}, {}
    for ieta in range(HB_IETA[0], HB_IETA[1] + 1):
        for d in range(1, HB_DMAX[ieta] + 1):
            _, tf, _, cf = build_shape(**params_HB(ieta, d))
            hb[(ieta, d)] = (tf, cf)
    for ieta in range(HE_IETA[0], HE_IETA[1] + 1):
        for d in range(1, HE_DMAX[ieta] + 1):
            _, tf, _, cf = build_shape(**params_HE(ieta, d))
            he[(ieta, d)] = (tf, cf)
    return hb, he


# ===========================================================================
# PLOT 1: DEFAULT SHAPE + VALIDATION AGAINST SHAPES 207 AND 208
# ===========================================================================

def load_digi_206(path='outputs/avg_digi_pulse.npy'):
    """
    Load the average MC digi pulse produced by digi_pulse_extraction/step3.

    Returns a numpy array of shape (N_TS,) with normalised TS fractions,
    or None if the file does not exist (step2/3 have not been run yet).
    """
    if os.path.exists(path):
        arr = np.load(path)
        s = arr.sum()
        return arr / s if s > 0 else arr
    return None


def plot_default():
    """
    Three-panel figure comparing shapes 206, digi_206, and 207.

    Left panel   — shape 206 dQ/dt on the 0.5 ns grid with TS band shading.
                   Shows the two-LogNormal structure and the SOI window.
    Centre panel — bar chart of TS charge fractions for 206, digi_206, and 207.
                   digi_206 is the average MC digi output (shape 206 + full
                   detector chain); the gap between digi_206 and 207 is what
                   the shape 206 parameter tuning must close.
    Right panel  — overlay of 206 (analytic), digi_206 (TS bars as step), and
                   207 (data LUT), all aligned to SOI_START.

    digi_206 is loaded from outputs/avg_digi_pulse.npy (produced by
    digi_pulse_extraction/step3_extract_pulse.py). If the file is not present
    the panel still renders without it, with a note in the title.

    Also prints a TS-by-TS comparison table to stdout.

    Saves to: outputs/default_pulse_shape.pdf
    """
    # Build shape 206 (analytical, 0.5 ns grid)
    ts_i, ts_f, t_fine, c_fine = build_shape()

    # Load shape 207 — normalise → resample to 0.5 ns grid → shift peak to SOI
    c207    = _shift_to_soi(interpolate_to_grid(_normalise(load_shape_207()), 1.0, t))
    ts_f207 = _shape_to_ts(c207)

    # Load digi_206 — average MC digi TS fractions from step3_extract_pulse.py
    ts_f_digi206 = load_digi_206()
    has_digi206  = ts_f_digi206 is not None

    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    digi_note = '' if has_digi206 else '  [digi_206 not available — run digi_pulse_extraction/step3]'
    fig.suptitle(
        'HCAL HB/HE SiPM Pulse Shapes — 206 (analytic) | digi_206 (MC digi avg) | 207 (data)\n'
        f'Source: HcalPulseShapes::analyticPulseShapeSiPMHE'
        f'  (CalibCalorimetry/HcalAlgos/src/HcalPulseShapes.cc){digi_note}',
        fontsize=10, fontweight='bold',
    )

    cmap_ts = plt.cm.tab10(np.linspace(0, 1, N_TS))

    # ── Left: continuous dQ/dt of shape 206 with TS shading ───────────────
    ax = axes[0]
    ax.plot(t_fine, c_fine, color='steelblue', lw=2,
            label='206 analytic (0.5 ns)')
    for i in range(N_TS):
        ax.axvspan(i * TS_WIDTH, (i+1) * TS_WIDTH, alpha=0.06, color=cmap_ts[i])
        ax.text((i+0.5)*TS_WIDTH, 0, f'TS{i}', ha='center', va='bottom',
                fontsize=7, color='grey')
    ax.axvline(SOI_START,            color='red', lw=1.4, ls='--',
               label=f'SOI start (TS{SOI_IDX})')
    ax.axvline(SOI_START + TS_WIDTH, color='red', lw=0.8, ls=':')
    ax.set_xlim(0, T_MAX)
    ax.set_ylim(0, 0.10)
    ax.set_xlabel('Time (ns)', fontsize=11)
    ax.set_ylabel('Normalised dQ/dt', fontsize=11)
    ax.set_title('Shape 206 — two-LogNormal SiPM kernel', fontsize=10)
    ax.grid(True, alpha=0.25)
    param_txt = (
        f'Component 1 (fast):\n'
        f'  A={DEFAULT["ln_A1"]:.4f}  σ={DEFAULT["ln_S1"]}'
        f'  θ={DEFAULT["ln_TH1"]}  m={DEFAULT["ln_M1"]} ns\n'
        f'Component 2 (slow):\n'
        f'  A={DEFAULT["ln_A2"]:.4f}  σ={DEFAULT["ln_S2"]}'
        f'  θ={DEFAULT["ln_TH2"]}  m={DEFAULT["ln_M2"]} ns'
    )
    ax.text(0.98, 0.98, param_txt, transform=ax.transAxes,
            fontsize=7, va='top', ha='right',
            bbox=dict(boxstyle='round', fc='white', alpha=0.85))
    ax.legend(fontsize=8, loc='upper right', bbox_to_anchor=(0.98, 0.62))

    # ── Centre: TS charge fractions bar chart — 206, digi_206, 207 ────────
    ax2  = axes[1]
    w    = 0.25
    off  = np.array([-w, 0, w])
    cols = ['steelblue', 'mediumpurple', 'darkorange']
    arrs = [ts_f, ts_f_digi206 if has_digi206 else np.zeros(N_TS), ts_f207]
    labs = ['206 analytic',
            'digi_206 (MC digi avg)' if has_digi206 else 'digi_206 (not available)',
            '207 — data LUT']
    alps = [0.82, 0.82 if has_digi206 else 0.3, 0.82]
    for arr, lab, col, o, al in zip(arrs, labs, cols, off, alps):
        bars = ax2.bar(ts_i + o, arr * 100, width=w, label=lab,
                       color=col, edgecolor='k', alpha=al)
    ax2.axvline(SOI_IDX - 0.5, color='red', lw=1.5, ls='--', label=f'SOI = TS{SOI_IDX}')
    ax2.axvline(SOI_IDX + 0.5, color='red', lw=1.5, ls='--')
    ax2.set_xlabel('Time Slice (TS)', fontsize=11)
    ax2.set_ylabel('Charge fraction (%)', fontsize=11)
    ax2.set_title('TS charge fractions: 206 | digi_206 | 207', fontsize=10)
    ax2.set_xticks(ts_i)
    ax2.set_xticklabels([f'TS{i}' for i in ts_i])
    ax2.legend(fontsize=8)
    ax2.grid(True, alpha=0.3, axis='y')

    # ── Right: shape overlay — 206 analytic, digi_206 (step), 207 ─────────
    ax3 = axes[2]
    ax3.plot(t, c_fine, color='steelblue', lw=2.0,
             label='206 analytic')
    if has_digi206:
        # digi_206 is TS-binned — draw as filled bars aligned to TS windows.
        # Height = fraction / TS_WIDTH to match dQ/dt units of the continuous shapes.
        for i, frac in enumerate(ts_f_digi206):
            ax3.bar(i * TS_WIDTH, frac / TS_WIDTH, width=TS_WIDTH,
                    align='edge', color='mediumpurple', alpha=0.35,
                    edgecolor='indigo', lw=0.8,
                    label='digi_206 (MC avg, TS bins)' if i == 0 else '')
    ax3.plot(t, c207, color='darkorange', lw=1.8, ls='--',
             label='207 — data LUT')
    ax3.axvline(SOI_START,            color='red', lw=1.2, ls='--',
                label=f'SOI ({SOI_START:.0f} ns)')
    ax3.axvline(SOI_START + TS_WIDTH, color='red', lw=0.7, ls=':')
    ax3.set_xlim(50, 200)
    ax3.set_ylim(bottom=0)
    ax3.set_xlabel('Time (ns)', fontsize=11)
    ax3.set_ylabel('Normalised dQ/dt', fontsize=11)
    ax3.set_title('206 (analytic) vs digi_206 (MC avg) vs 207 (data)\n'
                  '(zoomed ±3 TS around SOI)', fontsize=10)
    ax3.legend(fontsize=8)
    ax3.grid(True, alpha=0.25)

    # Print numerical TS comparison table
    print('\n  TS fraction comparison (shapes aligned to SOI):')
    hdr = f"  {'TS':>4}  {'206 analytic':>14}  {'207 (data)':>12}"
    if has_digi206:
        hdr += f"  {'digi_206':>10}  {'digi206-207':>12}"
    print(hdr)
    for i in range(N_TS):
        soi  = ' <- SOI' if i == SOI_IDX else ''
        line = (f'  TS{i}   {ts_f[i]*100:12.2f}%'
                f'  {ts_f207[i]*100:10.2f}%')
        if has_digi206:
            diff = (ts_f_digi206[i] - ts_f207[i]) * 100
            line += f'  {ts_f_digi206[i]*100:8.2f}%  {diff:+10.2f}%'
        print(line + soi)
    if has_digi206:
        print(f'\n  TS5/TS4 — 206: {ts_f[5]/ts_f[4]:.4f}  '
              f'digi_206: {ts_f_digi206[5]/ts_f_digi206[4]:.4f}  '
              f'207: {ts_f207[5]/ts_f207[4]:.4f}')
        print(f'  TS3/TS4 — 206: {ts_f[3]/ts_f[4]:.4f}  '
              f'digi_206: {ts_f_digi206[3]/ts_f_digi206[4]:.4f}  '
              f'207: {ts_f207[3]/ts_f207[4]:.4f}')

    plt.tight_layout(rect=[0, 0, 1, 0.90])
    out = 'outputs/default_pulse_shape.pdf'
    plt.savefig(out, bbox_inches='tight', dpi=150)
    plt.savefig(out.replace('.pdf', '.png'), bbox_inches='tight', dpi=150)
    plt.close()
    return out


# ===========================================================================
# PLOT 2: ieta/depth HEATMAPS AND OVERLAYS
# ===========================================================================

def _make_heatmap(ax, results, ieta_range, dmax_dict, ts_idx, title, cmap_name):
    """
    Draw a 2-D heatmap of TS charge fraction vs (ieta, depth).

    The colour of cell (ieta, depth) encodes what fraction of the total charge
    falls in TS `ts_idx`, expressed as a percentage.  Cells that are not
    defined in the geometry are left white (NaN).

    Parameters
    ----------
    ax        : matplotlib Axes
    results   : dict mapping (ieta, depth) → (ts_fracs, shape_fine)
    ieta_range: (min_ieta, max_ieta) tuple
    dmax_dict : dict mapping ieta → maximum depth
    ts_idx    : int — which TS to display (e.g. SOI_IDX=4 or SOI_IDX+1=5)
    title     : str — axes title
    cmap_name : str — matplotlib colormap name
    """
    ietas = list(range(ieta_range[0], ieta_range[1] + 1))
    max_d = max(dmax_dict[i] for i in ietas)
    mat   = np.full((max_d, len(ietas)), np.nan)
    for j, ieta in enumerate(ietas):
        for d in range(1, dmax_dict[ieta] + 1):
            if (ieta, d) in results:
                mat[d-1, j] = results[(ieta, d)][0][ts_idx] * 100   # convert to %
    vmin, vmax = np.nanmin(mat), np.nanmax(mat)
    im = ax.imshow(mat, origin='lower', aspect='auto', cmap=cmap_name,
                   vmin=vmin, vmax=vmax,
                   extent=[ieta_range[0]-0.5, ieta_range[1]+0.5, 0.5, max_d+0.5])
    for j, ieta in enumerate(ietas):
        for d in range(1, dmax_dict[ieta] + 1):
            v = mat[d-1, j]
            if not np.isnan(v):
                # choose white/black text based on colour brightness for readability
                brightness = (v - vmin) / max(vmax - vmin, 1e-9)
                tc = 'white' if brightness > 0.6 else 'black'
                ax.text(ieta, d, f'{v:.1f}', ha='center', va='center',
                        fontsize=6, color=tc)
    ax.set_xlabel('|ieta|', fontsize=9)
    ax.set_ylabel('Depth', fontsize=9)
    ax.set_title(title, fontsize=9)
    ax.set_yticks(range(1, max_d + 1))
    plt.colorbar(im, ax=ax, label='%', pad=0.02, shrink=0.85)


def _make_overlay(ax, results, ieta_range, dmax_dict, subdet, n=8):
    """
    Overlay dQ/dt shapes for a representative subset of (ieta, depth) cells.

    Selects up to `n` cells spread across the detector (one every len/n steps)
    and plots their fine-grid shapes together with the default shape 206 (grey
    dashed).  The spread of lines shows the expected variation of the pulse shape
    across the subdetector — cells far from the grey line are most mis-modelled
    by the single global shape 206.

    Parameters
    ----------
    ax        : matplotlib Axes
    results   : dict mapping (ieta, depth) → (ts_fracs, shape_fine)
    ieta_range: (min_ieta, max_ieta) tuple
    dmax_dict : dict mapping ieta → maximum depth
    subdet    : str — label for the plot title ("HB" or "HE")
    n         : int — maximum number of cells to overlay
    """
    keys = [(ieta, d)
            for ieta in range(ieta_range[0], ieta_range[1] + 1)
            for d in range(1, dmax_dict[ieta] + 1)
            if (ieta, d) in results]
    step = max(1, len(keys) // n)
    sel  = keys[::step][:n]
    cols = plt.cm.plasma(np.linspace(0.05, 0.95, len(sel)))
    _, _, _, cf_def = build_shape()   # shape 206 default for the reference line
    ax.plot(t, cf_def, color='grey', lw=2, ls='--', label='Default (206)', zorder=5)
    for (ieta, d), col in zip(sel, cols):
        ax.plot(t, results[(ieta, d)][1], color=col, lw=1.4, alpha=0.85,
                label=f'ieta={ieta},d={d}')
    ax.axvline(SOI_START,            color='red', lw=1.2, ls=':',
               label=f'SOI ({SOI_START:.0f} ns)')
    ax.axvline(SOI_START + TS_WIDTH, color='red', lw=0.7, ls=':')
    ax.set_xlim(50, 200)   # zoom to the region around SOI
    ax.set_ylim(bottom=0)
    ax.set_xlabel('Time (ns)', fontsize=9)
    ax.set_ylabel('Normalised dQ/dt', fontsize=9)
    ax.set_title(f'{subdet} — placeholder ieta/depth scaling\n'
                 f'(replace _DELTA_* after isotrack fit)',
                 fontsize=9)
    ax.legend(fontsize=6.5, ncol=1, loc='upper right')
    ax.grid(True, alpha=0.2)


def plot_ieta_depth(hb, he):
    """
    Six-panel figure showing ieta/depth variation of the pulse shape.

    Layout (2 rows × 3 columns):
      Row 1 (HB): SOI heatmap | SOI+1 heatmap | shape overlay
      Row 2 (HE): SOI heatmap | SOI+1 heatmap | shape overlay

    The SOI heatmap shows how much charge stays in the signal TS —
    it should be ~constant if the single global shape is a good model.
    The SOI+1 heatmap shows the out-of-time tail — this is what varies
    most with depth/ieta and is the primary motivation for per-cell shapes.

    Saves to: outputs/ieta_depth_pulse_shapes.pdf
    """
    fig = plt.figure(figsize=(20, 12))
    fig.suptitle(
        'HCAL HB + HE — ieta/depth-dependent pulse shapes (shape 206 LogNormal model)\n'
        'Scaling coefficients are linear-offset estimates — to be updated with isotrack TS ratio fits',
        fontsize=13, fontweight='bold',
    )
    ax = fig.add_subplot(2, 3, 1)
    _make_heatmap(ax, hb, HB_IETA, HB_DMAX, SOI_IDX,
                  f'HB  TS{SOI_IDX} (SOI) charge %', 'RdYlGn')
    ax = fig.add_subplot(2, 3, 2)
    _make_heatmap(ax, hb, HB_IETA, HB_DMAX, SOI_IDX+1,
                  f'HB  TS{SOI_IDX+1} (SOI+1) charge %', 'RdYlGn_r')
    ax = fig.add_subplot(2, 3, 3)
    _make_overlay(ax, hb, HB_IETA, HB_DMAX, 'HB', n=8)
    ax = fig.add_subplot(2, 3, 4)
    _make_heatmap(ax, he, HE_IETA, HE_DMAX, SOI_IDX,
                  f'HE  TS{SOI_IDX} (SOI) charge %', 'RdYlGn')
    ax = fig.add_subplot(2, 3, 5)
    _make_heatmap(ax, he, HE_IETA, HE_DMAX, SOI_IDX+1,
                  f'HE  TS{SOI_IDX+1} (SOI+1) charge %', 'RdYlGn_r')
    ax = fig.add_subplot(2, 3, 6)
    _make_overlay(ax, he, HE_IETA, HE_DMAX, 'HE', n=8)
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out = 'outputs/ieta_depth_pulse_shapes.pdf'
    plt.savefig(out, bbox_inches='tight', dpi=150)
    plt.savefig(out.replace('.pdf', '.png'), bbox_inches='tight', dpi=150)
    plt.close()
    return out


# ===========================================================================
# PLOT 3: LogNormal PARAMETER EVOLUTION vs DEPTH AND ieta
# ===========================================================================

def plot_params():
    """
    Eight-panel figure showing how M (peak position) and sigma (width) evolve.

    Layout: 2 rows (HB top, HE bottom) × 4 columns (m₁, σ₁, m₂, σ₂).
    Each panel shows the parameter value as a function of depth, with one
    line per ieta ring (every third ring for clarity).
    The grey dashed horizontal line marks the global default value (shape 206).

    Reading the plot:
      - Lines above the grey line → cells with a later, broader pulse than
        the global shape 206 assumes → MAHI underestimates their SOI+1 leakage.
      - Large spread between lines → the linear approximation breaks down and
        a more flexible parameterisation (e.g. a 2-D polynomial) may be needed
        after the isotrack fit.

    Saves to: outputs/pulse_shape_params.pdf
    """
    fig, axes = plt.subplots(2, 4, figsize=(20, 9))
    fig.suptitle(
        'LogNormal parameters vs ieta and depth  (HB + HE)\n'
        'PLACEHOLDER scaling — replace _DELTA_* constants after isotrack fit (NEXT STEP 2)',
        fontsize=13, fontweight='bold',
    )

    # Parameters to display and their human-readable labels
    pnames  = ['ln_M1',  'ln_S1',  'ln_M2',  'ln_S2']
    plabels = ['m₁ (median, ns)', 'σ₁ (shape)', 'm₂ (median, ns)', 'σ₂ (shape)']

    for col, (pn, pl) in enumerate(zip(pnames, plabels)):
        for row, (subdet, ieta_range, dmax, param_fn, marker) in enumerate([
            ('HB', HB_IETA, HB_DMAX, params_HB, 'o'),
            ('HE', HE_IETA, HE_DMAX, params_HE, 's'),
        ]):
            ax = axes[row, col]
            for ieta in range(ieta_range[0], ieta_range[1] + 1, 3):   # every 3rd ieta ring
                depths = list(range(1, dmax[ieta] + 1))
                vals   = [param_fn(ieta, d)[pn] for d in depths]
                ax.plot(depths, vals, marker=marker, ms=5, label=f'ieta={ieta}')
            ax.axhline(DEFAULT[pn], color='grey', ls='--', lw=1.5,
                       label='Default (206)')   # single-shape baseline for comparison
            ax.set_xlabel('Depth', fontsize=10)
            ax.set_ylabel(pl, fontsize=10)
            ax.set_title(f'{subdet}  {pl}', fontsize=10)
            ax.legend(fontsize=7, ncol=2)
            ax.grid(True, alpha=0.25)

    plt.tight_layout(rect=[0, 0, 1, 0.92])
    out = 'outputs/pulse_shape_params.pdf'
    plt.savefig(out, bbox_inches='tight', dpi=150)
    plt.savefig(out.replace('.pdf', '.png'), bbox_inches='tight', dpi=150)
    plt.close()
    return out


# ===========================================================================
# FIT SHAPE 206 PARAMETERS TO CORRECT FOR DIGITIZER DISTORTION
# ===========================================================================

def fit_shape_206_to_digi_target(digi_206_path='outputs/avg_digi_pulse.npy'):
    """
    Fit shape 206 LogNormal parameters so that the FULL DIGITIZER OUTPUT
    (mean(digitizer(shape_206_fitted))) matches shape 207.

    Strategy (iterative):
      Iteration 1: Run digitizer with default shape 206 → get avg_digi_pulse.npy
      Fit:         Find params so build_shape(params) TS fracs reproduce the
                   shape 207 TS fracs, corrected for the observed digitizer
                   distortion:
                     target_206 = shape_207 + (shape_206_default - avg_digi_default)
                   i.e. shape 206 must be shifted by the inverse of what the
                   digitizer does to it.
      Iteration 2: Update HcalPulseShapes.cc, rerun digitizer, check convergence.

    Requires avg_digi_pulse.npy from digi_pulse_extraction/step3_extract_pulse.py.
    If not present, falls back to fitting shape 206 directly to shape 207.

    Returns
    -------
    dict  — fitted parameters in DEFAULT key format, ready to pass to build_shape()
    """
    from scipy.optimize import minimize

    # Shape 207 TS fractions (target: what digi(shape_206_new) should produce)
    c207   = _shift_to_soi(interpolate_to_grid(_normalise(load_shape_207()), 1.0, t))
    ts_207 = _shape_to_ts(c207)

    # Default shape 206 TS fractions
    _, ts_206_default, _, _ = build_shape()

    # Load avg digi output from step3
    if os.path.exists(digi_206_path):
        ts_digi_default = np.load(digi_206_path)
        distortion = ts_digi_default - ts_206_default
        print(f'  Observed digitizer distortion (digi - shape_206 analytic):')
        for i, d in enumerate(distortion):
            print(f'    TS{i}: {d*100:+.2f}%')
        print(f'  Fitting shape 206 directly to shape 207.')
        print(f'  The inverse-distortion target was too aggressive (unphysical shapes).')
        print(f'  Distortion will be accounted for in the next iteration after rerunning digi.')
    else:
        print(f'  avg_digi_pulse.npy not found — fitting directly to shape 207')

    # The inverse-distortion target: shape_207 - (digi_default - shape_206_default)
    # This is what shape 206 must look like BEFORE the detector broadens it.
    if os.path.exists(digi_206_path):
        distortion = ts_digi_default - ts_206_default
        target_206 = ts_207 - distortion
        target_206 = np.maximum(target_206, 0)
        target_206 /= target_206.sum()
        print(f'  Inverse-distortion target_206 TS fractions:')
        for i, v in enumerate(target_206):
            print(f'    TS{i}: {v*100:.2f}%')
    else:
        target_206 = ts_207

    # Weights: emphasise TS3-TS6, down-weight pre-pulse (TS0-TS2)
    weights = np.array([0.1, 0.1, 0.1, 3.0, 1.0, 3.0, 2.0, 1.0, 0.5, 0.5])

    # Three-component LogNormal fit: x = [M1, S1, TH1, M2, S2, A2n, M3, S3, TH3, A3n]
    # Component 3 captures the pre-pulse shoulder (TS3) unreachable by 2 components.
    def objective(x):
        M1, S1, TH1, M2, S2, A2n, M3, S3, TH3, A3n = x
        _, ts_pred, _, _ = build_shape(
            ln_M1=M1, ln_S1=S1, ln_TH1=TH1,
            ln_M2=M2, ln_S2=S2, ln_A2=A2n / 6.94419,
            ln_A3=A3n / 6.94419, ln_S3=S3, ln_TH3=TH3, ln_M3=M3,
        )
        return float(np.sum(weights * (ts_pred - target_206) ** 2))

    x0 = [DEFAULT['ln_M1'], DEFAULT['ln_S1'], DEFAULT['ln_TH1'],
          DEFAULT['ln_M2'], DEFAULT['ln_S2'], 1.855,
          1.5,   0.8,   -2.0,  1.0]   # M3, S3, TH3, A3_num initial guess

    bounds = [
        (0.5,  8.0),    # M1
        (0.1,  1.5),    # S1
        (-3.0, 0.0),    # TH1
        (8.0,  20.0),   # M2: slow component, must be late
        (0.3,  2.0),    # S2
        (0.3,  4.0),    # A2_num
        (0.5,  6.0),    # M3: intermediate component
        (0.1,  2.0),    # S3
        (-5.0, 0.0),    # TH3
        (0.1,  3.0),    # A3_num
    ]

    res = minimize(objective, x0, method='L-BFGS-B', bounds=bounds,
                   options={'maxiter': 50000, 'ftol': 1e-12, 'gtol': 1e-8})

    M1, S1, TH1, M2, S2, A2n, M3, S3, TH3, A3n = res.x
    fitted = dict(
        ln_A1  = DEFAULT['ln_A1'],
        ln_S1  = S1,   ln_TH1 = TH1,  ln_M1 = M1,
        ln_A2  = A2n / 6.94419,
        ln_S2  = S2,   ln_TH2 = DEFAULT['ln_TH2'], ln_M2 = M2,
        ln_A3  = A3n / 6.94419,
        ln_S3  = S3,   ln_TH3 = TH3,  ln_M3 = M3,
    )

    _, ts_fitted, _, _ = build_shape(**fitted)

    print('\n=== Fit shape 206 — 3-component LogNormal (inverse-distortion target) ===')
    print(f'  Optimizer converged: {res.success}  (fun={res.fun:.2e})')
    print(f'\n  Component 1 (fast):  M1={M1:.4f}  S1={S1:.4f}  TH1={TH1:.4f}  A1=5.204/6.94419')
    print(f'  Component 2 (slow):  M2={M2:.4f}  S2={S2:.4f}  TH2={DEFAULT["ln_TH2"]:.3f}  A2={A2n:.4f}/6.94419')
    print(f'  Component 3 (pre):   M3={M3:.4f}  S3={S3:.4f}  TH3={TH3:.4f}  A3={A3n:.4f}/6.94419')

    print(f'\n  {"TS":>4}  {"207 target":>12}  {"206 default":>12}'
          f'  {"206 fitted":>12}  {"target_206":>12}')
    for i in range(N_TS):
        soi = ' <- SOI' if i == SOI_IDX else ''
        print(f'  TS{i}   {ts_207[i]*100:10.2f}%  {ts_206_default[i]*100:10.2f}%'
              f'  {ts_fitted[i]*100:10.2f}%  {target_206[i]*100:10.2f}%{soi}')

    cpp  = (f'  double A1(5.204 / 6.94419), sigma1_shape({S1:.4f}), '
            f'theta1_loc({TH1:.4f}), m1_scale({M1:.4f});\n')
    cpp += (f'  double A2({A2n:.3f} / 6.94419), sigma2_shape({S2:.4f}), '
            f'theta2_loc({DEFAULT["ln_TH2"]:.3f}), m2_scale({M2:.4f});\n')
    cpp += (f'  double A3({A3n:.3f} / 6.94419), sigma3_shape({S3:.4f}), '
            f'theta3_loc({TH3:.4f}), m3_scale({M3:.4f});\n')
    cpp += (f'  return onePulse(t, A1, sigma1_shape, theta1_loc, m1_scale)\n'
            f'       + onePulse(t, A2, sigma2_shape, theta2_loc, m2_scale)\n'
            f'       + onePulse(t, A3, sigma3_shape, theta3_loc, m3_scale);')
    print(f'\n  === HcalPulseShapes.cc analyticPulseShapeSiPMHE() update ===')
    print(cpp)

    out = 'outputs/fitted_shape206_params.txt'
    with open(out, 'w') as fh:
        fh.write('# Fitted shape 206 parameters — 3-component LogNormal\n')
        fh.write('# Target: mean(digitizer(shape_206_new)) = shape_207\n')
        fh.write('# Method: fit 3-component build_shape() to shape_207 - digitizer_distortion\n\n')
        fh.write('# C++ for HcalPulseShapes.cc analyticPulseShapeSiPMHE():\n')
        fh.write(cpp + '\n\n')
        fh.write(f'sigma1={S1:.6f}  theta1={TH1:.6f}  m1={M1:.6f}  A1_num=5.204\n')
        fh.write(f'sigma2={S2:.6f}  theta2={DEFAULT["ln_TH2"]:.6f}  m2={M2:.6f}  A2_num={A2n:.6f}\n')
        fh.write(f'sigma3={S3:.6f}  theta3={TH3:.6f}  m3={M3:.6f}  A3_num={A3n:.6f}\n')
    print(f'\n  Saved -> {out}')

    return fitted


# ===========================================================================
# MAIN
# ===========================================================================
if __name__ == '__main__':
    os.makedirs('outputs', exist_ok=True)

    print('=== Shape 206 parameters (HcalPulseShapes::analyticPulseShapeSiPMHE) ===')
    print(f'  Component 1 (fast):  A={DEFAULT["ln_A1"]:.6f}  sigma={DEFAULT["ln_S1"]}'
          f'  theta={DEFAULT["ln_TH1"]}  m={DEFAULT["ln_M1"]} ns')
    print(f'  Component 2 (slow):  A={DEFAULT["ln_A2"]:.6f}  sigma={DEFAULT["ln_S2"]}'
          f'  theta={DEFAULT["ln_TH2"]}  m={DEFAULT["ln_M2"]} ns')

    f1 = plot_default()   # also prints the 3-way TS comparison table

    _, tf_def, _, _ = build_shape()
    print('\n  Shape 206 TS fractions (peak aligned to SOI = TS4):')
    for i, f in enumerate(tf_def):
        mark = ' <- SOI' if i == SOI_IDX else ''
        print(f'  TS{i}: {f*100:6.2f}%{mark}')
    print(f'\nSaved -> {f1}')

    print('\n=== Fitting shape 206 (corrected for digitizer distortion) ===')
    fitted_params = fit_shape_206_to_digi_target()

    print('\n=== Scanning ieta/depth cells ===')
    hb, he = scan_all()
    print(f'  HB cells: {len(hb)}   HE cells: {len(he)}')

    f2 = plot_ieta_depth(hb, he)
    print(f'Saved -> {f2}')

    f3 = plot_params()
    print(f'Saved -> {f3}')
