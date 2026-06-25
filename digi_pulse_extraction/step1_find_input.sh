#!/usr/bin/env bash
# Find noPU GEN-SIM-DIGI-RAW RelVal input files for the HCAL digi pulse extraction.
# Run from inside cmsenv:
#   cd /afs/cern.ch/work/p/ptiwari/public/hcal/CMSSW_17_0_0_pre2/src/digi_pulse_extraction
#   cmsenv
#   bash step1_find_input.sh
#
# IMPORTANT: must use noPU RegeneratedGS samples:
# - PU samples: too many SimHits per event, re-digitization hangs.
# - RecycledGS noPU: SimHit IDs have inconsistent test-numbering, cause crash.
# - RegeneratedGS noPU: fresh GEN-SIM with consistent Run3 TestNumbering — use this.

set -e
echo "=== Querying DAS for noPU GEN-SIM-DIGI-RAW RelVal files ==="
echo ""
echo "--- QCD FlatPt RegeneratedGS noPU (CMSSW_16_1_0_pre4, 160X_mcRun3_2026_realistic_v6) ---"
echo "--- [RECOMMENDED — currently used in step2_digi_cfg.py] ---"
dasgoclient --query="file dataset=/RelValQCD_FlatPt_15_3000HS_14/CMSSW_16_1_0_pre4-160X_mcRun3_2026_realistic_v6_STD_RegeneratedGS_2026_noPU_20260420_140837-v3/GEN-SIM-DIGI-RAW" 2>/dev/null \
  | head -3 \
  | sed 's|^|root://cms-xrd-global.cern.ch/|' \
  || echo "  (no results)"
echo ""
echo "--- QCD FlatPt RegeneratedGS noPU (CMSSW_16_1_0_pre2, 151X — previous, kept for reference) ---"
dasgoclient --query="file dataset=/RelValQCD_FlatPt_15_3000HS_14/CMSSW_16_1_0_pre2-151X_mcRun3_2025_realistic_v4_STD_RegeneratedGS_2025_noPU-v1/GEN-SIM-DIGI-RAW" 2>/dev/null \
  | head -3 \
  | sed 's|^|root://cms-xrd-global.cern.ch/|' \
  || echo "  (no results)"
echo ""
echo "Copy one RegeneratedGS path into step2_digi_cfg.py as the fileNames value, then run:"
echo "  cmsRun step2_digi_cfg.py 2>&1 | tee step2_digi.log"
