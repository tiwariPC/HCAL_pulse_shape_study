import FWCore.ParameterSet.Config as cms
from Configuration.Eras.Era_Run3_cff import Run3

process = cms.Process('HCALDIGI', Run3)

# --- standard sequences ---
process.load('Configuration.StandardSequences.Services_cff')
process.load('SimGeneral.HepPDTESSource.pythiapdt_cfi')
process.load('Configuration.EventContent.EventContent_cff')
process.load('Configuration.StandardSequences.GeometryRecoDB_cff')
process.load('Configuration.StandardSequences.MagneticField_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')

# Ensure entire digitization sequence structure is loaded first
process.load('Configuration.StandardSequences.Digi_cff')
process.load('SimGeneral.MixingModule.mixNoPU_cfi')

process.RandomNumberGeneratorService = cms.Service("RandomNumberGeneratorService",
    mix = cms.PSet(
        initialSeed = cms.untracked.uint32(12345),
        engineName  = cms.untracked.string('HepJamesRandom'),
    )
)

process.SimpleMemoryCheck = cms.Service("SimpleMemoryCheck",
    ignoreTotal = cms.untracked.int32(1)
)

process.load('FWCore.MessageService.MessageLogger_cfi')
process.MessageLogger.cerr.threshold = cms.untracked.string('ERROR')
# FwkReport is INFO level — must set limit explicitly to override the ERROR threshold
process.MessageLogger.cerr.FwkReport = cms.untracked.PSet(
    reportEvery = cms.untracked.int32(10),
    limit       = cms.untracked.int32(9999999),
)

# --- input: noPU sample ---
process.source = cms.Source("PoolSource",
    fileNames = cms.untracked.vstring(
        'root://cms-xrd-global.cern.ch//store/relval/CMSSW_16_1_0_pre4/RelValQCD_FlatPt_15_3000HS_14/GEN-SIM-DIGI-RAW/160X_mcRun3_2026_realistic_v6_STD_RegeneratedGS_2026_noPU_20260420_140837-v3/2590000/dad13440-8163-4d0b-b2bc-7fe12c941359.root'
    ),
    inputCommands = cms.untracked.vstring(
        'keep *',
        'drop *_simHcalDigis_*_*',    # drop already-digitized HCAL (we re-run digi)
        'drop *_hcalDigis_*_*',       # drop raw HCAL digis
        'drop *_mix_*_*',             # drop previous CaloSamples output
        'drop *_hbhereco_*_*',        # drop reco products — not needed
        'drop *_hfreco_*_*',
        'drop *_horeco_*_*',
        'drop *_towerMaker_*_*',
        'drop *_genParticles_*_*',
        'drop *_genParticlesForJets_*_*',
        'drop *_kt4GenJets_*_*',
        'drop *_kt6GenJets_*_*',
        'drop *_iterativeCone5GenJets_*_*',
        'drop *_ak4GenJets_*_*',
        'drop *_ak7GenJets_*_*',
        'drop *_ak8GenJets_*_*',
        'drop *_ak4GenJetsNoNu_*_*',
        'drop *_ak8GenJetsNoNu_*_*',
        'drop *_genCandidatesForMET_*_*',
        'drop *_genParticlesForMETAllVisible_*_*',
        'drop *_genMetCalo_*_*',
        'drop *_genMetCaloAndNonPrompt_*_*',
        'drop *_genMetTrue_*_*',
        'drop *_genMetIC5GenJs_*_*'
    )
)

process.maxEvents = cms.untracked.PSet(
    input = cms.untracked.int32(1000)    # ~500 MB output; signalTotPrecise is 10 MB/event
)

process.options = cms.untracked.PSet(
    wantSummary = cms.untracked.bool(True)
)

# --- Global Tag ---
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(
    process.GlobalTag, '160X_mcRun3_2026_realistic_v6', ''
)

# --- HCAL Digitizer Configuration ---
process.mix.digitizers.hcal.debugCaloSamples = cms.bool(True)
process.mix.digitizers.hcal.doNoise        = cms.bool(False)
process.mix.digitizers.hcal.doEmpty        = cms.bool(False)
process.mix.digitizers.hcal.doThermalNoise = cms.bool(False)
process.mix.digitizers.hcal.doIonFeedback  = cms.bool(False)
process.mix.digitizers.hcal.TestNumbering          = cms.bool(True)
process.mix.digitizers.hcal.TestNumberingPU        = cms.bool(True)
process.mix.digitizers.hcal.doNeutralDensityFilter = cms.bool(False)

# Time phase correction for re-digitization from GEN-SIM-DIGI-RAW:
# SimHit times already include the original tzero shift from the first simulation.
# Re-applying the same tzero double-shifts the pulse by ~25 ns (one TS late).
# Subtract 25 ns (one bunch spacing) from timePhase to cancel the double-application.
# Pulse is one TS (25 ns) late when re-digitizing from GEN-SIM-DIGI-RAW.
# Larger timePhase → larger tzero → photons placed earlier → pulse shifts to lower TS.
# Add 25 ns to shift pulse from TS5 back to TS4.
# Default timePhase: hb=6.0, he=6.0 → corrected: hb=31.0, he=31.0
process.mix.digitizers.hcal.hb.timePhase = cms.double(31.0)
process.mix.digitizers.hcal.he.timePhase = cms.double(31.0)

# --- CaloSamplesAnalyzer ---
process.CaloSamplesAnalyzer = cms.EDAnalyzer("CaloSamplesAnalyzer",
    hf1            = process.mix.digitizers.hcal.hf1,
    hf2            = process.mix.digitizers.hcal.hf2,
    ho             = process.mix.digitizers.hcal.ho,
    hb             = process.mix.digitizers.hcal.hb,
    he             = process.mix.digitizers.hcal.he,
    zdc            = process.mix.digitizers.hcal.zdc,
    hoZecotek      = process.mix.digitizers.hcal.hoZecotek,
    hoHamamatsu    = process.mix.digitizers.hcal.hoHamamatsu,
    hitsProducer   = process.mix.digitizers.hcal.hitsProducer,
    TestNumbering  = cms.bool(False),
    CaloSamplesTag = cms.InputTag("mix", "HcalSamples"),
)

process.TFileService = cms.Service("TFileService",
    # Write to /tmp to avoid AFS quota issues (debugcalosamples.root is ~2.5 GB/1000 events).
    # After the job, copy to pulse_shape_fitting/outputs/ only if quota allows.
    fileName = cms.string('../pulse_shape_fitting/outputs/debugcalosamples.root')
)

# --- paths and schedule ---
process.main_step = cms.Path(process.mix * process.CaloSamplesAnalyzer)
process.schedule  = cms.Schedule(process.main_step)