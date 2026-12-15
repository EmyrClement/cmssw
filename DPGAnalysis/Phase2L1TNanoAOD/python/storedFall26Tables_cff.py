"""Stored CMSSW_20_0_0_patch2 Fall26 schema; do not use for native rerun products."""
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var
from DPGAnalysis.Phase2L1TNanoAOD.tpNanotables_cff import (
    ecalEBTable, hcalBarrelTable, hfTable, hgcalTowerTable, hgcalClusterTable,
    trackTable,
)
from DPGAnalysis.Phase2L1TNanoAOD.gttTables_cff import gttVertexTable
from DPGAnalysis.Phase2L1TNanoAOD.gmtTables_cff import gmtMuonTable as _nativeGMT

gmtMuonTable = _nativeGMT.clone()
# This field is unfilled in the stored 20_0_0_patch2 production.
del gmtMuonTable.variables.hwZ0

# Historical Ideal-input HF clusters from the stored Fall26 production
hfClusterTable = cms.EDProducer(
    "SimpleCorrelatorPFClusterFlatTableProducer",
    src = cms.InputTag("l1tPFClustersFromCombinedCaloHF", "calibrated"),
    name = cms.string("HFClusters"),
    doc = cms.string("UNRESOLVED hardware fidelity: CMSSW-20 HF Ideal-input PFCluster projection"),
    cut = cms.string(""),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        pt = Var("pt()", float, doc = "Ideal-input pT in GeV; not a decoded hardware word", precision = -1),
        eta = Var("eta()", float, doc = "Ideal-input global pseudorapidity; hardware correspondence unresolved", precision = -1),
        phi = Var("phi()", float, doc = "Ideal-input global phi in radians; hardware correspondence unresolved", precision = -1),
    ),
)


# Historical Ideal-input barrel clusters from the stored Fall26 production
barrelPFClusterTable = hfClusterTable.clone(
    src = cms.InputTag('l1tPFClustersFromCombinedCaloHCal', 'calibrated'),
    name = cms.string('BarrelPFClusters'),
    doc = cms.string('Fall26 stored CTL1 Ideal barrel hadron input; source quantities, hardware correspondence unresolved'),
)



# The same persistent class has different getters in CMSSW_20_1_0_pre5.
# Extract bounded integer slices BEFORE the expression engine converts to double.
# Never pass data().to_uint64() through the generic numeric expression engine.
gctDigiClusterTable = cms.EDProducer(
    'SimpleDigitizedClusterCorrelatorFlatTableProducer',
    src = cms.InputTag('l1tPhase2L1CaloEGammaEmulator', 'GCTDigitizedClusterToCorrelator'),
    name = cms.string('GCT_EMClusters'),
    doc = cms.string('Stored GCT cluster words in CMSSW_20_0_0_patch2 layout; before the dropped CTL1 link conversion'),
    cut = cms.string(''),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        card = Var('cardNumber()', 'uint', doc = 'Metadata: stored GCT card index 0-2; no CTL1 link/slot retained'),
        hwPt = Var('data().range(11,0).to_uint()', 'uint', doc = '12-bit transverse-energy code [11:0], 0.5 GeV/count'),
        hwEta = Var('data().range(19,12).to_uint()', 'uint', doc = 'Unsigned 8-bit global crystal eta index [19:12], production layout'),
        hwPhi = Var('data().range(26,20).to_uint()', 'uint', doc = 'Unsigned 7-bit card-local crystal phi index [26:20], production layout'),
        hwIsoRaw = Var('data().range(38,36).to_uint()', 'uint', doc = 'Raw stored isolation bits [38:36]; low three sum bits overlap flag bit 38, not an isolated physical sum'),
        hwIsoFlags = Var('data().range(39,38).to_uint()', 'uint', doc = 'Stored isolation flag bits [39:38]; bit 38 is ORed with isolation-sum bit 2 in the production packer'),
        hwShapeFlags = Var('data().range(52,51).to_uint()', 'uint', doc = 'Stored shower-shape working-point flags [52:51]'),
        hwBrems = Var('data().range(54,53).to_uint()', 'uint', doc = 'Populated brems code [54:53], production layout'),
    ),
)
# H/E, H/E flags, fine-grain and timing are unfilled and omitted.
# Bits [50:40] contain unused/placeholder fields, not a populated raw shape.
# The sender already removes zero-energy cluster rows; no padding is invented.

gctDigiTowerTable = cms.EDProducer(
    'SimpleDigitizedTowerCorrelatorFlatTableProducer',
    src = cms.InputTag('l1tPhase2L1CaloEGammaEmulator', 'GCTDigitizedTowerToCorrelator'),
    name = cms.string('GCT_Towers'),
    doc = cms.string('Stored GCT tower words; all source rows including zero energy; not TM18 hadron payloads'),
    cut = cms.string(''),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        card = Var('cardNumber()', 'uint', doc = 'Metadata: GCT card index 0-2'),
        fiber = Var('fiberNumber()', 'uint', doc = 'Metadata: GCT fiber index 0-47; 0-23 positive eta, 24-47 negative eta'),
        tower = Var('towerNumber()', 'uint', doc = 'Metadata: tower position 0-16 along the fiber, increasing outward from eta zero'),
        hwEt = Var('data().range(9,0).to_uint()', 'uint', doc = '10-bit transverse-energy code [9:0], 0.5 GeV/count'),
        hwHoe = Var('data().range(13,10).to_uint()', 'uint', doc = 'Populated logarithmic H/E code [13:10]; production convention'),
    ),
)

storedTPsTask = cms.Task(
    ecalEBTable, hcalBarrelTable, hfTable, hgcalTowerTable, hgcalClusterTable,
    trackTable, gttVertexTable, gmtMuonTable, gctDigiClusterTable,
    gctDigiTowerTable, hfClusterTable, barrelPFClusterTable,
)
storedCorrelatorSourcesTask = cms.Task(
    trackTable, gttVertexTable, gmtMuonTable, gctDigiClusterTable,
    hgcalClusterTable, hfClusterTable, barrelPFClusterTable,
)
