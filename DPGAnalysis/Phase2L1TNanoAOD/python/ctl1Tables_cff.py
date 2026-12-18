"""CTL1 tables for Phase-2 NanoAOD
Based on rerunning L1 in CMSSW_20_1_0_pre5 on Fall26 MC samples,
and extracting fields used by CTL1 emulator
These represent internal decoded objects, before going in to PF
They have been decoded, calibrated, so will differ from the objects that
actually arrive on the board
"""
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var

# Reuse the upstream table producers for most inputs
from DPGAnalysis.Phase2L1TNanoAOD.tpNanotables_cff import trackTable, hgcalClusterTable, hfTable
from DPGAnalysis.Phase2L1TNanoAOD.gttTables_cff import gttVertexTable
from DPGAnalysis.Phase2L1TNanoAOD.gmtTables_cff import gmtMuonTable
from DPGAnalysis.Phase2L1TNanoAOD.gctTables_cff import gctEmTable, gctPFTable, gctCTL1OutputsTask


# Task for CTL1 inputs
ctl1BoardInputsTask = cms.Task(
    trackTable, gttVertexTable, gmtMuonTable, gctCTL1OutputsTask,
    hgcalClusterTable, hfTable,
)


# Decoded PF as used by CTL1 PF
ctl1BarrelPFClusterTable = cms.EDProducer(
    "SimpleCorrelatorPFClusterFlatTableProducer",
    src = cms.InputTag("l1tLayer1Barrel", "DecodedHadClusters"),
    name = cms.string("CTL1_BarrelPFClusters"),
    doc = cms.string("CTL1 barrel PF hadron inputs after decoding/calibration/regionisation;"),
    cut = cms.string(""),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        pt = Var("pt()", float, doc = "Processed quantised pT in GeV", precision = -1),
        eta = Var("eta()", float, doc = "Global pseudorapidity reconstructed using the PF region", precision = -1),
        phi = Var("phi()", float, doc = "Global phi in radians reconstructed using the PF region", precision = -1),
        hwPt = Var("hwPt()", int, doc = "Processed CTL1 pT code, 0.25 GeV/count"),
    ),
)

# Decoded EM clusters as used by CTL1 PF
# Additional variables compared to PF clusters: EM-ID bits and pT resolution used by PF
ctl1BarrelEmClusterTable = ctl1BarrelPFClusterTable.clone(
    src = cms.InputTag("l1tLayer1Barrel", "DecodedEmClusters"),
    name = cms.string("CTL1_BarrelEmClusters"),
    doc = cms.string("CTL1 barrel PF EM inputs after decoding/calibration/regionisation;"),
)
ctl1BarrelEmClusterTable.variables.hwEmID = Var(
    "hwEmID()", "uint", doc = "CTL1 EM-ID bits copied from the GCT working-point bits",
)
ctl1BarrelEmClusterTable.variables.ptError = Var(
    "ptError()", float, doc = "Quantised EM pT resolution in GeV used by PF", precision = -1,
)

# Decoded HGCal clusters as used by CTL1 PF
# Store the populated decoded quantities, including those used by egamma
# or retained independently of the fields used by PF.
ctl1HGCalClusterTable = ctl1BarrelPFClusterTable.clone(
    src = cms.InputTag("l1tLayer1HGCal", "DecodedHadClusters"),
    name = cms.string("CTL1_HGCalClusters"),
    doc = cms.string("CTL1 HGCal PF calorimeter inputs after decoding/ID/selection/regionisation;"),
)
ctl1HGCalClusterTable.variables.hwEmID = Var(
    "hwEmID()", "uint", doc = "CTL1 HGCal EM-ID bits: PF, tight egamma and loose egamma",
)
ctl1HGCalClusterTable.variables.hOverE = Var(
    "hOverE()", float, doc = "H/E decoded from the internal quantised H/E field", precision = -1,
)

# Decoded HGCal clusters as used by CTL1 PF outside the tracker acceptance
ctl1HGCalNoTKClusterTable = ctl1BarrelPFClusterTable.clone(
    src = cms.InputTag("l1tLayer1HGCalNoTK", "DecodedHadClusters"),
    name = cms.string("CTL1_HGCalNoTKClusters"),
    doc = cms.string("CTL1 HGCal calorimeter inputs outside tracker acceptance before PF;"),
)
ctl1HGCalNoTKClusterTable.variables.hwEmID = Var(
    "hwEmID()", "uint", doc = "CTL1 HGCal EM-ID bits: PF, tight egamma and loose egamma",
)

# Decoded HF clusters as used by CTL1 PF
ctl1HFClusterTable = ctl1BarrelPFClusterTable.clone(
    src = cms.InputTag("l1tLayer1HF", "DecodedHadClusters"),
    name = cms.string("CTL1_HFClusters"),
    doc = cms.string("CTL1 HF PF inputs after Ideal preprocessing/quantisation/regionisation;"),
)

# Decoded tracks in the barrel as used by CTL1 PF
ctl1BarrelPFTrackTable = cms.EDProducer(
    "SimpleCorrelatorPFTrackFlatTableProducer",
    src = cms.InputTag("l1tLayer1Barrel", "DecodedTK"),
    name = cms.string("CTL1_BarrelPFTracks"),
    doc = cms.string("CTL1 barrel selected decoded/propagated tracks before regionisation and PF capacity limits"),
    cut = cms.string(""),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        pt = Var("pt()", float, doc = "Decoded quantised pT in GeV", precision = -1),
        eta = Var("eta()", float, doc = "Decoded global vertex pseudorapidity", precision = -1),
        phi = Var("phi()", float, doc = "Decoded global vertex phi in radians", precision = -1),
        z0 = Var("vz()", float, doc = "Decoded longitudinal impact parameter in cm", precision = -1),
        charge = Var("charge()", int, doc = "Decoded track charge"),
        caloEta = Var("caloEta()", float, doc = "Propagated global calorimeter pseudorapidity", precision = -1),
        caloPhi = Var("caloPhi()", float, doc = "Propagated global calorimeter phi in radians", precision = -1),
        hwPt = Var("hwPt()", int, doc = "Decoded CTL1 pT code, 0.25 GeV/count"),
        hwQuality = Var("quality()", int, doc = "CTL1 quality code derived from PFTrack wrapper software selection bits"),
        sourceTrackIdx = Var("track().key()", "uint", doc = "Metadata: index in the referenced upstream TTTrack collection; Tracks row only when its source matches and is unfiltered"),
    ),
)

# Decoded tracks in the endcap as used by CTL1 PF
# N.B. overlaps with the barrel tracks, but the PF algorithm explicitly uses the endcap tracks for HGCal PF
ctl1HGCalPFTrackTable = ctl1BarrelPFTrackTable.clone(
    src = cms.InputTag("l1tLayer1HGCal", "DecodedTK"),
    name = cms.string("CTL1_HGCalPFTracks"),
    doc = cms.string("CTL1 HGCal selected decoded/propagated tracks before regionisation and PF capacity limits"),
)

# Add hadronic payload accessors after cloning: EM clusters have a different
# payload type, and the HF converter does not populate these HGCal fields.
ctl1BarrelPFClusterTable.variables.emPt = Var(
    "hadCaloEmPt()", float, doc = "Independent ECAL pT component in GeV from the decoded hadronic payload; used by PF", precision = -1,
)
ctl1BarrelPFClusterTable.variables.hwEmPt = Var(
    "hadCaloHwEmPt()", int, doc = "Independent decoded ECAL pT code, 0.25 GeV/count",
)

# Both HGCal decoders retain EM pT and multiclass probabilities. The pileup
# probability accessor derives 1 - piProb - emProb in the internal fixed-point type.
for _table in (ctl1HGCalClusterTable, ctl1HGCalNoTKClusterTable):
    _table.variables.emPt = Var(
        "hadCaloEmPt()", float, doc = "Decoded EM-interpretation pT in GeV; independent of calibrated total pT", precision = -1,
    )
    _table.variables.hwEmPt = Var(
        "hadCaloHwEmPt()", int, doc = "Decoded EM pT code, 0.25 GeV/count",
    )
    _table.variables.piProb = Var(
        "hadCaloPiProb()", float, doc = "Decoded multiclass pion probability, quantised in steps of 1/128", precision = -1,
    )
    _table.variables.emProb = Var(
        "hadCaloEmProb()", float, doc = "Decoded multiclass EM probability, quantised in steps of 1/128", precision = -1,
    )
    _table.variables.puProb = Var(
        "hadCaloPuProb()", float, doc = "Pileup probability derived from stored pion/EM probabilities by the internal accessor; not the original softmax PU output", precision = -1,
    )
del _table

# slim=True in NoTK leaves these quantities unfilled; expose them only for
# the tracker-region decoder. H/E is likewise present only in that table.
ctl1HGCalClusterTable.variables.sigmaRRTot = Var(
    "hadCaloSigmaRRTot()", float, doc = "Decoded radial shower-width quantity; internal fixed-point value divided by 64 (LSB 1/32768)", precision = -1,
)
ctl1HGCalClusterTable.variables.meanZ = Var(
    "hadCaloMeanZ()", float, doc = "Decoded absolute shower-barycentre z in cm, internal code plus 320 cm", precision = -1,
)

ctl1PFInputTablesTask = cms.Task(
    gmtMuonTable,
    gttVertexTable,
    ctl1BarrelPFTrackTable,
    ctl1HGCalPFTrackTable,
    ctl1BarrelPFClusterTable,
    ctl1BarrelEmClusterTable,
    ctl1HGCalClusterTable,
    ctl1HGCalNoTKClusterTable,
    ctl1HFClusterTable,
)


# PF candidates from each region
ctl1BarrelPFCandidateTable = cms.EDProducer(
    "SimpleCorrelatorPFCandidateFlatTableProducer",
    src = cms.InputTag("l1tLayer1Barrel", "PF"),
    name = cms.string("CTL1_BarrelPFCandidates"),
    doc = cms.string("CTL1 barrel internal PF candidates before PUPPI"),
    cut = cms.string(""),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        pt = Var("pt()", float, doc = "PF pT in GeV", precision = -1),
        eta = Var("eta()", float, doc = "Global eta; vertex for charged, calorimeter for neutral candidates", precision = -1),
        phi = Var("phi()", float, doc = "Global phi in radians; vertex for charged, calorimeter for neutral candidates", precision = -1),
        pdgId = Var("pdgId()", int, doc = "Particle identity and charge expressed as a PDG ID"),
        charge = Var("charge()", int, doc = "Electric charge"),
        hwPt = Var("hwPt()", int, doc = "CTL1 pT code, 0.25 GeV/count"),
        z0 = Var("z0()", float, doc = "Charged longitudinal impact parameter in cm; zero for neutrals", precision = -1),
        dxy = Var("dxy()", float, doc = "Decoded sqrt(abs(dxy/cm)), despite accessor name; zero for neutrals", precision = -1),
        hwZ0 = Var("hwZ0()", int, doc = "Charged longitudinal impact-parameter code; zero for neutrals"),
        hwDxy = Var("hwDxy()", int, doc = "Charged sqrt(abs(dxy/cm)) code, 1/64 per count; zero for neutrals"),
        hwTkQuality = Var("hwTkQuality()", "uint", doc = "Charged track quality; zero for neutrals"),
        hwEmID = Var("hwEmID()", "uint", doc = "Neutral EM-ID bits; zero for charged candidates"),
        caloEta = Var("caloEta()", float, doc = "Global calorimeter eta", precision = -1),
        caloPhi = Var("caloPhi()", float, doc = "Global calorimeter phi in radians", precision = -1),
    ),
)

ctl1HGCalPFCandidateTable = ctl1BarrelPFCandidateTable.clone(
    src = cms.InputTag("l1tLayer1HGCal", "PF"),
    name = cms.string("CTL1_HGCalPFCandidates"),
    doc = cms.string("CTL1 HGCal internal PF candidates before PUPPI"),
)
ctl1HGCalNoTKPFCandidateTable = ctl1BarrelPFCandidateTable.clone(
    src = cms.InputTag("l1tLayer1HGCalNoTK", "PF"),
    name = cms.string("CTL1_HGCalNoTKPFCandidates"),
    doc = cms.string("CTL1 HGCal outside-tracker internal PF candidates before PUPPI"),
)
ctl1HFPFCandidateTable = ctl1BarrelPFCandidateTable.clone(
    src = cms.InputTag("l1tLayer1HF", "PF"),
    name = cms.string("CTL1_HFPFCandidates"),
    doc = cms.string("CTL1 HF internal PF candidates before PUPPI"),
)

# PUPPI candidates from each region
# Similar format to PF candidates, but without the calorimeter coordinates, and with the PUPPI weight added.
ctl1BarrelPuppiCandidateTable = ctl1BarrelPFCandidateTable.clone(
    src = cms.InputTag("l1tLayer1Barrel", "Puppi"),
    name = cms.string("CTL1_BarrelPuppiCandidates"),
    doc = cms.string("CTL1 barrel PUPPI output candidates"),
)
del ctl1BarrelPuppiCandidateTable.variables.caloEta
del ctl1BarrelPuppiCandidateTable.variables.caloPhi
ctl1BarrelPuppiCandidateTable.variables.pt.doc = cms.string("PUPPI-weighted pT in GeV")
ctl1BarrelPuppiCandidateTable.variables.hwEta = Var("hwEta()", int, doc = "Signed global eta code, pi/720 per count")
ctl1BarrelPuppiCandidateTable.variables.hwPhi = Var("hwPhi()", int, doc = "Signed global phi code, pi/720 radians per count")
ctl1BarrelPuppiCandidateTable.variables.puppiWeight = Var(
    "puppiWeight()", float, doc = "Neutral PUPPI weight; one for surviving charged candidates", precision = -1,
)
ctl1BarrelPuppiCandidateTable.variables.hwPuppiWeight = Var(
    "?(charge() == 0) ? puppiWeight()*256 : 0", "uint",
    doc = "Neutral nine-bit PUPPI weight code, 1/256 per count; zero for charged candidates (field absent)",
)
ctl1HGCalPuppiCandidateTable = ctl1BarrelPuppiCandidateTable.clone(
    src = cms.InputTag("l1tLayer1HGCal", "Puppi"),
    name = cms.string("CTL1_HGCalPuppiCandidates"),
    doc = cms.string("CTL1 HGCal PUPPI output candidates"),
)
ctl1HGCalNoTKPuppiCandidateTable = ctl1BarrelPuppiCandidateTable.clone(
    src = cms.InputTag("l1tLayer1HGCalNoTK", "Puppi"),
    name = cms.string("CTL1_HGCalNoTKPuppiCandidates"),
    doc = cms.string("CTL1 HGCal outside-tracker PUPPI output candidates"),
)
ctl1HFPuppiCandidateTable = ctl1BarrelPuppiCandidateTable.clone(
    src = cms.InputTag("l1tLayer1HF", "Puppi"),
    name = cms.string("CTL1_HFPuppiCandidates"),
    doc = cms.string("CTL1 HF PUPPI output candidates"),
)

ctl1PFCandidateTablesTask = cms.Task(
    ctl1BarrelPFCandidateTable, ctl1HGCalPFCandidateTable,
    ctl1HGCalNoTKPFCandidateTable, ctl1HFPFCandidateTable,
)
ctl1PuppiOutputTablesTask = cms.Task(
    ctl1BarrelPuppiCandidateTable, ctl1HGCalPuppiCandidateTable,
    ctl1HGCalNoTKPuppiCandidateTable, ctl1HFPuppiCandidateTable,
)
