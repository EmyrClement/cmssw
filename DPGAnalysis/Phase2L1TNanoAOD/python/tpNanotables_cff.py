"""TP tables for Phase-2 NanoAOD
Based on rerunning L1 in CMSSW_20_1_0_pre5 on Fall26 MC samples,
and currently on those objects/fields consumed by CTL1
"""
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var


# Legacy ECAL TPs
# Still the default in Fall26 MC samples, and when rerunning L1 in CMSSW_20_1_0_pre5.
ecalEBTable = cms.EDProducer(
    'SimpleEcalEBTPFlatTableProducer',
    src = cms.InputTag("simEcalEBTriggerPrimitiveDigis",""),
    cut = cms.string(''),
    name = cms.string('EcalEB'),
    doc = cms.string('One row per ECAL barrel TP; object-defined sample of interest; encoded units'),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        rawId = Var('id().rawId()', 'uint', doc = 'Raw detector ID'),
        ieta = Var('id().ieta()', int, doc = 'Detector eta index'),
        iphi = Var('id().iphi()', int, doc = 'Detector phi index'),
        encodedEt = Var('encodedEt()', int, doc = 'Selected energy code; -1 if unavailable'),
        time = Var('time()', int, doc = 'Selected time code; -1 if unavailable'),
        spike = Var('?sampleOfInterest() >= 0 ? l1aSpike() : -1', int, doc = 'Selected spike flag; -1 if unavailable'), # Explicit guard, as a bool accessor can return -1
        raw = Var('?sampleOfInterest() >= 0 ? encodedEt() + 1024*l1aSpike() + 2048*time() : -1', int, doc = 'Selected sample raw accessor word; -1 if unavailable'), # Reconstruct the exact 16-bit raw word from its 10+1+5 bit fields instead.
    ),
)

# HCAL inputs, barrel
hcalBarrelTable = cms.EDProducer(
    'SimpleHcalTPFlatTableProducer',
    src = cms.InputTag("simHcalTriggerPrimitiveDigis",""),
    cut = cms.string('abs(id().ieta()) <= 16'),
    name = cms.string('HcalBarrel'),
    doc = cms.string('Detector input; raw accessor values; no quality/energy cut'),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        rawId = Var('id().rawId()', 'uint', doc = 'Raw detector ID'),
        ieta = Var('id().ieta()', int, doc = 'Detector eta index'),
        iphi = Var('id().iphi()', int, doc = 'Detector phi index'),
        version = Var('id().version()', int, doc = 'HCAL trigger-tower ID version'),
        depth = Var('id().depth()', int, doc = 'HCAL trigger-tower depth'),
        presamples = Var('presamples()', int, doc = 'Number of samples before t0; index of the selected sample'),
        compressedEt = Var('t0().compressedEt()', int, doc = 'Raw energy code; no GeV conversion'),
        raw = Var('t0().raw()', int, doc = 'Raw t0 sample word'),
        fineGrain0 = Var('t0().fineGrain(0)', int, doc = 'Fine-grain bit 0'),
        fineGrain1 = Var('t0().fineGrain(1)', int, doc = 'Fine-grain bit 1'),
        fineGrain2 = Var('t0().fineGrain(2)', int, doc = 'Fine-grain bit 2'),
        fineGrain3 = Var('t0().fineGrain(3)', int, doc = 'Fine-grain bit 3'),
        fineGrain4 = Var('t0().fineGrain(4)', int, doc = 'Fine-grain bit 4'),
        fineGrain5 = Var('t0().fineGrain(5)', int, doc = 'Fine-grain bit 5'),
    ),
)

# HF inputs
# Same as for HCAL barrel with a selection on ieta
hfTable = hcalBarrelTable.clone(
    name = cms.string("HF"),
    cut = cms.string("abs(id().ieta()) >= 29"),
)

# HGCal towers
hgcalTowerTable = cms.EDProducer(
    'SimpleTPHGCalTowerFlatTableProducer',
    src = cms.InputTag("l1tHGCalTowerProducer","HGCalTowerProcessor"),
    cut = cms.string(''),
    name = cms.string('HGCal_Towers'),
    doc = cms.string('HGCal tower source values'),
    extension = cms.bool(False),
    minBX = cms.int32(0),
    maxBX = cms.int32(0),
    alwaysWriteBXValue = cms.bool(True),
    variables = cms.PSet(
        pt = Var('pt()', float, doc = 'Transverse momentum', precision = -1),
        eta = Var('eta()', float, doc = 'Pseudorapidity', precision = -1),
        phi = Var('phi()', float, doc = 'Azimuthal angle', precision = -1),
        etEm = Var('etEm()', float, doc = 'Electromagnetic transverse energy', precision = -1),
        etHad = Var('etHad()', float, doc = 'Hadronic transverse energy', precision = -1),
        rawId = Var('id().rawId()', 'uint', doc = 'Raw detector ID'),
        ieta = Var('id().iEta()', int, doc = 'Detector eta index'),
        iphi = Var('id().iPhi()', int, doc = 'Detector phi index'),
        zside = Var('zside()', int, doc = 'Detector z side'),
        subdet = Var('id().subdet()', int, doc = 'Subdetector identifier'),
    ),
)

# HGCal clusters
hgcalClusterTable = cms.EDProducer(
    "SimpleTPHGCalClusterFlatTableProducer",
    src = cms.InputTag("l1tHGCalBackEndLayer2Producer", "HGCalBackendLayer2Processor3DClustering"),
    name = cms.string("HGCal_Clusters"),
    doc = cms.string("HGCal source quantities"),
    cut = cms.string(""),
    extension = cms.bool(False),
    # CTL1 iterates the complete BXVector, but HGCal clusters are only produced in the BX=0 event.
    minBX = cms.int32(0),
    maxBX = cms.int32(0),
    alwaysWriteBXValue = cms.bool(True),
    variables = cms.PSet(
        pt = Var("pt()", float, doc = "Source cluster pT in GeV, before CTL1 encoding", precision = -1),
        eta = Var("eta()", float, doc = "Source global pseudorapidity, before CTL1 encoding", precision = -1),
        phi = Var("phi()", float, doc = "Source global phi in radians, before sector-local CTL1 encoding", precision = -1),
        ptEM = Var('iPt("EM")', float, doc = "Source EM-interpretation pT in GeV (EM=0); use in final HGC firmware unresolved", precision = -1),
        emFraction = Var("eot()", float, doc = "Source E-over-total shower fraction used by HGCal ID; distinct from total-cluster fraction", precision = -1),
        emFractionTotal = Var("?hOverE() < 0 ? 0 : 1/(hOverE()+1)", float, doc = "Total-cluster EM fraction supplied by the CMSSW encoder; invalid H/E maps to zero", precision = -1),
        zBarycenter = Var("zBarycenter()", float, doc = "Source shower barycenter z in cm; hardware offset/encoding unresolved", precision = -1),
        showerLength = Var("showerLength()", int, doc = "Source shower length in layers"),
        coreShowerLength = Var("coreShowerLength()", int, doc = "Source shower core length in layers"),
        sigmaZZ = Var("sigmaZZ()", float, doc = "Source longitudinal shower width, before CTL1 encoding", precision = -1),
        sigmaPhiPhiTot = Var("sigmaPhiPhiTot()", float, doc = "Source phi shower width, before CTL1 encoding", precision = -1),
        sigmaEtaEtaTot = Var("sigmaEtaEtaTot()", float, doc = "Source eta shower width, before CTL1 encoding", precision = -1),
    ),
)


# Tracks
trackTable = cms.EDProducer(
    "SimpleTPTrackFlatTableProducer",
    src = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"),
    cut = cms.string(""),
    name = cms.string("Tracks"),
    doc = cms.string("TF word fields before GTT conversion and CTL1 PFTrack redigitisation; all source tracks before board routing or selection"),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        hwValid = Var("getValidBits()", bool, doc = "Track-word valid bit [95]"),
        hwRInv = Var("getRinvBits()", "uint", doc = "Signed curvature code, 15-bit two's-complement pattern [94:80]"),
        hwPhi = Var("getPhiBits()", "uint", doc = "Local phi code relative to TF phi sector, 12-bit two's-complement pattern [79:68]"),
        hwChi2RPhi = Var("getChi2RPhiBits()", "uint", doc = "Reduced r-phi chi2 bin, 4-bit code [67:64]"),
        hwTanL = Var("getTanlBits()", "uint", doc = "Tan(lambda) code, 16-bit two's-complement pattern [63:48]"),
        hwZ0 = Var("getZ0Bits()", "uint", doc = "Longitudinal impact parameter code, 12-bit two's-complement pattern [47:36]"),
        hwChi2RZ = Var("getChi2RZBits()", "uint", doc = "Reduced r-z chi2 bin, 4-bit code [35:32]"),
        hwD0 = Var("getD0Bits()", "uint", doc = "Transverse impact parameter code, 13-bit two's-complement pattern [31:19]"),
        hwBendChi2 = Var("getBendChi2Bits()", "uint", doc = "Reduced stub-bend chi2 bin, 3-bit code [18:16]; retained even when not used downstream"),
        hwHitPattern = Var("getHitPatternBits()", "uint", doc = "Stub hit pattern, 7-bit mask [15:9]"),
        hwMVAQuality = Var("getMVAQualityBits()", "uint", doc = "Track-quality MVA bin, 3-bit code [8:6]"),
        phiSector = Var("phiSector()", "uint", doc = "Metadata: TF phi sector 0-8; routing context outside the 96-bit payload"),
        etaSign = Var("?momentum().eta() >= 0 ? 1 : -1", int, doc = "Metadata: TF routing hemisphere (-1 or +1), using the CMSSW Layer-1 convention; outside the 96-bit payload"),
    ),
)


ecalTPsTask = cms.Task(ecalEBTable)
hcalTPsTask = cms.Task(hcalBarrelTable, hfTable)
tracksTask = cms.Task(trackTable)
hgcalClustersTask = cms.Task(hgcalClusterTable)
hgcalTowersTask = cms.Task(hgcalTowerTable)
trackFinderOutputsTask = cms.Task(tracksTask)
hgcalOutputsTask = cms.Task(hgcalClustersTask, hgcalTowersTask)

# One task for all TPs arriving into the Level 1 system
# i.e. in principle not just those used by the correlator, but for now it is limited to the inputs used by CTL1.
tpTablesTask = cms.Task(
    ecalTPsTask, hcalTPsTask, trackFinderOutputsTask, hgcalOutputsTask,
)
