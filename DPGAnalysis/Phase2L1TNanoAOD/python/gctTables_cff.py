"""GCT outputs.
Based on rerunning L1 in CMSSW_20_1_0_pre5 on Fall26 MC samples,
and extracting fields used by CTL1
"""
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var


# Select EM clusters from (l1tPhase2CaloToCorrelatorTM18, DigitizedCaloToCorrelatorTM18)
gctEmTable = cms.EDProducer(
    "SimpleGCTEmTM18FlatTableProducer",
    src = cms.InputTag("l1tPhase2CaloToCorrelatorTM18", "DigitizedCaloToCorrelatorTM18"),
    name = cms.string("GCT_EMClusters"),
    doc = cms.string("GCT EM clusters sent to CTL1"),
    extension = cms.bool(False),
    variables = cms.PSet(
        hwPt = Var("pt().to_uint()", "uint", doc = "12-bit link pT code, 0.5 GeV/count"),
        hwEta = Var("eta().to_uint()", "uint", doc = "7-bit absolute crystal eta index; hemisphere follows the TM18 slot block"),
        hwPhi = Var("phi().to_int()", int, doc = "Signed 7-bit local phi code; release-20 producer floors the difference from the GCT SLR centre in degrees"),
        hwIso = Var("iso().to_uint()", "uint", doc = "6-bit relative isolation code; producer rounds 4*isolationEt/clusterEt, saturating at 63 (0.25/count)"),
        hwShape = Var("shape().to_uint()", "uint", doc = "6-bit shower-shape code from rounded 64*E2x5/E5x5; recorded exactly as packed"),
        hwWP = Var("wp().to_uint()", "uint", doc = "3-bit working points: bit 0 standalone, bit 1 loose track match, bit 2 photon"),
        hwBrems = Var("brems().to_uint()", "uint", doc = "2-bit brems code propagated from RCT"),
        hwValid = Var("test_bit(spare().to_uint(),0)", bool, doc = "Packed routing bit 0; producer sets it for populated EM payloads"),
        hwPhiHalf = Var("test_bit(spare().to_uint(),1)", bool, doc = "Packed routing bit 1; producer sets it in the upper-phi half of the GCT card"),
        hwPositiveEta = Var("test_bit(spare().to_uint(),2)", bool, doc = "Packed routing bit 2; producer sets it for positive eta"),
    ),
)



# Select PF clusters from (l1tPhase2CaloToCorrelatorTM18, DigitizedCaloToCorrelatorTM18)
gctPFTable = cms.EDProducer(
    "SimpleGCTHadTM18FlatTableProducer",
    src = cms.InputTag("l1tPhase2CaloToCorrelatorTM18", "DigitizedCaloToCorrelatorTM18"),
    name = cms.string("GCT_PFClusters"),
    doc = cms.string("GCT PF clusters sent to CTL1"),
    extension = cms.bool(False),
    variables = cms.PSet(
        hwPt = Var("pt().to_uint()", "uint", doc = "12-bit link pT code, 0.5 GeV/count"),
        hwEta = Var("eta().to_uint()", "uint", doc = "7-bit absolute eta index; hemisphere follows the TM18 slot block"),
        hwPhi = Var("phi().to_int()", int, doc = "Signed 7-bit local phi code; release-20 producer floors the difference from the GCT SLR centre in degrees"),
        hwEcal = Var("ecal().to_uint()", "uint", doc = "12-bit ECAL transverse-energy contribution, 0.5 GeV/count"),
        hwEtaFlag = Var("test_bit(spare().to_uint(),2)", bool, doc = "Packed spare bit 2; current hadron producer sets it for negative eta (opposite to the EM flag)"),
    ),
)


# Regular full towers used by the GCT jet/tau and as input to PF clustering
gctTowerTable = cms.EDProducer(
    "SimpleGCTTowerFlatTableProducer",
    src = cms.InputTag("l1tPhase2L1CaloEGammaEmulator", "GCTFullTowers"),
    name = cms.string("GCT_Towers"),
    doc = cms.string("GCT towers, used for jet/tau and PF clustering"),
    cut = cms.string(""),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        et = Var("ecalTowerEt()+hcalTowerEt()", float, doc = "Total tower transverse energy in GeV used by the GCT algorithms", precision = -1),
        ecalEt = Var("ecalTowerEt()", float, doc = "ECAL tower transverse energy in GeV, reconstructed from the tower energy and H/E", precision = -1),
        hcalEt = Var("hcalTowerEt()", float, doc = "HCAL tower transverse energy in GeV, reconstructed from the tower energy and H/E", precision = -1),
        ieta = Var("towerIEta()", int, doc = "Metadata: global GCT tower eta index 0-33, increasing from negative to positive eta"),
        iphi = Var("towerIPhi()", int, doc = "Metadata: global GCT tower phi index 0-71"),
        eta = Var("towerEta()", float, doc = "Global tower pseudorapidity derived from the tower index", precision = -1),
        phi = Var("towerPhi()", float, doc = "Global tower phi in radians derived from the tower index", precision = -1),
    ),
)


# Internal towers and board outputs to CTL1 are separate selections.
# Future GCT outputs to GT (jets, taus and sums) are not included yet.
gctTowerTask = cms.Task(gctTowerTable)
gctCTL1OutputsTask = cms.Task(gctEmTable, gctPFTable)
