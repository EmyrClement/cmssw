""" GMT muon tables for Phase-2 NanoAOD
Based on rerunning L1 in CMSSW_20_1_0_pre5 on Fall26 MC samples,
and extracting fields used by CTL1
"""
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var


# Stored Fall26 extraction explicitly omits z0, unfilled in that production.
gmtMuonTable = cms.EDProducer(
    "SimpleTriggerL1SAMuonFlatTableProducer",
    src = cms.InputTag("l1tSAMuonsGmt", "prompt"),
    cut = cms.string(""),
    name = cms.string("GMT_Muon"),
    doc = cms.string("Prompt standalone GMT muon input fields; all source muons before board routing or link truncation"),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        # Convert the GMT codes, not the inherited source p4 or CTL1 decoder output.
        pt = Var("phPt()", float, doc = "pT in GeV converted from the GMT hardware code; before CTL1 quantisation", precision = -1),
        eta = Var("phEta()", float, doc = "Global pseudorapidity converted from the GMT hardware code", precision = -1),
        phi = Var("phPhi()", float, doc = "Global phi in radians converted from the GMT hardware code", precision = -1),
        charge = Var("phCharge()", int, doc = "Charge converted from the GMT sign bit: +1 or -1"),
        hwValid = Var("hwPt() > 0", bool, doc = "Valid bit [0], defined by the GMT packer as hwPt > 0"),
        hwPt = Var("hwPt()", "uint", doc = "Unsigned 16-bit transverse momentum code [16:1], LSB 0.03125 GeV"),
        hwPhi = Var("hwPhi()", int, doc = "Signed 13-bit global phi code [29:17] as a signed integer"),
        hwEta = Var("hwEta()", int, doc = "Signed 14-bit global eta code [43:30] as a signed integer"),
        hwZ0 = Var("hwZ0()", int, doc = "Signed 5-bit z0 code [48:44]; native KMTF populated, OMTF/EMTF zero placeholders; no common physical scale assigned"),
        hwD0 = Var("hwD0()", int, doc = "Signed 7-bit transverse impact parameter code [55:49] as a signed integer"),
        hwCharge = Var("hwCharge()", bool, doc = "Charge/sign bit [56]: 0 positive, 1 negative"),
        hwQual = Var("hwQual()", "uint", doc = "All four GMT quality flags [60:57], including the bit dropped by the CTL1 decoder"),
    ),
)

gmtOutputsTask = cms.Task(gmtMuonTable)
