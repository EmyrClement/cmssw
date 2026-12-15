"""GTT input and output tables,
based on rerunning L1 in CMSSW_20_1_0_pre5 on Fall26 MC samples,
and extracting fields used by CTL1
"""
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var
from DPGAnalysis.Phase2L1TNanoAOD.tpNanotables_cff import trackTable, tracksTask


# FastHisto vertices
gttVertexTable = cms.EDProducer(
    "SimpleL1VtxWordCandidateFlatTableProducer",
    src = cms.InputTag("l1tVertexFinderEmulator", "L1VerticesEmulation"),
    cut = cms.string(""),
    name = cms.string("GTT_Vertex"),
    doc = cms.string("Populated GTT vertex-word fields for all source candidates; not the selected or padded CTL1 link sequence"),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        z0 = Var("z0()", float, doc = "Vertex z in cm decoded from the GTT word", precision = -1),
        sumPt = Var("pt()", float, doc = "Sum pT in GeV decoded from the GTT word for fastHistoEmulation; NN pattern-score interpretation for NNVtxEmulation", precision = -1),
        hwValid = Var("validBits()", bool, doc = "Vertex-word valid bit [0]"),
        hwZ0 = Var("z0Bits()", "uint", doc = "Longitudinal position, 15-bit two's-complement pattern [15:1], LSB 1/512 cm"),
        hwSumPt = Var("ptBits()", "uint", doc = "Raw 12-bit field [35:24]: summed transverse momentum with LSB 0.25 GeV for fastHistoEmulation; NN pattern-score bits for NNVtxEmulation"),
    ),
)

gttInputsTask = cms.Task(tracksTask)
gttOutputsTask = cms.Task(gttVertexTable)
