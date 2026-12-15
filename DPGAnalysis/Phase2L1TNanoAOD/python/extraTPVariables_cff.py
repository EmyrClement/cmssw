"""Additional TP variables to be stored in the NanoAOD tables
Beyond the set already stored, which typically represent those fields used/available in firmware
Currently some representative examples
"""
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var


extraTPVariables = {
    'gctDigiClusterTable': cms.PSet(
        rawLo = Var('data().range(31,0).to_uint()', 'uint', doc = 'Extra: exact raw word bits [31:0]'),
        rawHi = Var('data().range(63,32).to_uint()', 'uint', doc = 'Extra: exact raw word bits [63:32]'),
    ),
    'gctDigiTowerTable': cms.PSet(
        raw = Var('data().to_uint()', 'uint', doc = 'Extra: exact 16-bit stored tower word'),
    ),
    'trackTable': cms.PSet(
        pt = Var('momentum().perp()', float, doc = 'Extra: floating fit pT in GeV; not decoded from the TF word', precision = -1),
        eta = Var('momentum().eta()', float, doc = 'Extra: floating fit pseudorapidity', precision = -1),
        phi = Var('phi()', float, doc = 'Extra: floating fit global phi in radians', precision = -1),
        z0 = Var('z0()', float, doc = 'Extra: floating fit longitudinal impact parameter in cm', precision = -1),
        d0 = Var('d0()', float, doc = 'Extra: floating fit transverse impact parameter in cm', precision = -1),
        rInv = Var('rInv()', float, doc = 'Extra: floating fit signed curvature in inverse cm', precision = -1),
        tanL = Var('tanL()', float, doc = 'Extra: floating fit tan(lambda)', precision = -1),
        chi2 = Var('chi2()', float, doc = 'Extra: floating fit chi2', precision = -1),
        chi2Red = Var('chi2Red()', float, doc = 'Extra: floating reduced fit chi2', precision = -1),
        chi2BendRed = Var('chi2BendRed()', float, doc = 'Extra: floating reduced stub-bend chi2', precision = -1),
        trkMVA1 = Var('trkMVA1()', float, doc = 'Extra: floating track quality MVA1', precision = -1),
        nStubsWord = Var('getNStubs()', int, doc = 'Extra: redundant count of set bits in hwHitPattern, not reference-vector length'),
        hitPattern = Var('hitPattern()', 'uint', doc = 'Extra: floating-fit object hit pattern, distinct from hwHitPattern'),
        nFitPars = Var('nFitPars()', int, doc = 'Extra: fit configuration diagnostic, number of fit parameters'),
    ),
    'hgcalClusterTable': cms.PSet(
        energy = Var('energy()', float, doc = 'Extra: source four-vector energy in GeV', precision = -1),
        hOverE = Var('hOverE()', float, doc = 'Extra: source H/E used to derive the default emFractionTotal', precision = -1),
        nClusters = Var('size()', int, doc = 'Extra: number of constituent 2D clusters; not the transmitted trigger-cell count'),
        sigmaRRTot = Var('sigmaRRTot()', float, doc = 'Extra: source radial shower width injected into provisional CMSSW encoder spare bits; not a verified sender field', precision = -1),
    ),
    'ecalEBTable': cms.PSet(
        nSamples = Var('size()', int, doc = 'Extra: stored waveform length'),
        sampleIndex = Var('sampleOfInterest()', int, doc = 'Extra: object-defined selected sample index; -1 if unavailable'),
    ),
    'hcalBarrelTable': cms.PSet(
        nSamples = Var('size()', int, doc = 'Extra: stored waveform length'),
    ),
    'hfTable': cms.PSet(
        nSamples = Var('size()', int, doc = 'Extra: stored waveform length'),
    ),
    'hgcalTowerTable': cms.PSet(
        energy = Var('energy()', float, doc = 'Extra: source four-vector energy in GeV', precision = -1),
    ),
}
