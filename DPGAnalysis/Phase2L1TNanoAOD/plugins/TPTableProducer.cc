#include "DataFormats/EcalDigi/interface/EcalDigiCollections.h"
#include "PhysicsTools/NanoAOD/interface/SimpleFlatTableProducer.h"
#include "FWCore/Framework/interface/MakerMacros.h"

using SimpleEcalEBTPFlatTableProducer = SimpleFlatTableProducer<EcalEBTriggerPrimitiveDigi>;
DEFINE_FWK_MODULE(SimpleEcalEBTPFlatTableProducer);

#include "DataFormats/HcalDigi/interface/HcalDigiCollections.h"
#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/L1THGCal/interface/HGCalMulticluster.h"
#include "DataFormats/L1THGCal/interface/HGCalTower.h"

using SimpleHcalTPFlatTableProducer = SimpleFlatTableProducer<HcalTriggerPrimitiveDigi>;
using SimpleTPTrackFlatTableProducer = SimpleFlatTableProducer<TTTrack<Ref_Phase2TrackerDigi_>>;
using SimpleTPHGCalClusterFlatTableProducer = BXVectorSimpleFlatTableProducer<l1t::HGCalMulticluster>;
using SimpleTPHGCalTowerFlatTableProducer = BXVectorSimpleFlatTableProducer<l1t::HGCalTower>;
DEFINE_FWK_MODULE(SimpleHcalTPFlatTableProducer);
DEFINE_FWK_MODULE(SimpleTPTrackFlatTableProducer);
DEFINE_FWK_MODULE(SimpleTPHGCalClusterFlatTableProducer);
DEFINE_FWK_MODULE(SimpleTPHGCalTowerFlatTableProducer);

// Older/legacy GCT products are flat vectors.
#include "DataFormats/L1TCalorimeterPhase2/interface/DigitizedClusterCorrelator.h"
#include "DataFormats/L1TCalorimeterPhase2/interface/DigitizedTowerCorrelator.h"
using SimpleDigitizedClusterCorrelatorFlatTableProducer = SimpleFlatTableProducer<l1tp2::DigitizedClusterCorrelator>;
using SimpleDigitizedTowerCorrelatorFlatTableProducer = SimpleFlatTableProducer<l1tp2::DigitizedTowerCorrelator>;
DEFINE_FWK_MODULE(SimpleDigitizedClusterCorrelatorFlatTableProducer);
DEFINE_FWK_MODULE(SimpleDigitizedTowerCorrelatorFlatTableProducer);

#include "DataFormats/L1TParticleFlow/interface/PFCluster.h"
using SimpleCorrelatorPFClusterFlatTableProducer = SimpleFlatTableProducer<l1t::PFCluster>;
DEFINE_FWK_MODULE(SimpleCorrelatorPFClusterFlatTableProducer);

#include "DataFormats/L1TCalorimeterPhase2/interface/CaloTower.h"
using SimpleGCTTowerFlatTableProducer = SimpleFlatTableProducer<l1tp2::CaloTower>;
DEFINE_FWK_MODULE(SimpleGCTTowerFlatTableProducer);

#include "DataFormats/L1TParticleFlow/interface/PFTrack.h"
using SimpleCorrelatorPFTrackFlatTableProducer = SimpleFlatTableProducer<l1t::PFTrack>;
DEFINE_FWK_MODULE(SimpleCorrelatorPFTrackFlatTableProducer);

#include "DataFormats/L1TParticleFlow/interface/PFCandidate.h"
using SimpleCorrelatorPFCandidateFlatTableProducer = SimpleFlatTableProducer<l1t::PFCandidate>;
DEFINE_FWK_MODULE(SimpleCorrelatorPFCandidateFlatTableProducer);
