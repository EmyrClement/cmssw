#include <algorithm>
#include <cstdint>
#include <memory>
#include <string>
#include <variant>
#include <vector>

#include "DataFormats/L1TCalorimeterPhase2/interface/DigitizedCaloToCorrelatorTM18.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "PhysicsTools/NanoAOD/interface/SimpleFlatTableProducer.h"

// Light table producer for the GCT inputs.  Takes nested collections of TM18 card payloads and flattens them into a single table of the requested calorimeter type.  The table is configured in Python with the same syntax as other NanoAOD tables, but the input collection is fixed to the TM18 card payloads.  The table will contain one row per object of the requested type, with additional columns for the card and slot indices.
template <typename T>
class TM18SimpleFlatTableProducer
    : public SimpleFlatTableProducerBase<T, l1tp2::DigitizedCaloToCorrelatorCollectionTM18> {
public:
  using Collection = l1tp2::DigitizedCaloToCorrelatorCollectionTM18;
  using Base = SimpleFlatTableProducerBase<T, Collection>;

  explicit TM18SimpleFlatTableProducer(const edm::ParameterSet& params) : Base(params) {
    const auto names =
        params.getParameter<edm::ParameterSet>("variables").getParameterNamesForType<edm::ParameterSet>();
    for (const std::string name : {"card", "slot"}) {
      if (std::find(names.begin(), names.end(), name) != names.end()) {
        throw cms::Exception("Configuration") << "The TM18 table already defines column " << name;
      }
    }
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    auto desc = Base::baseDescriptions();
    descriptions.addWithDefaultLabel(desc);
  }

  std::unique_ptr<nanoaod::FlatTable> fillTable(const edm::Event&,
                                                const edm::Handle<Collection>& product) const override {
    std::vector<const T*> objects;
    std::vector<uint32_t> cards;
    std::vector<uint32_t> slots;
    if (product.isValid() || !this->skipNonExistingSrc_) {
      for (size_t card = 0; card < product->size(); ++card) {
        const auto& input = product->at(card).linkCard();
        for (size_t slot = 0; slot < input.size(); ++slot) {
          if (const auto* object = std::get_if<T>(&input[slot])) {
            objects.push_back(object);
            cards.push_back(card);
            slots.push_back(slot);
          }
        }
      }
    }
    auto table = std::make_unique<nanoaod::FlatTable>(objects.size(), this->name_, false, this->extension_);
    for (const auto& variable : this->vars_) {
      variable->fill(objects, *table);
    }
    table->template addColumn<uint32_t>(
        "card", cards, "Metadata: zero-based GCT card index in the consumed TM18 collection");
    table->template addColumn<uint32_t>(
        "slot", slots, "Metadata: absolute slot within the TM18 card frame; typed zero padding is retained");
    return table;
  }
};

using SimpleGCTEmTM18FlatTableProducer = TM18SimpleFlatTableProducer<l1tp2::GCTEmDigiCluster>;
using SimpleGCTHadTM18FlatTableProducer = TM18SimpleFlatTableProducer<l1tp2::GCTHadDigiCluster>;
DEFINE_FWK_MODULE(SimpleGCTEmTM18FlatTableProducer);
DEFINE_FWK_MODULE(SimpleGCTHadTM18FlatTableProducer);
