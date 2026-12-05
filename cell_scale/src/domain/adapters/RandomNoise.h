#pragma once
#include <random>
#include <memory>
#include "../ports/INoiseSource.h"
#include "StreamKeys.h"

namespace domain::adapters {

    class RandomNoise : public INoiseSource {
    public:
        // Legacy constructor: 32-bit seed passed directly to std::mt19937 (original behaviour, unchanged).
        explicit RandomNoise(unsigned seed = 42)
            : rng_(seed), U01_(0.0, 1.0), seed_(seed), keyed_(false) { streams::KeyLog::record(seed); }

        // Wide-seed constructor: 64-bit stream key expanded with std::seed_seq into the full mt19937 state.
        static std::unique_ptr<RandomNoise> fromKey(std::uint64_t key) {
            return std::unique_ptr<RandomNoise>(new RandomNoise(KeyTag{}, key));
        }

        // Diagnostic only: legacy 32-bit initial seed, but daughters derive 64-bit lineage keys (isolates daughter seeding).
        static std::unique_ptr<RandomNoise> legacySeedKeyedDaughters(unsigned seed) {
            auto r = std::unique_ptr<RandomNoise>(new RandomNoise(seed)); r->keyed_ = true; return r;
        }

        CellNoise next() override {
            return {U01_(rng_)};
        }

        [[nodiscard]] std::uint64_t getSeed() const override { return seed_; }
        [[nodiscard]] bool isKeyed() const override { return keyed_; }

    private:
        struct KeyTag {};
        RandomNoise(KeyTag, std::uint64_t key) : U01_(0.0, 1.0), seed_(key), keyed_(true) {
            std::seed_seq sq{static_cast<std::uint32_t>(key & 0xFFFFFFFFULL), static_cast<std::uint32_t>(key >> 32),
                             0x42524341u, 0x4F4E5345u};
            rng_.seed(sq);
            streams::KeyLog::record(key);
        }
        std::mt19937 rng_;
        std::uniform_real_distribution<double> U01_;
        std::uint64_t seed_;
        bool keyed_;
    };

}
