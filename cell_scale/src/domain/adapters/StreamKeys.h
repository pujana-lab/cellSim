#pragma once
// 64-bit random-stream identifiers for BRCA1-ONSET (wide-seed mode).
// Each cell owns one std::mt19937 stream. In wide mode the stream is initialized with std::seed_seq from a
// 64-bit key. Keys are derived hierarchically with the SplitMix64 finalizer:
//   initial cell:  key = mix(mix(TAG_TISSUE, tissue_id), cell_index)
//   daughter cell: key = mix(mix(TAG_DAUGHTER, mother_key), daughter_ordinal)
// tissue_id is a 64-bit identifier supplied by the caller (unique per simulated tissue), and daughter_ordinal counts
// the daughters created by that mother (0, 1, 2, ...). Distinct lineage paths therefore map to distinct keys, apart from
// chance 64-bit collisions (probability ~ n^2 / 2^65; ~1e-4 for 1e8 streams).
#include <cstdint>
#include <atomic>
#include <mutex>
#include <vector>
#include <cstdio>

namespace domain::adapters::streams {

inline constexpr std::uint64_t TAG_TISSUE   = 0x5442524341314F4EULL;   // arbitrary distinct constants
inline constexpr std::uint64_t TAG_DAUGHTER = 0x4441554748544552ULL;

inline std::uint64_t splitmix64(std::uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
inline std::uint64_t mix(std::uint64_t a, std::uint64_t b) {
    return splitmix64(splitmix64(a) ^ (b + 0x632BE59BD9B4E019ULL + (a << 6) + (a >> 2)));
}
inline std::uint64_t initialCellKey(std::uint64_t tissue_id, std::uint64_t cell_index) {
    return mix(mix(TAG_TISSUE, tissue_id), cell_index);
}
inline std::uint64_t daughterKey(std::uint64_t mother_key, std::uint64_t ordinal) {
    return mix(mix(TAG_DAUGHTER, mother_key), ordinal);
}

// Optional audit log of every stream seed/key created (off unless enabled by the application).
struct KeyLog {
    static std::atomic<bool>& enabled() { static std::atomic<bool> e{false}; return e; }
    static std::mutex& mtx() { static std::mutex m; return m; }
    static std::vector<std::uint64_t>& keys() { static std::vector<std::uint64_t> v; return v; }
    static void record(std::uint64_t k) {
        if (!enabled().load(std::memory_order_relaxed)) return;
        std::lock_guard<std::mutex> lk(mtx()); keys().push_back(k);
    }
    static void dump(const char* path) {
        std::lock_guard<std::mutex> lk(mtx());
        if (FILE* f = std::fopen(path, "wb")) { std::fwrite(keys().data(), sizeof(std::uint64_t), keys().size(), f); std::fclose(f); }
    }
};

} // namespace domain::adapters::streams
