#pragma once
#include  "CellNoise.h"
#include <cstdint>

namespace domain {

    struct INoiseSource {
        virtual ~INoiseSource() = default;
        virtual CellNoise next() = 0;
        // Exponer la semilla usada por la fuente de ruido para trazabilidad
        [[nodiscard]] virtual std::uint64_t getSeed() const = 0;
        // True when the source is a 64-bit keyed stream (wide-seed mode); daughters then derive keys by lineage.
        [[nodiscard]] virtual bool isKeyed() const { return false; }
    };


}
