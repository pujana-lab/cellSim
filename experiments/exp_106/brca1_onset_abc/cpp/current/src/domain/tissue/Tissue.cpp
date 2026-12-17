#include "Tissue.h"
#include "../exception/CellDeathException.h"
#include "../signal/ApoptosisSignal.h"
#include "../adapters/StreamKeys.h"
#include <stdexcept>

namespace domain {

void Tissue::setBackgroundDeath(double probability, std::uint64_t tissue_key) {
    if (!(probability >= 0.0 && probability <= 1.0))
        throw std::invalid_argument("invalid background death probability");
    background_death_ = probability;
    background_key_ = tissue_key;
}

void Tissue::live() {
    ++background_year_;
    last_background_deaths_ = 0;
    // Separate keyed uniforms: do not advance any genetic/division RNG streams.
    const auto year_key = adapters::streams::mix(
        adapters::streams::mix(0x4247444541544831ULL, background_key_), background_year_);

    std::vector<std::size_t> dead_indices;
    std::vector<std::unique_ptr<ICell>> new_daughters;

    // Immune surveillance: deliver Apoptosis signal to all currently-PRIMER cells.
    for (auto& cell : cells_) {
        if (!cell) continue;
        if (cell->getCurrentCellLifeStage() == CellLifeStage::PRIMER) {
            cell->receiveMessage(std::make_unique<ApoptosisSignal>(
                static_cast<std::uint64_t>(-1),
                "immune_surveillance",
                std::vector<std::uint64_t>{cell->id()}
            ));
        }
    }

    // Allow division attempts; enforce viable-cell capacity after losses.
    for (auto& cell : cells_) {
        if (cell && !cell->isNeoplastic()) {
            cell->setDivisionInhibited(false);
        }
    }

    for (std::size_t i = 0; i < cells_.size(); ++i) {
        if (!cells_[i]) continue;

        if (background_death_ > 0.0 && cells_[i]->alive() && !cells_[i]->isNeoplastic()) {
            const auto key = adapters::streams::mix(year_key, cells_[i]->id());
            const double u = static_cast<double>(key >> 11) * 0x1.0p-53;
            if (u < background_death_) {
                ++last_background_deaths_;
                dead_indices.push_back(i);
                continue;
            }
        }
        try {
            if (!cells_[i]->liveNoThrow()) { dead_indices.push_back(i); continue; }

            auto daughter = cells_[i]->takePendingDaughter();
            if (daughter) {
                if (logger_->enabled()) logger_->logTissue("[Tissue] Cell " + std::to_string(cells_[i]->id()) + " divided");
                new_daughters.push_back(std::move(daughter));
            }
        } catch (const CellDeathException& e) {
            if (logger_->enabled()) logger_->logTissue("[Tissue] Cell died: " + std::string(e.what()));
            dead_indices.push_back(i);
        } catch (const std::exception& e) {
            if (logger_->enabled()) logger_->logTissue("[Tissue] Cell exception: " + std::string(e.what()));
            dead_indices.push_back(i);
        }
    }

    // Remove dead cells (from back to front to preserve indices)
    // Stable compaction (same order as erasing back to front, but linear time).
    if (!dead_indices.empty()) {
        std::size_t k = 0, w = 0;
        for (std::size_t r = 0; r < cells_.size(); ++r) {
            if (k < dead_indices.size() && dead_indices[k] == r) { ++k; continue; }
            if (w != r) cells_[w] = std::move(cells_[r]);
            ++w;
        }
        cells_.resize(w);
    }

    last_death_count_ = static_cast<int>(dead_indices.size());

    // Saturation check: once tumoral cells >= non-tumoral alive cells the tissue
    // is considered dominated.  Set the flag so Simulation::run() can break early.
    std::size_t tumoral_count     = 0;
    std::size_t non_tumoral_count = 0;
    for (const auto& cell : cells_) {
        if (!cell || !cell->alive()) continue;
        if (cell->getCurrentCellLifeStage() == CellLifeStage::TUMORAL)
            ++tumoral_count;
        else
            ++non_tumoral_count;
    }

    if (tumoral_count > 0 && tumoral_count >= non_tumoral_count) {
        saturated_ = true;
        last_birth_count_ = 0;
        if (logger_->enabled()) logger_->logTissue("[Tissue] Tissue saturated (tumoral >= non-tumoral), simulation will stop");
        return;
    }

    int added_birth_count = 0;
    for (auto& daughter : new_daughters) {
        if (!daughter || !daughter->alive()) continue;
        if (!daughter->isNeoplastic() && max_healthy_cells_ > 0) {
            if (non_tumoral_count >= max_healthy_cells_) {
                if (logger_->enabled()) logger_->logTissue("[Tissue] Normal daughter discarded due to carrying capacity (" +
                                   std::to_string(max_healthy_cells_) + ")");
                continue;
            }
            ++non_tumoral_count;
        }
        addCell(std::move(daughter));
        ++added_birth_count;
    }
    last_birth_count_ = added_birth_count;
}

void Tissue::addCell(std::unique_ptr<ICell> cell) {
    if (!cell) {
        if (logger_->enabled()) logger_->logTissue("[Tissue] Attempted to add nullptr cell");
        return;
    }

    std::uint64_t cell_id = next_cell_id_.fetch_add(1, std::memory_order_relaxed);
    cell->setId(cell_id);

    if (logger_->enabled()) logger_->logTissue("[Tissue] Added cell id=" + std::to_string(cell_id));
    cells_.push_back(std::move(cell));
}

std::size_t Tissue::size() const {
    return cells_.size();
}

ICell* Tissue::getCell(std::size_t idx) {
    if (idx >= cells_.size()) return nullptr;
    return cells_[idx].get();
}

const ICell* Tissue::getCell(std::size_t idx) const {
    if (idx >= cells_.size()) return nullptr;
    return cells_[idx].get();
}

void Tissue::clear() {
    cells_.clear();
    if (logger_->enabled()) logger_->logTissue("[Tissue] Cleared all cells");
}

void Tissue::setId(std::uint64_t id) {
    tissue_id_ = id;
}

std::uint64_t Tissue::id() const {
    return tissue_id_;
}

std::vector<ICell*> Tissue::getLiveCells() {
    std::vector<ICell*> live;
    for (auto& cell : cells_) {
        if (cell && cell->alive()) {
            live.push_back(cell.get());
        }
    }
    return live;
}

std::vector<ICell*> Tissue::getCellsByStage(CellLifeStage stage) {
    std::vector<ICell*> result;
    for (auto& cell : cells_) {
        if (cell && cell->getCurrentCellLifeStage() == stage) {
            result.push_back(cell.get());
        }
    }
    return result;
}

} // namespace domain

