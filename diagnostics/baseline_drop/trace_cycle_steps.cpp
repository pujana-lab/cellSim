#include <iostream>
#include <vector>
#include <memory>
#include "../../cell_scale/src/domain/adapters/NullLogger.h"
#include "../../cell_scale/src/domain/adapters/RandomNoise.h"
#include "../../cell_scale/src/domain/cell/CellFactory.h"
#include "../../cell_scale/src/domain/cell/AgenticCell.h"
#include "../../cell_scale/src/domain/gene/GenomeFactory.h"
#include "../../cell_scale/src/application/bootstrapping/BootstrappingMetrics.h"

using application::bootstrapping::makeCellSeed;

int main() {
    int seed = 42;
    int n_cells = 1000;
    double p = 0.0363;
    double beta = 0.0342;
    double tp53_rate = 0.000898;
    double dl = 0.1912;
    double dh = 0.3782;
    double nu = 0.3002;
    double kappa_brca1 = 2.0;
    double age_drift = 0.00001;
    double d1_th = 2.0;
    double d2_th = 5.0;

    auto logger = std::make_shared<domain::adapters::NullLogger>();
    std::vector<std::unique_ptr<domain::AgenticCell>> cells;

    for (int i = 0; i < n_cells; ++i) {
        auto genome = domain::genome_factory::makeDefaultGenome(
            {{"BRCA1", beta}, {"TP53", tp53_rate}},
            {{"BRCA1", 0.0}, {"TP53", 0.0}}, logger);
        auto noise = std::make_unique<domain::adapters::RandomNoise>(makeCellSeed(seed, i));
        auto cell = domain::CellFactory::createCustomCell(
            std::move(noise), genome,
            dl, dh,
            p, nu, true,
            d1_th, d2_th, logger,
            0.0, kappa_brca1, age_drift);
        cells.push_back(std::move(cell));
    }

    std::cout << "Initial: 1000 cells created.\n";

    // Trace Cycle 1 step by step:
    // In Tissue::live():
    // Step 1: Pre-cycle inhibition check:
    bool inhibit_healthy = (1000 >= 1000); // true!
    for (auto& c : cells) {
        c->setDivisionInhibited(inhibit_healthy);
    }
    std::cout << "Cycle 1 pre-cycle: current_healthy_count = 1000 >= max_healthy_cells (1000) -> inhibit_healthy = " << (inhibit_healthy ? "true" : "false") << std::endl;

    // Run cell live()
    int deaths_c1 = 0;
    int daughters_c1 = 0;
    for (size_t i = 0; i < cells.size(); ++i) {
        try {
            cells[i]->live();
            auto d = cells[i]->takePendingDaughter();
            if (d) daughters_c1++;
        } catch (...) {
            deaths_c1++;
        }
    }
    std::cout << "Cycle 1 inside loop: deaths = " << deaths_c1 << ", daughters produced = " << daughters_c1 << std::endl;

    int b_c1 = 0, b_mm_c1 = 0;
    for (auto& c : cells) {
        if (c->getCurrentCellLifeStage() == domain::CellLifeStage::BASELINE) b_c1++;
        if (c->getBRCA1Status() == "-/-") b_mm_c1++;
    }
    std::cout << "Cycle 1 after cell->live(): Baseline = " << b_c1 << ", BRCA1 -/- = " << b_mm_c1 << std::endl;

    // Now Cycle 2:
    // What is current_healthy_count before cycle 2?
    size_t healthy_c2 = 0;
    for (auto& c : cells) if (!c->isNeoplastic()) healthy_c2++;
    bool inhibit_c2 = (healthy_c2 >= 1000);
    std::cout << "\nCycle 2 pre-cycle: current_healthy_count = " << healthy_c2 << " -> inhibit_healthy = " << (inhibit_c2 ? "true" : "false") << std::endl;
    for (auto& c : cells) c->setDivisionInhibited(inhibit_c2);

    int deaths_c2 = 0;
    std::vector<std::size_t> dead_idx;
    std::vector<std::unique_ptr<domain::ICell>> daughters_c2;
    for (size_t i = 0; i < cells.size(); ++i) {
        try {
            cells[i]->live();
            auto d = cells[i]->takePendingDaughter();
            if (d) daughters_c2.push_back(std::move(d));
        } catch (const std::exception& e) {
            deaths_c2++;
            dead_idx.push_back(i);
        }
    }
    std::cout << "Cycle 2 inside loop: deaths (thrown exceptions) = " << deaths_c2 << ", daughters produced = " << daughters_c2.size() << std::endl;

    return 0;
}
