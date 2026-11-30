#include <iostream>
#include <vector>
#include <memory>
#include "../../cell_scale/src/application/simulation/Simulation.h"
#include "../../cell_scale/src/application/bootstrapping/BootstrappingMetrics.h"
#include "../../cell_scale/src/domain/adapters/NullLogger.h"
#include "../../cell_scale/src/domain/adapters/RandomNoise.h"
#include "../../cell_scale/src/domain/cell/CellFactory.h"
#include "../../cell_scale/src/domain/gene/GenomeFactory.h"

using application::bootstrapping::makeCellSeed;

class DiagnosticSimulation : public application::Simulation {
public:
    explicit DiagnosticSimulation(int max_t): application::Simulation(max_t) {}
    domain::Tissue& getTissue() { return tissue_; }
};

int main() {
    int seed = 42;
    int n_cells = 1000;
    int max_cells = 1000;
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
    DiagnosticSimulation sim(80);
    sim.setMaxHealthyCells(max_cells);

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
        sim.addCell(std::move(cell));
    }

    std::cout << "--- T=0 Initial State (before any cycle) ---" << std::endl;
    auto cells0 = sim.getTissue().getLiveCells();
    std::cout << "Total cells: " << cells0.size() << std::endl;
    int b0 = 0, b_pm0 = 0, b_mm0 = 0, tp_pp0 = 0;
    for (auto* c : cells0) {
        if (c->getCurrentCellLifeStage() == domain::CellLifeStage::BASELINE) b0++;
        if (c->getBRCA1Status() == "+/-") b_pm0++;
        if (c->getBRCA1Status() == "-/-") b_mm0++;
        if (c->getTP53Status() == "+/+") tp_pp0++;
    }
    std::cout << "Baseline: " << b0 << ", BRCA1 +/-: " << b_pm0 << ", BRCA1 -/-: " << b_mm0 << ", TP53 +/+: " << tp_pp0 << std::endl;

    std::cout << "\n--- Executing Cycle 1 ---" << std::endl;
    sim.executeCellCycle();
    auto cells1 = sim.getTissue().getLiveCells();
    std::cout << "After Cycle 1: Total live cells: " << cells1.size() << std::endl;
    std::cout << "Last death count: " << sim.getTissue().lastDeathCount() << std::endl;
    std::cout << "Last birth count: " << sim.getTissue().lastBirthCount() << std::endl;

    int b1 = 0, u1 = 0, b_pm1 = 0, b_mm1 = 0, tp_pp1 = 0, tp_pm1 = 0;
    for (auto* c : cells1) {
        if (c->getCurrentCellLifeStage() == domain::CellLifeStage::BASELINE) b1++;
        if (c->getCurrentCellLifeStage() == domain::CellLifeStage::UNSTABLE) u1++;
        if (c->getBRCA1Status() == "+/-") b_pm1++;
        if (c->getBRCA1Status() == "-/-") b_mm1++;
        if (c->getTP53Status() == "+/+") tp_pp1++;
        if (c->getTP53Status() == "+/-") tp_pm1++;
    }
    std::cout << "Baseline: " << b1 << ", Unstable: " << u1 << ", BRCA1 +/-: " << b_pm1 << ", BRCA1 -/-: " << b_mm1
              << ", TP53 +/+: " << tp_pp1 << ", TP53 +/-: " << tp_pm1 << std::endl;

    return 0;
}
// Let us add Cycle 2 to trace_cycle.cpp
