#include <iostream>
#include <vector>
#include <memory>
#include <fstream>
#include <cmath>
#include "../../cell_scale/src/application/simulation/Simulation.h"
#include "../../cell_scale/src/application/bootstrapping/BootstrappingMetrics.h"
#include "../../cell_scale/src/domain/adapters/NullLogger.h"
#include "../../cell_scale/src/domain/adapters/RandomNoise.h"
#include "../../cell_scale/src/domain/cell/CellFactory.h"
#include "../../cell_scale/src/domain/cell/AgenticCell.h"
#include "../../cell_scale/src/domain/gene/GenomeFactory.h"

using application::bootstrapping::makeCellSeed;

class ExpSimulation : public application::Simulation {
public:
    explicit ExpSimulation(int max_t): application::Simulation(max_t) {}
    domain::Tissue& getTissue() { return tissue_; }
};

void run_experiment(const std::string& name, double age_drift, int max_cells_cap, const std::string& csv_out) {
    int n_tissues = 200;
    int n_cells = 1000;
    int max_t = 80;
    double p = 0.0363;
    double beta = 0.0342;
    double tp53_rate = 0.000898;
    double dl = 0.1912;
    double dh = 0.3782;
    double nu = 0.3002;
    double kappa_brca1 = 2.0;
    double d1_th = 999.0; // unachievable to remove tumor transformation
    double d2_th = 999.0;
    int seed_base = 42;

    std::ofstream out(csv_out);
    out << "tissue_id,year,total_alive,baseline,unstable,brca1_pm,brca1_mm,tp53_pp,tp53_pm,corpse_count\n";

    for (int t_idx = 0; t_idx < n_tissues; ++t_idx) {
        int seed = seed_base + t_idx * 1000;
        auto logger = std::make_shared<domain::adapters::NullLogger>();
        ExpSimulation sim(max_t);
        if (max_cells_cap > 0) {
            sim.setMaxHealthyCells(static_cast<std::size_t>(max_cells_cap));
        }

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

        // T = 0 record:
        {
            auto cells = sim.getTissue().getLiveCells();
            int b = 0, u = 0, b_pm = 0, b_mm = 0, tp_pp = 0, tp_pm = 0, corpses = 0;
            for (auto* c : cells) {
                if (c->getCurrentCellLifeStage() == domain::CellLifeStage::BASELINE) b++;
                else if (c->getCurrentCellLifeStage() == domain::CellLifeStage::UNSTABLE) u++;
                else if (c->getCurrentCellLifeStage() == domain::CellLifeStage::DEAD) corpses++;
                if (c->getBRCA1Status() == "+/-") b_pm++;
                else if (c->getBRCA1Status() == "-/-") b_mm++;
                if (c->getTP53Status() == "+/+") tp_pp++;
                else if (c->getTP53Status() == "+/-") tp_pm++;
            }
            out << t_idx << ",0," << cells.size() << "," << b << "," << u << "," << b_pm << "," << b_mm << "," << tp_pp << "," << tp_pm << "," << corpses << "\n";
        }

        for (int year = 1; year <= max_t; ++year) {
            sim.executeCellCycle();
            auto cells = sim.getTissue().getLiveCells();
            int b = 0, u = 0, b_pm = 0, b_mm = 0, tp_pp = 0, tp_pm = 0, corpses = 0;
            for (auto* c : cells) {
                if (c->getCurrentCellLifeStage() == domain::CellLifeStage::BASELINE) b++;
                else if (c->getCurrentCellLifeStage() == domain::CellLifeStage::UNSTABLE) u++;
                else if (c->getCurrentCellLifeStage() == domain::CellLifeStage::DEAD) corpses++;
                if (c->getBRCA1Status() == "+/-") b_pm++;
                else if (c->getBRCA1Status() == "-/-") b_mm++;
                if (c->getTP53Status() == "+/+") tp_pp++;
                else if (c->getTP53Status() == "+/-") tp_pm++;
            }
            out << t_idx << "," << year << "," << cells.size() << "," << b << "," << u << "," << b_pm << "," << b_mm << "," << tp_pp << "," << tp_pm << "," << corpses << "\n";
        }
    }
    out.close();
    std::cout << "Done experiment: " << name << " -> " << csv_out << std::endl;
}

int main() {
    // 1. Standard with alpha = 1e-5 and max_cells = 1000
    run_experiment("std_alpha_cap1000", 0.00001, 1000, "diagnostics/baseline_drop/exp_std_alpha_cap1000.csv");
    // 2. Alpha = 0 and max_cells = 1000
    run_experiment("zero_alpha_cap1000", 0.0, 1000, "diagnostics/baseline_drop/exp_zero_alpha_cap1000.csv");
    // 3. Alpha = 0 and max_cells = 0 (no capacity limit)
    run_experiment("zero_alpha_nocap", 0.0, 0, "diagnostics/baseline_drop/exp_zero_alpha_nocap.csv");
    // 4. Standard alpha = 1e-5 and max_cells = 0 (no capacity limit)
    run_experiment("std_alpha_nocap", 0.00001, 0, "diagnostics/baseline_drop/exp_std_alpha_nocap.csv");
    return 0;
}
