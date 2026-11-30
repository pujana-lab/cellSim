#include <iostream>
#include <vector>
#include <memory>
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

int main() {
    int n_tissues = 500;
    int n_cells = 1000;
    int max_t = 10;
    double p = 0.0363;
    double beta = 0.0342;
    double tp53_rate = 0.000898;
    double dl = 0.1912;
    double dh = 0.3782;
    double nu = 0.3002;
    double kappa_brca1 = 2.0;
    double d1_th = 999.0;
    double d2_th = 999.0;
    double age_drift = 0.0; // alpha = 0

    std::vector<double> sum_b_pre(max_t + 1, 0.0);
    std::vector<double> sum_b_post(max_t + 1, 0.0);
    std::vector<double> sum_corpses(max_t + 1, 0.0);

    for (int t_idx = 0; t_idx < n_tissues; ++t_idx) {
        int seed = 42 + t_idx * 1000;
        auto logger = std::make_shared<domain::adapters::NullLogger>();
        ExpSimulation sim(max_t);
        sim.setMaxHealthyCells(0); // nocap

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

        sum_b_pre[0] += 1000.0;
        sum_b_post[0] += 1000.0;

        for (int year = 1; year <= max_t; ++year) {
            // Count before cycle:
            int b_pre = 0;
            for (auto* c : sim.getTissue().getLiveCells()) {
                // If cell is still alive (not corpse) and baseline
                if (c->alive() && c->getCurrentCellLifeStage() == domain::CellLifeStage::BASELINE) {
                    b_pre++;
                }
            }
            sum_b_pre[year] += b_pre;

            sim.executeCellCycle();

            int b_post = 0;
            int corpses = 0;
            for (auto* c : sim.getTissue().getLiveCells()) {
                if (c->getCurrentCellLifeStage() == domain::CellLifeStage::BASELINE) {
                    b_post++;
                } else if (c->getCurrentCellLifeStage() == domain::CellLifeStage::DEAD) {
                    corpses++;
                }
            }
            sum_b_post[year] += b_post;
            sum_corpses[year] += corpses;
        }
    }

    std::cout << "Year\tB_pre (start of cycle)\tB_post (end of cycle, including corpses)\tCorpses (delayed death)\n";
    for (int y = 0; y <= max_t; ++y) {
        std::cout << y << "\t" << (sum_b_pre[y] / n_tissues) << "\t\t"
                  << (sum_b_post[y] / n_tissues) << "\t\t\t\t\t"
                  << (sum_corpses[y] / n_tissues) << "\n";
    }

    return 0;
}
