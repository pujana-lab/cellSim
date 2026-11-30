#include <iostream>
#include <vector>
#include <memory>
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
    // Let's run 10 tissues with the exact parameters of run_stage_trajectories:
    // d1_th = 2.0, d2_th = 5.0, max_cells = 1000
    // And print the counts of every stage each year.
    int n_tissues = 150;
    int n_cells = 1000;
    int max_t = 80;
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

    std::vector<double> sum_b(max_t + 1, 0.0);
    std::vector<double> sum_u(max_t + 1, 0.0);
    std::vector<double> sum_unprot(max_t + 1, 0.0);
    std::vector<double> sum_primer(max_t + 1, 0.0);
    std::vector<double> sum_tumoral(max_t + 1, 0.0);
    std::vector<double> sum_total(max_t + 1, 0.0);
    std::vector<double> sum_corpses(max_t + 1, 0.0);

    for (int t_idx = 0; t_idx < n_tissues; ++t_idx) {
        int seed = 42 + t_idx * 1000;
        auto logger = std::make_shared<domain::adapters::NullLogger>();
        ExpSimulation sim(max_t);
        sim.setMaxHealthyCells(1000);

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

        for (int year = 1; year <= max_t; ++year) {
            sim.executeCellCycle();
            auto cells = sim.getTissue().getLiveCells();
            int b=0, u=0, unprot=0, primer=0, tum=0, corpses=0;
            for (auto* c : cells) {
                auto st = c->getCurrentCellLifeStage();
                if (st == domain::CellLifeStage::BASELINE) b++;
                else if (st == domain::CellLifeStage::UNSTABLE) u++;
                else if (st == domain::CellLifeStage::UNPROTECTED) unprot++;
                else if (st == domain::CellLifeStage::PRIMER) primer++;
                else if (st == domain::CellLifeStage::TUMORAL) tum++;
                else if (st == domain::CellLifeStage::DEAD) corpses++;
            }
            sum_b[year] += b;
            sum_u[year] += u;
            sum_unprot[year] += unprot;
            sum_primer[year] += primer;
            sum_tumoral[year] += tum;
            sum_total[year] += cells.size();
            sum_corpses[year] += corpses;
        }
    }

    std::cout << "Year\tTotal\tBaseline\tCorpses\tUnstable\tUnprot\tPrimer\tTumoral\n";
    for (int y : {1, 2, 5, 10, 20, 30, 40, 50, 60, 70, 80}) {
        std::cout << y << "\t"
                  << (sum_total[y]/n_tissues) << "\t"
                  << (sum_b[y]/n_tissues) << "\t\t"
                  << (sum_corpses[y]/n_tissues) << "\t"
                  << (sum_u[y]/n_tissues) << "\t\t"
                  << (sum_unprot[y]/n_tissues) << "\t"
                  << (sum_primer[y]/n_tissues) << "\t"
                  << (sum_tumoral[y]/n_tissues) << "\n";
    }

    return 0;
}
