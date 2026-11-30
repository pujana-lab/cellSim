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
    int n_tissues = 300;
    int n_cells = 1000;
    int max_t = 80;
    double p = 0.0363;
    double beta = 0.0342;
    double tp53_rate = 0.000898;
    double dl = 0.1912;
    double dh = 0.3782;
    double nu = 0.3002;
    double kappa_brca1 = 2.0;
    double d1_th = 999.0;
    double d2_th = 999.0;

    auto test_sim = [&](double age_drift, const std::string& label) {
        std::vector<double> sum_b_alive(max_t + 1, 0.0);
        std::vector<double> sum_b_recorded(max_t + 1, 0.0);

        for (int t_idx = 0; t_idx < n_tissues; ++t_idx) {
            int seed = 42 + t_idx * 1000;
            auto logger = std::make_shared<domain::adapters::NullLogger>();
            ExpSimulation sim(max_t);
            sim.setMaxHealthyCells(0);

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

            sum_b_alive[0] += 1000.0;
            sum_b_recorded[0] += 1000.0;

            for (int year = 1; year <= max_t; ++year) {
                // Alive baseline before cycle:
                int b_alive = 0;
                for (auto* c : sim.getTissue().getLiveCells()) {
                    if (c->alive() && c->getCurrentCellLifeStage() == domain::CellLifeStage::BASELINE) {
                        b_alive++;
                    }
                }
                sum_b_alive[year] += b_alive;

                sim.executeCellCycle();

                // Recorded baseline after cycle:
                int b_rec = 0;
                for (auto* c : sim.getTissue().getLiveCells()) {
                    if (c->getCurrentCellLifeStage() == domain::CellLifeStage::BASELINE) {
                        b_rec++;
                    }
                }
                sum_b_recorded[year] += b_rec;
            }
        }

        std::cout << "=== " << label << " ===" << std::endl;
        std::cout << "t\tB_alive(t)/B(0) (Real Live Baseline)\tB_recorded(t) (in CSV)\n";
        for (int t : {1, 2, 10, 20, 40, 60, 80}) {
            std::cout << t << "\t" << (sum_b_alive[t] / (n_tissues * 1000.0))
                      << "\t\t\t\t\t" << (sum_b_recorded[t] / n_tissues) << "\n";
        }
    };

    test_sim(0.0, "Alpha = 0 (Pure neutral branch)");
    test_sim(0.00001, "Alpha = 1e-5 (With age drift D1)");

    return 0;
}
