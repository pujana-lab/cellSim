#include <iostream>
#include <vector>
#include <memory>
#include "../../cell_scale/src/domain/adapters/NullLogger.h"
#include "../../cell_scale/src/domain/adapters/RandomNoise.h"
#include "../../cell_scale/src/domain/cell/CellFactory.h"
#include "../../cell_scale/src/domain/cell/AgenticCell.h"
#include "../../cell_scale/src/domain/gene/GenomeFactory.h"

int main() {
    auto logger = std::make_shared<domain::adapters::NullLogger>();
    auto genome = domain::genome_factory::makeDefaultGenome(
        {{"BRCA1", 0.0}, {"TP53", 0.0}}, // no mutations to keep cell baseline
        {{"BRCA1", 0.0}, {"TP53", 0.0}}, logger);
    auto noise = std::make_unique<domain::adapters::RandomNoise>(42);
    auto cell = domain::CellFactory::createCustomCell(
        std::move(noise), genome,
        0.1912, 0.3782,
        0.0, 0.0, false, // no division
        2.0, 5.0, logger,
        0.0, 2.0, 0.00001); // age_drift = 1e-5

    std::cout << "Initial: Age = " << cell->getAge() << ", D1 = " << cell->getD1() << std::endl;
    for (int t = 1; t <= 10; ++t) {
        cell->live();
        std::cout << "Year " << t << ": Age = " << cell->getAge() << ", D1 = " << cell->getD1() << std::endl;
    }
    return 0;
}
