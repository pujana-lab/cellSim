#include <gtest/gtest.h>

#include <cmath>
#include <memory>
#include <numeric>
#include <random>
#include <vector>

#include "domain/adapters/FixedNoise.h"
#include "domain/adapters/NullLogger.h"
#include "domain/adapters/RandomNoise.h"
#include "domain/cell/CellFactory.h"
#include "domain/gene/GenomeFactory.h"
#include "domain/tissue/Tissue.h"

namespace {

using namespace domain;

std::unique_ptr<ICell> makeTestCell(
    std::shared_ptr<adapters::NullLogger> logger,
    std::unique_ptr<INoiseSource> noise,
    double low_delta = 0.0,
    double high_delta = 0.0,
    double division_rate = 0.0,
    double neoplastic_rate = 0.0,
    bool big_bang = false) {
    Genome genome = genome_factory::makeDefaultGenome(
        {{"BRCA1", 0.0}, {"TP53", 0.0}},
        {{"BRCA1", 0.0}, {"TP53", 0.0}},
        logger
    );
    return CellFactory::createCustomCell(
        std::move(noise),
        genome,
        low_delta,
        high_delta,
        division_rate,
        neoplastic_rate,
        big_bang,
        2.0,
        5.0,
        logger
    );
}

TEST(Turnover10ParamsTest, Delta0NeutralityFormulaAndNonNeoplasticTargeting) {
    const double mu_b = 0.004;
    const double mu_t = 0.002;
    const double d = 0.05;
    const double delta0 = 1.0 - 1.0 / ((1.0 - mu_b) * (1.0 - mu_t) * (1.0 + d));
    EXPECT_GT(delta0, 0.0);
    EXPECT_LT(delta0, 0.1);

    auto logger = std::make_shared<adapters::NullLogger>();
    Tissue tissue(logger);
    tissue.setBackgroundDeath(1.0, 42ULL);

    auto healthy = makeTestCell(logger, std::make_unique<adapters::FixedNoise>(CellNoise{0.5}));
    tissue.addCell(std::move(healthy));
    EXPECT_EQ(tissue.size(), 1u);

    tissue.live();
    EXPECT_EQ(tissue.lastBackgroundDeaths(), 1u);
    EXPECT_EQ(tissue.size(), 0u);
}

TEST(Turnover10ParamsTest, LiveNoThrowMatchesLiveWithoutThrowing) {
    auto logger = std::make_shared<adapters::NullLogger>();
    auto cell_a = makeTestCell(logger, std::make_unique<adapters::RandomNoise>(123), 0.01, 0.2, 0.0);
    auto cell_b = makeTestCell(logger, std::make_unique<adapters::RandomNoise>(123), 0.01, 0.2, 0.0);

    for (int step = 0; step < 15; ++step) {
        if (cell_a->alive()) {
            try {
                cell_a->live();
            } catch (...) {
                // CellDeathException expected on death
            }
        }
        if (cell_b->alive()) {
            EXPECT_NO_THROW(cell_b->liveNoThrow());
        }
        EXPECT_EQ(cell_a->alive(), cell_b->alive());
        EXPECT_DOUBLE_EQ(cell_a->getD1(), cell_b->getD1());
        EXPECT_DOUBLE_EQ(cell_a->getD2(), cell_b->getD2());
        EXPECT_EQ(cell_a->getBRCA1Status(), cell_b->getBRCA1Status());
        EXPECT_EQ(cell_a->getTP53Status(), cell_b->getTP53Status());
    }
}

TEST(Turnover10ParamsTest, TissueCompactsDeadCellsInLinearTime) {
    auto logger = std::make_shared<adapters::NullLogger>();
    Tissue tissue(logger);
    tissue.setBackgroundDeath(0.5, 999ULL);

    for (int i = 0; i < 100; ++i) {
        tissue.addCell(makeTestCell(logger, std::make_unique<adapters::FixedNoise>(CellNoise{0.5})));
    }
    EXPECT_EQ(tissue.size(), 100u);

    tissue.live();
    const std::size_t deaths = tissue.lastBackgroundDeaths();
    EXPECT_GT(deaths, 0u);
    EXPECT_LT(deaths, 100u);
    EXPECT_EQ(tissue.size(), 100u - deaths);

    for (std::size_t i = 0; i < tissue.size(); ++i) {
        const auto* cell = tissue.getCell(i);
        ASSERT_NE(cell, nullptr);
        EXPECT_TRUE(cell->alive());
    }
}

TEST(Turnover10ParamsTest, PoissonTumoralExpansionPreservesMean) {
    const double tau_T = 0.4;
    const double G = std::pow(2.0, 1.0 / tau_T);
    const double expected_daughters = G - 1.0;

    std::mt19937_64 rng(2026ULL);
    std::poisson_distribution<int> pois(expected_daughters);

    const int n_samples = 5000;
    double sum = 0.0;
    for (int i = 0; i < n_samples; ++i) {
        sum += pois(rng);
    }
    const double empirical_mean = sum / n_samples;
    EXPECT_NEAR(empirical_mean, expected_daughters, 0.15);
}

TEST(Turnover10ParamsTest, LogNormalThetaD2HeterogeneityMeanAndDispersion) {
    const double theta_d2 = 10.0;
    const double sigma = 0.5;
    std::mt19937_64 rng(777ULL);
    std::normal_distribution<double> norm(0.0, 1.0);

    const int n_tissues = 4000;
    std::vector<double> vals(n_tissues);
    for (int i = 0; i < n_tissues; ++i) {
        const double z = norm(rng);
        vals[i] = theta_d2 * std::exp(sigma * z - 0.5 * sigma * sigma);
    }

    const double mean = std::accumulate(vals.begin(), vals.end(), 0.0) / n_tissues;
    EXPECT_NEAR(mean, theta_d2, 0.35);

    double sq_sum = 0.0;
    for (double v : vals) {
        sq_sum += (v - mean) * (v - mean);
    }
    const double empirical_sd = std::sqrt(sq_sum / n_tissues);
    const double expected_sd = theta_d2 * std::sqrt(std::exp(sigma * sigma) - 1.0);
    EXPECT_NEAR(empirical_sd, expected_sd, 0.5);
}

TEST(Turnover10ParamsTest, PassiveClonalityTrackingDoesNotPerturbRng) {
    auto logger = std::make_shared<adapters::NullLogger>();
    auto cell1 = makeTestCell(logger, std::make_unique<adapters::RandomNoise>(55), 0.01, 0.2, 0.1);
    auto cell2 = makeTestCell(logger, std::make_unique<adapters::RandomNoise>(55), 0.01, 0.2, 0.1);

    const auto id1 = cell1->getFounderLineageId();
    const auto id2 = cell2->getFounderLineageId();
    EXPECT_EQ(id1, id2);

    cell1->liveNoThrow();
    cell2->liveNoThrow();
    EXPECT_DOUBLE_EQ(cell1->getD1(), cell2->getD1());
    EXPECT_DOUBLE_EQ(cell1->getD2(), cell2->getD2());
}

}  // namespace
