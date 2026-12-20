// Pure C++20 Progressive Hedging dual multipliers, consensus averages,
// lower-bound evaluation, and early-convergence checks.
#pragma once

#include "hnd/core/costs.hpp"
#include "hnd/core/graph.hpp"
#include "hnd/core/num.hpp"
#include "hnd/core/param.hpp"

#include <cstddef>
#include <utility>
#include <vector>

namespace hnd
{

// Snapshot of a single scenario-bundle subproblem solution.
struct BundleSolution
{
	std::vector<std::vector<std::vector<std::size_t>>> y_opt;           // [a][t][k]
	std::vector<std::vector<std::vector<std::size_t>>> z_opt;           // [a][t][k]
	std::vector<std::vector<std::vector<std::size_t>>> b_opt;           // [a][t][k]
	std::vector<std::vector<std::vector<std::vector<double>>>> x_opt;   // [a][t][w_local][k]
	std::vector<std::vector<std::vector<std::vector<double>>>> e1_opt;  // [i][t][w_local][k]
	std::vector<std::vector<std::vector<std::vector<double>>>> e2_opt;  // [i][t][w_local][k]
	std::vector<std::vector<std::vector<std::vector<double>>>> inv_opt; // [i][t][w_local][k]
};

struct StoppingCheckV2
{
	bool should_continue = true;
	// [i][j][k] in {0 = fixed zero, 1 = at least one built, 2 = unfixed}
	std::vector<std::vector<std::vector<std::size_t>>> y_fixed;
};

struct ProgressiveHedgingData
{
	// Dual multipliers [a][t][bundle][k]
	std::vector<std::vector<std::vector<std::vector<double>>>> lmb; // for y
	std::vector<std::vector<std::vector<std::vector<double>>>> pi;  // for z
	std::vector<std::vector<std::vector<std::vector<double>>>> dlt; // for b

	// Scenario-weighted consensus averages [a][t][k]
	std::vector<std::vector<std::vector<double>>> ybar;
	std::vector<std::vector<std::vector<double>>> zbar;
	std::vector<std::vector<std::vector<double>>> bbar;

	double rho = 10.0;

	ProgressiveHedgingData(const NumConfig &num, double rho_val, std::size_t num_bundles);

	void firstStageAggregation(
	  const std::vector<BundleSolution> &bundles, const NumConfig &num, const std::vector<double> &bundle_prob);

	void priceUpdate(const std::vector<BundleSolution> &bundles, const NumConfig &num, std::size_t num_bundles);

	// Returns true if bundles have NOT yet reached consensus (keep iterating).
	bool hasDisagreement(const std::vector<BundleSolution> &bundles, const NumConfig &num, double tol = 1e-4) const;

	// Pairwise (i -> j, commodity k) early-convergence check from the paper.
	StoppingCheckV2 checkNodePairConvergence(const std::vector<BundleSolution> &bundles, const NumConfig &num,
	  const NetworkGraph &graph, double target_ratio) const;

	// Computes Lagrangian dual lower bound across all bundles.
	double computeLowerBound(const std::vector<BundleSolution> &bundles, const NumConfig &num, const NetworkCosts &costs,
	  const ScenarioParams &param, const std::vector<double> &bundle_prob,
	  const std::vector<std::vector<std::size_t>> &scenario_bundles) const;
};

} // namespace hnd
