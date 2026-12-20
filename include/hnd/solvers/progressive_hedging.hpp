// Scenario-bundle subproblem and Progressive Hedging (PH-Full / PH-EC) driver.
#pragma once

#include "hnd/core/costs.hpp"
#include "hnd/core/graph.hpp"
#include "hnd/core/num.hpp"
#include "hnd/core/param.hpp"
#include "hnd/core/ph_data.hpp"
#include "hnd/core/results.hpp"

#include "gurobi_c++.h"

#include <cstddef>
#include <vector>

namespace hnd
{

class ProgressiveHedgingSubproblem
{
public:
	GRBModel model;
	BundleSolution sol;

	ProgressiveHedgingSubproblem(GRBEnv &env, const NumConfig &num, std::vector<std::size_t> scenario_bundle);

	void solveInitial(
	  const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs, const ScenarioParams &param);

	// Linearized augmented-Lagrangian update with warm start (solutionUpdateV4).
	void solveUpdate(const NumConfig &num, const NetworkCosts &costs, const ScenarioParams &param,
	  const ProgressiveHedgingData &ph_data, std::size_t bundle_idx);

	// Adds sum_{a in (i,j), t} y[a][t][k] >= 1 to fix corridor construction.
	void addCorridorCut(const NumConfig &num, const NetworkGraph &graph, std::size_t i, std::size_t j, std::size_t k);

private:
	void extractSolution(const NumConfig &num);

	std::vector<std::size_t> w_bundle_;
	std::vector<std::vector<std::vector<GRBVar>>> y_;
	std::vector<std::vector<std::vector<GRBVar>>> z_;
	std::vector<std::vector<std::vector<GRBVar>>> b_;
	std::vector<std::vector<std::vector<std::vector<GRBVar>>>> x_;
	std::vector<std::vector<std::vector<std::vector<GRBVar>>>> e1_;
	std::vector<std::vector<std::vector<std::vector<GRBVar>>>> e2_;
	std::vector<std::vector<std::vector<std::vector<GRBVar>>>> inv_;
};

struct PHOutcome
{
	SolverResult result;
	std::size_t iterations = 0;
	double init_time = 0.0;
	double iter_time = 0.0;
	double finalize_time = 0.0;
};

PHOutcome solveProgressiveHedging(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph,
  const NetworkCosts &costs, const ScenarioParams &param, double rho_val,
  const std::vector<std::vector<std::size_t>> &scenario_bundles, bool heuristic_flag, double heuristic_prob,
  bool early_convergence_flag, double ec_prob, double mem_limit_gb);

} // namespace hnd
