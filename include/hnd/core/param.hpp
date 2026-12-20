// Stochastic scenario parameters: scenario probabilities (p), seasonal net
// supply/demand trajectories (s), arc capacities (U), storage limits (C),
// and per-scenario node types for hydrogen supply uncertainty.
#pragma once

#include "hnd/core/graph.hpp"
#include "hnd/core/num.hpp"

#include <cstddef>
#include <random>
#include <vector>

namespace hnd
{

struct ScenarioParams
{
	std::vector<double> p;                                                 // [w]
	std::vector<std::vector<std::vector<std::vector<double>>>> s;          // [i][k][t][w]
	std::vector<double> u;                                                 // [a] arc flow capacity
	std::vector<std::vector<std::vector<std::vector<double>>>> cap;        // [i][t][w][k] storage cap
	std::vector<std::vector<std::vector<std::size_t>>> node_type_scenario; // [i][k][w]

	ScenarioParams() = default;

	// Synthetic scenario generation (growing H2, shrinking NG, seasonal + stochastic).
	ScenarioParams(
	  const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif);

	// Case-study scenario generation.
	ScenarioParams(const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen,
	  std::uniform_real_distribution<> &std_unif, int case_type);

	void setP(const NumConfig &num);
	void setU(const NumConfig &num, const NetworkGraph &graph);
	void setUCase(const NumConfig &num, const NetworkGraph &graph);
	void setNodeTypeScenario(
	  const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif);
	void setNodeTypeScenarioCase(const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen,
	  std::uniform_real_distribution<> &std_unif, int case_type);
	void setStorageCapScenario(const NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif);
	void setSupplyDemand(const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen,
	  std::uniform_real_distribution<> &std_unif, double growth_lb, double growth_ub, double h2_end_lb, double h2_end_ub,
	  double pow_base_lb, double pow_base_ub);
};

} // namespace hnd
