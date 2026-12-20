// Pipeline construction (f), conversion (g), flow (c), and imbalance penalty
// costs (h1, h2) for natural gas and hydrogen distribution.
#pragma once

#include "hnd/core/graph.hpp"
#include "hnd/core/num.hpp"

#include <vector>

namespace hnd
{

struct NetworkCosts
{
	std::vector<std::vector<std::vector<double>>> f; // [a][t][k] construction cost
	std::vector<std::vector<std::vector<double>>> g; // [a][t][k] conversion cost
	std::vector<std::vector<std::vector<double>>> c; // [a][t][k] unit flow cost
	std::vector<std::vector<double>> h1;             // [t][k] shortfall penalty
	std::vector<std::vector<double>> h2;             // [t][k] surplus penalty

	NetworkCosts() = default;
	NetworkCosts(const NumConfig &num, const NetworkGraph &graph, double end_cost_ratio);
	NetworkCosts(const NumConfig &num, const NetworkGraph &graph, double end_cost_ratio, bool is_case_study);

	void setF(const NumConfig &num, const NetworkGraph &graph, double end_cost_ratio);
	void setG(const NumConfig &num, double conversion_ratio);
	void setC(const NumConfig &num, const NetworkGraph &graph);
	void setH1(const NumConfig &num, bool scale_last_period);
	void setH2(const NumConfig &num);
};

} // namespace hnd
