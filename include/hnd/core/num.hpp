// Instance dimension and generator configuration for multi-period stochastic
// natural gas and hydrogen network design.
#pragma once

#include <cstddef>
#include <vector>

namespace hnd
{

struct NumConfig
{
	std::size_t node = 0;
	std::size_t arc = 0;
	std::size_t commodity = 2; // 0 = H2, 1 = natural gas
	std::size_t period = 0;
	std::size_t scenario = 0;

	std::vector<double> cap_standard;
	std::size_t arc_cap = 0;
	std::vector<double> node_type_prob;
	std::vector<double> node_dem_start;
	std::vector<double> node_dem_end;

	double scenario_randomizer = 0.2;
	std::size_t seasons = 2;

	std::vector<double> node_cap_standard;
	std::vector<std::vector<double>> cap_prob;

	double arc_prob = 1.0;

	NumConfig() = default;
	NumConfig(std::size_t num_node, std::size_t num_commodity, std::size_t num_period, std::size_t num_scenario,
	  std::vector<double> cap_std, std::vector<double> node_type_probabilities, std::vector<double> dem_start,
	  std::vector<double> dem_end, double scen_randomizer, std::size_t num_seasons, std::vector<double> node_cap_std,
	  std::vector<std::vector<double>> storage_cap_prob, double edge_prob);

	// Default benchmark configuration from the paper (Section 5).
	static NumConfig paperDefault(std::size_t num_node = 12, std::size_t num_period = 8, std::size_t num_scenario = 120,
	  std::size_t num_commodity = 2);
};

} // namespace hnd
