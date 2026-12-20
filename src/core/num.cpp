#include "hnd/core/num.hpp"

#include <utility>

namespace hnd
{

NumConfig::NumConfig(std::size_t num_node, std::size_t num_commodity, std::size_t num_period, std::size_t num_scenario,
  std::vector<double> cap_std, std::vector<double> node_type_probabilities, std::vector<double> dem_start,
  std::vector<double> dem_end, double scen_randomizer, std::size_t num_seasons, std::vector<double> node_cap_std,
  std::vector<std::vector<double>> storage_cap_prob, double edge_prob)
  : node(num_node), arc(0), commodity(num_commodity), period(num_period), scenario(num_scenario),
    cap_standard(std::move(cap_std)), arc_cap(cap_standard.size()), node_type_prob(std::move(node_type_probabilities)),
    node_dem_start(std::move(dem_start)), node_dem_end(std::move(dem_end)), scenario_randomizer(scen_randomizer),
    seasons(num_seasons), node_cap_standard(std::move(node_cap_std)), cap_prob(std::move(storage_cap_prob)),
    arc_prob(edge_prob)
{
}

NumConfig NumConfig::paperDefault(
  std::size_t num_node, std::size_t num_period, std::size_t num_scenario, std::size_t num_commodity)
{
	// Node types: supplier, household area, HRS, industry, intermediate.
	return NumConfig(num_node, num_commodity, num_period, num_scenario,
	  /*cap_std=*/{10.0, 25.0, 40.0},
	  /*node_type_probabilities=*/{0.2, 0.2, 0.3, 0.1, 0.2},
	  /*dem_start=*/{240.0, -20.0, -30.0, -50.0, 0.0},
	  /*dem_end=*/{120.0, -40.0, -40.0, -40.0, 0.0},
	  /*scen_randomizer=*/0.2,
	  /*num_seasons=*/2,
	  /*node_cap_std=*/{10000.0, 1000.0, 10.0},
	  /*storage_cap_prob=*/
	  {
	    {0.1, 0.9, 0.0},   // supplier
	    {0.0, 0.05, 0.95}, // household area
	    {0.0, 0.3, 0.7},   // HRS
	    {0.0, 0.5, 0.5},   // industry
	    {0.2, 0.1, 0.7},   // intermediate
	  },
	  /*edge_prob=*/1.0);
}

} // namespace hnd
