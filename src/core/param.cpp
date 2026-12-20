#include "hnd/core/param.hpp"

#include "hnd/core/utils.hpp"

#include <cmath>
#include <stdexcept>

namespace hnd
{

ScenarioParams::ScenarioParams(
  const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif)
{
	setP(num);
	setU(num, graph);
	setNodeTypeScenario(num, graph, gen, std_unif);
	setStorageCapScenario(num, gen, std_unif);
	setSupplyDemand(num, graph, gen, std_unif,
	  /*growth_lb=*/1.0, /*growth_ub=*/1.1,
	  /*h2_end_lb=*/1.3, /*h2_end_ub=*/1.7,
	  /*pow_base_lb=*/1.01, /*pow_base_ub=*/1.4);
}

ScenarioParams::ScenarioParams(const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen,
  std::uniform_real_distribution<> &std_unif, int case_type)
{
	setP(num);
	setUCase(num, graph);
	setNodeTypeScenarioCase(num, graph, gen, std_unif, case_type);
	setStorageCapScenario(num, gen, std_unif);
	setSupplyDemand(num, graph, gen, std_unif,
	  /*growth_lb=*/1.0, /*growth_ub=*/1.03,
	  /*h2_end_lb=*/1.05, /*h2_end_ub=*/1.1,
	  /*pow_base_lb=*/1.01, /*pow_base_ub=*/1.1);
}

void ScenarioParams::setP(const NumConfig &num)
{
	if (num.scenario == 0)
	{
		p.clear();
		return;
	}
	p.assign(num.scenario, 1.0 / static_cast<double>(num.scenario));
}

void ScenarioParams::setU(const NumConfig &num, const NetworkGraph &graph)
{
	u.assign(num.arc, 0.0);
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		const auto origin = static_cast<std::size_t>(graph.arc_node_pair[a][0]);
		const auto dest = static_cast<std::size_t>(graph.arc_node_pair[a][1]);
		u[a] = graph.arc_cap[a] * graph.dist[origin][dest] * 2.0;
	}
}

void ScenarioParams::setUCase(const NumConfig &num, const NetworkGraph &graph)
{
	u.assign(num.arc, 0.0);
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		u[a] = graph.arc_cap[a] * 5.0;
	}
}

void ScenarioParams::setStorageCapScenario(
  const NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif)
{
	cap.assign(num.node, std::vector<std::vector<std::vector<double>>>(num.period + 1,
	                       std::vector<std::vector<double>>(num.scenario, std::vector<double>(num.commodity, 0.0))));

	for (std::size_t w = 0; w < num.scenario; ++w)
	{
		for (std::size_t i = 0; i < num.node; ++i)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				const double prob = std_unif(gen);
				double cumul = 0.0;
				const std::size_t ntype = node_type_scenario[i][k][w];
				for (std::size_t n = 0; n < num.node_cap_standard.size(); ++n)
				{
					cumul += num.cap_prob[ntype][n];
					if (prob <= cumul)
					{
						for (std::size_t t = 0; t <= num.period; ++t)
						{
							cap[i][t][w][k] = num.node_cap_standard[n];
						}
						break;
					}
				}
			}
		}
	}
}

namespace
{
void ensureAtLeastOneH2Supplier(const NumConfig &num,
  std::vector<std::vector<std::vector<std::size_t>>> &node_type_scen, std::mt19937 &gen,
  std::uniform_real_distribution<> &std_unif)
{
	for (std::size_t w = 0; w < num.scenario; ++w)
	{
		bool has_supplier = false;
		for (std::size_t i = 0; i < num.node; ++i)
		{
			if (node_type_scen[i][0][w] == 0)
			{
				has_supplier = true;
				break;
			}
		}
		if (has_supplier)
		{
			continue;
		}
		std::vector<std::size_t> intermediates;
		for (std::size_t i = 0; i < num.node; ++i)
		{
			if (node_type_scen[i][0][w] == 4)
			{
				intermediates.push_back(i);
			}
		}
		if (!intermediates.empty())
		{
			const auto idx = static_cast<std::size_t>(std::floor(std_unif(gen) * static_cast<double>(intermediates.size())));
			const std::size_t safe_idx = idx < intermediates.size() ? idx : intermediates.size() - 1;
			node_type_scen[intermediates[safe_idx]][0][w] = 0;
		}
	}
}
} // namespace

void ScenarioParams::setNodeTypeScenario(
  const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif)
{
	const double prob_supply = num.node_type_prob[0] / (num.node_type_prob[0] + num.node_type_prob[4]);

	node_type_scenario.assign(
	  num.node, std::vector<std::vector<std::size_t>>(num.commodity, std::vector<std::size_t>(num.scenario, 0)));

	for (std::size_t w = 0; w < num.scenario; ++w)
	{
		for (std::size_t i = 0; i < num.node; ++i)
		{
			if (graph.node_type[i][0] == 0 || graph.node_type[i][0] == 4)
			{
				node_type_scenario[i][0][w] = (std_unif(gen) < prob_supply) ? 0 : 4;
			}
			else
			{
				node_type_scenario[i][0][w] = graph.node_type[i][0];
			}
			for (std::size_t k = 1; k < num.commodity; ++k)
			{
				node_type_scenario[i][k][w] = graph.node_type[i][k];
			}
		}
	}

	ensureAtLeastOneH2Supplier(num, node_type_scenario, gen, std_unif);
}

void ScenarioParams::setNodeTypeScenarioCase(const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen,
  std::uniform_real_distribution<> &std_unif, int case_type)
{
	node_type_scenario.assign(
	  num.node, std::vector<std::vector<std::size_t>>(num.commodity, std::vector<std::size_t>(num.scenario, 0)));

	if (case_type == 2)
	{
		int count_supp = 0;
		int count_inter = 0;
		for (std::size_t i = 0; i < num.node; ++i)
		{
			if (graph.node_type[i][0] == 0)
			{
				++count_supp;
			}
			else if (graph.node_type[i][0] == 4)
			{
				++count_inter;
			}
		}
		const double prob_supply = (count_supp + count_inter > 0)
		                             ? static_cast<double>(count_supp) / static_cast<double>(count_supp + count_inter)
		                             : 0.0;

		for (std::size_t w = 0; w < num.scenario; ++w)
		{
			for (std::size_t i = 0; i < num.node; ++i)
			{
				if (graph.node_type[i][0] == 0 || graph.node_type[i][0] == 4)
				{
					node_type_scenario[i][0][w] = (std_unif(gen) < prob_supply) ? 0 : 4;
				}
				else
				{
					node_type_scenario[i][0][w] = graph.node_type[i][0];
				}
				for (std::size_t k = 1; k < num.commodity; ++k)
				{
					node_type_scenario[i][k][w] = graph.node_type[i][k];
				}
			}
		}
		ensureAtLeastOneH2Supplier(num, node_type_scenario, gen, std_unif);
	}
	else
	{
		for (std::size_t w = 0; w < num.scenario; ++w)
		{
			for (std::size_t i = 0; i < num.node; ++i)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					node_type_scenario[i][k][w] = graph.node_type[i][k];
				}
			}
		}
	}
}

void ScenarioParams::setSupplyDemand(const NumConfig &num, const NetworkGraph &graph, std::mt19937 &gen,
  std::uniform_real_distribution<> &std_unif, double growth_lb, double growth_ub, double h2_end_lb, double h2_end_ub,
  double pow_base_lb, double pow_base_ub)
{
	if (num.commodity != 2)
	{
		throw std::invalid_argument("ScenarioParams::setSupplyDemand requires num.commodity == 2.");
	}

	s.assign(num.node, std::vector<std::vector<std::vector<double>>>(num.commodity,
	                     std::vector<std::vector<double>>(num.period, std::vector<double>(num.scenario, 0.0))));

	const double period_denom = num.period > 1 ? static_cast<double>(num.period - 1) : 1.0;

	for (std::size_t w = 0; w < num.scenario; ++w)
	{
		std::vector<std::vector<std::vector<double>>> s_base(
		  num.node, std::vector<std::vector<double>>(num.commodity, std::vector<double>(num.period, 0.0)));

		// Natural gas (k = 1) starts fully active; H2 (k = 0) starts inactive.
		for (std::size_t i = 0; i < num.node; ++i)
		{
			s_base[i][1][0] = num.node_dem_start[graph.node_type[i][1]];
		}

		const double pow_base = pow_base_lb + (pow_base_ub - pow_base_lb) * std_unif(gen);
		const std::vector<double> avail_prob = powerBasedGenerator(num.period, pow_base);

		// Transition time: NG retires before avail_time[i][1], H2 enters at avail_time[i][0].
		std::vector<std::vector<std::size_t>> avail_time(num.node, std::vector<std::size_t>(num.commodity, 0));
		for (std::size_t i = 0; i < num.node; ++i)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				const double prob = std_unif(gen);
				double cumul = 0.0;
				for (std::size_t t = 1; t < num.period; ++t)
				{
					cumul += avail_prob[t];
					if (prob <= cumul)
					{
						avail_time[i][k] = t;
						break;
					}
				}
			}
		}

		const double growth_factor = growth_lb + (growth_ub - growth_lb) * std_unif(gen);
		for (std::size_t i = 0; i < num.node; ++i)
		{
			for (std::size_t t = 1; t < num.period; ++t)
			{
				if (t < avail_time[i][1])
				{
					s_base[i][1][t] = s_base[i][1][t - 1] * growth_factor;
				}
			}
		}

		const double h2_end_size = h2_end_lb + (h2_end_ub - h2_end_lb) * std_unif(gen);
		for (std::size_t i = 0; i < num.node; ++i)
		{
			const std::size_t ntype = node_type_scenario[i][0][w];
			for (std::size_t t = avail_time[i][0]; t < num.period; ++t)
			{
				s_base[i][0][t] = num.node_dem_start[ntype] * std::pow(growth_factor, static_cast<double>(t)) * h2_end_size;
			}
		}

		// Apply alternating seasonal adjustment on odd periods.
		for (std::size_t i = 0; i < num.node; ++i)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				if (num.node_dem_start[graph.node_type[i][k]] == 0.0)
				{
					continue;
				}
				const std::size_t scen_type = node_type_scenario[i][k][w];
				const double start_val = num.node_dem_start[scen_type];
				const double end_val = num.node_dem_end[scen_type];
				for (std::size_t t = 1; t < num.period; t += 2)
				{
					s_base[i][k][t] = (start_val == 0.0) ? 0.0 : s_base[i][k][t] * (end_val / start_val);
				}
			}
		}

		// Apply growing uniform perturbation around baseline trajectory.
		for (std::size_t i = 0; i < num.node; ++i)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				for (std::size_t t = 0; t < num.period; ++t)
				{
					const double spread = num.scenario_randomizer * (static_cast<double>(t) / period_denom);
					const double lb = s_base[i][k][t] * (1.0 - spread);
					const double ub = s_base[i][k][t] * (1.0 + spread);
					s[i][k][t][w] = lb + (ub - lb) * std_unif(gen);
				}
			}
		}
	}
}

} // namespace hnd
