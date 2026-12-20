#include "hnd/core/costs.hpp"

#include <cmath>

namespace hnd
{

namespace
{
// Quadratic diameter-based pipeline construction cost coefficients (Section 5).
constexpr double kA0 = 5.0;
constexpr double kA1 = 0.25;
constexpr double kA2 = 0.002;
} // namespace

NetworkCosts::NetworkCosts(const NumConfig &num, const NetworkGraph &graph, double end_cost_ratio)
{
	setF(num, graph, end_cost_ratio);
	setG(num, 0.5);
	setC(num, graph);
	setH1(num, /*scale_last_period=*/false);
	setH2(num);
}

NetworkCosts::NetworkCosts(const NumConfig &num, const NetworkGraph &graph, double end_cost_ratio, bool is_case_study)
{
	setF(num, graph, end_cost_ratio);
	setG(num, is_case_study ? 0.3 : 0.5);
	setC(num, graph);
	setH1(num, /*scale_last_period=*/is_case_study);
	setH2(num);
}

void NetworkCosts::setF(const NumConfig &num, const NetworkGraph &graph, double end_cost_ratio)
{
	f.assign(num.arc, std::vector<std::vector<double>>(num.period, std::vector<double>(num.commodity, 0.0)));

	const double period_denom = num.period > 1 ? static_cast<double>(num.period - 1) : 1.0;
	const double period_scale = static_cast<double>(num.period) / 12.0;

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		const auto origin = static_cast<std::size_t>(graph.arc_node_pair[a][0]);
		const auto dest = static_cast<std::size_t>(graph.arc_node_pair[a][1]);
		const double cap = graph.arc_cap[a];
		const double base_cost = (kA0 + kA1 * cap + kA2 * cap * cap) * graph.dist[origin][dest];

		for (std::size_t t = 0; t < num.period; ++t)
		{
			const double discount = 1.0 - ((1.0 - end_cost_ratio) * static_cast<double>(t)) / period_denom;
			const double val = base_cost * discount * period_scale;
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				f[a][t][k] = val;
			}
		}
	}
}

void NetworkCosts::setG(const NumConfig &num, double conversion_ratio)
{
	g.assign(num.arc, std::vector<std::vector<double>>(num.period, std::vector<double>(num.commodity, 0.0)));

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				g[a][t][k] = f[a][t][k] * conversion_ratio;
			}
		}
	}
}

void NetworkCosts::setC(const NumConfig &num, const NetworkGraph &graph)
{
	c.assign(num.arc, std::vector<std::vector<double>>(num.period, std::vector<double>(num.commodity, 0.0)));

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		const auto origin = static_cast<std::size_t>(graph.arc_node_pair[a][0]);
		const auto dest = static_cast<std::size_t>(graph.arc_node_pair[a][1]);
		const double flow_cost = graph.dist[origin][dest] / 4.0 * 0.1;

		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				c[a][t][k] = flow_cost;
			}
		}
		// End-horizon multiplier approximates steady-state operations after T.
		if (num.period > 0)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				c[a][num.period - 1][k] *= static_cast<double>(num.period);
			}
		}
	}
}

void NetworkCosts::setH1(const NumConfig &num, bool scale_last_period)
{
	h1.assign(num.period, std::vector<double>(num.commodity, 1.0));
	if (scale_last_period && num.period > 0)
	{
		for (std::size_t k = 0; k < num.commodity; ++k)
		{
			h1[num.period - 1][k] *= static_cast<double>(num.period);
		}
	}
}

void NetworkCosts::setH2(const NumConfig &num)
{
	h2.assign(num.period, std::vector<double>(num.commodity, 0.0));
}

} // namespace hnd
