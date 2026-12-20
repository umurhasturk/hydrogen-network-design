#include "hnd/core/ph_data.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace hnd
{

ProgressiveHedgingData::ProgressiveHedgingData(const NumConfig &num, double rho_val, std::size_t num_bundles)
  : lmb(num.arc, std::vector<std::vector<std::vector<double>>>(
                   num.period, std::vector<std::vector<double>>(num_bundles, std::vector<double>(num.commodity, 0.0)))),
    pi(num.arc, std::vector<std::vector<std::vector<double>>>(
                  num.period, std::vector<std::vector<double>>(num_bundles, std::vector<double>(num.commodity, 0.0)))),
    dlt(num.arc, std::vector<std::vector<std::vector<double>>>(
                   num.period, std::vector<std::vector<double>>(num_bundles, std::vector<double>(num.commodity, 0.0)))),
    ybar(num.arc, std::vector<std::vector<double>>(num.period, std::vector<double>(num.commodity, 0.0))),
    zbar(num.arc, std::vector<std::vector<double>>(num.period, std::vector<double>(num.commodity, 0.0))),
    bbar(num.arc, std::vector<std::vector<double>>(num.period, std::vector<double>(num.commodity, 0.0))), rho(rho_val)
{
}

void ProgressiveHedgingData::firstStageAggregation(
  const std::vector<BundleSolution> &bundles, const NumConfig &num, const std::vector<double> &bundle_prob)
{
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (int a_i = 0; a_i < static_cast<int>(num.arc); ++a_i)
	{
		const auto a = static_cast<std::size_t>(a_i);
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				double ys = 0.0;
				double zs = 0.0;
				double bs = 0.0;
				for (std::size_t bu = 0; bu < bundle_prob.size(); ++bu)
				{
					ys += bundle_prob[bu] * static_cast<double>(bundles[bu].y_opt[a][t][k]);
					zs += bundle_prob[bu] * static_cast<double>(bundles[bu].z_opt[a][t][k]);
					bs += bundle_prob[bu] * static_cast<double>(bundles[bu].b_opt[a][t][k]);
				}
				ybar[a][t][k] = ys;
				zbar[a][t][k] = zs;
				bbar[a][t][k] = bs;
			}
		}
	}
}

void ProgressiveHedgingData::priceUpdate(
  const std::vector<BundleSolution> &bundles, const NumConfig &num, std::size_t num_bundles)
{
	// Only y non-anticipativity multipliers are updated in the linearized PH scheme (Section 4).
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (int a_i = 0; a_i < static_cast<int>(num.arc); ++a_i)
	{
		const auto a = static_cast<std::size_t>(a_i);
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				for (std::size_t bu = 0; bu < num_bundles; ++bu)
				{
					lmb[a][t][bu][k] += rho * (static_cast<double>(bundles[bu].y_opt[a][t][k]) - ybar[a][t][k]);
				}
			}
		}
	}
}

bool ProgressiveHedgingData::hasDisagreement(
  const std::vector<BundleSolution> &bundles, const NumConfig &num, double tol) const
{
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				for (std::size_t bu = 0; bu < bundles.size(); ++bu)
				{
					if (std::abs(ybar[a][t][k] - static_cast<double>(bundles[bu].y_opt[a][t][k])) > tol ||
					    std::abs(zbar[a][t][k] - static_cast<double>(bundles[bu].z_opt[a][t][k])) > tol ||
					    std::abs(bbar[a][t][k] - static_cast<double>(bundles[bu].b_opt[a][t][k])) > tol)
					{
						return true;
					}
				}
			}
		}
	}
	return false;
}

StoppingCheckV2 ProgressiveHedgingData::checkNodePairConvergence(const std::vector<BundleSolution> &bundles,
  const NumConfig &num, const NetworkGraph &graph, double target_ratio) const
{
	StoppingCheckV2 result;
	result.y_fixed.assign(
	  num.node, std::vector<std::vector<std::size_t>>(num.node, std::vector<std::size_t>(num.commodity, 0)));

	const std::size_t num_bundles = bundles.size();
	std::vector<std::size_t> counts(num_bundles, 0);

	double agreed = 0.0;
	double total = 0.0;

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t j = 0; j < num.node; ++j)
		{
			if (graph.node_pair_arcs[i][j].empty())
			{
				continue;
			}
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				total += 1.0;
				for (std::size_t bu = 0; bu < num_bundles; ++bu)
				{
					std::size_t sum_y = 0;
					for (std::size_t t = 0; t < num.period; ++t)
					{
						for (std::size_t a : graph.node_pair_arcs[i][j])
						{
							sum_y += bundles[bu].y_opt[a][t][k];
						}
					}
					counts[bu] = sum_y;
				}

				const auto [min_it, max_it] = std::minmax_element(counts.begin(), counts.end());
				if (*min_it == 0 && *max_it == 0)
				{
					agreed += 1.0;
					result.y_fixed[i][j][k] = 0;
				}
				else if (*min_it >= 1)
				{
					agreed += 1.0;
					result.y_fixed[i][j][k] = 1;
				}
				else
				{
					result.y_fixed[i][j][k] = 2;
				}
			}
		}
	}

	const double ratio = (total > 0.0) ? agreed / total : 1.0;
	result.should_continue = (ratio < target_ratio);
	return result;
}

double ProgressiveHedgingData::computeLowerBound(const std::vector<BundleSolution> &bundles, const NumConfig &num,
  const NetworkCosts &costs, const ScenarioParams &param, const std::vector<double> &bundle_prob,
  const std::vector<std::vector<std::size_t>> &scenario_bundles) const
{
	double lb = 0.0;

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				for (std::size_t bu = 0; bu < scenario_bundles.size(); ++bu)
				{
					lb +=
					  bundle_prob[bu] * static_cast<double>(bundles[bu].y_opt[a][t][k]) * (lmb[a][t][bu][k] + costs.f[a][t][k]);
					lb += bundle_prob[bu] * static_cast<double>(bundles[bu].z_opt[a][t][k]) * pi[a][t][bu][k];
					lb +=
					  bundle_prob[bu] * static_cast<double>(bundles[bu].b_opt[a][t][k]) * (dlt[a][t][bu][k] + costs.g[a][t][k]);

					for (std::size_t wl = 0; wl < scenario_bundles[bu].size(); ++wl)
					{
						const std::size_t w = scenario_bundles[bu][wl];
						lb += param.p[w] * bundles[bu].x_opt[a][t][wl][k] * costs.c[a][t][k];
					}
				}
			}
		}
	}

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				for (std::size_t bu = 0; bu < scenario_bundles.size(); ++bu)
				{
					for (std::size_t wl = 0; wl < scenario_bundles[bu].size(); ++wl)
					{
						const std::size_t w = scenario_bundles[bu][wl];
						lb += param.p[w] * bundles[bu].e1_opt[i][t][wl][k] * costs.h1[t][k];
						lb += param.p[w] * bundles[bu].e2_opt[i][t][wl][k] * costs.h2[t][k];
					}
				}
			}
		}
	}

	return lb;
}

} // namespace hnd
