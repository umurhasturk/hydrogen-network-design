#include "hnd/solvers/progressive_hedging.hpp"

#include "hnd/core/utils.hpp"
#include "hnd/solvers/extensive_form.hpp"

#include <chrono>
#include <iostream>
#include <limits>
#include <utility>

namespace hnd
{

namespace
{

void addHeuristicConstraints(std::vector<ProgressiveHedgingSubproblem> &subproblems, const NumConfig &num,
  const NetworkGraph &graph, const std::vector<double> &bundle_prob,
  std::vector<std::vector<std::size_t>> &heuristic_list, double prob_limit)
{
	const std::size_t num_bundles = bundle_prob.size();

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t j = 0; j < num.node; ++j)
		{
			if (i == j || graph.node_pair_arcs[i][j].empty())
			{
				continue;
			}
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				if (!notInHeuristic(i, j, k, heuristic_list))
				{
					continue;
				}
				double support = 0.0;
				for (std::size_t bu = 0; bu < num_bundles; ++bu)
				{
					bool built = false;
					for (std::size_t a : graph.node_pair_arcs[i][j])
					{
						for (std::size_t t = 0; t < num.period; ++t)
						{
							if (subproblems[bu].sol.y_opt[a][t][k] == 1)
							{
								support += bundle_prob[bu];
								built = true;
								break;
							}
						}
						if (built)
						{
							break;
						}
					}
					if (support > prob_limit)
					{
						break;
					}
				}

				if (support > prob_limit)
				{
					heuristic_list.push_back({i, j, k});
					for (auto &sp : subproblems)
					{
						sp.addCorridorCut(num, graph, i, j, k);
					}
				}
			}
		}
	}
}

std::vector<BundleSolution> collectSnapshots(const std::vector<ProgressiveHedgingSubproblem> &subproblems)
{
	std::vector<BundleSolution> snaps;
	snaps.reserve(subproblems.size());
	for (const auto &sp : subproblems)
	{
		snaps.push_back(sp.sol);
	}
	return snaps;
}

double computeExactObjective(const std::vector<BundleSolution> &bundles, const NumConfig &num,
  const NetworkCosts &costs, const ScenarioParams &param, const std::vector<std::vector<std::size_t>> &scenario_bundles)
{
	double total = 0.0;
	for (std::size_t bu = 0; bu < scenario_bundles.size(); ++bu)
	{
		for (std::size_t wl = 0; wl < scenario_bundles[bu].size(); ++wl)
		{
			const double pw = param.p[scenario_bundles[bu][wl]];
			for (std::size_t a = 0; a < num.arc; ++a)
			{
				for (std::size_t t = 0; t < num.period; ++t)
				{
					for (std::size_t k = 0; k < num.commodity; ++k)
					{
						total += pw * costs.f[a][t][k] * static_cast<double>(bundles[bu].y_opt[a][t][k]);
						total += pw * costs.g[a][t][k] * static_cast<double>(bundles[bu].b_opt[a][t][k]);
						total += pw * costs.c[a][t][k] * bundles[bu].x_opt[a][t][wl][k];
					}
				}
			}
			for (std::size_t i = 0; i < num.node; ++i)
			{
				for (std::size_t t = 0; t < num.period; ++t)
				{
					for (std::size_t k = 0; k < num.commodity; ++k)
					{
						total += pw * costs.h1[t][k] * bundles[bu].e1_opt[i][t][wl][k];
						total += pw * costs.h2[t][k] * bundles[bu].e2_opt[i][t][wl][k];
					}
				}
			}
		}
	}
	return total;
}

} // namespace

PHOutcome solveProgressiveHedging(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph,
  const NetworkCosts &costs, const ScenarioParams &param, double rho_val,
  const std::vector<std::vector<std::size_t>> &scenario_bundles, bool heuristic_flag, double heuristic_prob,
  bool early_convergence_flag, double ec_prob, double mem_limit_gb)
{
	const std::size_t num_bundles = scenario_bundles.size();
	std::vector<double> bundle_prob(num_bundles, 0.0);
	for (std::size_t bu = 0; bu < num_bundles; ++bu)
	{
		for (std::size_t w : scenario_bundles[bu])
		{
			bundle_prob[bu] += param.p[w];
		}
	}

	ProgressiveHedgingData ph_data(num, rho_val, num_bundles);
	std::vector<ProgressiveHedgingSubproblem> subproblems;
	subproblems.reserve(num_bundles);

	const auto t_start = std::chrono::high_resolution_clock::now();
	for (std::size_t bu = 0; bu < num_bundles; ++bu)
	{
		subproblems.emplace_back(env, num, scenario_bundles[bu]);
	}

#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (int bu = 0; bu < static_cast<int>(num_bundles); ++bu)
	{
		subproblems[static_cast<std::size_t>(bu)].solveInitial(num, graph, costs, param);
	}

	const auto t_init_end = std::chrono::high_resolution_clock::now();
	const double init_time = std::chrono::duration<double>(t_init_end - t_start).count();

	auto snaps = collectSnapshots(subproblems);
	bool keep_going = true;
	std::vector<std::vector<std::vector<std::size_t>>> y_fixed;
	if (early_convergence_flag)
	{
		auto check = ph_data.checkNodePairConvergence(snaps, num, graph, ec_prob);
		keep_going = check.should_continue;
		y_fixed = std::move(check.y_fixed);
	}

	double y_sum_rate = ec_prob;
	double prob_limit = heuristic_prob;
	std::vector<std::vector<std::size_t>> heuristic_list;
	std::size_t num_iter = 0;

	while (keep_going)
	{
		++num_iter;
		y_sum_rate *= 0.97;
		if (heuristic_flag)
		{
			addHeuristicConstraints(subproblems, num, graph, bundle_prob, heuristic_list, prob_limit);
		}
		prob_limit *= 0.97;

		snaps = collectSnapshots(subproblems);
		ph_data.firstStageAggregation(snaps, num, bundle_prob);
		ph_data.priceUpdate(snaps, num, num_bundles);

#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (int bu = 0; bu < static_cast<int>(num_bundles); ++bu)
		{
			const auto idx = static_cast<std::size_t>(bu);
			subproblems[idx].solveUpdate(num, costs, param, ph_data, idx);
		}

		snaps = collectSnapshots(subproblems);
		const double lb = ph_data.computeLowerBound(snaps, num, costs, param, bundle_prob, scenario_bundles);
		std::cout << "PH iter " << num_iter << " LB = " << lb << '\n';

		if (early_convergence_flag)
		{
			auto check = ph_data.checkNodePairConvergence(snaps, num, graph, y_sum_rate);
			keep_going = check.should_continue;
			y_fixed = std::move(check.y_fixed);
		}
		else
		{
			keep_going = ph_data.hasDisagreement(snaps, num);
		}
	}

	const auto t_iter_end = std::chrono::high_resolution_clock::now();
	const double iter_time = std::chrono::duration<double>(t_iter_end - t_init_end).count();

	PHOutcome outcome;
	outcome.iterations = num_iter;
	outcome.init_time = init_time;
	outcome.iter_time = iter_time;

	if (early_convergence_flag)
	{
		outcome.result = solveRestrictedModel(env, num, graph, costs, param, y_fixed, mem_limit_gb);
		const auto t_end = std::chrono::high_resolution_clock::now();
		outcome.finalize_time = std::chrono::duration<double>(t_end - t_iter_end).count();
		outcome.result.sol_time = std::chrono::duration<double>(t_end - t_start).count();
		return outcome;
	}

	const double obj = computeExactObjective(snaps, num, costs, param, scenario_bundles);
	std::vector<std::vector<std::vector<std::vector<double>>>> gx(
	  num.arc, std::vector<std::vector<std::vector<double>>>(
	             num.period, std::vector<std::vector<double>>(num.scenario, std::vector<double>(num.commodity, 0.0))));
	std::vector<std::vector<std::vector<std::vector<double>>>> ge1(
	  num.node, std::vector<std::vector<std::vector<double>>>(
	              num.period, std::vector<std::vector<double>>(num.scenario, std::vector<double>(num.commodity, 0.0))));
	std::vector<std::vector<std::vector<std::vector<double>>>> ge2 = ge1;

	for (std::size_t bu = 0; bu < num_bundles; ++bu)
	{
		for (std::size_t wl = 0; wl < scenario_bundles[bu].size(); ++wl)
		{
			const std::size_t w = scenario_bundles[bu][wl];
			for (std::size_t a = 0; a < num.arc; ++a)
			{
				for (std::size_t t = 0; t < num.period; ++t)
				{
					for (std::size_t k = 0; k < num.commodity; ++k)
					{
						gx[a][t][w][k] = snaps[bu].x_opt[a][t][wl][k];
					}
				}
			}
			for (std::size_t i = 0; i < num.node; ++i)
			{
				for (std::size_t t = 0; t < num.period; ++t)
				{
					for (std::size_t k = 0; k < num.commodity; ++k)
					{
						ge1[i][t][w][k] = snaps[bu].e1_opt[i][t][wl][k];
						ge2[i][t][w][k] = snaps[bu].e2_opt[i][t][wl][k];
					}
				}
			}
		}
	}

	const double total_time = std::chrono::duration<double>(t_iter_end - t_start).count();
	outcome.result = SolverResult::fromValues(
	  obj, total_time, param.p, costs, std::move(gx), snaps[0].y_opt, snaps[0].z_opt, snaps[0].b_opt, ge1, ge2);
	return outcome;
}

} // namespace hnd
