#include "hnd/solvers/progressive_hedging.hpp"

#include <stdexcept>
#include <string>
#include <utility>

namespace hnd
{

ProgressiveHedgingSubproblem::ProgressiveHedgingSubproblem(
  GRBEnv &env, const NumConfig &num, std::vector<std::size_t> scenario_bundle)
  : model(env), w_bundle_(std::move(scenario_bundle)),
    y_(num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity))),
    z_(num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity))),
    b_(num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity))),
    x_(num.arc, std::vector<std::vector<std::vector<GRBVar>>>(
                  num.period, std::vector<std::vector<GRBVar>>(w_bundle_.size(), std::vector<GRBVar>(num.commodity)))),
    e1_(num.node, std::vector<std::vector<std::vector<GRBVar>>>(num.period,
                    std::vector<std::vector<GRBVar>>(w_bundle_.size(), std::vector<GRBVar>(num.commodity)))),
    e2_(num.node, std::vector<std::vector<std::vector<GRBVar>>>(num.period,
                    std::vector<std::vector<GRBVar>>(w_bundle_.size(), std::vector<GRBVar>(num.commodity)))),
    inv_(num.node, std::vector<std::vector<std::vector<GRBVar>>>(num.period + 1,
                     std::vector<std::vector<GRBVar>>(w_bundle_.size(), std::vector<GRBVar>(num.commodity))))
{
}

void ProgressiveHedgingSubproblem::extractSolution(const NumConfig &num)
{
	const std::size_t n_scen = w_bundle_.size();

	sol.y_opt.assign(
	  num.arc, std::vector<std::vector<std::size_t>>(num.period, std::vector<std::size_t>(num.commodity, 0)));
	sol.z_opt = sol.y_opt;
	sol.b_opt = sol.y_opt;
	sol.x_opt.assign(num.arc, std::vector<std::vector<std::vector<double>>>(num.period,
	                            std::vector<std::vector<double>>(n_scen, std::vector<double>(num.commodity, 0.0))));

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				sol.y_opt[a][t][k] = (y_[a][t][k].get(GRB_DoubleAttr_X) > 0.5) ? 1 : 0;
				sol.z_opt[a][t][k] = (z_[a][t][k].get(GRB_DoubleAttr_X) > 0.5) ? 1 : 0;
				sol.b_opt[a][t][k] = (b_[a][t][k].get(GRB_DoubleAttr_X) > 0.5) ? 1 : 0;
				for (std::size_t wl = 0; wl < n_scen; ++wl)
				{
					sol.x_opt[a][t][wl][k] = x_[a][t][wl][k].get(GRB_DoubleAttr_X);
				}
			}
		}
	}

	sol.e1_opt.assign(num.node, std::vector<std::vector<std::vector<double>>>(num.period,
	                              std::vector<std::vector<double>>(n_scen, std::vector<double>(num.commodity, 0.0))));
	sol.e2_opt = sol.e1_opt;
	sol.inv_opt.assign(num.node, std::vector<std::vector<std::vector<double>>>(num.period + 1,
	                               std::vector<std::vector<double>>(n_scen, std::vector<double>(num.commodity, 0.0))));

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t wl = 0; wl < n_scen; ++wl)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					sol.e1_opt[i][t][wl][k] = e1_[i][t][wl][k].get(GRB_DoubleAttr_X);
					sol.e2_opt[i][t][wl][k] = e2_[i][t][wl][k].get(GRB_DoubleAttr_X);
				}
			}
		}
		for (std::size_t t = 0; t <= num.period; ++t)
		{
			for (std::size_t wl = 0; wl < n_scen; ++wl)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					sol.inv_opt[i][t][wl][k] = inv_[i][t][wl][k].get(GRB_DoubleAttr_X);
				}
			}
		}
	}
}

void ProgressiveHedgingSubproblem::solveInitial(
  const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs, const ScenarioParams &param)
{
	const std::size_t n_scen = w_bundle_.size();
	double prob_bundle = 0.0;
	for (std::size_t w : w_bundle_)
	{
		prob_bundle += param.p[w];
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				y_[a][t][k] = model.addVar(0.0, 1.0, costs.f[a][t][k], GRB_BINARY);
				z_[a][t][k] = model.addVar(0.0, 1.0, 0.0, GRB_BINARY);
				b_[a][t][k] = model.addVar(0.0, 1.0, costs.g[a][t][k], GRB_BINARY);
				for (std::size_t wl = 0; wl < n_scen; ++wl)
				{
					const double weight = param.p[w_bundle_[wl]] / prob_bundle;
					x_[a][t][wl][k] = model.addVar(0.0, GRB_INFINITY, costs.c[a][t][k] * weight, GRB_CONTINUOUS);
				}
			}
		}
	}

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t wl = 0; wl < n_scen; ++wl)
			{
				const double weight = param.p[w_bundle_[wl]] / prob_bundle;
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					e1_[i][t][wl][k] = model.addVar(0.0, GRB_INFINITY, costs.h1[t][k] * weight, GRB_CONTINUOUS);
					e2_[i][t][wl][k] = model.addVar(0.0, GRB_INFINITY, costs.h2[t][k] * weight, GRB_CONTINUOUS);
				}
			}
		}
		for (std::size_t t = 0; t <= num.period; ++t)
		{
			for (std::size_t wl = 0; wl < n_scen; ++wl)
			{
				const std::size_t w = w_bundle_[wl];
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					inv_[i][t][wl][k] = model.addVar(0.0, param.cap[i][t][w][k], 0.0, GRB_CONTINUOUS);
				}
			}
		}
	}

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t wl = 0; wl < n_scen; ++wl)
			{
				const std::size_t w = w_bundle_[wl];
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					GRBLinExpr out_flow = 0;
					for (std::size_t a : graph.out_arcs[i])
					{
						out_flow += x_[a][t][wl][k];
					}
					GRBLinExpr in_flow = 0;
					for (std::size_t a : graph.in_arcs[i])
					{
						in_flow += x_[a][t][wl][k];
					}
					model.addConstr(inv_[i][t + 1][wl][k] == inv_[i][t][wl][k] + param.s[i][k][t][w] + e1_[i][t][wl][k] -
					                                           e2_[i][t][wl][k] - (out_flow - in_flow));
				}
			}
		}
		for (std::size_t wl = 0; wl < n_scen; ++wl)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				model.addConstr(inv_[i][0][wl][k] == 0);
			}
		}
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t wl = 0; wl < n_scen; ++wl)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					model.addConstr(x_[a][t][wl][k] <= param.u[a] * z_[a][t][k]);
				}
			}
		}
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		GRBLinExpr sum_y = 0;
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				sum_y += y_[a][t][k];
			}
		}
		model.addConstr(sum_y <= 1);
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				model.addConstr(y_[a][t][k] <= z_[a][t][k]);
			}
			GRBLinExpr sum_z = 0;
			GRBLinExpr sum_y = 0;
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				sum_z += z_[a][t][k];
				for (std::size_t tt = 0; tt <= t; ++tt)
				{
					sum_y += y_[a][tt][k];
				}
			}
			model.addConstr(sum_z == sum_y);
		}
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 1; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				GRBLinExpr other_prev = 0;
				for (std::size_t kk = 0; kk < num.commodity; ++kk)
				{
					if (k != kk)
					{
						other_prev += z_[a][t - 1][kk];
					}
				}
				model.addConstr(z_[a][t][k] + other_prev <= 1 + b_[a][t][k]);
			}
		}
	}

	for (std::size_t k = 0; k < num.commodity; ++k)
	{
		for (std::size_t a : graph.a_prime[k])
		{
			model.addConstr(y_[a][0][k] == 1);
		}
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		GRBLinExpr sum_b = 0;
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				sum_b += b_[a][t][k];
			}
		}
		model.addConstr(sum_b <= 1);
	}

	model.set(GRB_IntParam_Threads, 1);
	model.set(GRB_IntParam_OutputFlag, 0);
	model.set(GRB_DoubleParam_MIPGap, 0.10);
	model.optimize();

	if (model.get(GRB_IntAttr_Status) != GRB_OPTIMAL)
	{
		throw std::runtime_error(
		  "PH initial subproblem did not reach optimal status: " + std::to_string(model.get(GRB_IntAttr_Status)));
	}
	extractSolution(num);
}

void ProgressiveHedgingSubproblem::solveUpdate(const NumConfig &num, const NetworkCosts &costs,
  const ScenarioParams &param, const ProgressiveHedgingData &ph_data, std::size_t bundle_idx)
{
	const std::size_t n_scen = w_bundle_.size();
	double prob_bundle = 0.0;
	for (std::size_t w : w_bundle_)
	{
		prob_bundle += param.p[w];
	}

	GRBLinExpr new_obj = 0;
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				const double y_coeff =
				  ph_data.lmb[a][t][bundle_idx][k] + costs.f[a][t][k] + ph_data.rho * (0.5 - ph_data.ybar[a][t][k]);
				new_obj += y_[a][t][k] * y_coeff;
				y_[a][t][k].set(GRB_DoubleAttr_Start, static_cast<double>(sol.y_opt[a][t][k]));
				z_[a][t][k].set(GRB_DoubleAttr_Start, static_cast<double>(sol.z_opt[a][t][k]));
				new_obj += b_[a][t][k] * costs.g[a][t][k];
				b_[a][t][k].set(GRB_DoubleAttr_Start, static_cast<double>(sol.b_opt[a][t][k]));

				for (std::size_t wl = 0; wl < n_scen; ++wl)
				{
					const double weight = param.p[w_bundle_[wl]] / prob_bundle;
					new_obj += x_[a][t][wl][k] * (costs.c[a][t][k] * weight);
					x_[a][t][wl][k].set(GRB_DoubleAttr_Start, sol.x_opt[a][t][wl][k]);
				}
			}
		}
	}

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t wl = 0; wl < n_scen; ++wl)
			{
				const double weight = param.p[w_bundle_[wl]] / prob_bundle;
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					new_obj += e1_[i][t][wl][k] * (costs.h1[t][k] * weight);
					e1_[i][t][wl][k].set(GRB_DoubleAttr_Start, sol.e1_opt[i][t][wl][k]);
					new_obj += e2_[i][t][wl][k] * (costs.h2[t][k] * weight);
					// Fix warm-start bug from raw code (used e1_opt instead of e2_opt).
					e2_[i][t][wl][k].set(GRB_DoubleAttr_Start, sol.e2_opt[i][t][wl][k]);
				}
			}
		}
		for (std::size_t t = 0; t <= num.period; ++t)
		{
			for (std::size_t wl = 0; wl < n_scen; ++wl)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					inv_[i][t][wl][k].set(GRB_DoubleAttr_Start, sol.inv_opt[i][t][wl][k]);
				}
			}
		}
	}

	model.setObjective(new_obj, GRB_MINIMIZE);
	model.set(GRB_IntParam_Threads, 1);
	model.set(GRB_DoubleParam_MIPGap, 0.10);
	model.optimize();

	if (model.get(GRB_IntAttr_Status) != GRB_OPTIMAL)
	{
		throw std::runtime_error(
		  "PH subproblem update did not reach optimal status: " + std::to_string(model.get(GRB_IntAttr_Status)));
	}
	extractSolution(num);
}

void ProgressiveHedgingSubproblem::addCorridorCut(
  const NumConfig &num, const NetworkGraph &graph, std::size_t i, std::size_t j, std::size_t k)
{
	GRBLinExpr sum_y = 0;
	for (std::size_t a : graph.node_pair_arcs[i][j])
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			sum_y += y_[a][t][k];
		}
	}
	model.addConstr(sum_y >= 1);
}

} // namespace hnd
