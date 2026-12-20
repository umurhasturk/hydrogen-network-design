#include "hnd/solvers/extensive_form.hpp"

#include <chrono>
#include <string>

namespace hnd
{

namespace
{

// Shared first-stage design constraints (construction, assignment, conversion, initial NG).
void addFirstStageConstraints(GRBModel &model, const NumConfig &num, const NetworkGraph &graph,
  const std::vector<std::vector<std::vector<GRBVar>>> &y, const std::vector<std::vector<std::vector<GRBVar>>> &z,
  const std::vector<std::vector<std::vector<GRBVar>>> &b)
{
	// At most one initial construction per arc.
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		GRBLinExpr sum_y = 0;
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				sum_y += y[a][t][k];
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
				model.addConstr(y[a][t][k] <= z[a][t][k]);
			}
			GRBLinExpr sum_z = 0;
			GRBLinExpr sum_y = 0;
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				sum_z += z[a][t][k];
				for (std::size_t tt = 0; tt <= t; ++tt)
				{
					sum_y += y[a][tt][k];
				}
			}
			model.addConstr(sum_z == sum_y);
		}
	}

	// Detect commodity conversion between t-1 and t.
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
						other_prev += z[a][t - 1][kk];
					}
				}
				model.addConstr(z[a][t][k] + other_prev <= 1 + b[a][t][k]);
			}
		}
	}

	// Existing network A'_k is fixed active at t = 0.
	for (std::size_t k = 0; k < num.commodity; ++k)
	{
		for (std::size_t a : graph.a_prime[k])
		{
			model.addConstr(y[a][0][k] == 1);
		}
	}

	// Logical cut: at most one conversion per arc over the planning horizon.
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		GRBLinExpr sum_b = 0;
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				sum_b += b[a][t][k];
			}
		}
		model.addConstr(sum_b <= 1);
	}
}

SolverResult solveStochasticFormulation(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph,
  const NetworkCosts &costs, const ScenarioParams &param,
  const std::vector<std::vector<std::vector<std::size_t>>> *y_fixed, double mem_limit_gb, double time_limit_sec)
{
	GRBModel model(env);

	std::vector<std::vector<std::vector<GRBVar>>> y(
	  num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity)));
	std::vector<std::vector<std::vector<GRBVar>>> z(
	  num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity)));
	std::vector<std::vector<std::vector<GRBVar>>> b(
	  num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity)));
	std::vector<std::vector<std::vector<std::vector<GRBVar>>>> x(
	  num.arc, std::vector<std::vector<std::vector<GRBVar>>>(
	             num.period, std::vector<std::vector<GRBVar>>(num.scenario, std::vector<GRBVar>(num.commodity))));

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				const std::string tag = std::to_string(a) + "_" + std::to_string(t) + "_" + std::to_string(k);
				y[a][t][k] = model.addVar(0.0, 1.0, costs.f[a][t][k], GRB_BINARY, "y_" + tag);
				z[a][t][k] = model.addVar(0.0, 1.0, 0.0, GRB_BINARY, "z_" + tag);
				b[a][t][k] = model.addVar(0.0, 1.0, costs.g[a][t][k], GRB_BINARY, "b_" + tag);
				for (std::size_t w = 0; w < num.scenario; ++w)
				{
					x[a][t][w][k] = model.addVar(
					  0.0, GRB_INFINITY, costs.c[a][t][k] * param.p[w], GRB_CONTINUOUS, "x_" + tag + "_" + std::to_string(w));
				}
			}
		}
	}

	std::vector<std::vector<std::vector<std::vector<GRBVar>>>> e1(
	  num.node, std::vector<std::vector<std::vector<GRBVar>>>(
	              num.period, std::vector<std::vector<GRBVar>>(num.scenario, std::vector<GRBVar>(num.commodity))));
	std::vector<std::vector<std::vector<std::vector<GRBVar>>>> e2(
	  num.node, std::vector<std::vector<std::vector<GRBVar>>>(
	              num.period, std::vector<std::vector<GRBVar>>(num.scenario, std::vector<GRBVar>(num.commodity))));
	std::vector<std::vector<std::vector<std::vector<GRBVar>>>> inv(
	  num.node, std::vector<std::vector<std::vector<GRBVar>>>(
	              num.period + 1, std::vector<std::vector<GRBVar>>(num.scenario, std::vector<GRBVar>(num.commodity))));

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t w = 0; w < num.scenario; ++w)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					e1[i][t][w][k] = model.addVar(0.0, GRB_INFINITY, costs.h1[t][k] * param.p[w], GRB_CONTINUOUS);
					e2[i][t][w][k] = model.addVar(0.0, GRB_INFINITY, costs.h2[t][k] * param.p[w], GRB_CONTINUOUS);
				}
			}
		}
		for (std::size_t t = 0; t <= num.period; ++t)
		{
			for (std::size_t w = 0; w < num.scenario; ++w)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					inv[i][t][w][k] = model.addVar(0.0, param.cap[i][t][w][k], 0.0, GRB_CONTINUOUS);
				}
			}
		}
	}

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t w = 0; w < num.scenario; ++w)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					GRBLinExpr out_flow = 0;
					for (std::size_t a : graph.out_arcs[i])
					{
						out_flow += x[a][t][w][k];
					}
					GRBLinExpr in_flow = 0;
					for (std::size_t a : graph.in_arcs[i])
					{
						in_flow += x[a][t][w][k];
					}
					model.addConstr(inv[i][t + 1][w][k] == inv[i][t][w][k] + param.s[i][k][t][w] + e1[i][t][w][k] -
					                                         e2[i][t][w][k] - (out_flow - in_flow));
				}
			}
		}
		for (std::size_t w = 0; w < num.scenario; ++w)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				model.addConstr(inv[i][0][w][k] == 0);
			}
		}
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t w = 0; w < num.scenario; ++w)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					model.addConstr(x[a][t][w][k] <= param.u[a] * z[a][t][k]);
				}
			}
		}
	}

	addFirstStageConstraints(model, num, graph, y, z, b);

	if (y_fixed != nullptr)
	{
		for (std::size_t i = 0; i < num.node; ++i)
		{
			for (std::size_t j = 0; j < num.node; ++j)
			{
				if (i == j)
				{
					continue;
				}
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					const std::size_t flag = (*y_fixed)[i][j][k];
					if (flag == 2)
					{
						continue;
					}
					GRBLinExpr sum_y = 0;
					for (std::size_t t = 0; t < num.period; ++t)
					{
						for (std::size_t a : graph.node_pair_arcs[i][j])
						{
							sum_y += y[a][t][k];
						}
					}
					if (flag == 0)
					{
						model.addConstr(sum_y == 0);
					}
					else
					{
						model.addConstr(sum_y >= 1);
					}
				}
			}
		}
	}

	model.set(GRB_DoubleParam_MIPGap, 0.01);
	model.set(GRB_DoubleParam_MemLimit, mem_limit_gb);
	model.set(GRB_DoubleParam_TimeLimit, time_limit_sec);

	const auto start = std::chrono::high_resolution_clock::now();
	model.optimize();
	const auto end = std::chrono::high_resolution_clock::now();
	const double sol_time = std::chrono::duration<double>(end - start).count();
	const double obj = model.get(GRB_DoubleAttr_ObjVal);

	std::vector<std::vector<std::vector<std::size_t>>> y_val(
	  num.arc, std::vector<std::vector<std::size_t>>(num.period, std::vector<std::size_t>(num.commodity, 0)));
	std::vector<std::vector<std::vector<std::size_t>>> z_val = y_val;
	std::vector<std::vector<std::vector<std::size_t>>> b_val = y_val;
	std::vector<std::vector<std::vector<std::vector<double>>>> x_val(
	  num.arc, std::vector<std::vector<std::vector<double>>>(
	             num.period, std::vector<std::vector<double>>(num.scenario, std::vector<double>(num.commodity, 0.0))));

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				if (y[a][t][k].get(GRB_DoubleAttr_X) > 0.5)
				{
					y_val[a][t][k] = 1;
				}
				if (z[a][t][k].get(GRB_DoubleAttr_X) > 0.5)
				{
					z_val[a][t][k] = 1;
				}
				if (b[a][t][k].get(GRB_DoubleAttr_X) > 0.5)
				{
					b_val[a][t][k] = 1;
				}
				for (std::size_t w = 0; w < num.scenario; ++w)
				{
					x_val[a][t][w][k] = x[a][t][w][k].get(GRB_DoubleAttr_X);
				}
			}
		}
	}

	std::vector<std::vector<std::vector<std::vector<double>>>> e1_val(
	  num.node, std::vector<std::vector<std::vector<double>>>(
	              num.period, std::vector<std::vector<double>>(num.scenario, std::vector<double>(num.commodity, 0.0))));
	std::vector<std::vector<std::vector<std::vector<double>>>> e2_val = e1_val;

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t w = 0; w < num.scenario; ++w)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					e1_val[i][t][w][k] = e1[i][t][w][k].get(GRB_DoubleAttr_X);
					e2_val[i][t][w][k] = e2[i][t][w][k].get(GRB_DoubleAttr_X);
				}
			}
		}
	}

	return SolverResult::fromValues(obj, sol_time, param.p, costs, std::move(x_val), std::move(y_val), std::move(z_val),
	  std::move(b_val), e1_val, e2_val);
}

} // namespace

SolverResult solveExtensiveForm(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs,
  const ScenarioParams &param, double mem_limit_gb, double time_limit_sec)
{
	return solveStochasticFormulation(env, num, graph, costs, param, nullptr, mem_limit_gb, time_limit_sec);
}

SolverResult solveRestrictedModel(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph,
  const NetworkCosts &costs, const ScenarioParams &param,
  const std::vector<std::vector<std::vector<std::size_t>>> &y_fixed, double mem_limit_gb, double time_limit_sec)
{
	return solveStochasticFormulation(env, num, graph, costs, param, &y_fixed, mem_limit_gb, time_limit_sec);
}

SolverResult solveMeanModel(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs,
  const ScenarioParams &param, double mem_limit_gb, double time_limit_sec)
{
	// Build a single averaged-scenario copy and reuse the extensive-form solver.
	NumConfig mean_num = num;
	mean_num.scenario = 1;

	ScenarioParams mean_param;
	mean_param.p = {1.0};
	mean_param.u = param.u;
	mean_param.s.assign(num.node, std::vector<std::vector<std::vector<double>>>(num.commodity,
	                                std::vector<std::vector<double>>(num.period, std::vector<double>(1, 0.0))));
	mean_param.cap.assign(num.node, std::vector<std::vector<std::vector<double>>>(num.period + 1,
	                                  std::vector<std::vector<double>>(1, std::vector<double>(num.commodity, 0.0))));

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t k = 0; k < num.commodity; ++k)
		{
			for (std::size_t t = 0; t < num.period; ++t)
			{
				double avg_s = 0.0;
				for (std::size_t w = 0; w < num.scenario; ++w)
				{
					avg_s += param.s[i][k][t][w] * param.p[w];
				}
				mean_param.s[i][k][t][0] = avg_s;
			}
			for (std::size_t t = 0; t <= num.period; ++t)
			{
				double avg_c = 0.0;
				for (std::size_t w = 0; w < num.scenario; ++w)
				{
					avg_c += param.cap[i][t][w][k] * param.p[w];
				}
				mean_param.cap[i][t][0][k] = avg_c;
			}
		}
	}

	return solveStochasticFormulation(env, mean_num, graph, costs, mean_param, nullptr, mem_limit_gb, time_limit_sec);
}

} // namespace hnd
