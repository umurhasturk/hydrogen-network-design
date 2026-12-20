#include "hnd/solvers/benders.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>

namespace hnd
{

BendersSubproblem::BendersSubproblem(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph,
  const NetworkCosts &costs, const ScenarioParams &param,
  const std::vector<std::vector<std::vector<std::size_t>>> &z_opt, std::size_t w)
  : model(std::make_unique<GRBModel>(env)),
    u_(num.node, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity))),
    v_(num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity))),
    psi_(num.node, std::vector<std::vector<GRBVar>>(num.period + 1, std::vector<GRBVar>(num.commodity))),
    phi_(num.node, std::vector<GRBVar>(num.commodity))
{
	model->set(GRB_IntParam_OutputFlag, 0);
	model->set(GRB_IntParam_Threads, 1);

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				u_[i][t][k] = model->addVar(-GRB_INFINITY, 0.0, -param.s[i][k][t][w], GRB_CONTINUOUS);
			}
		}
		for (std::size_t t = 0; t <= num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				psi_[i][t][k] = model->addVar(-GRB_INFINITY, 0.0, -param.cap[i][t][w][k], GRB_CONTINUOUS);
			}
		}
		for (std::size_t k = 0; k < num.commodity; ++k)
		{
			phi_[i][k] = model->addVar(-GRB_INFINITY, GRB_INFINITY, 0.0, GRB_CONTINUOUS);
		}
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				v_[a][t][k] =
				  model->addVar(-GRB_INFINITY, 0.0, -param.u[a] * static_cast<double>(z_opt[a][t][k]), GRB_CONTINUOUS);
			}
		}
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		const auto origin = static_cast<std::size_t>(graph.arc_node_pair[a][0]);
		const auto dest = static_cast<std::size_t>(graph.arc_node_pair[a][1]);
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				model->addConstr(u_[origin][t][k] - u_[dest][t][k] + v_[a][t][k] <= costs.c[a][t][k]);
			}
		}
	}

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				model->addConstr(-u_[i][t][k] <= costs.h1[t][k]);
			}
		}
		for (std::size_t t = 0; t <= num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				GRBLinExpr expr = psi_[i][t][k];
				if (t == 0)
				{
					expr += -u_[i][t][k] + phi_[i][k];
				}
				else if (t == num.period)
				{
					expr += u_[i][t - 1][k];
				}
				else
				{
					expr += u_[i][t - 1][k] - u_[i][t][k];
				}
				model->addConstr(expr <= 0);
			}
		}
	}

	model->set(GRB_DoubleParam_MIPGap, 0.01);
}

void BendersSubproblem::optimize(const NumConfig &num)
{
	model->optimize();
	obj = -model->get(GRB_DoubleAttr_ObjVal);

	u_opt.assign(num.node, std::vector<std::vector<double>>(num.period, std::vector<double>(num.commodity, 0.0)));
	v_opt.assign(num.arc, std::vector<std::vector<double>>(num.period, std::vector<double>(num.commodity, 0.0)));
	psi_opt.assign(num.node, std::vector<std::vector<double>>(num.period + 1, std::vector<double>(num.commodity, 0.0)));
	phi_opt.assign(num.node, std::vector<double>(num.commodity, 0.0));

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				u_opt[i][t][k] = u_[i][t][k].get(GRB_DoubleAttr_X);
			}
		}
		for (std::size_t t = 0; t <= num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				psi_opt[i][t][k] = psi_[i][t][k].get(GRB_DoubleAttr_X);
			}
		}
		for (std::size_t k = 0; k < num.commodity; ++k)
		{
			phi_opt[i][k] = phi_[i][k].get(GRB_DoubleAttr_X);
		}
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				v_opt[a][t][k] = v_[a][t][k].get(GRB_DoubleAttr_X);
			}
		}
	}
}

BendersMaster::BendersMaster(
  GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs, const ScenarioParams &param)
  : model(env), y_(num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity))),
    z_(num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity))),
    b_(num.arc, std::vector<std::vector<GRBVar>>(num.period, std::vector<GRBVar>(num.commodity))), theta_(num.scenario)
{
	model.set(GRB_IntParam_OutputFlag, 0);

	for (std::size_t w = 0; w < num.scenario; ++w)
	{
		theta_[w] = model.addVar(0.0, GRB_INFINITY, param.p[w], GRB_CONTINUOUS, "theta_" + std::to_string(w));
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

	model.set(GRB_DoubleParam_MIPGap, 0.01);
}

void BendersMaster::addCuts(
  const NumConfig &num, const ScenarioParams &param, const std::vector<BendersSubproblem> &subproblems)
{
	for (std::size_t w = 0; w < num.scenario; ++w)
	{
		GRBLinExpr cut = 0;
		for (std::size_t i = 0; i < num.node; ++i)
		{
			for (std::size_t t = 0; t < num.period; ++t)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					cut += subproblems[w].u_opt[i][t][k] * param.s[i][k][t][w];
				}
			}
			for (std::size_t t = 0; t <= num.period; ++t)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					cut += subproblems[w].psi_opt[i][t][k] * param.cap[i][t][w][k];
				}
			}
		}
		for (std::size_t a = 0; a < num.arc; ++a)
		{
			for (std::size_t t = 0; t < num.period; ++t)
			{
				for (std::size_t k = 0; k < num.commodity; ++k)
				{
					cut += subproblems[w].v_opt[a][t][k] * param.u[a] * z_[a][t][k];
				}
			}
		}
		model.addConstr(theta_[w] >= cut);
	}
}

void BendersMaster::optimize(const NumConfig &num, const ScenarioParams &param)
{
	model.optimize();
	obj = model.get(GRB_DoubleAttr_ObjVal);

	y_opt.assign(num.arc, std::vector<std::vector<std::size_t>>(num.period, std::vector<std::size_t>(num.commodity, 0)));
	z_opt = y_opt;
	b_opt = y_opt;
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		for (std::size_t t = 0; t < num.period; ++t)
		{
			for (std::size_t k = 0; k < num.commodity; ++k)
			{
				if (y_[a][t][k].get(GRB_DoubleAttr_X) > 0.5)
				{
					y_opt[a][t][k] = 1;
				}
				if (z_[a][t][k].get(GRB_DoubleAttr_X) > 0.5)
				{
					z_opt[a][t][k] = 1;
				}
				if (b_[a][t][k].get(GRB_DoubleAttr_X) > 0.5)
				{
					b_opt[a][t][k] = 1;
				}
			}
		}
	}

	first_stage_obj = obj;
	theta_opt.assign(num.scenario, 0.0);
	for (std::size_t w = 0; w < num.scenario; ++w)
	{
		theta_opt[w] = theta_[w].get(GRB_DoubleAttr_X);
		first_stage_obj -= theta_opt[w] * param.p[w];
	}
}

BendersOutcome solveBenders(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs,
  const ScenarioParams &param, double time_limit_sec)
{
	const auto t_start = std::chrono::high_resolution_clock::now();

	BendersMaster master(env, num, graph, costs, param);
	master.optimize(num, param);

	double lb = master.obj;
	double ub = std::numeric_limits<double>::infinity();
	std::size_t iterations = 0;

	while (!std::isfinite(ub) || (ub - lb) / std::max(std::abs(ub), 1.0) * 100.0 > 1.0)
	{
		++iterations;
		std::vector<BendersSubproblem> subproblems(num.scenario);

		double current_obj = master.first_stage_obj;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : current_obj)
#endif
		for (int w_i = 0; w_i < static_cast<int>(num.scenario); ++w_i)
		{
			const auto w = static_cast<std::size_t>(w_i);
			subproblems[w] = BendersSubproblem(env, num, graph, costs, param, master.z_opt, w);
			subproblems[w].optimize(num);
			current_obj += subproblems[w].obj * param.p[w];
		}

		const double elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_start).count();
		if (elapsed > time_limit_sec)
		{
			return {ub, lb, time_limit_sec, iterations};
		}

		ub = std::min(ub, current_obj);
		master.addCuts(num, param, subproblems);
		master.optimize(num, param);
		lb = std::max(lb, master.obj);

		std::cout << "Benders iter " << iterations << ": [" << lb << ", " << ub << "]\n";
	}

	const double total_time = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_start).count();
	return {ub, lb, total_time, iterations};
}

} // namespace hnd
