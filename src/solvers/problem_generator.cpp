#include "hnd/solvers/problem_generator.hpp"

#include <string>

namespace hnd
{

std::vector<std::vector<std::size_t>> solveInitialNetwork(
  GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs, const ScenarioParams &param)
{
	GRBModel model(env);
	model.set(GRB_IntParam_OutputFlag, 0);

	std::vector<GRBVar> y(num.arc);
	std::vector<GRBVar> x(num.arc);
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		y[a] = model.addVar(0.0, 1.0, costs.f[a][0][1], GRB_BINARY, "y" + std::to_string(a));
		x[a] = model.addVar(0.0, GRB_INFINITY, costs.c[a][0][1], GRB_CONTINUOUS, "x" + std::to_string(a));
	}

	std::vector<GRBVar> e(num.node);
	for (std::size_t i = 0; i < num.node; ++i)
	{
		e[i] = model.addVar(0.0, GRB_INFINITY, costs.h1[0][1] * 100.0, GRB_CONTINUOUS, "e" + std::to_string(i));
	}

	for (std::size_t i = 0; i < num.node; ++i)
	{
		GRBLinExpr out_flow = 0;
		for (std::size_t a : graph.out_arcs[i])
		{
			out_flow += x[a];
		}
		GRBLinExpr in_flow = 0;
		for (std::size_t a : graph.in_arcs[i])
		{
			in_flow += x[a];
		}
		const double avg_supply = (param.s[i][1][0][0] + param.s[i][1][1][0]) / 2.0;
		model.addConstr(out_flow - in_flow <= avg_supply + e[i]);
	}

	for (std::size_t a = 0; a < num.arc; ++a)
	{
		model.addConstr(x[a] <= param.u[a] * y[a]);
	}

	model.optimize();

	std::vector<std::vector<std::size_t>> a_prime(num.commodity);
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		if (y[a].get(GRB_DoubleAttr_X) > 0.99)
		{
			a_prime[1].push_back(a);
		}
	}
	return a_prime;
}

std::tuple<NetworkGraph, NetworkCosts, ScenarioParams> generateProblem(NumConfig &num, std::mt19937 &gen,
  std::uniform_real_distribution<> &std_unif, std::uniform_int_distribution<> &sample_unif, GRBEnv &env)
{
	NetworkGraph graph(num, gen, std_unif, sample_unif);
	NetworkCosts costs(num, graph, 0.5);
	ScenarioParams param(num, graph, gen, std_unif);

	graph.a_prime = solveInitialNetwork(env, num, graph, costs, param);

	// Pre-existing natural gas arcs incur zero initial construction cost at t = 0.
	for (std::size_t k = 0; k < num.commodity; ++k)
	{
		for (std::size_t a : graph.a_prime[k])
		{
			for (std::size_t kk = 0; kk < num.commodity; ++kk)
			{
				costs.f[a][0][kk] = 0.0;
			}
		}
	}

	return {std::move(graph), std::move(costs), std::move(param)};
}

} // namespace hnd
