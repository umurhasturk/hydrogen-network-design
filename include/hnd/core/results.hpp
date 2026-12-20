// Solver-independent solution summary and cost breakdown.
#pragma once

#include "hnd/core/costs.hpp"
#include "hnd/core/param.hpp"

#include <cstddef>
#include <vector>

namespace hnd
{

struct SolverResult
{
	double obj = 0.0;
	double sol_time = 0.0;

	double fixed_cost = 0.0;
	double conv_cost = 0.0;
	double flow_cost = 0.0;
	double error_cost_plus = 0.0;
	double error_cost_minus = 0.0;

	double flow_amount = 0.0;
	double error_amount_plus = 0.0;
	double error_amount_minus = 0.0;

	std::vector<std::vector<std::vector<std::size_t>>> y;         // [a][t][k]
	std::vector<std::vector<std::vector<std::size_t>>> z;         // [a][t][k]
	std::vector<std::vector<std::vector<std::size_t>>> b;         // [a][t][k]
	std::vector<std::vector<std::vector<std::vector<double>>>> x; // [a][t][w][k]

	static SolverResult fromValues(double objective, double solve_seconds, const std::vector<double> &scenario_probs,
	  const NetworkCosts &costs, std::vector<std::vector<std::vector<std::vector<double>>>> x_val,
	  std::vector<std::vector<std::vector<std::size_t>>> y_val, std::vector<std::vector<std::vector<std::size_t>>> z_val,
	  std::vector<std::vector<std::vector<std::size_t>>> b_val,
	  const std::vector<std::vector<std::vector<std::vector<double>>>> &e1_val,
	  const std::vector<std::vector<std::vector<std::vector<double>>>> &e2_val);
};

} // namespace hnd
