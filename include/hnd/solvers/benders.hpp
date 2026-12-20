// L-shaped (Benders decomposition) benchmark solver with scenario-separable dual subproblems.
#pragma once

#include "hnd/core/costs.hpp"
#include "hnd/core/graph.hpp"
#include "hnd/core/num.hpp"
#include "hnd/core/param.hpp"

#include "gurobi_c++.h"

#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

namespace hnd
{

struct BendersOutcome
{
	double upper_bound = 0.0;
	double lower_bound = 0.0;
	double sol_time = 0.0;
	std::size_t iterations = 0;
};

class BendersSubproblem
{
public:
	std::unique_ptr<GRBModel> model;
	double obj = 0.0;

	std::vector<std::vector<std::vector<double>>> u_opt;
	std::vector<std::vector<std::vector<double>>> v_opt;
	std::vector<std::vector<std::vector<double>>> psi_opt;
	std::vector<std::vector<double>> phi_opt;

	BendersSubproblem() = default;
	BendersSubproblem(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs,
	  const ScenarioParams &param, const std::vector<std::vector<std::vector<std::size_t>>> &z_opt, std::size_t w);

	void optimize(const NumConfig &num);

private:
	std::vector<std::vector<std::vector<GRBVar>>> u_;
	std::vector<std::vector<std::vector<GRBVar>>> v_;
	std::vector<std::vector<std::vector<GRBVar>>> psi_;
	std::vector<std::vector<GRBVar>> phi_;
};

class BendersMaster
{
public:
	GRBModel model;
	double obj = 0.0;
	double first_stage_obj = 0.0;

	std::vector<std::vector<std::vector<std::size_t>>> y_opt;
	std::vector<std::vector<std::vector<std::size_t>>> z_opt;
	std::vector<std::vector<std::vector<std::size_t>>> b_opt;
	std::vector<double> theta_opt;

	BendersMaster(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs,
	  const ScenarioParams &param);

	void addCuts(const NumConfig &num, const ScenarioParams &param, const std::vector<BendersSubproblem> &subproblems);

	void optimize(const NumConfig &num, const ScenarioParams &param);

private:
	std::vector<std::vector<std::vector<GRBVar>>> y_;
	std::vector<std::vector<std::vector<GRBVar>>> z_;
	std::vector<std::vector<std::vector<GRBVar>>> b_;
	std::vector<GRBVar> theta_;
};

BendersOutcome solveBenders(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs,
  const ScenarioParams &param, double time_limit_sec = 10800.0);

} // namespace hnd
