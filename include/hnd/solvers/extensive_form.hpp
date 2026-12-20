// Extensive-form stochastic MIP, mean-value (EV) model, and restricted MIP
// used to finalize solutions after early convergence in Progressive Hedging.
#pragma once

#include "hnd/core/costs.hpp"
#include "hnd/core/graph.hpp"
#include "hnd/core/num.hpp"
#include "hnd/core/param.hpp"
#include "hnd/core/results.hpp"

#include "gurobi_c++.h"

#include <cstddef>
#include <vector>

namespace hnd
{

SolverResult solveExtensiveForm(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs,
  const ScenarioParams &param, double mem_limit_gb, double time_limit_sec = 10800.0);

SolverResult solveMeanModel(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs,
  const ScenarioParams &param, double mem_limit_gb, double time_limit_sec = 10800.0);

SolverResult solveRestrictedModel(GRBEnv &env, const NumConfig &num, const NetworkGraph &graph,
  const NetworkCosts &costs, const ScenarioParams &param,
  const std::vector<std::vector<std::vector<std::size_t>>> &y_fixed, double mem_limit_gb,
  double time_limit_sec = 3600.0);

} // namespace hnd
