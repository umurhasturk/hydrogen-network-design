// Gurobi-backed problem generator that seeds the initial natural gas network A'_1.
#pragma once

#include "hnd/core/costs.hpp"
#include "hnd/core/graph.hpp"
#include "hnd/core/num.hpp"
#include "hnd/core/param.hpp"

#include "gurobi_c++.h"

#include <random>
#include <tuple>
#include <vector>

namespace hnd
{

std::vector<std::vector<std::size_t>> solveInitialNetwork(
  GRBEnv &env, const NumConfig &num, const NetworkGraph &graph, const NetworkCosts &costs, const ScenarioParams &param);

std::tuple<NetworkGraph, NetworkCosts, ScenarioParams> generateProblem(NumConfig &num, std::mt19937 &gen,
  std::uniform_real_distribution<> &std_unif, std::uniform_int_distribution<> &sample_unif, GRBEnv &env);

} // namespace hnd
