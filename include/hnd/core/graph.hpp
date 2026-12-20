// Directed network topology, distances, arc capacities, and node types.
// Supports both synthetic instances and optional external case-study coordinates.
#pragma once

#include "hnd/core/num.hpp"

#include <cstddef>
#include <random>
#include <vector>

namespace hnd
{

class NetworkGraph
{
public:
	std::vector<std::vector<int>> arc_node;        // [a][i] in {+1, -1, 0}
	std::vector<std::vector<int>> arc_node_pair;   // [a] = {origin, destination}
	std::vector<std::vector<std::size_t>> a_prime; // [k] existing arcs for commodity k
	std::vector<double> x_coord;
	std::vector<double> y_coord;
	std::vector<std::vector<double>> dist;
	std::vector<double> arc_cap;
	std::vector<std::vector<std::size_t>> node_type;                   // [i][k]
	std::vector<std::vector<std::size_t>> out_arcs;                    // [i] outgoing arc indices
	std::vector<std::vector<std::size_t>> in_arcs;                     // [i] incoming arc indices
	std::vector<std::vector<std::vector<std::size_t>>> node_pair_arcs; // [i][j] parallel arcs

	NetworkGraph() = default;

	// Generates a synthetic Euclidean instance and updates num.arc.
	NetworkGraph(NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif,
	  std::uniform_int_distribution<> &sample_unif);

	// Loads external case-study files (x.txt, y.txt, nodetype*.txt) and updates num.arc.
	NetworkGraph(NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif, int case_type);

	void assignNodeSets(const NumConfig &num);

private:
	void setArcNodePair(const std::vector<std::vector<int>> &incidence);
	void setDistSynthetic(const NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif);
	void setNodeTypeSynthetic(const NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif,
	  std::uniform_int_distribution<> &sample_unif);
	void setArcsSynthetic(NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif);

	void setDistCase(const NumConfig &num);
	void setNodeTypeCase(const NumConfig &num, int case_type);
	void setArcsCase(NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif);
};

} // namespace hnd
