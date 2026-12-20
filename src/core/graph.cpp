#include "hnd/core/graph.hpp"

#include "hnd/core/utils.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace hnd
{

namespace
{
constexpr double kCoordUpperBound = 10.0;
constexpr double kDetourRatio = 1.15;
constexpr double kEarthRadiusKmScaled = 6371.0 / 10.0;
constexpr double kColocatedTol = 0.01;
} // namespace

NetworkGraph::NetworkGraph(NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif,
  std::uniform_int_distribution<> &sample_unif)
{
	setDistSynthetic(num, gen, std_unif);
	setNodeTypeSynthetic(num, gen, std_unif, sample_unif);
	setArcsSynthetic(num, gen, std_unif);
	assignNodeSets(num);
}

NetworkGraph::NetworkGraph(NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif, int case_type)
{
	setDistCase(num);
	setNodeTypeCase(num, case_type);
	setArcsCase(num, gen, std_unif);
	assignNodeSets(num);
}

void NetworkGraph::assignNodeSets(const NumConfig &num)
{
	out_arcs.assign(num.node, {});
	in_arcs.assign(num.node, {});
	for (std::size_t a = 0; a < num.arc; ++a)
	{
		const auto origin = static_cast<std::size_t>(arc_node_pair[a][0]);
		const auto dest = static_cast<std::size_t>(arc_node_pair[a][1]);
		out_arcs[origin].push_back(a);
		in_arcs[dest].push_back(a);
	}
}

void NetworkGraph::setArcNodePair(const std::vector<std::vector<int>> &incidence)
{
	arc_node_pair.assign(incidence.size(), std::vector<int>(2, 0));
	for (std::size_t a = 0; a < incidence.size(); ++a)
	{
		for (std::size_t i = 0; i < incidence[a].size(); ++i)
		{
			if (incidence[a][i] == 1)
			{
				arc_node_pair[a][0] = static_cast<int>(i);
			}
			else if (incidence[a][i] == -1)
			{
				arc_node_pair[a][1] = static_cast<int>(i);
			}
		}
	}
}

void NetworkGraph::setDistSynthetic(const NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif)
{
	x_coord.resize(num.node);
	y_coord.resize(num.node);
	for (std::size_t i = 0; i < num.node; ++i)
	{
		x_coord[i] = std_unif(gen) * kCoordUpperBound;
		y_coord[i] = std_unif(gen) * kCoordUpperBound;
	}

	dist.assign(num.node, std::vector<double>(num.node, 0.0));
	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t j = 0; j < num.node; ++j)
		{
			const double dx = x_coord[i] - x_coord[j];
			const double dy = y_coord[i] - y_coord[j];
			dist[i][j] = std::sqrt(dx * dx + dy * dy);
		}
	}
}

void NetworkGraph::setNodeTypeSynthetic(const NumConfig &num, std::mt19937 &gen,
  std::uniform_real_distribution<> &std_unif, std::uniform_int_distribution<> &sample_unif)
{
	node_type.assign(num.node, std::vector<std::size_t>(num.commodity, 0));
	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t k = 0; k < num.commodity; ++k)
		{
			const double prob = std_unif(gen);
			double cumul = 0.0;
			for (std::size_t m = 0; m < num.node_type_prob.size(); ++m)
			{
				cumul += num.node_type_prob[m];
				if (prob <= cumul)
				{
					node_type[i][k] = m;
					break;
				}
			}
		}
	}

	// Guarantee at least one supplier (type 0) for each commodity.
	for (std::size_t k = 0; k < num.commodity; ++k)
	{
		bool has_supplier = false;
		for (std::size_t i = 0; i < num.node; ++i)
		{
			if (node_type[i][k] == 0)
			{
				has_supplier = true;
				break;
			}
		}
		if (!has_supplier)
		{
			node_type[static_cast<std::size_t>(sample_unif(gen))][k] = 0;
		}
	}
}

void NetworkGraph::setArcsSynthetic(NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif)
{
	arc_node.clear();
	arc_cap.clear();
	node_pair_arcs.assign(num.node, std::vector<std::vector<std::size_t>>(num.node));
	a_prime.assign(num.commodity, {});

	std::size_t arc_count = 0;
	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t j = 0; j < num.node; ++j)
		{
			if (i == j)
			{
				continue;
			}
			// Keep arc (i, j) only when no intermediate node offers a much shorter detour.
			bool keep_pair = true;
			for (std::size_t k = 0; k < num.node; ++k)
			{
				if (k != i && k != j && dist[i][j] * kDetourRatio > dist[i][k] + dist[k][j])
				{
					keep_pair = false;
					break;
				}
			}
			if (!keep_pair)
			{
				continue;
			}
			for (std::size_t c = 0; c < num.arc_cap; ++c)
			{
				if (std_unif(gen) <= num.arc_prob)
				{
					std::vector<int> incidence(num.node, 0);
					incidence[i] = 1;
					incidence[j] = -1;
					arc_node.push_back(std::move(incidence));
					arc_cap.push_back(num.cap_standard[c]);
					node_pair_arcs[i][j].push_back(arc_count);
					++arc_count;
				}
			}
		}
	}

	num.arc = arc_node.size();
	setArcNodePair(arc_node);
}

void NetworkGraph::setDistCase(const NumConfig &num)
{
	x_coord = readVector("x.txt", num.node);
	y_coord = readVector("y.txt", num.node);
	dist.assign(num.node, std::vector<double>(num.node, 0.0));

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t j = i + 1; j < num.node; ++j)
		{
			const double lat1 = (x_coord[i] / 180.0) * std::numbers::pi;
			const double lat2 = (x_coord[j] / 180.0) * std::numbers::pi;
			const double lon1 = (y_coord[i] / 180.0) * std::numbers::pi;
			const double lon2 = (y_coord[j] / 180.0) * std::numbers::pi;
			const double cosine = std::clamp(
			  std::sin(lat1) * std::sin(lat2) + std::cos(lat1) * std::cos(lat2) * std::cos(lon2 - lon1), -1.0, 1.0);
			const double d = std::acos(cosine) * kEarthRadiusKmScaled;
			dist[i][j] = d;
			dist[j][i] = d;
		}
	}
}

void NetworkGraph::setNodeTypeCase(const NumConfig &num, int case_type)
{
	const std::vector<double> type0 = readVector(case_type == 1 ? "nodetype1.txt" : "nodetype2.txt", num.node);
	const std::vector<double> type1 = readVector("nodetypeNG.txt", num.node);

	node_type.assign(num.node, std::vector<std::size_t>(num.commodity, 0));
	for (std::size_t i = 0; i < num.node; ++i)
	{
		node_type[i][0] = static_cast<std::size_t>(std::llround(type0[i]));
		node_type[i][1] = static_cast<std::size_t>(std::llround(type1[i]));
	}
}

void NetworkGraph::setArcsCase(NumConfig &num, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif)
{
	arc_node.clear();
	arc_cap.clear();
	node_pair_arcs.assign(num.node, std::vector<std::vector<std::size_t>>(num.node));
	a_prime.assign(num.commodity, {});

	std::size_t arc_count = 0;
	std::vector<std::size_t> eliminated_nodes;

	for (std::size_t i = 0; i < num.node; ++i)
	{
		for (std::size_t j = i + 1; j < num.node; ++j)
		{
			if (dist[i][j] < kColocatedTol)
			{
				eliminated_nodes.push_back(j);
				for (std::size_t c = 0; c < num.arc_cap; ++c)
				{
					std::vector<int> incidence(num.node, 0);
					incidence[i] = 1;
					incidence[j] = -1;
					arc_node.push_back(incidence);
					arc_cap.push_back(num.cap_standard[c]);
					node_pair_arcs[i][j].push_back(arc_count++);

					incidence[j] = 1;
					incidence[i] = -1;
					arc_node.push_back(std::move(incidence));
					arc_cap.push_back(num.cap_standard[c]);
					node_pair_arcs[j][i].push_back(arc_count++);
				}
			}
		}
	}

	auto is_eliminated = [&](std::size_t idx)
	{ return std::find(eliminated_nodes.begin(), eliminated_nodes.end(), idx) != eliminated_nodes.end(); };

	for (std::size_t i = 0; i < num.node; ++i)
	{
		if (is_eliminated(i))
		{
			continue;
		}
		for (std::size_t j = 0; j < num.node; ++j)
		{
			if (i == j || is_eliminated(j))
			{
				continue;
			}
			bool keep_pair = true;
			for (std::size_t k = 0; k < num.node; ++k)
			{
				if (k != i && k != j && !is_eliminated(k) && dist[i][j] * kDetourRatio > dist[i][k] + dist[k][j])
				{
					keep_pair = false;
					break;
				}
			}
			if (!keep_pair)
			{
				continue;
			}
			for (std::size_t c = 0; c < num.arc_cap; ++c)
			{
				if (std_unif(gen) <= num.arc_prob)
				{
					std::vector<int> incidence(num.node, 0);
					incidence[i] = 1;
					incidence[j] = -1;
					arc_node.push_back(std::move(incidence));
					arc_cap.push_back(num.cap_standard[c]);
					node_pair_arcs[i][j].push_back(arc_count++);
				}
			}
		}
	}

	num.arc = arc_node.size();
	setArcNodePair(arc_node);
}

} // namespace hnd
