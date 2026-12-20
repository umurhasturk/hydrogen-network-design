// Pure C++20 smoke tests for hydrogen-network-design core modules.
#include "hnd/core/costs.hpp"
#include "hnd/core/graph.hpp"
#include "hnd/core/num.hpp"
#include "hnd/core/param.hpp"
#include "hnd/core/ph_data.hpp"
#include "hnd/core/results.hpp"
#include "hnd/core/utils.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <string>

namespace
{

int g_failures = 0;

void expect(bool cond, const std::string &msg)
{
	if (!cond)
	{
		std::cerr << "FAIL: " << msg << '\n';
		++g_failures;
	}
}

void expectNear(double a, double b, double tol, const std::string &msg)
{
	if (std::abs(a - b) > tol)
	{
		std::cerr << "FAIL: " << msg << " (got " << a << ", expected " << b << ")\n";
		++g_failures;
	}
}

void testNumAndPowerGenerator()
{
	auto num = hnd::NumConfig::paperDefault(8, 4, 12, 2);
	expect(num.node == 8, "num.node == 8");
	expect(num.period == 4, "num.period == 4");
	expect(num.scenario == 12, "num.scenario == 12");
	expect(num.cap_standard.size() == 3, "3 arc capacity tiers");
	expect(num.arc_cap == 3, "arc_cap matches cap_standard size");

	const auto probs = hnd::powerBasedGenerator(6, 1.25);
	expect(probs.size() == 6, "powerBasedGenerator length == 6");
	expectNear(probs[0], 0.0, 1e-12, "powerBasedGenerator t=0 is zero");
	const double sum = std::accumulate(probs.begin(), probs.end(), 0.0);
	expectNear(sum, 1.0, 1e-12, "powerBasedGenerator sums to 1");
	expect(probs[5] > probs[1], "powerBasedGenerator increases over time");
}

void testGraphAndReproducibility()
{
	auto make_graph = [](std::size_t seed, hnd::NumConfig &num)
	{
		std::mt19937 gen(static_cast<std::mt19937::result_type>(seed));
		std::uniform_real_distribution<> std_unif(0.0, 1.0);
		std::uniform_int_distribution<> sample_unif(0, static_cast<int>(num.node - 1));
		return hnd::NetworkGraph(num, gen, std_unif, sample_unif);
	};

	auto n1 = hnd::NumConfig::paperDefault(8, 4, 12, 2);
	auto n2 = hnd::NumConfig::paperDefault(8, 4, 12, 2);
	const auto g1 = make_graph(42, n1);
	const auto g2 = make_graph(42, n2);

	expect(n1.arc > 0, "graph has candidate arcs");
	expect(n1.arc == n2.arc, "same seed yields same arc count");
	expect(g1.arc_node_pair == g2.arc_node_pair, "same seed yields identical topology");

	for (std::size_t i = 0; i < n1.node; ++i)
	{
		expectNear(g1.dist[i][i], 0.0, 1e-12, "distance diagonal is zero");
		for (std::size_t j = 0; j < n1.node; ++j)
		{
			expectNear(g1.dist[i][j], g1.dist[j][i], 1e-12, "distance matrix is symmetric");
		}
	}

	for (std::size_t a = 0; a < n1.arc; ++a)
	{
		const auto o = static_cast<std::size_t>(g1.arc_node_pair[a][0]);
		const auto d = static_cast<std::size_t>(g1.arc_node_pair[a][1]);
		expect(g1.arc_node[a][o] == 1 && g1.arc_node[a][d] == -1, "incidence matrix matches arc_node_pair");
		expect(o != d, "no self-loops");
	}

	for (std::size_t k = 0; k < n1.commodity; ++k)
	{
		bool has_supplier = false;
		for (std::size_t i = 0; i < n1.node; ++i)
		{
			if (g1.node_type[i][k] == 0)
			{
				has_supplier = true;
			}
		}
		expect(has_supplier, "at least one supplier per commodity");
	}
}

void testCostsAndScenarios()
{
	auto num = hnd::NumConfig::paperDefault(8, 4, 12, 2);
	std::mt19937 gen(7);
	std::uniform_real_distribution<> std_unif(0.0, 1.0);
	std::uniform_int_distribution<> sample_unif(0, static_cast<int>(num.node - 1));

	const hnd::NetworkGraph graph(num, gen, std_unif, sample_unif);
	const hnd::NetworkCosts costs(num, graph, 0.5);
	const hnd::ScenarioParams param(num, graph, gen, std_unif);

	expect(costs.f.size() == num.arc, "f has arc dimension");
	expect(costs.g.size() == num.arc, "g has arc dimension");
	expect(costs.c.size() == num.arc, "c has arc dimension");
	expectNear(costs.g[0][0][0], 0.5 * costs.f[0][0][0], 1e-12, "g == 0.5 * f for synthetic");
	expectNear(costs.c[0][num.period - 1][0], costs.c[0][0][0] * static_cast<double>(num.period), 1e-12,
	  "last period flow cost scaled by T");

	const double p_sum = std::accumulate(param.p.begin(), param.p.end(), 0.0);
	expectNear(p_sum, 1.0, 1e-12, "scenario probabilities sum to 1");
	expect(param.s.size() == num.node, "s[i] size == node");
	expect(param.cap.size() == num.node, "cap[i] size == node");
	expect(param.u.size() == num.arc, "u[a] size == arc");

	for (std::size_t w = 0; w < num.scenario; ++w)
	{
		bool has_h2_supplier = false;
		for (std::size_t i = 0; i < num.node; ++i)
		{
			if (param.node_type_scenario[i][0][w] == 0)
			{
				has_h2_supplier = true;
			}
		}
		expect(has_h2_supplier, "every scenario has at least one H2 supplier");
	}
}

void testBundleGrouperAndUtils()
{
	const auto even = hnd::bundleGrouper(12, 4);
	expect(even.size() == 3, "12 / 4 => 3 bundles");
	expect(even[0].size() == 4 && even[2].back() == 11, "even bundles cover 0..11");

	const auto odd = hnd::bundleGrouper(10, 4);
	expect(odd.size() == 3, "10 / 4 => 3 bundles");
	expect(odd[2].size() == 2 && odd[2][0] == 8 && odd[2][1] == 9, "last odd bundle has 2 items");

	expect(hnd::findInVector(std::vector<int>{3, 5, 7}, 5) == 1, "findInVector hit");
	expect(hnd::findInVector(std::vector<int>{3, 5, 7}, 9) == hnd::kNotFound, "findInVector miss");
	expectNear(hnd::roundSignificant(12345.0, 3), 12300.0, 1e-9, "roundSignificant 3 digits");

	const std::vector<std::vector<std::size_t>> h_list{{0, 1, 0}};
	expect(!hnd::notInHeuristic(0, 1, 0, h_list), "notInHeuristic detects present triple");
	expect(hnd::notInHeuristic(0, 2, 0, h_list), "notInHeuristic allows new triple");
}

void testPHMathAndResultBreakdown()
{
	auto num = hnd::NumConfig::paperDefault(4, 2, 2, 2);
	std::mt19937 gen(11);
	std::uniform_real_distribution<> std_unif(0.0, 1.0);
	std::uniform_int_distribution<> sample_unif(0, static_cast<int>(num.node - 1));
	const hnd::NetworkGraph graph(num, gen, std_unif, sample_unif);
	const hnd::NetworkCosts costs(num, graph, 0.5);
	const hnd::ScenarioParams param(num, graph, gen, std_unif);

	const auto bundles = hnd::bundleGrouper(num.scenario, 1);
	const std::vector<double> bundle_prob{0.5, 0.5};

	hnd::ProgressiveHedgingData ph(num, 10.0, 2);
	std::vector<hnd::BundleSolution> snaps(2);
	for (std::size_t b = 0; b < 2; ++b)
	{
		snaps[b].y_opt.assign(
		  num.arc, std::vector<std::vector<std::size_t>>(num.period, std::vector<std::size_t>(num.commodity, 0)));
		snaps[b].z_opt = snaps[b].y_opt;
		snaps[b].b_opt = snaps[b].y_opt;
		snaps[b].x_opt.assign(num.arc, std::vector<std::vector<std::vector<double>>>(num.period,
		                                 std::vector<std::vector<double>>(1, std::vector<double>(num.commodity, 1.0))));
		snaps[b].e1_opt.assign(num.node, std::vector<std::vector<std::vector<double>>>(num.period,
		                                   std::vector<std::vector<double>>(1, std::vector<double>(num.commodity, 0.0))));
		snaps[b].e2_opt = snaps[b].e1_opt;
	}

	snaps[0].y_opt[0][0][0] = 1;
	snaps[1].y_opt[0][0][0] = 0;
	ph.firstStageAggregation(snaps, num, bundle_prob);
	expectNear(ph.ybar[0][0][0], 0.5, 1e-12, "ybar aggregates equal-weight disagreement");
	expect(ph.hasDisagreement(snaps, num), "disagreement detected");

	ph.priceUpdate(snaps, num, 2);
	expectNear(ph.lmb[0][0][0][0], 5.0, 1e-12, "dual price +5 for bundle 0");
	expectNear(ph.lmb[0][0][1][0], -5.0, 1e-12, "dual price -5 for bundle 1");

	const double lb = ph.computeLowerBound(snaps, num, costs, param, bundle_prob, bundles);
	expect(std::isfinite(lb) && lb > 0.0, "lower bound is finite and positive");

	snaps[1].y_opt[0][0][0] = 1;
	ph.firstStageAggregation(snaps, num, bundle_prob);
	expect(!ph.hasDisagreement(snaps, num), "consensus reached");

	const auto check = ph.checkNodePairConvergence(snaps, num, graph, 1.0);
	expect(!check.should_continue, "node-pair convergence stops at 100% agreement");
}

} // namespace

int main()
{
	testNumAndPowerGenerator();
	testGraphAndReproducibility();
	testCostsAndScenarios();
	testBundleGrouperAndUtils();
	testPHMathAndResultBreakdown();

	if (g_failures == 0)
	{
		std::cout << "All HND smoke tests passed.\n";
		return EXIT_SUCCESS;
	}
	std::cerr << g_failures << " test(s) failed.\n";
	return EXIT_FAILURE;
}
