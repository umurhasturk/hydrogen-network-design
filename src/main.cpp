// CLI entry point for multi-period stochastic natural gas and hydrogen
// network design (Progressive Hedging, extensive form, mean model, Benders).
#include "hnd/core/costs.hpp"
#include "hnd/core/graph.hpp"
#include "hnd/core/num.hpp"
#include "hnd/core/param.hpp"
#include "hnd/core/ph_data.hpp"
#include "hnd/core/utils.hpp"
#include "hnd/solvers/benders.hpp"
#include "hnd/solvers/extensive_form.hpp"
#include "hnd/solvers/problem_generator.hpp"
#include "hnd/solvers/progressive_hedging.hpp"

#include <cstdlib>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

namespace
{

struct CliOptions
{
	std::string method = "ph";
	std::size_t nodes = 12;
	std::size_t periods = 8;
	std::size_t scenarios = 120;
	std::size_t bundle_size = 8;
	std::size_t commodities = 2;
	double rho = 10.0;
	double heuristic_prob = 0.2;
	double ec_prob = 1.0;
	std::size_t instances = 1;
	std::size_t seed = 1;
	double time_limit = 10800.0;
	double mem_limit = 32.0;
	bool save_outputs = false;
	bool show_help = false;
};

void printUsage(const char *prog)
{
	std::cout << "Usage: " << prog << " [options]\n\n"
	          << "Options:\n"
	          << "  --method <name>       ph | ph-ec | gurobi | mean | benders (default: ph)\n"
	          << "  --nodes <N>           Number of network nodes (default: 12)\n"
	          << "  --periods <T>         Number of planning periods (default: 8)\n"
	          << "  --scenarios <W>       Number of scenarios (default: 120)\n"
	          << "  --bundle-size <B>     Scenario bundle size for PH (default: 8)\n"
	          << "  --commodities <K>     Number of commodities (default: 2; 0=H2, 1=NG)\n"
	          << "  --rho <val>           PH augmented-Lagrangian penalty (default: 10)\n"
	          << "  --instances <M>       Number of instances to run (default: 1)\n"
	          << "  --seed <S>            Starting RNG seed / instance index (default: 1)\n"
	          << "  --time-limit <sec>    Solver time limit in seconds (default: 10800)\n"
	          << "  --mem-limit <GB>      Gurobi memory limit in GB (default: 32)\n"
	          << "  --save-outputs        Append summary rows to *_<method>.txt files\n"
	          << "  --help                Show this help message\n";
}

std::string requireValue(int argc, char *argv[], int &i, const std::string &flag)
{
	if (i + 1 >= argc)
	{
		throw std::invalid_argument("Missing value for " + flag);
	}
	return argv[++i];
}

CliOptions parseArgs(int argc, char *argv[])
{
	CliOptions opts;
	for (int i = 1; i < argc; ++i)
	{
		const std::string arg = argv[i];
		if (arg == "--help" || arg == "-h")
		{
			opts.show_help = true;
			return opts;
		}
		else if (arg == "--method")
		{
			opts.method = requireValue(argc, argv, i, arg);
		}
		else if (arg == "--nodes")
		{
			opts.nodes = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--periods")
		{
			opts.periods = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--scenarios")
		{
			opts.scenarios = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--bundle-size")
		{
			opts.bundle_size = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--commodities")
		{
			opts.commodities = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--rho")
		{
			opts.rho = std::stod(requireValue(argc, argv, i, arg));
		}
		else if (arg == "--instances")
		{
			opts.instances = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--seed")
		{
			opts.seed = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--time-limit")
		{
			opts.time_limit = std::stod(requireValue(argc, argv, i, arg));
		}
		else if (arg == "--mem-limit")
		{
			opts.mem_limit = std::stod(requireValue(argc, argv, i, arg));
		}
		else if (arg == "--save-outputs")
		{
			opts.save_outputs = true;
		}
		else
		{
			throw std::invalid_argument("Unknown option: " + arg);
		}
	}
	return opts;
}

} // namespace

int main(int argc, char *argv[])
{
	try
	{
		const CliOptions opts = parseArgs(argc, argv);
		if (opts.show_help)
		{
			printUsage(argv[0]);
			return EXIT_SUCCESS;
		}

		GRBEnv env;
		for (std::size_t idx = 0; idx < opts.instances; ++idx)
		{
			const std::size_t inst = opts.seed + idx;
			std::mt19937 gen(static_cast<std::mt19937::result_type>(inst));
			std::uniform_real_distribution<> std_unif(0.0, 1.0);
			std::uniform_int_distribution<> sample_unif(0, static_cast<int>(opts.nodes - 1));

			auto num = hnd::NumConfig::paperDefault(opts.nodes, opts.periods, opts.scenarios, opts.commodities);
			auto [graph, costs, param] = hnd::generateProblem(num, gen, std_unif, sample_unif, env);

			const std::string prefix =
			  std::to_string(num.node) + "_" + std::to_string(num.period) + "_" + std::to_string(num.scenario);

			if (opts.method == "gurobi")
			{
				auto res = hnd::solveExtensiveForm(env, num, graph, costs, param, opts.mem_limit, opts.time_limit);
				std::cout << "[gurobi] inst=" << inst << " obj=" << res.obj << " time=" << res.sol_time << "s\n";
				if (opts.save_outputs)
				{
					hnd::appendRow(prefix + "_gurobi.txt",
					  {static_cast<double>(num.node), static_cast<double>(num.period), static_cast<double>(num.scenario),
					    static_cast<double>(inst), res.obj, res.sol_time, res.fixed_cost, res.conv_cost, res.flow_cost,
					    res.error_cost_plus, res.error_cost_minus});
				}
			}
			else if (opts.method == "mean")
			{
				auto res = hnd::solveMeanModel(env, num, graph, costs, param, opts.mem_limit, opts.time_limit);
				std::cout << "[mean] inst=" << inst << " obj=" << res.obj << " time=" << res.sol_time << "s\n";
				if (opts.save_outputs)
				{
					hnd::appendRow(prefix + "_mean.txt",
					  {static_cast<double>(num.node), static_cast<double>(num.period), static_cast<double>(num.scenario),
					    static_cast<double>(inst), res.obj, res.sol_time, res.fixed_cost, res.conv_cost, res.flow_cost,
					    res.error_cost_plus, res.error_cost_minus});
				}
			}
			else if (opts.method == "ph" || opts.method == "ph-ec")
			{
				const bool use_heuristic = (opts.method == "ph");
				const auto bundles = hnd::bundleGrouper(num.scenario, opts.bundle_size);
				auto out = hnd::solveProgressiveHedging(env, num, graph, costs, param, opts.rho, bundles, use_heuristic,
				  opts.heuristic_prob, true, opts.ec_prob, opts.mem_limit);
				const std::string tag = use_heuristic ? "phfu" : "phec";
				std::cout << "[" << opts.method << "] inst=" << inst << " obj=" << out.result.obj << " iters=" << out.iterations
				          << " time=" << out.result.sol_time << "s\n";
				if (opts.save_outputs)
				{
					hnd::appendRow(prefix + "_" + tag + ".txt",
					  {static_cast<double>(num.node), static_cast<double>(num.period), static_cast<double>(num.scenario),
					    static_cast<double>(inst), opts.rho, static_cast<double>(opts.bundle_size), opts.heuristic_prob,
					    opts.ec_prob, out.result.obj, out.result.sol_time, out.init_time, out.iter_time, out.finalize_time,
					    out.result.fixed_cost, out.result.conv_cost, out.result.flow_cost, out.result.error_cost_plus,
					    out.result.error_cost_minus, static_cast<double>(out.iterations)});
				}
			}
			else if (opts.method == "benders")
			{
				auto out = hnd::solveBenders(env, num, graph, costs, param, opts.time_limit);
				std::cout << "[benders] inst=" << inst << " ub=" << out.upper_bound << " lb=" << out.lower_bound
				          << " iters=" << out.iterations << " time=" << out.sol_time << "s\n";
				if (opts.save_outputs)
				{
					hnd::appendRow(prefix + "_benders.txt",
					  {static_cast<double>(num.node), static_cast<double>(num.period), static_cast<double>(num.scenario),
					    static_cast<double>(inst), out.upper_bound, out.sol_time});
				}
			}
			else
			{
				throw std::invalid_argument("Unknown method: " + opts.method);
			}
		}
		return EXIT_SUCCESS;
	}
	catch (const std::exception &e)
	{
		std::cerr << "Error: " << e.what() << '\n';
		return EXIT_FAILURE;
	}
}
