#include "hnd/core/utils.hpp"
#include "hnd/core/results.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <utility>

namespace hnd
{

SolverResult SolverResult::fromValues(double objective, double solve_seconds, const std::vector<double> &scenario_probs,
  const NetworkCosts &costs, std::vector<std::vector<std::vector<std::vector<double>>>> x_val,
  std::vector<std::vector<std::vector<std::size_t>>> y_val, std::vector<std::vector<std::vector<std::size_t>>> z_val,
  std::vector<std::vector<std::vector<std::size_t>>> b_val,
  const std::vector<std::vector<std::vector<std::vector<double>>>> &e1_val,
  const std::vector<std::vector<std::vector<std::vector<double>>>> &e2_val)
{
	SolverResult res;
	res.obj = objective;
	res.sol_time = solve_seconds;
	res.y = std::move(y_val);
	res.z = std::move(z_val);
	res.b = std::move(b_val);
	res.x = std::move(x_val);

	for (std::size_t a = 0; a < res.y.size(); ++a)
	{
		for (std::size_t t = 0; t < res.y[a].size(); ++t)
		{
			for (std::size_t k = 0; k < res.y[a][t].size(); ++k)
			{
				if (res.y[a][t][k] >= 1)
				{
					res.fixed_cost += costs.f[a][t][k];
				}
				if (res.b[a][t][k] >= 1)
				{
					res.conv_cost += costs.g[a][t][k];
				}
			}
		}
	}

	for (std::size_t a = 0; a < res.x.size(); ++a)
	{
		for (std::size_t t = 0; t < res.x[a].size(); ++t)
		{
			for (std::size_t w = 0; w < res.x[a][t].size(); ++w)
			{
				for (std::size_t k = 0; k < res.x[a][t][w].size(); ++k)
				{
					const double weighted = res.x[a][t][w][k] * scenario_probs[w];
					res.flow_amount += weighted;
					res.flow_cost += weighted * costs.c[a][t][k];
				}
			}
		}
	}

	for (std::size_t i = 0; i < e1_val.size(); ++i)
	{
		for (std::size_t t = 0; t < e1_val[i].size(); ++t)
		{
			for (std::size_t w = 0; w < e1_val[i][t].size(); ++w)
			{
				for (std::size_t k = 0; k < e1_val[i][t][w].size(); ++k)
				{
					const double w1 = e1_val[i][t][w][k] * scenario_probs[w];
					const double w2 = e2_val[i][t][w][k] * scenario_probs[w];
					res.error_amount_plus += w1;
					res.error_amount_minus += w2;
					res.error_cost_plus += w1 * costs.h1[t][k];
					res.error_cost_minus += w2 * costs.h2[t][k];
				}
			}
		}
	}

	return res;
}

std::size_t findInVector(const std::vector<int> &vec, int val)
{
	for (std::size_t idx = 0; idx < vec.size(); ++idx)
	{
		if (vec[idx] == val)
		{
			return idx;
		}
	}
	return kNotFound;
}

std::size_t findInVector(const std::vector<std::size_t> &vec, std::size_t val)
{
	for (std::size_t idx = 0; idx < vec.size(); ++idx)
	{
		if (vec[idx] == val)
		{
			return idx;
		}
	}
	return kNotFound;
}

double roundSignificant(double value, std::size_t sig_digits)
{
	if (value == 0.0 || sig_digits == 0)
	{
		return 0.0;
	}
	const double abs_val = std::abs(value);
	const double order = std::floor(std::log10(abs_val));
	const double scale = std::pow(10.0, static_cast<double>(sig_digits) - 1.0 - order);
	return std::rint(value * scale) / scale;
}

std::vector<double> powerBasedGenerator(std::size_t num_periods, double pow_base)
{
	std::vector<double> probs(num_periods, 0.0);
	double total = 0.0;
	for (std::size_t t = 0; t < num_periods; ++t)
	{
		const double w = std::pow(pow_base, static_cast<double>(t)) - 1.0;
		probs[t] = w;
		total += w;
	}
	if (total > 0.0)
	{
		for (std::size_t t = 1; t < num_periods; ++t)
		{
			probs[t] /= total;
		}
	}
	return probs;
}

std::vector<std::vector<std::size_t>> bundleGrouper(std::size_t num_scenarios, std::size_t bundle_size)
{
	if (bundle_size == 0)
	{
		throw std::invalid_argument("bundleGrouper: bundle_size must be >= 1.");
	}
	std::vector<std::vector<std::size_t>> bundles;
	for (std::size_t start = 0; start < num_scenarios; start += bundle_size)
	{
		const std::size_t end = std::min(start + bundle_size, num_scenarios);
		std::vector<std::size_t> bundle;
		bundle.reserve(end - start);
		for (std::size_t w = start; w < end; ++w)
		{
			bundle.push_back(w);
		}
		bundles.push_back(std::move(bundle));
	}
	return bundles;
}

bool notInHeuristic(
  std::size_t i, std::size_t j, std::size_t k, const std::vector<std::vector<std::size_t>> &heuristic_list)
{
	for (const auto &entry : heuristic_list)
	{
		if (entry.size() >= 3 && entry[0] == i && entry[1] == j && entry[2] == k)
		{
			return false;
		}
	}
	return true;
}

std::vector<double> readVector(const std::string &file_name, std::size_t dim1)
{
	std::ifstream in(file_name);
	if (!in)
	{
		throw std::runtime_error("Failed to open input file: " + file_name);
	}
	std::vector<double> values(dim1, 0.0);
	for (std::size_t i = 0; i < dim1; ++i)
	{
		if (!(in >> values[i]))
		{
			throw std::runtime_error("Unexpected EOF reading " + file_name);
		}
	}
	return values;
}

void appendRow(const std::string &file_name, const std::vector<double> &row)
{
	std::ofstream out(file_name, std::ios::app);
	if (!out)
	{
		throw std::runtime_error("Failed to open output file: " + file_name);
	}
	out << std::setprecision(10);
	for (std::size_t i = 0; i < row.size(); ++i)
	{
		if (i > 0)
		{
			out << '\t';
		}
		out << row[i];
	}
	out << '\n';
}

} // namespace hnd
