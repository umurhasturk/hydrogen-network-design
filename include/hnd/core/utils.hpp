// General utilities: scenario bundling, power-law timing probabilities,
// vector lookup, rounding, and text I/O helpers.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace hnd
{

// Returns the index of val in vec, or npos if absent.
constexpr std::size_t kNotFound = static_cast<std::size_t>(-1);
std::size_t findInVector(const std::vector<int> &vec, int val);
std::size_t findInVector(const std::vector<std::size_t> &vec, std::size_t val);

// Rounds value to sig_digits significant figures.
double roundSignificant(double value, std::size_t sig_digits);

// Generates period probabilities proportional to pow_base^t - 1 (t >= 1).
std::vector<double> powerBasedGenerator(std::size_t num_periods, double pow_base);

// Partitions scenarios [0, num_scenarios) into contiguous bundles of size <= bundle_size.
std::vector<std::vector<std::size_t>> bundleGrouper(std::size_t num_scenarios, std::size_t bundle_size);

// Returns true if (i, j, k) is not yet recorded in heuristic_list.
bool notInHeuristic(
  std::size_t i, std::size_t j, std::size_t k, const std::vector<std::vector<std::size_t>> &heuristic_list);

// Text I/O helpers (used for optional case-study inputs and result logging).
std::vector<double> readVector(const std::string &file_name, std::size_t dim1);
void appendRow(const std::string &file_name, const std::vector<double> &row);

} // namespace hnd
