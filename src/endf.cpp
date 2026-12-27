#include "openmc/endf.h"

#include <algorithm> // for copy
#include <cmath>     // for log, exp
#include <iterator>  // for back_inserter
#include <stdexcept> // for runtime_error

#include <fmt/format.h>

#include "openmc/tensor.h"

#include "openmc/array.h"
#include "openmc/constants.h"
#include "openmc/hdf5_interface.h"
#include "openmc/search.h"

namespace openmc {

//==============================================================================
// Functions
//==============================================================================

Interpolation int2interp(int i)
{
  // TODO: We are ignoring specification of two-dimensional interpolation
  // schemes (method of corresponding points and unit base interpolation). Those
  // should be accounted for in the distribution classes somehow.

  switch (i) {
  case 1:
  case 11:
  case 21:
    return Interpolation::histogram;
  case 2:
  case 12:
  case 22:
    return Interpolation::lin_lin;
  case 3:
  case 13:
  case 23:
    return Interpolation::lin_log;
  case 4:
  case 14:
  case 24:
    return Interpolation::log_lin;
  case 5:
  case 15:
  case 25:
    return Interpolation::log_log;
  default:
    throw std::runtime_error {"Invalid interpolation code."};
  }
}

bool is_fission(int mt)
{
  return mt == N_FISSION || mt == N_F || mt == N_NF || mt == N_2NF ||
         mt == N_3NF;
}

bool is_disappearance(int mt)
{
  if (mt >= N_DISAPPEAR && mt <= N_DA) {
    return true;
  } else if (mt >= N_P0 && mt <= N_AC) {
    return true;
  } else if (mt == N_TA || mt == N_DT || mt == N_P3HE || mt == N_D3HE ||
             mt == N_3HEA || mt == N_3P) {
    return true;
  } else {
    return false;
  }
}

bool is_inelastic_scatter(int mt)
{
  if (mt < 100) {
    if (is_fission(mt)) {
      return false;
    } else {
      return mt >= MISC && mt != 27;
    }
  } else if (mt <= 200) {
    return !is_disappearance(mt);
  } else if (mt >= N_2N0 && mt <= N_2NC) {
    return true;
  } else {
    return false;
  }
}

bool is_discrete_charged_level(int mt)
{
  return (mt >= N_P0 && mt < N_PC) || (mt >= N_D0 && mt < N_DC) ||
         (mt >= N_T0 && mt < N_TC) || (mt >= N_3HE0 && mt < N_3HEC) ||
         (mt >= N_A0 && mt < N_AC);
}

bool is_discrete_level(int mt)
{
  return (mt >= N_N1 && mt < N_NC) || (mt >= N_2N0 && mt < N_2NC) ||
         is_discrete_charged_level(mt);
}

std::optional<ExitChannel> reaction_exit_channel(int mt)
{
  if (mt == ELASTIC || (mt >= N_N1 && mt <= N_NC))
    return ExitChannel {1};
  if (mt >= N_P0 && mt <= N_PC)
    return ExitChannel {0, 1};
  if (mt >= N_D0 && mt <= N_DC)
    return ExitChannel {0, 0, 1};
  if (mt >= N_T0 && mt <= N_TC)
    return ExitChannel {0, 0, 0, 1};
  if (mt >= N_3HE0 && mt <= N_3HEC)
    return ExitChannel {0, 0, 0, 0, 1};
  if (mt >= N_A0 && mt <= N_AC)
    return ExitChannel {0, 0, 0, 0, 0, 1};
  if (mt >= N_2N0 && mt <= N_2NC)
    return ExitChannel {2};

  struct ChannelEntry {
    int mt;
    ExitChannel channel;
  };
  static constexpr ChannelEntry channels[] = {{N_2ND, {2, 0, 1}}, {N_2N, {2}},
    {N_3N, {3}}, {N_NA, {1, 0, 0, 0, 0, 1}}, {N_N3A, {1, 0, 0, 0, 0, 3}},
    {N_2NA, {2, 0, 0, 0, 0, 1}}, {N_3NA, {3, 0, 0, 0, 0, 1}}, {N_NP, {1, 1}},
    {N_N2A, {1, 0, 0, 0, 0, 2}}, {N_2N2A, {2, 0, 0, 0, 0, 2}},
    {N_ND, {1, 0, 1}}, {N_NT, {1, 0, 0, 1}}, {N_N3HE, {1, 0, 0, 0, 1}},
    {N_ND2A, {1, 0, 1, 0, 0, 2}}, {N_NT2A, {1, 0, 0, 1, 0, 2}}, {N_4N, {4}},
    {N_2NP, {2, 1}}, {N_3NP, {3, 1}}, {N_N2P, {1, 2}},
    {N_NPA, {1, 1, 0, 0, 0, 1}}, {N_GAMMA, {}}, {N_P, {0, 1}}, {N_D, {0, 0, 1}},
    {N_T, {0, 0, 0, 1}}, {N_3HE, {0, 0, 0, 0, 1}}, {N_A, {0, 0, 0, 0, 0, 1}},
    {N_2A, {0, 0, 0, 0, 0, 2}}, {N_3A, {0, 0, 0, 0, 0, 3}}, {N_2P, {0, 2}},
    {N_PA, {0, 1, 0, 0, 0, 1}}, {N_T2A, {0, 0, 0, 1, 0, 2}},
    {N_D2A, {0, 0, 1, 0, 0, 2}}, {N_PD, {0, 1, 1}}, {N_PT, {0, 1, 0, 1}},
    {N_DA, {0, 0, 1, 0, 0, 1}}, {N_5N, {5}}, {N_6N, {6}}, {N_2NT, {2, 0, 0, 1}},
    {N_TA, {0, 0, 0, 1, 0, 1}}, {N_4NP, {4, 1}}, {N_3ND, {3, 0, 1}},
    {N_NDA, {1, 0, 1, 0, 0, 1}}, {N_2NPA, {2, 1, 0, 0, 0, 1}}, {N_7N, {7}},
    {N_8N, {8}}, {N_5NP, {5, 1}}, {N_6NP, {6, 1}}, {N_7NP, {7, 1}},
    {N_4NA, {4, 0, 0, 0, 0, 1}}, {N_5NA, {5, 0, 0, 0, 0, 1}},
    {N_6NA, {6, 0, 0, 0, 0, 1}}, {N_7NA, {7, 0, 0, 0, 0, 1}},
    {N_4ND, {4, 0, 1}}, {N_5ND, {5, 0, 1}}, {N_6ND, {6, 0, 1}},
    {N_3NT, {3, 0, 0, 1}}, {N_4NT, {4, 0, 0, 1}}, {N_5NT, {5, 0, 0, 1}},
    {N_6NT, {6, 0, 0, 1}}, {N_2N3HE, {2, 0, 0, 0, 1}},
    {N_3N3HE, {3, 0, 0, 0, 1}}, {N_4N3HE, {4, 0, 0, 0, 1}}, {N_3N2P, {3, 2}},
    {N_3N2A, {3, 0, 0, 0, 0, 2}}, {N_3NPA, {3, 1, 0, 0, 0, 1}},
    {N_DT, {0, 0, 1, 1}}, {N_NPD, {1, 1, 1}}, {N_NPT, {1, 1, 0, 1}},
    {N_NDT, {1, 0, 1, 1}}, {N_NP3HE, {1, 1, 0, 0, 1}},
    {N_ND3HE, {1, 0, 1, 0, 1}}, {N_NT3HE, {1, 0, 0, 1, 1}},
    {N_NTA, {1, 0, 0, 1, 0, 1}}, {N_2N2P, {2, 2}}, {N_P3HE, {0, 1, 0, 0, 1}},
    {N_D3HE, {0, 0, 1, 0, 1}}, {N_3HEA, {0, 0, 0, 0, 1, 1}}, {N_4N2P, {4, 2}},
    {N_4N2A, {4, 0, 0, 0, 0, 2}}, {N_4NPA, {4, 1, 0, 0, 0, 1}}, {N_3P, {0, 3}},
    {N_N3P, {1, 3}}, {N_3N2PA, {3, 2, 0, 0, 0, 1}}, {N_5N2P, {5, 2}}};

  for (const auto& entry : channels) {
    if (entry.mt == mt)
      return entry.channel;
  }
  return std::nullopt;
}

bool mt_matches(int event_mt, int target_mt)
{
  // Direct match
  if (event_mt == target_mt)
    return true;

  // Check if event_mt is a component of target_mt summation reaction
  switch (target_mt) {
  case TOTAL_XS:
    return event_mt == ELASTIC || mt_matches(event_mt, N_NONELASTIC);

  case N_NONELASTIC: {
    static constexpr int components[] = {4, 5, 11, 16, 17, 22, 23, 24, 25, 27,
      28, 29, 30, 32, 33, 34, 35, 36, 37, 41, 42, 44, 45, 152, 153, 154, 156,
      157, 158, 159, 160, 161, 162, 163, 164, 165, 166, 167, 168, 169, 170, 171,
      172, 173, 174, 175, 176, 177, 178, 179, 180, 181, 183, 184, 185, 186, 187,
      188, 189, 190, 194, 195, 196, 198, 199, 200};
    for (int mt : components) {
      if (mt_matches(event_mt, mt))
        return true;
    }
    return false;
  }

  case N_LEVEL:
    // Inelastic scattering levels
    return event_mt >= 50 && event_mt <= N_NC;

  case N_2N:
    // (n,2n) to excited states
    return event_mt >= N_2N0 && event_mt <= N_2NC;

  case N_FISSION:
    return is_fission(event_mt);

  case 27:
    return is_fission(event_mt) || is_disappearance(event_mt);

  case N_DISAPPEAR: {
    return is_disappearance(event_mt);
  }

  case N_P:
    // (n,p) to excited states
    return event_mt >= N_P0 && event_mt <= N_PC;

  case N_D:
    // (n,d) to excited states
    return event_mt >= N_D0 && event_mt <= N_DC;

  case N_T:
    // (n,t) to excited states
    return event_mt >= N_T0 && event_mt <= N_TC;

  case N_3HE:
    // (n,3He) to excited states
    return event_mt >= N_3HE0 && event_mt <= N_3HEC;

  case N_A:
    // (n,alpha) to excited states
    return event_mt >= N_A0 && event_mt <= N_AC;

  case 501:
    return event_mt == 502 || event_mt == 504 || mt_matches(event_mt, 516) ||
           mt_matches(event_mt, 522);

  case PAIR_PROD:
    return event_mt == PAIR_PROD_ELEC || event_mt == PAIR_PROD_NUC;

  case PHOTOELECTRIC:
    return event_mt >= 534 && event_mt < 573;

  default:
    return false;
  }
}

unique_ptr<Function1D> read_function(hid_t group, const char* name)
{
  hid_t obj_id = open_object(group, name);
  std::string func_type;
  read_attribute(obj_id, "type", func_type);
  unique_ptr<Function1D> func;
  if (func_type == "Tabulated1D") {
    func = make_unique<Tabulated1D>(obj_id);
  } else if (func_type == "Polynomial") {
    func = make_unique<Polynomial>(obj_id);
  } else if (func_type == "CoherentElastic") {
    func = make_unique<CoherentElasticXS>(obj_id);
  } else if (func_type == "IncoherentElastic") {
    func = make_unique<IncoherentElasticXS>(obj_id);
  } else if (func_type == "Sum") {
    func = make_unique<Sum1D>(obj_id);
  } else {
    throw std::runtime_error {"Unknown function type " + func_type +
                              " for dataset " + object_name(obj_id)};
  }
  close_object(obj_id);
  return func;
}

//==============================================================================
// Polynomial implementation
//==============================================================================

Polynomial::Polynomial(hid_t dset)
{
  // Read coefficients into a vector
  read_dataset(dset, coef_);
}

double Polynomial::operator()(double x) const
{
  // Use Horner's rule to evaluate polynomial. Note that coefficients are
  // ordered in increasing powers of x.
  double y = 0.0;
  for (auto c = coef_.crbegin(); c != coef_.crend(); ++c) {
    y = y * x + *c;
  }
  return y;
}

//==============================================================================
// Tabulated1D implementation
//==============================================================================

Tabulated1D::Tabulated1D(hid_t dset)
{
  read_attribute(dset, "breakpoints", nbt_);
  n_regions_ = nbt_.size();

  // Change 1-indexing to 0-indexing
  for (auto& b : nbt_)
    --b;

  vector<int> int_temp;
  read_attribute(dset, "interpolation", int_temp);

  // Convert vector of ints into Interpolation
  for (const auto i : int_temp)
    int_.push_back(int2interp(i));

  tensor::Tensor<double> arr;
  read_dataset(dset, arr);

  tensor::View<double> xs = arr.slice(0);
  tensor::View<double> ys = arr.slice(1);

  std::copy(xs.begin(), xs.end(), std::back_inserter(x_));
  std::copy(ys.begin(), ys.end(), std::back_inserter(y_));
  n_pairs_ = x_.size();
}

double Tabulated1D::operator()(double x) const
{
  // find which bin the abscissa is in -- if the abscissa is outside the
  // tabulated range, the first or last point is chosen, i.e. no interpolation
  // is done outside the energy range
  int i;
  if (x < x_[0]) {
    return y_[0];
  } else if (x > x_[n_pairs_ - 1]) {
    return y_[n_pairs_ - 1];
  } else {
    i = lower_bound_index(x_.begin(), x_.end(), x);
  }

  // determine interpolation scheme
  Interpolation interp;
  if (n_regions_ == 0) {
    interp = Interpolation::lin_lin;
  } else {
    interp = int_[0];
    for (int j = 0; j < n_regions_; ++j) {
      if (i < nbt_[j]) {
        interp = int_[j];
        break;
      }
    }
  }

  // handle special case of histogram interpolation
  if (interp == Interpolation::histogram)
    return y_[i];

  // determine bounding values
  double x0 = x_[i];
  double x1 = x_[i + 1];
  double y0 = y_[i];
  double y1 = y_[i + 1];

  // determine interpolation factor and interpolated value
  double r;
  switch (interp) {
  case Interpolation::lin_lin:
    r = (x - x0) / (x1 - x0);
    return y0 + r * (y1 - y0);
  case Interpolation::lin_log:
    r = log(x / x0) / log(x1 / x0);
    return y0 + r * (y1 - y0);
  case Interpolation::log_lin:
    r = (x - x0) / (x1 - x0);
    return y0 * exp(r * log(y1 / y0));
  case Interpolation::log_log:
    r = log(x / x0) / log(x1 / x0);
    return y0 * exp(r * log(y1 / y0));
  default:
    throw std::runtime_error {"Invalid interpolation scheme."};
  }
}

//==============================================================================
// CoherentElasticXS implementation
//==============================================================================

CoherentElasticXS::CoherentElasticXS(hid_t dset)
{
  // Read 2D array from dataset
  tensor::Tensor<double> arr;
  read_dataset(dset, arr);

  // Get views for Bragg edges and structure factors
  tensor::View<double> E = arr.slice(0);
  tensor::View<double> s = arr.slice(1);

  // Copy Bragg edges and partial sums of structure factors
  std::copy(E.begin(), E.end(), std::back_inserter(bragg_edges_));
  std::copy(s.begin(), s.end(), std::back_inserter(factors_));
}

double CoherentElasticXS::operator()(double E) const
{
  if (E < bragg_edges_[0]) {
    // If energy is below that of the lowest Bragg peak, the elastic cross
    // section will be zero
    return 0.0;
  } else {
    auto i_grid =
      lower_bound_index(bragg_edges_.begin(), bragg_edges_.end(), E);
    return factors_[i_grid] / E;
  }
}

//==============================================================================
// IncoherentElasticXS implementation
//==============================================================================

IncoherentElasticXS::IncoherentElasticXS(hid_t dset)
{
  array<double, 2> tmp;
  read_dataset(dset, nullptr, tmp);
  bound_xs_ = tmp[0];
  debye_waller_ = tmp[1];
}

double IncoherentElasticXS::operator()(double E) const
{
  // Determine cross section using ENDF-102, Eq. (7.5)
  double W = debye_waller_;
  return bound_xs_ / 2.0 * ((1 - std::exp(-4.0 * E * W)) / (2.0 * E * W));
}

//==============================================================================
// Sum1D implementation
//==============================================================================

Sum1D::Sum1D(hid_t group)
{
  // Get number of functions
  int n;
  read_attribute(group, "n", n);

  // Get each function
  for (int i = 0; i < n; ++i) {
    auto dset_name = fmt::format("func_{}", i + 1);
    functions_.push_back(read_function(group, dset_name.c_str()));
  }
}

double Sum1D::operator()(double x) const
{
  double result = 0.0;
  for (auto& func : functions_) {
    result += (*func)(x);
  }
  return result;
}

} // namespace openmc
