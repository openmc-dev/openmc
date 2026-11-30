#include "openmc/random_dist.h"

#include <cmath>
#include <cstdlib>
#include <string>

#include "openmc/constants.h"
#include "openmc/random_lcg.h"

namespace openmc {

namespace {

enum class WattMethod {
  DEFAULT,
  BOOSTED_MAXWELLIAN,
  CANDIDATE_REJECTION,
  SHIFTED_NORMAL
};

// 初回呼び出し時に1回だけ環境変数 OPENMC_WATT_METHOD を読み込む
WattMethod get_watt_method()
{
  static const WattMethod method = []() {
    const char* env = std::getenv("OPENMC_WATT_METHOD");
    if (!env) return WattMethod::DEFAULT;
    std::string val(env);
    if (val == "boosted_maxwellian") return WattMethod::BOOSTED_MAXWELLIAN;
    if (val == "candidate_rejection") return WattMethod::CANDIDATE_REJECTION;
    if (val == "shifted_normal") return WattMethod::SHIFTED_NORMAL;
    return WattMethod::DEFAULT;
  }();
  return method;
}

// =========================================================================
// 1. Boosted Maxwellian Direct Method (HW4の実装をここに記述)
// =========================================================================
double watt_boosted_maxwellian(double a, double b, uint64_t* seed)
{
  // TODO: HW4で導出したBoosted Maxwellianのコードをここに移植
  // ヒント: 同ファイル内の maxwell_spectrum(T, seed) や prn(seed) がそのまま使えます
  double w = maxwell_spectrum(a, seed);
  return w + 0.25 * a * a * b +
         uniform_distribution(-1., 1., seed) * std::sqrt(a * a * b * w);
}

// =========================================================================
// 2. Candidate Rejection Algorithm (HW4の実装をここに記述)
// =========================================================================
double watt_candidate_rejection(double a, double b, uint64_t* seed)
{
  // TODO: HW4で導出したCandidate Rejectionのループをここに移植
  while (true) {
    double xi1 = prn(seed);
    double xi2 = prn(seed);
    // 棄却条件を記述...
    return a; // 仮の戻り値
  }
}

// =========================================================================
// 3. Novel Shifted-Normal Algorithm (HW4の実装をここに記述)
// =========================================================================
double watt_shifted_normal(double a, double b, uint64_t* seed)
{
  // TODO: HW4で導出したShifted-Normalのパラメータと棄却ループをここに移植
  // ヒント: 同ファイル内の normal_variate(mean, std_dev, seed) がそのまま使えます
  double ab = a * b;
  double mu = a * (1.0 + 0.5 * ab);
  double sigma = a * std::sqrt(1.0 + ab);

  while (true) {
    double E = normal_variate(mu, sigma, seed);
    if (E <= 0.0) continue;

    // ターゲット分布と正規包絡線の比率計算...
    // if (prn(seed) < accept_prob) return E;
    return E; // 仮の戻り値
  }
}

} // namespace

double uniform_distribution(double a, double b, uint64_t* seed)
{
  return a + (b - a) * prn(seed);
}

int64_t uniform_int_distribution(int64_t a, int64_t b, uint64_t* seed)
{
  return a + static_cast<int64_t>(prn(seed) * (b - a + 1));
}

double maxwell_spectrum(double T, uint64_t* seed)
{
  // Set the random numbers
  double r1 = prn(seed);
  double r2 = prn(seed);
  double r3 = prn(seed);

  // determine cosine of pi/2*r
  double c = std::cos(PI / 2. * r3);

  // Determine outgoing energy
  return -T * (std::log(r1) + std::log(r2) * c * c);
}

double watt_spectrum(double a, double b, uint64_t* seed)
{
  switch (get_watt_method()) {
    case WattMethod::BOOSTED_MAXWELLIAN:
      return watt_boosted_maxwellian(a, b, seed);
    case WattMethod::CANDIDATE_REJECTION:
      return watt_candidate_rejection(a, b, seed);
    case WattMethod::SHIFTED_NORMAL:
      return watt_shifted_normal(a, b, seed);
    case WattMethod::DEFAULT:
    default: {
      double w = maxwell_spectrum(a, seed);
      return w + 0.25 * a * a * b +
             uniform_distribution(-1., 1., seed) * std::sqrt(a * a * b * w);
    }
  }
}

double normal_variate(double mean, double standard_deviation, uint64_t* seed)
{
  // Sample a normal variate using Marsaglia's polar method
  double x, y, r2;
  do {
    x = uniform_distribution(-1., 1., seed);
    y = uniform_distribution(-1., 1., seed);
    r2 = x * x + y * y;
  } while (r2 > 1 || r2 == 0);
  double z = std::sqrt(-2.0 * std::log(r2) / r2);
  return mean + standard_deviation * z * x;
}

} // namespace openmc