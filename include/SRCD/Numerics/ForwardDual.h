/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 *
 * Copied from AIMMS at commit 908940e (solvers/include/aimms/forward_dual.hpp, with erfc from
 * material_models/radiation_damage/spatially_resolved_cluster_dynamics/model/kinetics/closure/dual_functions.hpp), the
 * SRCD part of AIMMS being public under GPL v2 (migration plan, decision:srcd-public). Converted to MoDELib: namespace
 * model::ad, class ForwardDual, no Kokkos macro; the arithmetic is unchanged. Declared in include/SRCD/COPIED_FROM_AIMMS.md.
 */

#ifndef model_ForwardDual_H_
#define model_ForwardDual_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace model
{
    /*! Forward-mode automatic differentiation for the exact Jacobian of the SRCD kinetics (manuscript sec:slow).
     *
     *  A ForwardDual<N> holds a value and its derivatives along N seed directions (N fixed at compile time);
     *  ForwardDual<ad::Dynamic> holds them in a std::vector sized at run time. Arithmetic follows the chain rule:
     *    (a + b)' = a' + b'      (a b)' = a' b + a b'      (a / b)' = (a' - (a / b) b') / b
     *    pow(a, c)' = c a^(c-1) a'      pow(a, b)' = a^b (b' log a + b a' / a)
     *    exp, expm1, log, sqrt, cbrt, abs, sin, cos, tanh, erfc
     *  Comparisons act on the value; max/min take the second argument on a tie (max(c, 0) has derivative 0 at 0).
     *  The functions live in namespace model::ad and are found by argument-dependent lookup from unqualified calls
     *  (write `using std::exp;` beside them, so that the same template code takes doubles and duals).
     *
     *    ad::jacobian(f, y, m, J)                dense Jacobian (row-major, m x n) of a function written as
     *                                            template <class T> void f(const T* y, T* out)
     *    ad::jacobianCSC(f, y, m, colPtr, ...)   CSC values on a given pattern, one seed per colour of a greedy
     *                                            Curtis-Powell-Reid colouring (the values equal the dense ones)
     */
    namespace ad
    {
        constexpr int Dynamic = -1;

        namespace detail
        {
            template <int N>
            struct Storage
            {
                std::array<double, N> d{};
                explicit Storage(std::size_t = N) {}
                std::size_t size() const { return N; }
                double& operator[](std::size_t i) { return d[i]; }
                double operator[](std::size_t i) const { return d[i]; }
            };

            template <>
            struct Storage<Dynamic>
            {
                std::vector<double> d;
                explicit Storage(std::size_t n = 0) : d(n, 0.0) {}
                std::size_t size() const { return d.size(); }
                double& operator[](std::size_t i) { return d[i]; }
                double operator[](std::size_t i) const { return d[i]; }
            };
        }

        template <int N = Dynamic>
        class ForwardDual
        {
        public:
            double v = 0.0;
            detail::Storage<N> d;

            ForwardDual() : d(N == Dynamic ? 0 : static_cast<std::size_t>(N)) {}
            ForwardDual(double value) : v(value), d(N == Dynamic ? 0 : static_cast<std::size_t>(N)) {}  // implicit
            ForwardDual(double value, std::size_t seeds) : v(value), d(seeds) {}

            //! The variable `index` of `seeds` directions: derivative 1 along `index`.
            static ForwardDual variable(double value, std::size_t index, std::size_t seeds = (N == Dynamic ? 0 : N))
            {
                ForwardDual x(value, seeds);
                x.d[index] = 1.0;
                return x;
            }
            std::size_t seeds() const { return d.size(); }
            double value() const { return v; }
            double derivative(std::size_t i) const { return i < d.size() ? d[i] : 0.0; }

            ForwardDual& operator+=(const ForwardDual& b) { return *this = *this + b; }
            ForwardDual& operator-=(const ForwardDual& b) { return *this = *this - b; }
            ForwardDual& operator*=(const ForwardDual& b) { return *this = *this * b; }
            ForwardDual& operator/=(const ForwardDual& b) { return *this = *this / b; }
        };

        namespace detail
        {
            template <int N>
            std::size_t seedsOf(const ForwardDual<N>& a, const ForwardDual<N>& b)
            {
                if constexpr (N == Dynamic)
                {
                    if (a.seeds() && b.seeds() && a.seeds() != b.seeds())
                    {
                        throw std::invalid_argument("ad::ForwardDual: duals with different numbers of seed directions");
                    }
                    return std::max(a.seeds(), b.seeds());
                }
                else
                {
                    return static_cast<std::size_t>(N);
                }
            }

            //! r.d[i] = ca * a.d[i] + cb * b.d[i], treating a missing (constant) derivative as 0.
            template <int N>
            ForwardDual<N> combine(double value, double ca, const ForwardDual<N>& a, double cb, const ForwardDual<N>& b)
            {
                const std::size_t n = seedsOf(a, b);
                ForwardDual<N> r(value, n);
                for (std::size_t i = 0; i < n; ++i) r.d[i] = ca * a.derivative(i) + cb * b.derivative(i);
                return r;
            }

            template <int N>
            ForwardDual<N> chain(double value, double slope, const ForwardDual<N>& a)
            {
                ForwardDual<N> r(value, a.seeds());
                for (std::size_t i = 0; i < a.seeds(); ++i) r.d[i] = slope * a.d[i];
                return r;
            }
        }

        template <int N> ForwardDual<N> operator+(const ForwardDual<N>& a) { return a; }
        template <int N> ForwardDual<N> operator-(const ForwardDual<N>& a) { return detail::chain(-a.v, -1.0, a); }

        template <int N> ForwardDual<N> operator+(const ForwardDual<N>& a, const ForwardDual<N>& b)
        {
            const std::size_t n = detail::seedsOf(a, b);
            ForwardDual<N> r(a.v + b.v, n);
            for (std::size_t i = 0; i < n; ++i) r.d[i] = a.derivative(i) + b.derivative(i);
            return r;
        }
        template <int N> ForwardDual<N> operator-(const ForwardDual<N>& a, const ForwardDual<N>& b)
        {
            const std::size_t n = detail::seedsOf(a, b);
            ForwardDual<N> r(a.v - b.v, n);
            for (std::size_t i = 0; i < n; ++i) r.d[i] = a.derivative(i) - b.derivative(i);
            return r;
        }
        template <int N> ForwardDual<N> operator*(const ForwardDual<N>& a, const ForwardDual<N>& b)
        {
            const std::size_t n = detail::seedsOf(a, b);
            ForwardDual<N> r(a.v * b.v, n);
            for (std::size_t i = 0; i < n; ++i) r.d[i] = a.derivative(i) * b.v + a.v * b.derivative(i);
            return r;
        }
        template <int N> ForwardDual<N> operator/(const ForwardDual<N>& a, const ForwardDual<N>& b)
        {
            const std::size_t n = detail::seedsOf(a, b);
            const double q = a.v / b.v;
            ForwardDual<N> r(q, n);
            for (std::size_t i = 0; i < n; ++i) r.d[i] = (a.derivative(i) - q * b.derivative(i)) / b.v;
            return r;
        }
        template <int N> ForwardDual<N> operator+(const ForwardDual<N>& a, double b) { return a + ForwardDual<N>(b); }
        template <int N> ForwardDual<N> operator+(double a, const ForwardDual<N>& b) { return ForwardDual<N>(a) + b; }
        template <int N> ForwardDual<N> operator-(const ForwardDual<N>& a, double b) { return a - ForwardDual<N>(b); }
        template <int N> ForwardDual<N> operator-(double a, const ForwardDual<N>& b) { return ForwardDual<N>(a) - b; }
        template <int N> ForwardDual<N> operator*(const ForwardDual<N>& a, double b) { return detail::chain(a.v * b, b, a); }
        template <int N> ForwardDual<N> operator*(double a, const ForwardDual<N>& b) { return detail::chain(a * b.v, a, b); }
        template <int N> ForwardDual<N> operator/(const ForwardDual<N>& a, double b) { return detail::chain(a.v / b, 1.0 / b, a); }
        template <int N> ForwardDual<N> operator/(double a, const ForwardDual<N>& b) { return ForwardDual<N>(a) / b; }

        // Comparisons on the value.
        template <int N> bool operator<(const ForwardDual<N>& a, const ForwardDual<N>& b) { return a.v < b.v; }
        template <int N> bool operator<=(const ForwardDual<N>& a, const ForwardDual<N>& b) { return a.v <= b.v; }
        template <int N> bool operator>(const ForwardDual<N>& a, const ForwardDual<N>& b) { return a.v > b.v; }
        template <int N> bool operator>=(const ForwardDual<N>& a, const ForwardDual<N>& b) { return a.v >= b.v; }
        template <int N> bool operator==(const ForwardDual<N>& a, const ForwardDual<N>& b) { return a.v == b.v; }
        template <int N> bool operator!=(const ForwardDual<N>& a, const ForwardDual<N>& b) { return a.v != b.v; }
        template <int N> bool operator<(const ForwardDual<N>& a, double b) { return a.v < b; }
        template <int N> bool operator>(const ForwardDual<N>& a, double b) { return a.v > b; }
        template <int N> bool operator<=(const ForwardDual<N>& a, double b) { return a.v <= b; }
        template <int N> bool operator>=(const ForwardDual<N>& a, double b) { return a.v >= b; }

        template <int N> ForwardDual<N> exp(const ForwardDual<N>& a) { const double e = std::exp(a.v); return detail::chain(e, e, a); }
        template <int N> ForwardDual<N> log(const ForwardDual<N>& a) { return detail::chain(std::log(a.v), 1.0 / a.v, a); }
        //! exp(a) - 1 without the cancellation at small a
        template <int N> ForwardDual<N> expm1(const ForwardDual<N>& a) { return detail::chain(std::expm1(a.v), std::exp(a.v), a); }
        template <int N> ForwardDual<N> sqrt(const ForwardDual<N>& a)
        {
            const double s = std::sqrt(a.v);
            ForwardDual<N> r(s, a.seeds());
            for (std::size_t i = 0; i < a.seeds(); ++i) r.d[i] = a.d[i] / (2.0 * s);
            return r;
        }
        template <int N> ForwardDual<N> cbrt(const ForwardDual<N>& a)
        {
            const double c = std::cbrt(a.v);
            ForwardDual<N> r(c, a.seeds());
            for (std::size_t i = 0; i < a.seeds(); ++i) r.d[i] = a.d[i] / (3.0 * c * c);
            return r;
        }
        template <int N> ForwardDual<N> abs(const ForwardDual<N>& a)
        {
            return detail::chain(std::abs(a.v), a.v > 0.0 ? 1.0 : (a.v < 0.0 ? -1.0 : 0.0), a);
        }
        template <int N> ForwardDual<N> sin(const ForwardDual<N>& a) { return detail::chain(std::sin(a.v), std::cos(a.v), a); }
        template <int N> ForwardDual<N> cos(const ForwardDual<N>& a) { return detail::chain(std::cos(a.v), -std::sin(a.v), a); }
        template <int N> ForwardDual<N> tanh(const ForwardDual<N>& a)
        {
            const double t = std::tanh(a.v);
            return detail::chain(t, 1.0 - t * t, a);
        }
        //! erfc(a)' = -(2 / sqrt(pi)) exp(-a^2) a' (the threshold function of manuscript eq:gate)
        template <int N> ForwardDual<N> erfc(const ForwardDual<N>& a)
        {
            constexpr double twoOverSqrtPi = 1.12837916709551257390;
            return detail::chain(std::erfc(a.v), -twoOverSqrtPi * std::exp(-a.v * a.v), a);
        }
        template <int N> ForwardDual<N> pow(const ForwardDual<N>& a, double c)
        {
            if (c == 0.0) return ForwardDual<N>(1.0, a.seeds());
            return detail::chain(std::pow(a.v, c), c * std::pow(a.v, c - 1.0), a);
        }
        template <int N> ForwardDual<N> pow(const ForwardDual<N>& a, const ForwardDual<N>& b)
        {
            const double p = std::pow(a.v, b.v);
            const double da = (b.v == 0.0) ? 0.0 : b.v * std::pow(a.v, b.v - 1.0);
            const double db = (p == 0.0) ? 0.0 : p * std::log(a.v > 0.0 ? a.v : 1.0);
            return detail::combine(p, da, a, db, b);
        }
        template <int N> ForwardDual<N> pow(double a, const ForwardDual<N>& b) { return pow(ForwardDual<N>(a), b); }
        template <int N> ForwardDual<N> max(const ForwardDual<N>& a, const ForwardDual<N>& b) { return a.v > b.v ? a : b; }
        template <int N> ForwardDual<N> min(const ForwardDual<N>& a, const ForwardDual<N>& b) { return a.v < b.v ? a : b; }
        template <int N> ForwardDual<N> max(const ForwardDual<N>& a, double b) { return a.v > b ? a : ForwardDual<N>(b, a.seeds()); }
        template <int N> ForwardDual<N> min(const ForwardDual<N>& a, double b) { return a.v < b ? a : ForwardDual<N>(b, a.seeds()); }

        //! The value of a double or of a dual, for code templated on the scalar.
        inline double valueOf(const double& a) { return a; }
        template <int N> double valueOf(const ForwardDual<N>& a) { return a.v; }

        // ── Jacobians ────────────────────────────────────────────────────────────────

        //! The dense Jacobian (row-major, m x n) of f at y, where f is callable as f(const ForwardDual<>* y, ForwardDual<>* out).
        template <class F>
        void jacobian(F&& f, const std::vector<double>& y, std::size_t m, std::vector<double>& J)
        {
            const std::size_t n = y.size();
            std::vector<ForwardDual<Dynamic>> x(n), out(m, ForwardDual<Dynamic>(0.0, n));
            for (std::size_t j = 0; j < n; ++j) x[j] = ForwardDual<Dynamic>::variable(y[j], j, n);
            f(x.data(), out.data());
            J.assign(m * n, 0.0);
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t j = 0; j < n; ++j) J[i * n + j] = out[i].derivative(j);
        }

        //! A greedy Curtis-Powell-Reid colouring of a CSC pattern (n columns): columns in order of decreasing count of
        //! nonzeros (ties by index), each the smallest colour no column sharing a row has. Returns the colours.
        inline std::vector<int> colorColumns(std::size_t m, const std::vector<int64_t>& colPtr,
                                             const std::vector<int64_t>& rowIdx)
        {
            const std::size_t n = colPtr.size() - 1;
            std::vector<std::vector<std::size_t>> rowsOf(m);
            for (std::size_t j = 0; j < n; ++j)
                for (int64_t k = colPtr[j]; k < colPtr[j + 1]; ++k) rowsOf[static_cast<std::size_t>(rowIdx[k])].push_back(j);
            std::vector<std::size_t> order(n);
            for (std::size_t j = 0; j < n; ++j) order[j] = j;
            std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
                return (colPtr[a + 1] - colPtr[a]) > (colPtr[b + 1] - colPtr[b]);
            });
            std::vector<int> colors(n, -1);
            for (std::size_t j : order)
            {
                std::vector<char> used;
                for (int64_t k = colPtr[j]; k < colPtr[j + 1]; ++k)
                    for (std::size_t other : rowsOf[static_cast<std::size_t>(rowIdx[k])])
                    {
                        const int c = colors[other];
                        if (c >= 0)
                        {
                            if (static_cast<std::size_t>(c) >= used.size()) used.resize(static_cast<std::size_t>(c) + 1, 0);
                            used[static_cast<std::size_t>(c)] = 1;
                        }
                    }
                int c = 0;
                while (static_cast<std::size_t>(c) < used.size() && used[static_cast<std::size_t>(c)]) ++c;
                colors[j] = c;
            }
            return colors;
        }

        //! The values (in pattern order) of the Jacobian of f at y on a CSC pattern, one seed per colour.
        template <class F>
        void jacobianCSC(F&& f, const std::vector<double>& y, std::size_t m, const std::vector<int64_t>& colPtr,
                         const std::vector<int64_t>& rowIdx, std::vector<double>& values)
        {
            const std::size_t n = y.size();
            const std::vector<int> colors = colorColumns(m, colPtr, rowIdx);
            const std::size_t nColors = colors.empty() ? 0 : static_cast<std::size_t>(*std::max_element(colors.begin(), colors.end()) + 1);
            std::vector<ForwardDual<Dynamic>> x(n), out(m, ForwardDual<Dynamic>(0.0, nColors));
            for (std::size_t j = 0; j < n; ++j) x[j] = ForwardDual<Dynamic>::variable(y[j], static_cast<std::size_t>(colors[j]), nColors);
            f(x.data(), out.data());
            values.assign(static_cast<std::size_t>(colPtr[n]), 0.0);
            for (std::size_t j = 0; j < n; ++j)
                for (int64_t k = colPtr[j]; k < colPtr[j + 1]; ++k)
                    values[static_cast<std::size_t>(k)] = out[static_cast<std::size_t>(rowIdx[k])].derivative(static_cast<std::size_t>(colors[j]));
        }
    }
}
#endif
