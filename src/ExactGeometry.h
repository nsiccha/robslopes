#ifndef ROBSLOPES_EXACT_GEOMETRY_H
#define ROBSLOPES_EXACT_GEOMETRY_H

#include "HelpFunctions.h"
#include <boost/multiprecision/cpp_int.hpp>
#include <numeric>
#include <vector>

namespace robslopes_exact {
using Rational = boost::multiprecision::cpp_rational;

// Keep sampled intersections exact until the selected slope is returned.
// A double input converts exactly to cpp_rational (binary stored value).
struct Slope {
    int infinity = 0;
    Rational value = 0;
    Slope() = default;
    explicit Slope(const Rational& x) : value(x) {}
    static Slope infinite(int sign) {
        Slope x;
        x.infinity = sign;
        return x;
    }
    static Slope boundary(double x) {
        if (std::isnan(x)) Rcpp::stop("slope boundary must not be NaN");
        return std::isfinite(x) ? Slope(Rational(x)) : infinite(x < 0 ? -1 : 1);
    }
    double as_double() const {
        return infinity ? infinity * arma::datum::inf : value.convert_to<double>();
    }
};
inline bool operator<(const Slope& a, const Slope& b) {
    return a.infinity != b.infinity ? a.infinity < b.infinity :
        a.infinity == 0 && a.value < b.value;
}
inline bool operator==(const Slope& a, const Slope& b) {
    return a.infinity == b.infinity && (a.infinity || a.value == b.value);
}

struct Geometry {
    std::vector<Rational> x, y;
    Geometry(const arma::vec& X, const arma::vec& Y) {
        if (X.size() != Y.size()) Rcpp::stop("x and y should have the same length");
        x.reserve(X.size()); y.reserve(Y.size());
        for (arma::uword i = 0; i < X.size(); ++i) {
            if (!std::isfinite(X(i)) || !std::isfinite(Y(i)))
                Rcpp::stop("rank selection requires finite coordinates");
            x.emplace_back(X(i)); y.emplace_back(Y(i));
        }
    }
    Slope slope(arma::uword i, arma::uword j) const {
        return x[i] == x[j] ? Slope::infinite(1) :
            Slope(Rational((y[j] - y[i]) / (x[j] - x[i])));
    }

    // The existing dual-line permutation/count algorithm, with exact keys.
    // It represents (lo, hi] or (lo, hi), with equality counts in column 3.
    arma::umat permutation(const Slope& lo, const Slope& hi, bool open) const {
        const arma::uword n = x.size();
        std::vector<Rational> lower(n), upper(n), lower_tie(n), upper_tie(n);
        arma::uvec order_lo(n), order_hi(n), rank_lo(n);
        for (arma::uword i = 0; i < n; ++i) {
            order_lo(i) = order_hi(i) = i;
            if (lo.infinity) { lower[i] = -x[i]; lower_tie[i] = -y[i]; }
            else { lower[i] = x[i] * lo.value - y[i]; lower_tie[i] = x[i]; }
            if (hi.infinity) { upper[i] = x[i]; upper_tie[i] = open ? -y[i] : y[i]; }
            else { upper[i] = x[i] * hi.value - y[i]; upper_tie[i] = open ? -x[i] : x[i]; }
        }
        auto order = [](arma::uvec& indices, const std::vector<Rational>& keys,
                        const std::vector<Rational>& ties) {
            std::stable_sort(indices.begin(), indices.end(), [&](arma::uword i, arma::uword j) {
                return keys[i] < keys[j] || (keys[i] == keys[j] && ties[i] < ties[j]);
            });
        };
        order(order_lo, lower, lower_tie);
        order(order_hi, upper, upper_tie);
        for (arma::uword i = 0; i < n; ++i) rank_lo(order_lo(i)) = i;
        arma::umat result(n, open ? 4 : 3, arma::fill::zeros);
        result.col(0) = rank_lo(order_hi);
        result.col(1) = order_lo;
        result.col(2) = rank_lo;
        if (open) {
            for (arma::uword begin = 0; begin < n;) {
                arma::uword end = begin + 1;
                while (end < n && upper[order_hi(end)] == upper[order_hi(begin)]) ++end;
                for (arma::uword first = begin; first < end;) {
                    arma::uword last = first + 1;
                    while (last < end && upper_tie[order_hi(last)] == upper_tie[order_hi(first)]) ++last;
                    // Coincident lines do not contribute an intersection.
                    for (arma::uword i = first; i < last; ++i)
                        result(order_hi(i), 3) = (end - begin) - (last - first);
                    first = last;
                }
                begin = end;
            }
        }
        return result;
    }
};
}
#endif
