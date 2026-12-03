// -*- mode: C++; c-indent-level: 4; c-basic-offset: 4; indent-tabs-mode: nil; -*-

// we only include RcppArmadillo.h which pulls Rcpp.h in for us
// #include "RcppArmadillo.h"

// via the depends attribute we tell Rcpp to create hooks for
// RcppArmadillo so that the build process will know what to do
//
// [[Rcpp::depends(RcppArmadillo)]]

// include functions to construct permutations
#include "HelpFunctions.h"
#include "ExactGeometry.h"
using robslopes_exact::Geometry;
using robslopes_exact::Slope;

//////////////////////
// Count inversions //
//////////////////////

void merge_TS(arma::uvec& y, arma::uword left, arma::uword middle, arma::uword right, arma::uword& invCount)
{
  // c is number of inversions
  arma::uword i, j, k;
  const arma::uword n1 = middle - left + 1;
  const arma::uword n2 = right - middle;
  
  arma::uvec Left = y.subvec(left, left + n1 - 1);
  arma::uvec Right = y.subvec(middle + 1, middle + n2);
  
  
  i = 0, j = 0, k = left;
  while (i < n1 && j < n2)
  {
    if (Left(i) <= Right(j))
    {
      y(k++) = Left(i++);
    }
    else
    {//copy from the right an increase inversion count
      invCount+= n1 - i;
      y(k++) = Right(j++);
    }
  }
  
  while (i < n1)
  {
    y(k++) = Left(i++);
  }
  
  while (j < n2)
  {
    y(k++) = Right(j++);
  }
}


void mergeSort_TS(arma::uvec& y, arma::uword left, arma::uword right, arma::uword& invCount)
{
  // assumes y is an vector of distinct integers 0, 1, ... n-1 without gaps
  // 
  if (left < right)
  {
    arma::uword middle = left + (right - left) / 2;
    mergeSort_TS(y, left, middle, invCount);
    mergeSort_TS(y, middle + 1, right, invCount);
    merge_TS(y, left, middle, right, invCount);
  }
}


arma::uword countInversions(arma::uvec y)
{
  // calculate number of inversions in vector y
  // y is assumed to contain distinct integers from 1 to n without gaps
  // algorithm uses a modification of merge sort
  
  int n = y.size();
  if (n < 2) return 0;
  arma::uword result = 0;
  mergeSort_TS(y, 0, n - 1, result);
  return(result);
}




//////////////////////////////////
// Sample intersection abscissa //
//////////////////////////////////

// The merge-sort inversion sampler is unchanged; index positions and exact
// sampled slopes have separate storage instead of sharing a double vector.
void merge2_TS(arma::uvec& y, arma::uword left, arma::uword middle, arma::uword right,
               const arma::uvec& sampleInds, std::vector<Slope>& samples,
               const Geometry& geometry, arma::uword& invCount,
               arma::uword& sampleIndex, const arma::uvec& valToline)
{
    const arma::uword n1 = middle - left + 1, n2 = right - middle;
    arma::uvec Left = y.subvec(left, left + n1 - 1);
    arma::uvec Right = y.subvec(middle + 1, middle + n2);
    arma::uword i = 0, j = 0, k = left;
    while (i < n1 && j < n2) {
        if (Left(i) <= Right(j)) y(k++) = Left(i++);
        else {
            arma::uword newCount = invCount + n1 - i;
            while (sampleIndex < samples.size() && sampleInds(sampleIndex) < newCount) {
                arma::uword itemp = i + sampleInds(sampleIndex) - invCount;
                samples[sampleIndex++] = geometry.slope(valToline(Right(j)), valToline(Left(itemp)));
            }
            invCount = newCount;
            y(k++) = Right(j++);
        }
    }
    while (i < n1) y(k++) = Left(i++);
    while (j < n2) y(k++) = Right(j++);
}

void mergeSort2_TS(arma::uvec& y, arma::uword left, arma::uword right,
                   const arma::uvec& sampleInds, std::vector<Slope>& samples,
                   const Geometry& geometry, arma::uword& invCount,
                   arma::uword& sampleIndex, const arma::uvec& valToline)
{
    if (left < right) {
        arma::uword middle = left + (right - left) / 2;
        mergeSort2_TS(y, left, middle, sampleInds, samples, geometry, invCount, sampleIndex, valToline);
        mergeSort2_TS(y, middle + 1, right, sampleInds, samples, geometry, invCount, sampleIndex, valToline);
        merge2_TS(y, left, middle, right, sampleInds, samples, geometry, invCount, sampleIndex, valToline);
    }
}

std::vector<Slope> sampleIA(arma::uvec y, const arma::uvec& sampleInds,
                            const Geometry& geometry, const arma::uvec& valToline,
                            arma::uword population)
{
    std::vector<Slope> samples(sampleInds.size());
    arma::uword invCount = 0, sampleIndex = 0;
    if (y.size() > 1)
        mergeSort2_TS(y, 0, y.size() - 1, sampleInds, samples, geometry, invCount, sampleIndex, valToline);
    if (invCount != population || sampleIndex != samples.size())
        Rcpp::stop("intersection population does not match the sampled interval");
    std::sort(samples.begin(), samples.end());
    return samples;
}

///////////////
// Theil Sen //
///////////////

// [[Rcpp::export]]
arma::vec rcpp_TheilSen(const arma::vec X, const arma::vec Y, const bool verbose,
                        const arma::uword medind0, const arma::uword medind1)
{
    const arma::uword n = X.size(), c = 20, r = n, t = 3;
    if (n < 2 || medind0 < 1 || medind0 > n)
        Rcpp::stop("invalid data size or intercept rank");
    const Geometry geometry(X, Y);
    Slope theta_lo = Slope::infinite(-1), theta_hi = Slope::infinite(1);
    Slope selected;
    bool upper_open = false, selected_pivot = false;
    arma::uword C = countInversions(geometry.permutation(theta_lo, theta_hi, upper_open).col(0));
    arma::uword L = 0;
    if (medind1 < 1 || medind1 > C) Rcpp::stop("slope rank is outside the intersection population");
    int iterationCounter = 0;
    if (verbose) Rcpp::Rcout << "Initialization finished, starting interval contraction." << std::endl;

    while (C > c * n) {
        Rcpp::checkUserInterrupt();
        if (medind1 <= L || medind1 - L > C) Rcpp::stop("slope rank left the contraction interval");
        arma::uvec positions = arma::conv_to<arma::uvec>::from(arma::floor(arma::sort(arma::randu<arma::vec>(r)) * double(C)));
        arma::umat permutation = geometry.permutation(theta_lo, theta_hi, upper_open);
        std::vector<Slope> samples = sampleIA(permutation.col(0), positions, geometry, permutation.col(1), C);
        arma::uword k = medind1 - L;
        arma::uword k_lo = std::max(1.0, std::floor(double(k) * double(n) / double(C) - t * std::sqrt(n) / 2.0)) - 1;
        arma::uword k_hi = std::min(double(n), std::ceil(double(k) * double(n) / double(C) + t * std::sqrt(n) / 2.0)) - 1;
        Slope thetaP_lo = samples[k_lo], thetaP_hi = samples[k_hi];
        ++iterationCounter;

        if (thetaP_lo == thetaP_hi) {
            permutation = geometry.permutation(theta_lo, thetaP_lo, true);
            arma::uword below = countInversions(permutation.col(0));
            arma::uword equal = arma::sum(permutation.col(3)) / 2;
            if (below > C || equal > C - below) Rcpp::stop("invalid pivot population");
            if (k > below && k <= below + equal) {
                selected = thetaP_lo; selected_pivot = true; break;
            }
            if (k <= below) {
                theta_hi = thetaP_lo; upper_open = true; C = below;
            } else {
                theta_lo = thetaP_lo; L += below + equal; C -= below + equal;
            }
            continue;
        }

        permutation = geometry.permutation(theta_lo, thetaP_lo, false);
        arma::uword count1 = countInversions(permutation.col(0));
        permutation = geometry.permutation(thetaP_lo, thetaP_hi, true);
        arma::uword count2 = countInversions(permutation.col(0));
        arma::uword count3 = arma::sum(permutation.col(3)) / 2;
        if (count1 > C || count2 > C - count1 || count3 > C - count1 - count2)
            Rcpp::stop("invalid interval population");
        arma::uword count4 = C - count1 - count2 - count3;
        if (k <= count1) {
            theta_hi = thetaP_lo; upper_open = false; C = count1;
        } else if (k <= count1 + count2) {
            theta_lo = thetaP_lo; theta_hi = thetaP_hi; upper_open = false;
            L += count1; C = count2 + count3;
        } else if (k <= count1 + count2 + count3) {
            selected = thetaP_hi; selected_pivot = true; break;
        } else {
            theta_lo = thetaP_hi; L += count1 + count2 + count3; C = count4;
        }
        // Retry contraction rather than enumerating a still-quadratic population.
    }
    if (verbose) Rcpp::Rcout << "Interval contraction ended after " << iterationCounter << " iterations." << std::endl;
    if (!selected_pivot) {
        if (C > c * n || medind1 <= L || medind1 - L > C)
            Rcpp::stop("invalid bounded enumeration population");
        arma::uvec positions = arma::regspace<arma::uvec>(0, C - 1);
        arma::umat permutation = geometry.permutation(theta_lo, theta_hi, upper_open);
        std::vector<Slope> samples = sampleIA(permutation.col(0), positions, geometry, permutation.col(1), C);
        selected = samples[medind1 - L - 1];
        if (verbose) Rcpp::Rcout << "Enumerated " << C << " intersections (limit " << c * n << ")." << std::endl;
    } else if (verbose) Rcpp::Rcout << "Selected an exact pivot without enumeration." << std::endl;

    arma::vec result(2);
    result(1) = selected.as_double();
    arma::vec residuals = Y - result(1) * X;
    std::nth_element(residuals.begin(), residuals.begin() + medind0 - 1, residuals.end());
    result(0) = residuals(medind0 - 1);
    return result;
}

// [[Rcpp::export]]
arma::uvec rcpp_countIAs(const arma::vec X, const arma::vec Y,
                        const double theta_lo, const double theta_hi)
{
    const Geometry geometry(X, Y);
    Slope lo = Slope::boundary(theta_lo), hi = Slope::boundary(theta_hi);
    if (hi < lo) Rcpp::stop("lower slope boundary exceeds upper boundary");
    arma::uvec result(2, arma::fill::zeros);
    if (hi.infinity < 0) return result;
    arma::umat permutation = geometry.permutation(lo, hi, true);
    result(0) = lo.infinity > 0 ? 0 : countInversions(permutation.col(0));
    result(1) = arma::sum(permutation.col(3)) / 2;
    return result;
}
