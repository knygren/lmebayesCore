// Row-group partition used by the local block ING sampler.
// Copied from glmbayesCore group_utils.cpp (normalize_group_cpp only).

#include "RcppArmadillo.h"
#include "simfuncs_groups.h"
#include <algorithm>
#include <string>
#include <vector>

namespace glmbayes {
namespace sim {
namespace group {

namespace {

using Rcpp::CharacterVector;
using Rcpp::IntegerVector;
using Rcpp::List;

List split_factor_rows(const IntegerVector& block, int l2) {
  CharacterVector lev = block.attr("levels");
  const int k = lev.size();
  List rows(k);
  IntegerVector counts(k, 0);
  for (int i = 0; i < l2; ++i) {
    counts[block[i] - 1]++;
  }
  for (int j = 0; j < k; ++j) {
    rows[j] = IntegerVector(counts[j]);
  }
  IntegerVector pos(k, 0);
  for (int i = 0; i < l2; ++i) {
    const int j = block[i] - 1;
    IntegerVector r = rows[j];
    r[pos[j]++] = i + 1;
    rows[j] = r;
  }
  IntegerVector l2_blocks(k);
  IntegerVector starts(k);
  int cum = 0;
  for (int j = 0; j < k; ++j) {
    l2_blocks[j] = counts[j];
    starts[j] = cum + 1;
    cum += counts[j];
  }
  return List::create(
    Rcpp::Named("k") = k,
    Rcpp::Named("ids") = lev,
    Rcpp::Named("l2_blocks") = l2_blocks,
    Rcpp::Named("starts") = starts,
    Rcpp::Named("rows") = rows
  );
}

} // anonymous namespace

List normalize_group_cpp(SEXP group_sexp, int l2) {
  if (l2 < 1) {
    Rcpp::stop("'l2' must be a positive integer (length of y).");
  }

  if (Rf_isNewList(group_sexp)) {
    List group_list(group_sexp);
    if (group_list.size() < 1) {
      Rcpp::stop("'group' list must have at least one element.");
    }
    const int k = group_list.size();
    List rows(k);
    std::vector<int> all_idx;
    all_idx.reserve(l2);
    for (int j = 0; j < k; ++j) {
      IntegerVector idx = group_list[j];
      std::vector<int> seen;
      IntegerVector rv;
      for (int i = 0; i < idx.size(); ++i) {
        const int r = idx[i];
        if (Rcpp::IntegerVector::is_na(r) || r < 1 || r > l2) {
          Rcpp::stop("Row indices in 'group' must be integers in 1:l2.");
        }
        if (std::find(seen.begin(), seen.end(), r) != seen.end()) continue;
        seen.push_back(r);
        rv.push_back(r);
        all_idx.push_back(r);
      }
      rows[j] = rv;
    }
    std::sort(all_idx.begin(), all_idx.end());
    if (static_cast<int>(all_idx.size()) != l2) {
      Rcpp::stop("Row indices in 'group' list must be disjoint and cover 1:l2.");
    }
    for (int i = 0; i < l2; ++i) {
      if (all_idx[i] != i + 1) {
        Rcpp::stop("Row indices in 'group' list must cover exactly 1:l2.");
      }
    }
    CharacterVector ids = group_list.names();
    bool replace_ids = ids.size() != group_list.size();
    if (!replace_ids) {
      for (int j = 0; j < ids.size(); ++j) {
        if (CharacterVector::is_na(ids[j]) || Rcpp::as<std::string>(ids[j]).empty()) {
          replace_ids = true;
          break;
        }
      }
    }
    if (replace_ids) {
      ids = CharacterVector(k);
      for (int j = 0; j < k; ++j) {
        ids[j] = ("group" + std::to_string(j + 1)).c_str();
      }
    }
    IntegerVector l2_blocks(k);
    IntegerVector starts(k);
    int cum = 0;
    for (int j = 0; j < k; ++j) {
      IntegerVector r = rows[j];
      l2_blocks[j] = r.size();
      starts[j] = cum + 1;
      cum += r.size();
    }
    return List::create(
      Rcpp::Named("k") = k,
      Rcpp::Named("ids") = ids,
      Rcpp::Named("l2_blocks") = l2_blocks,
      Rcpp::Named("starts") = starts,
      Rcpp::Named("rows") = rows
    );
  }

  if (Rf_isFactor(group_sexp)) {
    IntegerVector block(group_sexp);
    if (block.size() != l2) {
      Rcpp::stop("'group' factor length must equal l2.");
    }
    return split_factor_rows(block, l2);
  }

  IntegerVector block;
  if (Rcpp::is<IntegerVector>(group_sexp)) {
    block = IntegerVector(group_sexp);
  } else if (Rcpp::is<NumericVector>(group_sexp)) {
    block = Rcpp::as<IntegerVector>(group_sexp);
  } else {
    Rcpp::stop("'group' must be a factor, integer vector, or list of row indices.");
  }

  if (block.size() == l2) {
    Rcpp::Environment base_env = Rcpp::Environment::base_env();
    Rcpp::Function factor_fun = base_env["factor"];
    SEXP fblock = factor_fun(block);
    return split_factor_rows(IntegerVector(fblock), l2);
  }

  if (block.size() >= 1 && block.size() < l2) {
    int sum = 0;
    for (int i = 0; i < block.size(); ++i) {
      if (block[i] < 1) Rcpp::stop("l2_blocks counts must be positive.");
      sum += block[i];
    }
    if (sum != l2) {
      Rcpp::stop("sum(group) must equal length(y) (%d).", l2);
    }
    const int k = block.size();
    List rows(k);
    IntegerVector l2_blocks(k);
    IntegerVector starts(k);
    int start = 1;
    CharacterVector ids(k);
    for (int j = 0; j < k; ++j) {
      const int len = block[j];
      IntegerVector r(len);
      for (int t = 0; t < len; ++t) r[t] = start + t;
      rows[j] = r;
      l2_blocks[j] = len;
      starts[j] = start;
      ids[j] = ("group" + std::to_string(j + 1)).c_str();
      start += len;
    }
    return List::create(
      Rcpp::Named("k") = k,
      Rcpp::Named("ids") = ids,
      Rcpp::Named("l2_blocks") = l2_blocks,
      Rcpp::Named("starts") = starts,
      Rcpp::Named("rows") = rows
    );
  }

  Rcpp::stop(
    "'group' must be a factor or integer vector of length l2, a list of row indices, ",
    "or an integer vector of l2_blocks counts."
  );
}

}  // namespace group
}  // namespace sim
}  // namespace glmbayes
