#include <Rcpp.h>

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>
#include <cmath>

#include "bdd.h"
#include "error.h"
#include "event.h"
#include "expression.h"
#include "expression/constant.h"
#include "expression/exponential.h"
#include "fault_tree.h"
#include "fault_tree_analysis.h"
#include "mocus.h"
#include "model.h"
#include "probability_analysis.h"
#include "settings.h"
#include "zbdd.h"
#include "importance_analysis.h"

template <class Calculator>
Rcpp::DataFrame extract_importance(
    scram::core::ProbabilityAnalyzer<Calculator>* pa) {
  scram::core::ImportanceAnalyzer<Calculator> ia(pa);
  ia.Analyze();

  const auto& imp = ia.importance();
  R_xlen_t n = imp.size();
  Rcpp::CharacterVector ev_id(n);
  Rcpp::IntegerVector occ(n);
  Rcpp::NumericVector mif(n), cif(n), dif(n), raw(n), rrw(n);

  R_xlen_t i = 0;
  for (const auto& entry : imp) {
    ev_id[i] = entry.event.id();
    occ[i]   = entry.factors.occurrence;
    mif[i]   = entry.factors.mif;
    cif[i]   = entry.factors.cif;
    dif[i]   = entry.factors.dif;
    raw[i]   = entry.factors.raw;
    rrw[i]   = entry.factors.rrw;
    ++i;
  }

  return Rcpp::DataFrame::create(
      Rcpp::Named("tag")        = ev_id,
      Rcpp::Named("occurrence") = occ,
      Rcpp::Named("MIF")        = mif,
      Rcpp::Named("CIF")        = cif,
      Rcpp::Named("DIF")        = dif,
      Rcpp::Named("RAW")        = raw,
      Rcpp::Named("RRW")        = rrw);
}


template <class Algorithm>
Rcpp::List run_scram(const scram::mef::Gate& root_gate,
                     scram::mef::MissionTime* mission_time_expr,
                     const scram::core::Settings& settings,
                     const std::string& tree_name) {
  scram::core::FaultTreeAnalyzer<Algorithm> fta(root_gate, settings);
  fta.Analyze();

  std::vector<std::string> products;
  for (const auto& product : fta.products()) {
    std::string line;
    bool first = true;
    for (const auto& literal : product) {
      if (!first) line += " * ";
      if (literal.complement) line += "!";
      line += literal.event.id();
      first = false;
    }
    products.push_back(line);
  }

  Rcpp::List result;
  result["tree_name"] = tree_name;
  result["products"]  = products;

  if (settings.probability_analysis() || settings.importance_analysis()) {
    double p_total = NA_REAL;
    switch (settings.approximation()) {
      case scram::core::Approximation::kNone: {
        scram::core::ProbabilityAnalyzer<scram::core::Bdd> pa(&fta, mission_time_expr);
        pa.Analyze();
        p_total = pa.p_total();
        if (settings.importance_analysis()) {
          result["importance"] = extract_importance(&pa);
        }
        break;
      }
      case scram::core::Approximation::kRareEvent: {
        scram::core::ProbabilityAnalyzer<scram::core::RareEventCalculator> pa(&fta, mission_time_expr);
        pa.Analyze();
        p_total = pa.p_total();
        if (settings.importance_analysis()) {
          result["importance"] = extract_importance(&pa);
        }
        break;
      }
      case scram::core::Approximation::kMcub: {
        scram::core::ProbabilityAnalyzer<scram::core::McubCalculator> pa(&fta, mission_time_expr);
        pa.Analyze();
        p_total = pa.p_total();
        if (settings.importance_analysis()) {
          result["importance"] = extract_importance(&pa);
        }
        break;
      }
    }
    if (settings.probability_analysis()) {
      result["probability"] = p_total;
    }
  }

  return result;
}


RcppExport SEXP calc_test3(SEXP chars_in, SEXP _ints_in, SEXP _nums_in,
                           SEXP _set_key, SEXP _set_val) {
  BEGIN_RCPP

  // 1. Unpack ftree2cpp flat packed vectors (exact same layout as calc_test / smoke_test)

//Rcpp::StringVector tag_v=chars_in;
Rcpp::StringVector tag_v;
tag_v = Rcpp::clone(Rcpp::StringVector(chars_in));
int df_rows = tag_v.size()-1;

//Rcpp::StringVector name[1];
//name[0]=tag_v[df_rows];
std::string tree_name = Rcpp::as<std::string>(tag_v[df_rows]);
tag_v.erase(df_rows);

Rcpp::IntegerVector ints_in=_ints_in;
Rcpp::NumericVector nums_in=_nums_in;

Rcpp::IntegerVector id_v(ints_in.begin(), std::next(ints_in.begin(), df_rows));
Rcpp::NumericVector cfr_v(nums_in.begin(), std::next(nums_in.begin(), df_rows));

Rcpp::IntegerVector type_v(ints_in.begin()+df_rows, std::next(ints_in.begin()+df_rows, df_rows));
Rcpp::NumericVector pbf_v(nums_in.begin()+df_rows, std::next(nums_in.begin()+df_rows, df_rows));

Rcpp::IntegerVector etype_v(ints_in.begin()+2*df_rows, std::next(ints_in.begin()+2*df_rows, df_rows));
Rcpp::NumericVector crt_v(nums_in.begin()+2*df_rows, std::next(nums_in.begin()+2*df_rows, df_rows));

Rcpp::IntegerVector parent_v(ints_in.begin()+3*df_rows, std::next(ints_in.begin()+3*df_rows, df_rows));
Rcpp::NumericVector p1_v(nums_in.begin()+3*df_rows, std::next(nums_in.begin()+3*df_rows, df_rows));

Rcpp::IntegerVector utype_v(ints_in.begin()+4*df_rows, std::next(ints_in.begin()+4*df_rows, df_rows));
Rcpp::NumericVector p2_v(nums_in.begin()+4*df_rows, std::next(nums_in.begin()+4*df_rows, df_rows));

Rcpp::NumericVector up1_v(nums_in.begin()+5*df_rows, std::next(nums_in.begin()+5*df_rows, df_rows));

Rcpp::NumericVector up2_v(nums_in.begin()+6*df_rows, std::next(nums_in.begin()+6*df_rows, df_rows));

  Rcpp::IntegerVector set_key(_set_key);
  Rcpp::NumericVector set_val(_set_val);
// df_rows is already declared in line 78
 //   int df_rows = id_v.size();
    if (df_rows == 0) Rcpp::stop("FaultTree data frame is empty.");

    // 1. Parse Settings
    scram::core::Settings settings;
    bool mission_time_overridden = false;
    for (int i = 0; i < set_key.size(); ++i) {
      int k = set_key[i];
      double v = set_val[i];
      switch (k) {
        case 0:
          settings.algorithm(static_cast<scram::core::Algorithm>(static_cast<int>(v)));
          break;
        case 1:
          settings.approximation(static_cast<scram::core::Approximation>(static_cast<int>(v)));
          break;
        case 2:
          settings.probability_analysis(true);
          break;
        case 3:
          settings.importance_analysis(true);
          break;
        case 4:
          settings.uncertainty_analysis(true);
          break;
        case 5:
          settings.safety_integrity_levels(true);
          break;
        case 6:
          settings.ccf_analysis(true);
          break;
        case 7:
          settings.prime_implicants(true);
          break;
        case 8:
          settings.mission_time(v);
          mission_time_overridden = true;
          break;
        case 9:
          settings.seed(static_cast<int>(v));
          break;
        case 10:
          settings.num_trials(static_cast<int>(v));
          break;
        case 11:
          settings.num_bins(static_cast<int>(v));
          break;
        case 12:
          settings.num_quantiles(static_cast<int>(v));
          break;
        case 13:
          settings.limit_order(static_cast<int>(v));
          break;
        case 14:
          settings.time_step(v);
          break;
        case 15:
          settings.cut_off(v);
          break;
        default:
          Rcpp::stop("Unknown setting key: %d", k);
      }
    }

    if (!mission_time_overridden && p2_v[0] > 0.0) {
      settings.mission_time(p2_v[0]);
    }

}
