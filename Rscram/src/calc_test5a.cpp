						
#include <Rcpp.h>						
						
#include <memory>						
#include <string>						
#include <unordered_map>						
#include <vector>						
#include <cmath>						
#include <algorithm>						
						
#include "expression/random_deviate.h"						
#include "uncertainty_analysis.h"						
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

/*
Best Cleanup Option

• Simplest: Delete the unused extract_uncertainty template function and keep the single inline block inside case scram::core::Approximation::kNone:.
• Cleanest (if you want modular helpers like extract_importance): Keep a non-templated helper Rcpp::List extract_uncertainty(scram::core::ProbabilityAnalyzer<scram::core::Bdd>* pa) at file scope and call result["uncertainty"] = extract_uncertainty(&pa); inside kNone.


template <class Calculator>						
Rcpp::List extract_uncertainty(						
    scram::core::ProbabilityAnalyzer<Calculator>* pa) {						
  scram::core::UncertaintyAnalyzer<Calculator> ua(pa);						
  ua.Analyze();						
						
  const auto& ci    = ua.confidence_interval();						
  const auto& q_vec = ua.quantiles();						
  Rcpp::NumericVector quantiles_out(q_vec.begin(), q_vec.end());						
						
  const auto& dist = ua.distribution();						
  R_xlen_t n_bins = dist.size();						
  Rcpp::NumericVector bin_lower(n_bins), bin_upper(n_bins), bin_density(n_bins);						
  for (R_xlen_t b = 0; b < n_bins; ++b) {						
    bin_lower[b]   = dist[b].first;
    bin_upper[b]   = dist[b + 1].first;	  
    bin_density[b] = dist[b].second;						
  }						
						
  return Rcpp::List::create(						
      Rcpp::Named("mean")         = ua.mean(),						
      Rcpp::Named("sigma")        = ua.sigma(),						
      Rcpp::Named("error_factor") = ua.error_factor(),						
      Rcpp::Named("ci_lower")     = ci.first,						
      Rcpp::Named("ci_upper")     = ci.second,						
      Rcpp::Named("quantiles")    = quantiles_out,						
      Rcpp::Named("histogram")    = Rcpp::DataFrame::create(						
          Rcpp::Named("lower")   = bin_lower,
          Rcpp::Named("upper")   = bin_upper,  
          Rcpp::Named("density") = bin_density)						
  );						
}						
*/						
						
template <class Algorithm>						
static Rcpp::List run_scram(const scram::mef::Gate& root_gate,						
                     scram::mef::MissionTime* mission_time_expr,						
                     const scram::core::Settings& settings,						
                     const std::string& tree_name) {						
  scram::core::FaultTreeAnalyzer<Algorithm> fta(root_gate, settings);						
  fta.Analyze();						
						
 /*						
Cleanest Fix: Sort in C++ Before Returning to R						
						
Sorting in C++ right inside run_scram() is tiny, super fast (even for tens of thousands of cut sets),						
and ensures every algorithm (bdd, zbdd, mocus) returns cut sets in the exact same						
						
 deterministic, engineer-friendly order.						
Replace your products loop in run_scram (lines 71–83) with this:						
*/						
						
  struct CutSetRow {						
    int order;						
    double prob;						
    std::string expr;						
  };						
						
  std::vector<CutSetRow> sorted_products;						
  for (const auto& product : fta.products()) {						
    std::vector<std::string> literals;						
    double p_prod = 1.0;						
						
    for (const auto& literal : product) {						
      std::string name = literal.complement ? ("!" + literal.event.id()) : literal.event.id();						
      literals.push_back(name);						
      // Optional: compute individual cut-set probability at the same time						
      double p_ev = literal.event.p();						
      p_prod *= literal.complement ? (1.0 - p_ev) : p_ev;						
    }						
						
    // Sort literals within each cut set (e.g. "e1 * e2", never "e2 * e1")						
    std::sort(literals.begin(), literals.end());						
						
    std::string line;						
    for (size_t i = 0; i < literals.size(); ++i) {						
      if (i > 0) line += " * ";						
      line += literals[i];						
    }						
						
    sorted_products.push_back({static_cast<int>(literals.size()), p_prod, line});						
  }						
						
  // Sort by Order ascending (1st order, 2nd order, ...), then alphabetically						
  std::sort(sorted_products.begin(), sorted_products.end(),						
            [](const CutSetRow& a, const CutSetRow& b) {						
              if (a.order != b.order) return a.order < b.order;						
              return a.expr < b.expr;						
            });						
						
  R_xlen_t n_cs = sorted_products.size();						
  Rcpp::IntegerVector cs_order(n_cs);						
  Rcpp::NumericVector cs_prob(n_cs);						
  Rcpp::CharacterVector cs_expr(n_cs);						
						
  for (R_xlen_t i = 0; i < n_cs; ++i) {						
    cs_order[i] = sorted_products[i].order;						
    cs_prob[i]  = sorted_products[i].prob;						
    cs_expr[i]  = sorted_products[i].expr;						
  }						
						
  Rcpp::List result;						
  result["tree_name"] = tree_name;						
 // one could add this here						
// result["num_products"]= static_cast<int>(products.size());						
  result["cutsets"] = Rcpp::DataFrame::create(						
      Rcpp::Named("order") = cs_order,						
      Rcpp::Named("prob")  = cs_prob,						
      Rcpp::Named("cutset") = cs_expr);						
						
						
  if (settings.probability_analysis() || settings.importance_analysis()) {						
    double p_total = NA_REAL;						
    switch (settings.approximation()) {						
      case scram::core::Approximation::kNone: {						
        scram::core::ProbabilityAnalyzer<scram::core::Bdd> pa(&fta, mission_time_expr);						
        pa.Analyze();						
						
// D. Running UncertaintyAnalyzer in run_scram						
// Inside run_scram, right after pa.Analyze();:						
						
// (Note: Because UncertaintyAnalyzer requires a ProbabilityAnalyzer over a BDD, 						
// place this block inside the Approximation::kNone case where pa is 						
// ProbabilityAnalyzer<scram::core::Bdd>, and keep settings.seed(...) fixed when 						
// testing against XML SCRAM so Monte Carlo draws are reproducible!)						
						
if (settings.uncertainty_analysis()) {						
  scram::core::UncertaintyAnalyzer<scram::core::Bdd> ua(&pa);						
  ua.Analyze();						
						
  const auto& ci = ua.confidence_interval();						
  const auto& q_vec = ua.quantiles();						
  Rcpp::NumericVector quantiles_out(q_vec.begin(), q_vec.end());						
						
  const auto& dist = ua.distribution();						
  R_xlen_t n_bins = dist.size() - 1 : 0;						
  Rcpp::NumericVector bin_lower(n_bins), bin_upper(n_bins), bin_density(n_bins);						
  for (R_xlen_t b = 0; b < n_bins; ++b) {						
    bin_lower[b]   = dist[b].first;	
    bin_upper[b]   = dist[b + 1].first;						
    bin_density[b] = dist[b].second;						
  }						
						
  result["uncertainty"] = Rcpp::List::create(						
      Rcpp::Named("mean")         = ua.mean(),						
      Rcpp::Named("sigma")        = ua.sigma(),						
      Rcpp::Named("error_factor") = ua.error_factor(),						
      Rcpp::Named("ci_lower")     = ci.first,						
      Rcpp::Named("ci_upper")     = ci.second,						
      Rcpp::Named("quantiles")    = quantiles_out,						
      Rcpp::Named("histogram")    = Rcpp::DataFrame::create(						
          Rcpp::Named("lower")   = bin_lower,
          Rcpp::Named("upper")   = bin_upper,						
          Rcpp::Named("density") = bin_density)						
  );						
}						
						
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
						
						
RcppExport SEXP calc_test5a(SEXP chars_in, SEXP _ints_in, SEXP _nums_in,						
                           SEXP _set_key, SEXP _set_val) {						
  try {						
						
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
Rcpp::NumericVector pbf_v = Rcpp::clone(						
      Rcpp::NumericVector(nums_in.begin() + df_rows, nums_in.begin() + 2 * df_rows));						
						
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
						
    // 2. Build MEF Model and FaultTree						
    auto model = std::make_unique<scram::mef::Model>(tree_name);						
    model->mission_time().value(settings.mission_time());						
						
    auto ft_owner = std::make_unique<scram::mef::FaultTree>(tree_name);						
    scram::mef::FaultTree* ft = ft_owner.get();						
    model->Add(std::move(ft_owner));						
						
						
    std::unordered_map<std::string, scram::mef::BasicEvent*> events_by_tag;						
    std::unordered_map<std::string, scram::mef::HouseEvent*> houses_by_tag;						
    std::unordered_map<std::string, scram::mef::Gate*> gates_by_tag;						
    std::unordered_map<std::string, std::vector<std::string>> children_by_gate_tag;						
    scram::mef::Gate* root_gate = nullptr;						
						
// previously declared, but not used now						
//std::unordered_map<std::string, int> gate_type_by_tag;						
//std::unordered_map<std::string, int> gate_min_by_tag;						
//std::unordered_map<int, std::string> tag_by_id;						
						
//  Right before Pass 1 in calc_test5, define a small lambda that returns a 						
//  scram::mef::Expression* (owned by model) whenever utp > 0:						
						
auto make_deviate = [&](int utp, double up1, double up2, const std::string& tag) -> scram::mef::Expression* {						
  auto p1 = std::make_unique<scram::mef::ConstantExpression>(up1);						
  auto p2 = std::make_unique<scram::mef::ConstantExpression>(up2);						
  scram::mef::Expression* p1_ptr = p1.get();						
  scram::mef::Expression* p2_ptr = p2.get();						
  model->Add(std::move(p1));						
  model->Add(std::move(p2));						
						
  std::unique_ptr<scram::mef::RandomDeviate> dev;						
  switch (utp) {						
    case 1:						
      dev = std::make_unique<scram::mef::UniformDeviate>(p1_ptr, p2_ptr);						
      break;						
    case 2:						
      dev = std::make_unique<scram::mef::NormalDeviate>(p1_ptr, p2_ptr);						
      break;						
    case 3:						
      dev = std::make_unique<scram::mef::LognormalDeviate>(p1_ptr, p2_ptr);						
      break;						
    case 4:						
      dev = std::make_unique<scram::mef::GammaDeviate>(p1_ptr, p2_ptr);						
      break;						
    case 5:						
      dev = std::make_unique<scram::mef::BetaDeviate>(p1_ptr, p2_ptr);						
      break;						
    default:						
      Rcpp::stop("Unsupported deviate utp %d on '%s'.", utp, tag.c_str());						
  }						
						
//  (Calling dev->Validate() right after construction gives clean R error messages 						
//  if min >= max or sigma <= 0.)						
  dev->Validate();						
  scram::mef::Expression* ptr = dev.get();						
  model->Add(std::move(dev));						
  return ptr;						
};						
						
    // Pass 1: Create primary BasicEvents, HouseEvents, and Gates (skip type == 0 duplicates)						
    for (int r = 0; r < df_rows; ++r) {						
      int t = type_v[r];						
      std::string tag = Rcpp::as<std::string>(tag_v[r]);						
						
      if (t == 0) {						
        continue;						
						
      } else if (t == 9) {						
        // House Event (true / false)						
        if (houses_by_tag.count(tag)) continue;						
        auto house = std::make_unique<scram::mef::HouseEvent>(tag);						
        house->state(pbf_v[r] > 0.5);						
        houses_by_tag[tag] = house.get();						
        model->Add(std::move(house));	

//updated pass1 code for calc_test5a
      } else if (t < 10) {
        // Basic Events: 1=Active, 2=Latent, 3=Demand, 4=Probability, 5=Exposed
        if (events_by_tag.count(tag)) continue;
        auto event = std::make_unique<scram::mef::BasicEvent>(tag);
        int utp = utype_v[r];

        // Helper: returns a RandomDeviate if utp > 0, otherwise a ConstantExpression
        auto rate_or_prob_expr = [&](double nominal_val) -> scram::mef::Expression* {
          if (utp > 0) {
            return make_deviate(utp, up1_v[r], up2_v[r], tag);
          }
          auto c = std::make_unique<scram::mef::ConstantExpression>(nominal_val);
          scram::mef::Expression* ptr = c.get();
          model->Add(std::move(c));
          return ptr;
        };

        if (t == 1) {
          // Active (Repairable): GLM(gamma = 0.0, lambda, mu = 1/crt_v, time)
          if (crt_v[r] <= 0.0) {
            Rcpp::stop("Active event '%s' requires positive repair time crt.", tag.c_str());
          }
          auto gamma  = std::make_unique<scram::mef::ConstantExpression>(0.0);
          scram::mef::Expression* lambda_ptr = rate_or_prob_expr(cfr_v[r]);
          auto mu     = std::make_unique<scram::mef::ConstantExpression>(1.0 / crt_v[r]);
          auto expr   = std::make_unique<scram::mef::Glm>(
              gamma.get(), lambda_ptr, mu.get(), &model->mission_time());
          event->expression(expr.get());
          model->Add(std::move(gamma));
          model->Add(std::move(mu));
          model->Add(std::move(expr));

        } else if (t == 2) {
          // Latent (Periodic Test): p2_v = test interval (tau), theta = 0.0, crt_v = repair time
          double interval_val = p2_v[r];
          if (interval_val <= 0.0) {
            Rcpp::stop("Latent event '%s' requires positive test interval p2.", tag.c_str());
          }
          scram::mef::Expression* lambda_ptr = rate_or_prob_expr(cfr_v[r]);
          auto tau    = std::make_unique<scram::mef::ConstantExpression>(interval_val);
          auto theta  = std::make_unique<scram::mef::ConstantExpression>(0.0);

          if (crt_v[r] > 0.0) {
            auto mu   = std::make_unique<scram::mef::ConstantExpression>(1.0 / crt_v[r]);
            auto expr = std::make_unique<scram::mef::PeriodicTest>(
                lambda_ptr, mu.get(), tau.get(), theta.get(), &model->mission_time());
            event->expression(expr.get());
            model->Add(std::move(mu));
            model->Add(std::move(expr));
          } else {
            auto expr = std::make_unique<scram::mef::PeriodicTest>(
                lambda_ptr, tau.get(), theta.get(), &model->mission_time());
            event->expression(expr.get());
            model->Add(std::move(expr));
          }
          model->Add(std::move(tau));
          model->Add(std::move(theta));

        } else if (t == 3) {
          // Pure Demand (probability = 1.0 unless uncertain)
          event->expression(rate_or_prob_expr(1.0));

        } else if (t == 4) {
          // Fixed Probability
          if (utp <= 0 && (pbf_v[r] < 0.0 || pbf_v[r] > 1.0)) {
            Rcpp::stop("Invalid probability on event '%s'.", tag.c_str());
          }
          event->expression(rate_or_prob_expr(pbf_v[r]));

        } else if (t == 5) {
          // Exposed: etype 1 = Exponential, etype 2 = Weibull
          if (etype_v[r] == 1) {
            scram::mef::Expression* lambda_ptr = rate_or_prob_expr(cfr_v[r]);
            auto expr = std::make_unique<scram::mef::Exponential>(
                lambda_ptr, &model->mission_time());
            event->expression(expr.get());
            model->Add(std::move(expr));
          } else if (etype_v[r] == 2) {
            double beta  = p1_v[r];
            double shift = p2_v[r];
            double scale = ((1.0 / cfr_v[r]) - shift) / std::tgamma(1.0 + 1.0 / beta);
            auto alpha_e = std::make_unique<scram::mef::ConstantExpression>(scale);
            auto beta_e  = std::make_unique<scram::mef::ConstantExpression>(beta);
            auto t0_e    = std::make_unique<scram::mef::ConstantExpression>(shift);
            auto expr    = std::make_unique<scram::mef::Weibull>(
                alpha_e.get(), beta_e.get(), t0_e.get(), &model->mission_time());
            event->expression(expr.get());
            model->Add(std::move(alpha_e));
            model->Add(std::move(beta_e));
            model->Add(std::move(t0_e));
            model->Add(std::move(expr));
          } else {
            Rcpp::stop("Unsupported exposed etype %d on '%s'.", etype_v[r], tag.c_str());
          }
        } else {
          Rcpp::stop("Unsupported basic event type %d on '%s'.", t, tag.c_str());
        }

        events_by_tag[tag] = event.get();
        model->Add(std::move(event));
		
/*						
      } else if (t < 10) {						
        // Basic Events: 1=Active, 2=Latent, 3=Demand, 4=Probability, 5=Exposed						
        if (events_by_tag.count(tag)) continue;						
        auto event = std::make_unique<scram::mef::BasicEvent>(tag);						
						
        if (t == 1) {						
          // Active (Repairable): GLM(gamma = 0.0, lambda = cfr_v, mu = 1/crt_v, time)						
          if (crt_v[r] <= 0.0) {						
            Rcpp::stop("Active event '%s' requires positive repair time crt.", tag.c_str());						
          }						
          auto gamma  = std::make_unique<scram::mef::ConstantExpression>(0.0);						
          auto lambda = std::make_unique<scram::mef::ConstantExpression>(cfr_v[r]);						
          auto mu     = std::make_unique<scram::mef::ConstantExpression>(1.0 / crt_v[r]);						
          auto expr   = std::make_unique<scram::mef::Glm>(						
              gamma.get(), lambda.get(), mu.get(), &model->mission_time());						
          event->expression(expr.get());						
          model->Add(std::move(gamma));						
          model->Add(std::move(lambda));						
          model->Add(std::move(mu));						
          model->Add(std::move(expr));						
						
        } else if (t == 2) {						
          // Latent (Periodic Test): p2_v = test interval (tau), theta = 0.0, crt_v = repair time						
          double interval_val = p2_v[r];						
          if (interval_val <= 0.0) {						
            Rcpp::stop("Latent event '%s' requires positive test interval p2.", tag.c_str());						
          }						
          auto lambda = std::make_unique<scram::mef::ConstantExpression>(cfr_v[r]);						
          auto tau    = std::make_unique<scram::mef::ConstantExpression>(interval_val);						
          auto theta  = std::make_unique<scram::mef::ConstantExpression>(0.0);						
						
          if (crt_v[r] > 0.0) {						
						
            auto mu   = std::make_unique<scram::mef::ConstantExpression>(1.0 / crt_v[r]);						
            auto expr = std::make_unique<scram::mef::PeriodicTest>(						
                lambda.get(), mu.get(), tau.get(), theta.get(), &model->mission_time());						
            event->expression(expr.get());						
            model->Add(std::move(mu));						
            model->Add(std::move(expr));						
          } else {						
            auto expr = std::make_unique<scram::mef::PeriodicTest>(						
                lambda.get(), tau.get(), theta.get(), &model->mission_time());						
            event->expression(expr.get());						
            model->Add(std::move(expr));						
          }						
						
						
          model->Add(std::move(lambda));						
          model->Add(std::move(tau));						
          model->Add(std::move(theta));						
						
						
        } else if (t == 3) {						
          // Pure Demand (probability = 1.0)						
          auto prob = std::make_unique<scram::mef::ConstantExpression>(1.0);						
          event->expression(prob.get());						
          model->Add(std::move(prob));						
						
        } else if (t == 4) {						
          // Fixed Probability						
          if (pbf_v[r] < 0.0 || pbf_v[r] > 1.0) {						
            Rcpp::stop("Invalid probability on event '%s'.", tag.c_str());						
          }						
          auto prob = std::make_unique<scram::mef::ConstantExpression>(pbf_v[r]);						
          event->expression(prob.get());						
          model->Add(std::move(prob));						
						
        } else if (t == 5) {						
          // Exposed: etype 1 = Exponential, etype 2 = Weibull						
          if (etype_v[r] == 1) {						
            auto lambda = std::make_unique<scram::mef::ConstantExpression>(cfr_v[r]);						
            auto expr   = std::make_unique<scram::mef::Exponential>(						
                lambda.get(), &model->mission_time());						
            event->expression(expr.get());						
            model->Add(std::move(lambda));						
            model->Add(std::move(expr));						
          } else if (etype_v[r] == 2) {						
            double beta  = p1_v[r];						
            double shift = p2_v[r];						
            double scale = ((1.0 / cfr_v[r]) - shift) / std::tgamma(1.0 + 1.0 / beta);						
            auto alpha_e = std::make_unique<scram::mef::ConstantExpression>(scale);						
            auto beta_e  = std::make_unique<scram::mef::ConstantExpression>(beta);						
            auto t0_e    = std::make_unique<scram::mef::ConstantExpression>(shift);						
            auto expr    = std::make_unique<scram::mef::Weibull>(						
                alpha_e.get(), beta_e.get(), t0_e.get(), &model->mission_time());						
            event->expression(expr.get());						
            model->Add(std::move(alpha_e));						
            model->Add(std::move(beta_e));						
            model->Add(std::move(t0_e));						
            model->Add(std::move(expr));						
          } else {						
            Rcpp::stop("Unsupported exposed etype %d on '%s'.", etype_v[r], tag.c_str());						
          }						
        } else {						
          Rcpp::stop("Unsupported basic event type %d on '%s'.", t, tag.c_str());						
        }						
						
        events_by_tag[tag] = event.get();						
        model->Add(std::move(event));						
*/						
      } else {						
        // Primary Gates						
        if (gates_by_tag.count(tag)) continue;						
        auto gate = std::make_unique<scram::mef::Gate>(tag);						
			scram::mef::Gate* gate_ptr = gate.get();			
						
        if (parent_v[r] < 0) {						
          root_gate = gate_ptr;						
        }						
        gates_by_tag[tag] = gate_ptr;						
			model->Add(std::move(gate));			
			ft->Add(gate_ptr);			
      }						
    }						
						
    if (!root_gate) {						
      Rcpp::stop("No top gate found (expected a gate row with parent < 0).");						
    }						
						
std::unordered_map<int, int> row_by_id;						
for (int i = 0; i < id_v.size(); ++i) {						
  row_by_id[id_v[i]] = i;						
}						
						
    // Pass 1a: Collect children for primary gates only						
    for (int r = 0; r < df_rows; ++r) {						
      int pid = parent_v[r];						
      if (pid <= 0) continue;						
      auto pit = row_by_id.find(pid);						
      if (pit == row_by_id.end()) {						
        Rcpp::stop("Parent id %d not found.", pid);						
      }						
      int prow = pit->second;						
      if (type_v[prow] == 0) {						
        continue;						
      }						
      std::string parent_tag = Rcpp::as<std::string>(tag_v[prow]);						
      std::string child_tag  = Rcpp::as<std::string>(tag_v[r]);						
      children_by_gate_tag[parent_tag].push_back(child_tag);						
    }						
						
						
    // Pass 2: Attach Formulas to Primary Gates						
    for (int r = 0; r < df_rows; ++r) {						
      int t = type_v[r];						
      if (t < 10) continue;						
						
      std::string tag = Rcpp::as<std::string>(tag_v[r]);						
      scram::mef::Gate* gate = gates_by_tag[tag];						
      const auto& children   = children_by_gate_tag[tag];						
						
      if (children.empty()) {						
        Rcpp::stop("Gate '%s' has no children.", tag.c_str());						
      }						
						
      scram::mef::Operator op;						
      if (children.size() == 1) {						
        op = scram::mef::kNull;						
      } else if (t == 10) {						
        op = scram::mef::kOr;						
      } else if (t == 11 || t == 12 || t == 14 || t == 15) {						
        op = scram::mef::kAnd;						
      } else if (t == 16) {						
//        op = scram::mef::kAtleast;						
			op = scram::mef::kVote;  			
						
      } else {						
        Rcpp::stop("Unsupported gate type %d on '%s'.", t, tag.c_str());						
      }						
						
      if (op == scram::mef::kVote) {						
        int k_votes = static_cast<int>(p1_v[r]);						
        int n_children = static_cast<int>(children.size());						
        if (k_votes <= 1) {						
          op = scram::mef::kOr;						
        } else if (k_votes >= n_children) {						
          op = scram::mef::kAnd;						
        }						
      }						
						
      auto formula = std::make_unique<scram::mef::Formula>(op);						
//     if (op == scram::mef::kAtleast) {						
      if (op == scram::mef::kVote) {						
        //formula->min_number(static_cast<int>(p1_v[r]));						
        formula->vote_number(static_cast<int>(p1_v[r]));						
      }						
						
     for (const std::string& ctag : children) {						
						
        if (events_by_tag.count(ctag)) {						
          formula->AddArgument(events_by_tag[ctag]);						
        } else if (houses_by_tag.count(ctag)) {						
          formula->AddArgument(houses_by_tag[ctag]);						
        } else if (gates_by_tag.count(ctag)) {						
						
						
          formula->AddArgument(gates_by_tag[ctag]);						
        } else {						
          Rcpp::stop("Child tag '%s' not found in events, houses, or gates.", ctag.c_str());						
						
        }						
						
						
      }						
      gate->formula(std::move(formula));						
    }						
						
						
    // 3. Collect Top Event and Run Analysis						
    ft->CollectTopEvents();						
						
	std::unordered_map<std::string, double> prob_by_tag;					
						
    // 3a. Store exact probabilities for all Basic Events and House Events						
    for (const auto& kv : houses_by_tag) {						
      prob_by_tag[kv.first] = kv.second->state() ? 1.0 : 0.0;						
    }						
    for (const auto& kv : events_by_tag) {						
      prob_by_tag[kv.first] = kv.second->p();						
    }						
						
    // 3b. Run SCRAM's exact BDD ProbabilityAnalyzer on every Gate						
    scram::core::Settings bdd_settings;						
    bdd_settings.algorithm(scram::core::Algorithm::kBdd);						
    bdd_settings.approximation(scram::core::Approximation::kNone);						
    bdd_settings.probability_analysis(true);						
    bdd_settings.mission_time(settings.mission_time());						
						
    for (const auto& kv : gates_by_tag) {						
      scram::core::FaultTreeAnalyzer<scram::core::Bdd> gate_fta(*kv.second, bdd_settings);						
      gate_fta.Analyze();						
      scram::core::ProbabilityAnalyzer<scram::core::Bdd> gate_pa(&gate_fta, &model->mission_time());						
      gate_pa.Analyze();						
      prob_by_tag[kv.first] = gate_pa.p_total();						
    }						
						
    // 3c. Fill pbf_v across ALL rows (both primary and type == 0 duplicate rows)						
    for (int r = 0; r < df_rows; ++r) {						
      std::string tag = Rcpp::as<std::string>(tag_v[r]);						
      auto it = prob_by_tag.find(tag);						
      if (it != prob_by_tag.end()) {						
        pbf_v[r] = it->second;						
      }						
    }						
						
						
						
/*						
    // 2b. Bottom-up gate probability calculation to fill pbf_v						
    std::unordered_map<std::string, double> prob_by_tag;						
    std::unordered_map<std::string, int> primary_row_by_tag;						
						
    for (int r = 0; r < df_rows; ++r) {						
      int t = type_v[r];						
      if (t == 0) continue;						
      std::string tag = Rcpp::as<std::string>(tag_v[r]);						
      if (!primary_row_by_tag.count(tag)) {						
        primary_row_by_tag[tag] = r;						
      }						
      if (t == 9) {						
        double p = houses_by_tag[tag]->state() ? 1.0 : 0.0;						
        prob_by_tag[tag] = p;						
        pbf_v[r] = p;						
      } else if (t < 10) {						
        double p = events_by_tag[tag]->p();						
        prob_by_tag[tag] = p;						
        pbf_v[r] = p;						
      }						
    }						
						
    // Recursive bottom-up gate evaluator						
    std::function<double(const std::string&)> eval_gate_prob =						
        [&](const std::string& tag) -> double {						
      auto it = prob_by_tag.find(tag);						
      if (it != prob_by_tag.end()) {						
        return it->second;						
      }						
						
      int r = primary_row_by_tag.at(tag);						
      int t = type_v[r];						
      const auto& children = children_by_gate_tag[tag];						
						
      std::vector<double> cprobs;						
      cprobs.reserve(children.size());						
      for (const std::string& ctag : children) {						
        if (prob_by_tag.count(ctag)) {						
          cprobs.push_back(prob_by_tag[ctag]);						
        } else {						
          cprobs.push_back(eval_gate_prob(ctag));						
        }						
      }						
						
      double p_gate = 0.0;						
      if (cprobs.size() == 1) {						
        p_gate = cprobs[0];						
      } else if (t == 10) {						
        // OR gate: 1 - prod(1 - p_i)						
        double q_prod = 1.0;						
        for (double p : cprobs) q_prod *= (1.0 - p);						
        p_gate = 1.0 - q_prod;						
      } else if (t == 11 || t == 12 || t == 14 || t == 15) {						
        // AND / INHIBIT / ALARM / PRIORITY: prod(p_i)						
        double p_prod = 1.0;						
        for (double p : cprobs) p_prod *= p;						
        p_gate = p_prod;						
      } else if (t == 16) {						
        // VOTE (k-of-n): exact DP for P(X >= k)						
        int k_votes = static_cast<int>(p1_v[r]);						
        int n_children = static_cast<int>(cprobs.size());						
        if (k_votes <= 0) {						
          p_gate = 1.0;						
        } else if (k_votes > n_children) {						
          p_gate = 0.0;						
        } else {						
          std::vector<double> dp(n_children + 1, 0.0);						
          dp[0] = 1.0;						
          for (int i = 0; i < n_children; ++i) {						
            double pi = cprobs[i];						
            for (int j = i + 1; j >= 1; --j) {						
              dp[j] = dp[j] * (1.0 - pi) + dp[j - 1] * pi;						
            }						
            dp[0] *= (1.0 - pi);						
          }						
          for (int j = k_votes; j <= n_children; ++j) {						
            p_gate += dp[j];						
          }						
        }						
      }						
						
      prob_by_tag[tag] = p_gate;						
      pbf_v[r] = p_gate;						
      return p_gate;						
    };						
						
    // Evaluate all primary gates bottom-up and fill duplicate (type == 0) rows						
    for (int r = 0; r < df_rows; ++r) {						
      int t = type_v[r];						
      std::string tag = Rcpp::as<std::string>(tag_v[r]);						
      if (t >= 10) {						
        eval_gate_prob(tag);						
      }						
    }						
    for (int r = 0; r < df_rows; ++r) {						
      if (type_v[r] == 0) {						
        std::string tag = Rcpp::as<std::string>(tag_v[r]);						
        auto it = prob_by_tag.find(tag);						
        if (it != prob_by_tag.end()) {						
          pbf_v[r] = it->second;						
        }						
      }						
    }						
*/						
						
						
						
    Rcpp::List out;						
    switch (settings.algorithm()) {						
      case scram::core::Algorithm::kBdd:						
        out = run_scram<scram::core::Bdd>(*root_gate, &model->mission_time(), settings, tree_name);						
        break;						
      case scram::core::Algorithm::kZbdd:						
        out = run_scram<scram::core::Zbdd>(*root_gate, &model->mission_time(), settings, tree_name);						
        break;						
      case scram::core::Algorithm::kMocus:						
        out = run_scram<scram::core::Mocus>(*root_gate, &model->mission_time(), settings, tree_name);						
        break;						
      default:						
        Rcpp::stop("Unsupported SCRAM algorithm.");						
    }						
						
    out["pbf"] = pbf_v;						
    return out;						
						
    } catch (std::exception& __ex__) {  // <-- 2. Put this right before the closing brace						
    forward_exception_to_r(__ex__);						
  } catch (...) {						
    ::Rf_error("c++ exception (unknown reason)");						
  }						
  return R_NilValue;						
  						
						
} //<-- Closes RcppExport SEXP calc_test3(...)						
						
