#include "Rscram.h"

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "bdd.h"
#include "event.h"
#include "expression/constant.h"
#include "expression/exponential.h"
#include "fault_tree.h"
#include "fault_tree_analysis.h"
#include "mocus.h"
#include "model.h"
#include "probability_analysis.h"
#include "settings.h"
#include "zbdd.h"

namespace {

// Helper 1: Build Settings from R's (set_key, set_val) vectors
scram::core::Settings build_settings(const Rcpp::IntegerVector& set_key,
                                     const Rcpp::NumericVector& set_val,
                                     double default_mission_time) {
  scram::core::Settings settings;
  if (default_mission_time > 0) {
    settings.mission_time(default_mission_time);
  }

  for (int i = 0; i < set_key.size(); ++i) {
    switch (set_key[i]) {
      case 0:
        settings.algorithm(static_cast<scram::core::Algorithm>(static_cast<int>(set_val[i])));
        break;
      case 1:
        settings.approximation(static_cast<scram::core::Approximation>(static_cast<int>(set_val[i])));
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
        settings.mission_time(static_cast<double>(set_val[i]));
        break;
      case 9:
        settings.seed(static_cast<int>(set_val[i]));
        break;
      case 10:
        settings.num_trials(static_cast<int>(set_val[i]));
        break;
      case 11:
        settings.num_bins(static_cast<int>(set_val[i]));
        break;
      case 12:
        settings.num_quantiles(static_cast<int>(set_val[i]));
        break;
      case 13:
        settings.limit_order(static_cast<int>(set_val[i]));
        break;
      case 14:
        settings.time_step(static_cast<double>(set_val[i]));
        break;
      case 15:
        settings.cut_off(static_cast<double>(set_val[i]));
        break;
      default:
        Rcpp::stop("Unknown setting key: %d", set_key[i]);
    }
  }
  return settings;
}

// Helper 2: Extract ProductContainer (cut sets or prime implicants) into an R DataFrame
Rcpp::DataFrame extract_products(const scram::core::ProductContainer& products) {
  std::vector<int> orders;
  std::vector<double> probs;
  std::vector<std::string> terms;

  orders.reserve(products.size());
  probs.reserve(products.size());
  terms.reserve(products.size());

  for (const scram::core::Product& prod : products) {
    std::string term;
    for (const scram::core::Literal& lit : prod) {
      if (!term.empty()) term += " * ";
      if (lit.complement) term += "~";
      term += lit.event.name();
    }
    orders.push_back(prod.order());
    probs.push_back(prod.p());
    terms.push_back(std::move(term));
  }

  return Rcpp::DataFrame::create(
      Rcpp::Named("order") = orders,
      Rcpp::Named("prob") = probs,
      Rcpp::Named("events") = terms,
      Rcpp::Named("stringsAsFactors") = false);
}

// Helper 3: Run ProbabilityAnalyzer using the configured approximation
template <class Algorithm>
double compute_probability(scram::core::FaultTreeAnalyzer<Algorithm>& fta,
                           scram::mef::MissionTime* mission_time,
                           scram::core::Approximation approx) {
  using namespace scram::core;
  switch (approx) {
    case Approximation::kNone: {
      ProbabilityAnalyzer<Bdd> prob(&fta, mission_time);
      prob.Analyze();
      return prob.p_total();
    }
    case Approximation::kRareEvent: {
      ProbabilityAnalyzer<RareEventCalculator> prob(&fta, mission_time);
      prob.Analyze();
      return prob.p_total();
    }
    case Approximation::kMcub: {
      ProbabilityAnalyzer<McubCalculator> prob(&fta, mission_time);
      prob.Analyze();
      return prob.p_total();
    }
    default:
      Rcpp::stop("Unsupported probability approximation.");
  }
}

}  // namespace

SEXP calc_test(SEXP chars_in, SEXP _ints_in, SEXP _nums_in,
               SEXP _set_key, SEXP _set_val) {
  BEGIN_RCPP

  // 1. Unpack ftree2cpp vectors (same as smoke_test)
  Rcpp::StringVector tag_v(chars_in);
  int df_rows = tag_v.size() - 1;
  std::string ft_name = Rcpp::as<std::string>(tag_v[df_rows]);
  tag_v.erase(df_rows);

  Rcpp::IntegerVector ints_in(_ints_in);
  Rcpp::NumericVector nums_in(_nums_in);

  Rcpp::IntegerVector id_v(ints_in.begin(), ints_in.begin() + df_rows);
  Rcpp::IntegerVector type_v(ints_in.begin() + df_rows, ints_in.begin() + 2 * df_rows);
  Rcpp::IntegerVector parent_v(ints_in.begin() + 3 * df_rows, ints_in.begin() + 4 * df_rows);

  Rcpp::NumericVector cfr_v(nums_in.begin(), nums_in.begin() + df_rows);
  Rcpp::NumericVector p2_v(nums_in.begin() + 4 * df_rows, nums_in.begin() + 5 * df_rows);

  // 2. Build Settings (using root row p2_v[0] as default mission time)
  scram::core::Settings settings =
      build_settings(Rcpp::IntegerVector(_set_key), Rcpp::NumericVector(_set_val), p2_v[0]);

  // 3. Build SCRAM Model & FaultTree
  auto model = std::make_unique<scram::mef::Model>(ft_name + "_model");
  auto ft = std::make_unique<scram::mef::FaultTree>(ft_name);
  model->mission_time().value(settings.mission_time());

  std::unordered_map<int, std::vector<std::string>> children_by_parent;
  std::vector<int> gate_rows;

  for (int i = 0; i < df_rows; ++i) {
    std::string tag = Rcpp::as<std::string>(tag_v[i]);
    if (parent_v[i] > 0) {
      children_by_parent[parent_v[i]].push_back(tag);
    }

    if (type_v[i] == 5) {
      auto event = std::make_unique<scram::mef::BasicEvent>(tag);
      auto lambda = std::make_unique<scram::mef::ConstantExpression>(cfr_v[i]);
      auto exp_expr = std::make_unique<scram::mef::Exponential>(
          lambda.get(), &model->mission_time());

      event->expression(exp_expr.get());
      event->Validate();
      ft->Add(event.get());

      model->Add(std::move(lambda));
      model->Add(std::move(exp_expr));
      model->Add(std::move(event));
    } else if (type_v[i] >= 10) {
      auto gate = std::make_unique<scram::mef::Gate>(tag);
      ft->Add(gate.get());
      model->Add(std::move(gate));
      gate_rows.push_back(i);
    }
  }

  for (int row : gate_rows) {
    std::string gate_tag = Rcpp::as<std::string>(tag_v[row]);
    scram::mef::Operator op = (type_v[row] == 10) ? scram::mef::kOr : scram::mef::kAnd;
    auto formula = std::make_unique<scram::mef::Formula>(op);

    for (const auto& child_tag : children_by_parent[id_v[row]]) {
      formula->AddArgument(model->GetEvent(child_tag));
    }

    auto* gate_ptr = boost::get<scram::mef::Gate*>(model->GetEvent(gate_tag));
    gate_ptr->formula(std::move(formula));
    gate_ptr->Validate();
  }

  ft->CollectTopEvents();
  const scram::mef::Gate* top_gate = ft->top_events().front();
  model->Add(std::move(ft));

  // 4. Dispatch Qualitative & Quantitative Analysis
  double p_total = NA_REAL;
  Rcpp::DataFrame products_df;

  switch (settings.algorithm()) {
    case scram::core::Algorithm::kBdd: {
      scram::core::FaultTreeAnalyzer<scram::core::Bdd> fta(*top_gate, settings);
      fta.Analyze();
      products_df = extract_products(fta.products());
      if (settings.probability_analysis()) {
        p_total = compute_probability(fta, &model->mission_time(), settings.approximation());
      }
      break;
    }
    case scram::core::Algorithm::kMocus: {
      scram::core::FaultTreeAnalyzer<scram::core::Mocus> fta(*top_gate, settings);
      fta.Analyze();
      products_df = extract_products(fta.products());
      if (settings.probability_analysis()) {
        p_total = compute_probability(fta, &model->mission_time(), settings.approximation());
      }
      break;
    }
    case scram::core::Algorithm::kZbdd: {
      scram::core::FaultTreeAnalyzer<scram::core::Zbdd> fta(*top_gate, settings);
      fta.Analyze();
      products_df = extract_products(fta.products());
      if (settings.probability_analysis()) {
        p_total = compute_probability(fta, &model->mission_time(), settings.approximation());
      }
      break;
    }
  }

  return Rcpp::List::create(
      Rcpp::Named("algorithm") = scram::core::kAlgorithmToString[static_cast<int>(settings.algorithm())],
      Rcpp::Named("approximation") = scram::core::kApproximationToString[static_cast<int>(settings.approximation())],
      Rcpp::Named("prime_implicants") = settings.prime_implicants(),
      Rcpp::Named("p_total") = p_total,
      Rcpp::Named("products") = products_df);

  END_RCPP
}
