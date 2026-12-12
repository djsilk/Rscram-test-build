#include <Rcpp.h>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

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

template <class Algorithm>
Rcpp::List run_scram(const scram::mef::Gate& root_gate,
                     scram::mef::MissionTime* mission_time_expr,
                     const scram::core::Settings& settings) {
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

  double p_total = NA_REAL;
  if (settings.probability_analysis()) {
    switch (settings.approximation()) {
      case scram::core::Approximation::kNone: {
        scram::core::ProbabilityAnalyzer<scram::core::Bdd> pa(&fta, mission_time_expr);
        pa.Analyze();
        p_total = pa.p_total();
        break;
      }
      case scram::core::Approximation::kRareEvent: {
        scram::core::ProbabilityAnalyzer<scram::core::RareEventCalculator> pa(&fta, mission_time_expr);
        pa.Analyze();
        p_total = pa.p_total();
        break;
      }
      case scram::core::Approximation::kMcub: {
        scram::core::ProbabilityAnalyzer<scram::core::McubCalculator> pa(&fta, mission_time_expr);
        pa.Analyze();
        p_total = pa.p_total();
        break;
      }
    }
  }

  return Rcpp::List::create(
      Rcpp::Named("p_total") = p_total,
      Rcpp::Named("num_products") = static_cast<int>(products.size()),
      Rcpp::Named("products") = products
  );
}

RcppExport SEXP calc_test2r(SEXP chars_in, SEXP _ints_in, SEXP _nums_in,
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

    // 2. Build MEF Model and FaultTree
    auto model = std::make_unique<scram::mef::Model>(tree_name);
    model->mission_time().value(settings.mission_time());

    auto ft_owner = std::make_unique<scram::mef::FaultTree>(tree_name);
    scram::mef::FaultTree* ft = ft_owner.get();
    model->Add(std::move(ft_owner));

    std::unordered_map<int, int> row_by_id;
    for (int r = 0; r < df_rows; ++r) {
      row_by_id[id_v[r]] = r;
    }

    std::unordered_map<std::string, scram::mef::BasicEvent*> events_by_tag;
    std::unordered_map<std::string, scram::mef::Gate*> gates_by_tag;
    std::unordered_map<std::string, std::vector<std::string>> children_by_gate_tag;
    scram::mef::Gate* root_gate = nullptr;

    // Pass 1: Create primary BasicEvents and primary Gates (skip type == 0 duplicates)
    for (int r = 0; r < df_rows; ++r) {
      int t = type_v[r];
      std::string tag = Rcpp::as<std::string>(tag_v[r]);

      if (t == 0) {
        continue;
      } else if (t < 10) {
        if (events_by_tag.count(tag)) continue;
        auto event = std::make_unique<scram::mef::BasicEvent>(tag);

        if (t == 1) {
          auto lambda = std::make_unique<scram::mef::ConstantExpression>(cfr_v[r]);
          auto expr = std::make_unique<scram::mef::Exponential>(
              lambda.get(), &model->mission_time());
          event->expression(expr.get());
          model->Add(std::move(lambda));
          model->Add(std::move(expr));
        } else if (t == 2) {
          double tau_val = (crt_v[r] > 0.0) ? crt_v[r] : 0.0;
          double period_val = p2_v[r];
          if (period_val <= 0.0) {
            Rcpp::stop("Latent event '%s' requires positive inspection period p2.", tag.c_str());
          }
          auto lambda = std::make_unique<scram::mef::ConstantExpression>(cfr_v[r]);
          auto tau = std::make_unique<scram::mef::ConstantExpression>(tau_val);
          auto theta = std::make_unique<scram::mef::ConstantExpression>(0.0);
          auto period = std::make_unique<scram::mef::ConstantExpression>(period_val);
          auto expr = std::make_unique<scram::mef::PeriodicTest>(
              lambda.get(), tau.get(), theta.get(), period.get());
          event->expression(expr.get());
          model->Add(std::move(lambda));
          model->Add(std::move(tau));
          model->Add(std::move(theta));
          model->Add(std::move(period));
          model->Add(std::move(expr));
        } else if (t == 4) {
          if (pbf_v[r] < 0.0 || pbf_v[r] > 1.0) {
            Rcpp::stop("Invalid probability on event '%s'.", tag.c_str());
          }
          auto prob = std::make_unique<scram::mef::ConstantExpression>(pbf_v[r]);
          event->expression(prob.get());
          model->Add(std::move(prob));
        } else {
          Rcpp::stop("Unsupported basic event type %d on '%s'.", t, tag.c_str());
        }

        events_by_tag[tag] = event.get();
        model->Add(std::move(event));
      } else {
        if (gates_by_tag.count(tag)) continue;
        auto gate = std::make_unique<scram::mef::Gate>(tag);
        if (parent_v[r] < 0) {
          root_gate = gate.get();
        }
        gates_by_tag[tag] = gate.get();
        model->Add(std::move(gate));
      }
    }

    if (!root_gate) {
      Rcpp::stop("No top gate found (expected a gate row with parent < 0).");
    }

    // Collect children for primary gates only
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
      std::string child_tag = Rcpp::as<std::string>(tag_v[r]);
      children_by_gate_tag[parent_tag].push_back(child_tag);
    }

    // Pass 2: Attach Formulas to Primary Gates
    for (int r = 0; r < df_rows; ++r) {
      int t = type_v[r];
      if (t < 10) continue;

      std::string tag = Rcpp::as<std::string>(tag_v[r]);
      scram::mef::Gate* gate = gates_by_tag[tag];
      const auto& children = children_by_gate_tag[tag];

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
      } else {
        Rcpp::stop("Unsupported gate type %d on '%s'.", t, tag.c_str());
      }

      auto formula = std::make_unique<scram::mef::Formula>(op);
      for (const std::string& ctag : children) {
        auto eit = events_by_tag.find(ctag);
        if (eit != events_by_tag.end()) {
          formula->AddArgument(eit->second);
        } else {
          auto git = gates_by_tag.find(ctag);
          if (git != gates_by_tag.end()) {
            formula->AddArgument(git->second);
          } else {
            Rcpp::stop("Child tag '%s' not found in events or gates.", ctag.c_str());
          }
        }
      }
      gate->formula(std::move(formula));
    }

    // 3. Collect Top Event and Run Analysis
    ft->CollectTopEvents();

    switch (settings.algorithm()) {
      case scram::core::Algorithm::kBdd:
        return run_scram<scram::core::Bdd>(*root_gate, &model->mission_time(), settings);
      case scram::core::Algorithm::kZbdd:
        return run_scram<scram::core::Zbdd>(*root_gate, &model->mission_time(), settings);
      case scram::core::Algorithm::kMocus:
        return run_scram<scram::core::Mocus>(*root_gate, &model->mission_time(), settings);
    }
    return R_NilValue;

  END_RCPP  
}
