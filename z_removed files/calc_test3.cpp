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
//  BEGIN_RCPP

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






    std::unordered_map<std::string, scram::mef::BasicEvent*> events_by_tag;
    std::unordered_map<std::string, scram::mef::HouseEvent*> houses_by_tag;
    std::unordered_map<std::string, scram::mef::Gate*> gates_by_tag;
    std::unordered_map<std::string, std::vector<std::string>> children_by_gate_tag;
    scram::mef::Gate* root_gate = nullptr;

//std::unordered_map<std::string, int> gate_type_by_tag;
//std::unordered_map<std::string, int> gate_min_by_tag;
//std::unordered_map<int, std::string> tag_by_id;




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

      } else {
        // Primary Gates
        if (gates_by_tag.count(tag)) continue;
        auto gate = std::make_unique<scram::mef::Gate>(tag);
        if (parent_v[r] < 0) {
          root_gate = gate.get();
        }
        gates_by_tag[tag] = gate.get();
 //       ft->Add(std::move(gate));
		 model->Add(std::move(gate));
      }
    }

    if (!root_gate) {
      Rcpp::stop("No top gate found (expected a gate row with parent < 0).");
    }



std::unordered_map<int, int> row_by_id;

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

      auto formula = std::make_unique<scram::mef::Formula>(op);
//     if (op == scram::mef::kAtleast) {
      if (op == scram::mef::Vote) {		  
        formula->min_number(static_cast<int>(p1_v[r]));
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

    switch (settings.algorithm()) {
      case scram::core::Algorithm::kBdd:
        return run_scram<scram::core::Bdd>(*root_gate, &model->mission_time(), settings, tree_name);
      case scram::core::Algorithm::kZbdd:
        return run_scram<scram::core::Zbdd>(*root_gate, &model->mission_time(), settings, tree_name);
      case scram::core::Algorithm::kMocus:
        return run_scram<scram::core::Mocus>(*root_gate, &model->mission_time(), settings, tree_name);
    }
    return R_NilValue;




Rcpp::List build_scram_return(
//    const scram::core::RiskAnalysis& analysis,
    const scram::core::Analysis& analysis,	
    const scram::core::Settings& settings,
    const std::string& tree_name) {
  
  Rcpp::List out;
  out["tree_name"] = tree_name;

  // 1. Minimal Cut Sets / Prime Implicants (FaultTreeAnalysis)
  if (!analysis.fault_tree_analyses().empty()) {
    const auto& fta = *analysis.fault_tree_analyses().begin()->second;
    const auto& products = fta.products();
    
    Rcpp::List cut_sets(products.size());
    Rcpp::NumericVector product_probs(products.size());
    
    R_xlen_t idx = 0;
    for (const auto& product : products) {
      Rcpp::CharacterVector literals(product.size());
      R_xlen_t lit_idx = 0;
      for (const auto& literal : product) {
        std::string name = literal.event.name();
        if (literal.complement) {
          name = "~" + name;  // Negated literal in prime implicants
        }
        literals[lit_idx++] = name;
      }
      cut_sets[idx] = literals;
      product_probs[idx] = scram::core::CalculateProbability(product);
      ++idx;
    }
    out["products"] = cut_sets;           // Cut sets or prime implicants
    out["product_probs"] = product_probs;
  }

  // 2. Top Event Probability (ProbabilityAnalysis)
  if (settings.probability_analysis() && !analysis.probability_analyses().empty()) {
    const auto& pa = *analysis.probability_analyses().begin()->second;
    out["probability"] = pa.p_total();
  }

  // 3. Importance Factors (ImportanceAnalysis)
  if (settings.importance_analysis() && !analysis.importance_analyses().empty()) {
    const auto& ia = *analysis.importance_analyses().begin()->second;
    const auto& factors = ia.importance();
    
    R_xlen_t n = factors.size();
    Rcpp::CharacterVector ev_names(n);
    Rcpp::NumericVector mif(n), cif(n), dif(n), raw(n), rrw(n);
    
    R_xlen_t i = 0;
    for (const auto& entry : factors) {
      ev_names[i] = entry.event.name();
      mif[i] = entry.factors.mif;  // Marginal (Birnbaum)
      cif[i] = entry.factors.cif;  // Criticality
      dif[i] = entry.factors.dif;  // Diagnostic (Fussell-Vesely)
      raw[i] = entry.factors.raw;  // Risk Achievement Worth
      rrw[i] = entry.factors.rrw;  // Risk Reduction Worth
      ++i;
    }
    out["importance"] = Rcpp::DataFrame::create(
      Rcpp::Named("event") = ev_names,
      Rcpp::Named("MIF")   = mif,
      Rcpp::Named("CIF")   = cif,
      Rcpp::Named("DIF")   = dif,
      Rcpp::Named("RAW")   = raw,
      Rcpp::Named("RRW")   = rrw
    );
  }

  // 4. Uncertainty Analysis (Monte Carlo / LHS)
  if (settings.uncertainty_analysis() && !analysis.uncertainty_analyses().empty()) {
    const auto& ua = *analysis.uncertainty_analyses().begin()->second;
    const auto& quantiles = ua.quantiles();
    
    out["uncertainty"] = Rcpp::List::create(
      Rcpp::Named("mean")      = ua.mean(),
      Rcpp::Named("sigma")     = ua.sigma(),
      Rcpp::Named("error_factor") = ua.error_factor(),
      Rcpp::Named("quantiles") = Rcpp::NumericVector(quantiles.begin(), quantiles.end())
    );
  }

  return out;

//  END_RCPP  
}


