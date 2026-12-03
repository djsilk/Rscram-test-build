#include "Rscram.h"

#include <unordered_map>
#include <vector>
#include "event.h"
#include "expression/constant.h"
#include "expression/exponential.h"
#include "fault_tree.h"
#include "model.h"

//Rcpp namespace items are specifically called below
//using namespace Rcpp;

SEXP smoke_test(SEXP chars_in, SEXP _ints_in, SEXP _nums_in)  {
// Unpack the "by type" argument vectors into ftree-like named Rcpp vectors
// Note: we are also recovering the name of the inputting ftree to use as fault-tree name
Rcpp::StringVector tag_v=chars_in;
int df_rows = tag_v.size()-1;
Rcpp::StringVector name[1];
name[0]=tag_v[df_rows];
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

////////// new smoke_test code //////////

std::string ft_name = Rcpp::as<std::string>(name[0]);

auto model = std::make_unique<scram::mef::Model>(ft_name + "_model");
auto ft = std::make_unique<scram::mef::FaultTree>(ft_name);

// Set mission time from root row (p2_v[0] == 8760)
if (p2_v[0] > 0) {
  model->mission_time().value(p2_v[0]);
}

std::unordered_map<int, std::vector<std::string>> children_by_parent;
std::vector<int> gate_rows;

// Pass 1: Instantiate BasicEvents and Gates, and record parent -> child links
for (int i = 0; i < df_rows; ++i) {
  std::string tag = Rcpp::as<std::string>(tag_v[i]);

  if (parent_v[i] > 0) {
    children_by_parent[parent_v[i]].push_back(tag);
  }

  //////////// will likely become a case block ////////////
  if (type_v[i] == 5) {  // Basic event (etype_v[i] == 1 -> Exponential)
    auto event = std::make_unique<scram::mef::BasicEvent>(tag);
    auto lambda = std::make_unique<scram::mef::ConstantExpression>(cfr_v[i]);
    auto exp_expr = std::make_unique<scram::mef::Exponential>(
        lambda.get(), &model->mission_time());

    event->expression(exp_expr.get());
    ft->Add(event.get());

    model->Add(std::move(lambda));
    model->Add(std::move(exp_expr));
    model->Add(std::move(event));
  } else if (type_v[i] >= 10) {  // Gate (10 = OR, 11 = AND)
    auto gate = std::make_unique<scram::mef::Gate>(tag);
    ft->Add(gate.get());
    model->Add(std::move(gate));
    gate_rows.push_back(i);
  }
}

// Pass 2: Attach Formulas to each Gate using Model::GetEvent()
for (int row : gate_rows) {
  std::string gate_tag = Rcpp::as<std::string>(tag_v[row]);
  int gate_id = id_v[row];

 ///////////// will need to expand this test for more than OR and AND /////////
  scram::mef::Operator op = (type_v[row] == 10) ? scram::mef::kOr : scram::mef::kAnd;
  auto formula = std::make_unique<scram::mef::Formula>(op);

  for (const auto& child_tag : children_by_parent[gate_id]) {
    formula->AddArgument(model->GetEvent(child_tag));
  }

  auto gate_arg = model->GetEvent(gate_tag);
  boost::get<scram::mef::Gate*>(gate_arg)->formula(std::move(formula));
}

ft->CollectTopEvents();
model->Add(std::move(ft));

// Read back from the live SCRAM Model to verify instantiation & evaluation
std::vector<std::string> out_events;
std::vector<double> out_scram_p;
for (const auto& ev : model->basic_events()) {
  ev->Validate();
  out_events.push_back(ev->name());
  out_scram_p.push_back(ev->p());
}

std::vector<std::string> out_gates;
std::vector<int> out_num_args;
for (const auto& g : model->gates()) {
  g->Validate();
  out_gates.push_back(g->name());
  out_num_args.push_back(g->formula().num_args());
}

return Rcpp::List::create(
    Rcpp::Named("mission_time") = model->mission_time().value(),
    Rcpp::Named("top_event") = model->fault_trees().begin()->get()->top_events().front()->name(),
    Rcpp::Named("events") = Rcpp::DataFrame::create(
        Rcpp::Named("tag") = out_events,
        Rcpp::Named("scram_p") = out_scram_p),
    Rcpp::Named("gates") = Rcpp::DataFrame::create(
        Rcpp::Named("tag") = out_gates,
        Rcpp::Named("num_args") = out_num_args)
);




}

