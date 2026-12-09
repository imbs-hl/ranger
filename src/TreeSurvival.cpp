/*-------------------------------------------------------------------------------
 This file is part of ranger.

 Copyright (c) [2014-2018] [Marvin N. Wright]

 This software may be modified and distributed under the terms of the MIT license.

 Please note that the C++ core of ranger is distributed under MIT license and the
 R package "ranger" under GPL3 license.
 #-------------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <iostream>
#include <iterator>
#include <numeric>

#include "utility.h"
#include "TreeSurvival.h"
#include "Data.h"

namespace ranger {

TreeSurvival::TreeSurvival(std::vector<double>* unique_timepoints, std::vector<size_t>* response_timepointIDs,
    size_t num_causes) :
    unique_timepoints(unique_timepoints), response_timepointIDs(response_timepointIDs), num_causes(num_causes), num_deaths(
        0), num_samples_at_risk(0) {
  this->num_timepoints = unique_timepoints->size();
}

TreeSurvival::TreeSurvival(std::vector<std::vector<size_t>>& child_nodeIDs, std::vector<size_t>& split_varIDs,
    std::vector<double>& split_values, std::vector<std::vector<double>> chf, std::vector<double>* unique_timepoints,
    std::vector<size_t>* response_timepointIDs, size_t num_causes) :
    Tree(child_nodeIDs, split_varIDs, split_values), unique_timepoints(unique_timepoints), response_timepointIDs(
        response_timepointIDs), num_causes(num_causes), chf(chf), num_deaths(0), num_samples_at_risk(0) {
  this->num_timepoints = unique_timepoints->size();
}

void TreeSurvival::allocateMemory() {
  // Number of deaths (per cause) and samples at risk for each timepoint
  num_deaths.resize(num_causes * num_timepoints);
  num_samples_at_risk.resize(num_timepoints);
}

void TreeSurvival::appendToFileInternal(std::ofstream& file) {  // #nocov start

  // Convert to vector without empty elements and save
  std::vector<size_t> terminal_nodes;
  std::vector<std::vector<double>> chf_vector;
  for (size_t i = 0; i < chf.size(); ++i) {
    if (!chf[i].empty()) {
      terminal_nodes.push_back(i);
      chf_vector.push_back(chf[i]);
    }
  }
  saveVector1D(terminal_nodes, file);
  saveVector2D(chf_vector, file);
} // #nocov end

void TreeSurvival::createEmptyNodeInternal() {
  chf.push_back(std::vector<double>());
}

void TreeSurvival::computeSurvival(size_t nodeID) {

  // Competing risks: Aalen-Johansen estimate of the cumulative incidence function of each cause
  if (num_causes > 1) {
    std::vector<double> cif(num_causes * num_timepoints);
    std::vector<double> cif_value(num_causes, 0);
    double survival = 1;
    for (size_t t = 0; t < num_timepoints; ++t) {
      if (num_samples_at_risk[t] != 0) {
        size_t num_events = 0;
        for (size_t k = 0; k < num_causes; ++k) {
          size_t num_events_cause = num_deaths[k * num_timepoints + t];
          cif_value[k] += survival * (double) num_events_cause / (double) num_samples_at_risk[t];
          num_events += num_events_cause;
        }
        survival *= 1 - (double) num_events / (double) num_samples_at_risk[t];
      }
      for (size_t k = 0; k < num_causes; ++k) {
        cif[k * num_timepoints + t] = cif_value[k];
      }
    }
    chf[nodeID] = cif;
    return;
  }

  std::vector<double> chf_temp;
  chf_temp.reserve(num_timepoints);
  double chf_value = 0;
  for (size_t i = 0; i < num_timepoints; ++i) {
    if (num_samples_at_risk[i] != 0) {
      chf_value += (double) num_deaths[i] / (double) num_samples_at_risk[i];
    }
    chf_temp.push_back(chf_value);
  }
  chf[nodeID] = chf_temp;
}

double TreeSurvival::computePredictionAccuracyInternal(std::vector<double>* prediction_error_casewise) {

  // Competing risks: Mean over causes of the concordance index of the summed cumulative incidence
  if (num_causes > 1) {
    double concordance = 0;
    std::vector<double> sum_cif(prediction_terminal_nodeIDs.size());
    for (size_t k = 0; k < num_causes; ++k) {
      for (size_t i = 0; i < prediction_terminal_nodeIDs.size(); ++i) {
        auto first = chf[prediction_terminal_nodeIDs[i]].begin() + k * num_timepoints;
        sum_cif[i] = std::accumulate(first, first + num_timepoints, 0.0);
      }
      concordance += computeConcordanceIndexCompetingRisks(*data, sum_cif, oob_sampleIDs, k + 1);
    }
    return concordance / num_causes;
  }

  // Compute summed chf for samples
  std::vector<double> sum_chf;
  for (size_t i = 0; i < prediction_terminal_nodeIDs.size(); ++i) {
    size_t terminal_nodeID = prediction_terminal_nodeIDs[i];
    sum_chf.push_back(std::accumulate(chf[terminal_nodeID].begin(), chf[terminal_nodeID].end(), 0.0));
  }

  // Return concordance index
  return computeConcordanceIndex(*data, sum_chf, oob_sampleIDs, prediction_error_casewise);
}

bool TreeSurvival::splitNodeInternal(size_t nodeID, std::vector<size_t>& possible_split_varIDs) {

  // Save node statistics
  if (save_node_stats) {
    size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];
    num_samples_nodes[nodeID] = num_samples_node;
    computeDeathCounts(nodeID);
    computeSurvival(nodeID);
  }
  
  // Stop if node is pure
  bool pure = true;
  double pure_time = 0;
  double pure_status = 0;
  for (size_t pos = start_pos[nodeID]; pos < end_pos[nodeID]; ++pos) {
    size_t sampleID = sampleIDs[pos];
    double time = data->get_y(sampleID, 0);
    double status = data->get_y(sampleID, 1);
    if (pos != start_pos[nodeID] && (time != pure_time || status != pure_status)) {
      pure = false;
      break;
    }
    pure_time = time;
    pure_status = status;
  }
  if (pure) {
    if (!save_node_stats) {
      computeDeathCounts(nodeID);
      computeSurvival(nodeID);
    }
    return true;
  }

  if (splitrule == MAXSTAT) {
    return findBestSplitMaxstat(nodeID, possible_split_varIDs);
  } else if (splitrule == EXTRATREES) {
    return findBestSplitExtraTrees(nodeID, possible_split_varIDs);
  } else {
    return findBestSplit(nodeID, possible_split_varIDs);
  }
}

bool TreeSurvival::findBestSplit(size_t nodeID, std::vector<size_t>& possible_split_varIDs) {

  double best_decrease = -1;
  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];
  size_t best_varID = 0;
  double best_value = 0;

  // Brier and competing risks splitting work on the event table of the node, shared by all split variables.
  // The death counts are only required to split with the other rules and in terminal nodes.
  bool use_event_table = usesEventTable();
  if (!save_node_stats && !use_event_table) {
    computeDeathCounts(nodeID);
  }

  // Stop if maximum node size or depth reached
  if (num_samples_node <= (*min_node_size)[0] || (nodeID >= last_left_nodeID && max_depth > 0 && depth >= max_depth)) {
    if (!save_node_stats) {
      if (use_event_table) {
        computeDeathCounts(nodeID);
      }
      computeSurvival(nodeID);
    }
    return true;
  }

  // Stop early if no split posssible
  if (num_samples_node >= 2 * (*min_bucket)[0]) {

    if (use_event_table) {
      computeNodeEventTable(nodeID);
    }

    // For all possible split variables
    for (auto& varID : possible_split_varIDs) {

      // Find best split value, if ordered consider all values as split values, else all 2-partitions
      if (use_event_table) {
        // No split possible without events
        if (!node_has_events) {
          break;
        }
        if (data->isOrderedVariable(varID)) {
          findBestSplitValueEventTable(nodeID, varID, best_value, best_varID, best_decrease);
        } else {
          findBestSplitValueEventTableUnordered(nodeID, varID, best_value, best_varID, best_decrease);
        }
      } else if (data->isOrderedVariable(varID)) {
        if (splitrule == LOGRANK) {
          findBestSplitValueLogRank(nodeID, varID, best_value, best_varID, best_decrease);
        } else if (splitrule == AUC || splitrule == AUC_IGNORE_TIES) {
          findBestSplitValueAUC(nodeID, varID, best_value, best_varID, best_decrease);
        }
      } else {
        findBestSplitValueLogRankUnordered(nodeID, varID, best_value, best_varID, best_decrease);
      }

    }
  }

  // Stop and save CHF if no good split found (this is terminal node).
  if (best_decrease < 0) {
    if (!save_node_stats) {
      if (use_event_table) {
        computeDeathCounts(nodeID);
      }
      computeSurvival(nodeID);
    }
    return true;
  } else {
    // If not terminal node save best values
    split_varIDs[nodeID] = best_varID;
    split_values[nodeID] = best_value;
    
    // Save split statistics
    if (save_node_stats) {
      split_stats[nodeID] = best_decrease;
    }

    // Compute decrease of impurity for this node and add to variable importance if needed
    if (importance_mode == IMP_GINI || importance_mode == IMP_GINI_CORRECTED) {
      addImpurityImportance(nodeID, best_varID, best_decrease);
    }

    // Regularization
    saveSplitVarID(best_varID);

    return false;
  }
}

bool TreeSurvival::findBestSplitMaxstat(size_t nodeID, std::vector<size_t>& possible_split_varIDs) {

  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];

  // Stop if maximum node size or depth reached
  if (num_samples_node <= (*min_node_size)[0] || (nodeID >= last_left_nodeID && max_depth > 0 && depth >= max_depth)) {
    if (!save_node_stats) {
      computeDeathCounts(nodeID);
      computeSurvival(nodeID);
    }
    return true;
  }

  // Compute scores
  std::vector<double> time;
  time.reserve(num_samples_node);
  std::vector<double> status;
  status.reserve(num_samples_node);
  for (size_t pos = start_pos[nodeID]; pos < end_pos[nodeID]; ++pos) {
    size_t sampleID = sampleIDs[pos];
    time.push_back(data->get_y(sampleID, 0));
    status.push_back(data->get_y(sampleID, 1));
  }
  std::vector<double> scores = logrankScores(time, status);

  // Save split stats
  std::vector<double> pvalues;
  pvalues.reserve(possible_split_varIDs.size());
  std::vector<double> values;
  values.reserve(possible_split_varIDs.size());
  std::vector<double> candidate_varIDs;
  candidate_varIDs.reserve(possible_split_varIDs.size());
  std::vector<double> test_statistics;
  test_statistics.reserve(possible_split_varIDs.size());

  // Compute p-values
  for (auto& varID : possible_split_varIDs) {

    // Get all observations
    std::vector<double> x;
    x.reserve(num_samples_node);
    for (size_t pos = start_pos[nodeID]; pos < end_pos[nodeID]; ++pos) {
      size_t sampleID = sampleIDs[pos];
      x.push_back(data->get_x(sampleID, varID));
    }

    // Order by x
    std::vector<size_t> indices = order(x, false);
    //std::vector<size_t> indices = orderInData(data, sampleIDs[nodeID], varID, false);

    // Compute maximally selected rank statistics
    double best_maxstat;
    double best_split_value;
    maxstat(scores, x, indices, best_maxstat, best_split_value, minprop, 1 - minprop);
    //maxstatInData(scores, data, sampleIDs[nodeID], varID, indices, best_maxstat, best_split_value, minprop, 1 - minprop);

    if (best_maxstat > -1) {
      // Compute number of samples left of cutpoints
      std::vector<size_t> num_samples_left = numSamplesLeftOfCutpoint(x, indices);
      //std::vector<size_t> num_samples_left = numSamplesLeftOfCutpointInData(data, sampleIDs[nodeID], varID, indices);

      // Remove largest cutpoint (all observations left)
      num_samples_left.pop_back();

      // Use unadjusted p-value if only 1 split point
      double pvalue;
      if (num_samples_left.size() == 1) {
        pvalue = maxstatPValueUnadjusted(best_maxstat);
      } else {
        // Compute p-values
        double pvalue_lau92 = maxstatPValueLau92(best_maxstat, minprop, 1 - minprop);
        double pvalue_lau94 = maxstatPValueLau94(best_maxstat, minprop, 1 - minprop, num_samples_node,
            num_samples_left);

        // Use minimum of Lau92 and Lau94
        pvalue = std::min(pvalue_lau92, pvalue_lau94);
      }

      // Save split stats
      pvalues.push_back(pvalue);
      values.push_back(best_split_value);
      candidate_varIDs.push_back(varID);
      test_statistics.push_back(best_maxstat);
    }
  }

  double adjusted_best_pvalue = std::numeric_limits<double>::max();
  size_t best_varID = 0;
  double best_value = 0;
  double best_maxstat = 0;

  if (pvalues.size() > 0) {
    // Adjust p-values with Benjamini/Hochberg
    std::vector<double> adjusted_pvalues = adjustPvalues(pvalues);

    double min_pvalue = std::numeric_limits<double>::max();
    for (size_t i = 0; i < pvalues.size(); ++i) {
      if (pvalues[i] < min_pvalue) {
        min_pvalue = pvalues[i];
        best_varID = candidate_varIDs[i];
        best_value = values[i];
        adjusted_best_pvalue = adjusted_pvalues[i];
        best_maxstat = test_statistics[i];
      }
    }
  }

  // Stop and save CHF if no good split found (this is terminal node).
  if (adjusted_best_pvalue > alpha) {
    if (!save_node_stats) {
      computeDeathCounts(nodeID);
      computeSurvival(nodeID);
    }
    return true;
  } else {
    // If not terminal node save best values
    split_varIDs[nodeID] = best_varID;
    split_values[nodeID] = best_value;
    
    // Save split statistics
    if (save_node_stats) {
      split_stats[nodeID] = best_maxstat;
    }

    // Compute decrease of impurity for this node and add to variable importance if needed
    if (importance_mode == IMP_GINI || importance_mode == IMP_GINI_CORRECTED) {
      addImpurityImportance(nodeID, best_varID, best_maxstat);
    }

    return false;
  }
}

void TreeSurvival::computeDeathCounts(size_t nodeID) {

  // Initialize
  std::fill(num_deaths.begin(), num_deaths.end(), 0);
  std::fill(num_samples_at_risk.begin(), num_samples_at_risk.end(), 0);

  for (size_t pos = start_pos[nodeID]; pos < end_pos[nodeID]; ++pos) {
    size_t sampleID = sampleIDs[pos];
    double survival_time = data->get_y(sampleID, 0);

    size_t t = 0;
    while (t < num_timepoints && (*unique_timepoints)[t] < survival_time) {
      ++num_samples_at_risk[t];
      ++t;
    }

    // Now t is the survival time, add to at risk and to death if death
    if (t < num_timepoints) {
      ++num_samples_at_risk[t];
      double status = data->get_y(sampleID, 1);
      if (num_causes > 1) {
        // Competing risks: Status is the cause of the event
        if (status >= 1) {
          ++num_deaths[((size_t) status - 1) * num_timepoints + t];
        }
      } else if (status == 1) {
        ++num_deaths[t];
      }
    }
  }
}

void TreeSurvival::computeNodeEventTable(size_t nodeID) {

  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];
  node_has_events = false;
  if (num_timepoints == 0) {
    return;
  }
  double last_timepoint = (*unique_timepoints)[num_timepoints - 1];

  // Timepoint ID and cause of each sample, same conventions as in computeDeathCounts()
  sample_timepointID.resize(num_samples_node);
  sample_event.resize(num_samples_node);
  for (size_t i = 0; i < num_samples_node; ++i) {
    size_t sampleID = sampleIDs[start_pos[nodeID] + i];

    // Samples observed longer than the last timepoint are at risk at all timepoints and still under observation
    // after, they get an ID after the last timepoint and never have an event
    if (data->get_y(sampleID, 0) > last_timepoint) {
      sample_timepointID[i] = num_timepoints;
      sample_event[i] = NO_EVENT;
      continue;
    }
    sample_timepointID[i] = (*response_timepointIDs)[sampleID];

    // Save cause in sample_event for now, replaced by index in event table below
    double status = data->get_y(sampleID, 1);
    if (status >= 1) {
      sample_event[i] = (size_t) status - 1;
      node_has_events = true;
    } else {
      sample_event[i] = NO_EVENT;
    }
  }

  // Timepoints of the samples in this node
  node_timepointIDs = sample_timepointID;
  std::sort(node_timepointIDs.begin(), node_timepointIDs.end());
  node_timepointIDs.erase(std::unique(node_timepointIDs.begin(), node_timepointIDs.end()), node_timepointIDs.end());
  size_t num_node_timepoints = node_timepointIDs.size();

  // Count events and samples at risk
  node_num_events.assign(num_causes * num_node_timepoints, 0);
  node_num_at_risk.assign(num_node_timepoints, 0);
  sample_exit.resize(num_samples_node);
  std::vector<size_t> num_exits(num_node_timepoints + 1, 0);
  for (size_t i = 0; i < num_samples_node; ++i) {
    // A sample is at risk at all node timepoints up to its own timepoint
    sample_exit[i] = std::upper_bound(node_timepointIDs.begin(), node_timepointIDs.end(), sample_timepointID[i])
        - node_timepointIDs.begin();
    ++num_exits[sample_exit[i]];

    if (sample_event[i] != NO_EVENT) {
      sample_event[i] = sample_event[i] * num_node_timepoints + sample_exit[i] - 1;
      ++node_num_events[sample_event[i]];
    }
  }
  size_t num_at_risk = num_samples_node;
  for (size_t j = 0; j < num_node_timepoints; ++j) {
    num_at_risk -= num_exits[j];
    node_num_at_risk[j] = num_at_risk;
  }

  left_num_exits.resize(num_node_timepoints + 1);
  left_num_events.resize(num_causes * num_node_timepoints);
}

void TreeSurvival::resetLeftChild() {
  std::fill(left_num_exits.begin(), left_num_exits.end(), 0);
  std::fill(left_num_events.begin(), left_num_events.end(), 0);
}

void TreeSurvival::addToLeftChild(size_t node_pos) {
  ++left_num_exits[sample_exit[node_pos]];
  if (sample_event[node_pos] != NO_EVENT) {
    ++left_num_events[sample_event[node_pos]];
  }
}

void TreeSurvival::findBestSplitValueEventTable(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
    double& best_decrease) {

  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];

  // Sort samples in node by covariate value
  std::vector<std::pair<double, size_t>> sorted;
  sorted.reserve(num_samples_node);
  for (size_t i = 0; i < num_samples_node; ++i) {
    sorted.emplace_back(data->get_x(sampleIDs[start_pos[nodeID] + i], varID), i);
  }
  std::sort(sorted.begin(), sorted.end());

  // Try next variable if all equal for this
  if (sorted.front().first == sorted.back().first) {
    return;
  }

  // Move samples from the right to the left child one by one and evaluate all splits between different values
  resetLeftChild();
  for (size_t i = 0; i < num_samples_node - 1; ++i) {
    addToLeftChild(sorted[i].second);

    // No split between equal values
    if (sorted[i].first == sorted[i + 1].first) {
      continue;
    }

    // Stop if minimal bucket size reached
    size_t num_samples_left_child = i + 1;
    size_t num_samples_right_child = num_samples_node - num_samples_left_child;
    if (num_samples_right_child < (*min_bucket)[0]) {
      break;
    }
    if (num_samples_left_child < (*min_bucket)[0]) {
      continue;
    }

    double decrease = computeSplitStatistic(num_samples_left_child, num_samples_node);
    if (decrease <= 0) {
      continue;
    }

    // Regularization
    regularize(decrease, varID);

    if (decrease > best_decrease) {
      best_value = (sorted[i].first + sorted[i + 1].first) / 2;
      best_varID = varID;
      best_decrease = decrease;

      // Use smaller value if average is numerically the same as the larger value
      if (best_value == sorted[i + 1].first) {
        best_value = sorted[i].first;
      }
    }
  }
}

void TreeSurvival::findBestSplitValueEventTableUnordered(size_t nodeID, size_t varID, double& best_value,
    size_t& best_varID, double& best_decrease) {

  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];

  // Create possible split values
  std::vector<double> factor_levels;
  data->getAllValues(factor_levels, sampleIDs, varID, start_pos[nodeID], end_pos[nodeID]);

  // Try next variable if all equal for this
  if (factor_levels.size() < 2) {
    return;
  }

  // Number of possible splits is 2^num_levels
  size_t num_splits = (1ULL << factor_levels.size());

  // Compute split statistic for each possible split
  // Split where all left (0) or all right (1) are excluded
  // The second half of numbers is just left/right switched the first half -> Exclude second half
  for (size_t local_splitID = 1; local_splitID < num_splits / 2; ++local_splitID) {

    // Compute overall splitID by shifting local factorIDs to global positions
    size_t splitID = 0;
    for (size_t j = 0; j < factor_levels.size(); ++j) {
      if ((local_splitID & (1ULL << j))) {
        double level = factor_levels[j];
        size_t factorID = floor(level) - 1;
        splitID = splitID | (1ULL << factorID);
      }
    }

    // Samples go to the right child if bitwise splitID at position factorID is 1
    resetLeftChild();
    size_t num_samples_left_child = 0;
    for (size_t i = 0; i < num_samples_node; ++i) {
      double value = data->get_x(sampleIDs[start_pos[nodeID] + i], varID);
      size_t factorID = floor(value) - 1;
      if (!(splitID & (1ULL << factorID))) {
        addToLeftChild(i);
        ++num_samples_left_child;
      }
    }

    // Stop if minimal bucket size reached
    size_t num_samples_right_child = num_samples_node - num_samples_left_child;
    if (num_samples_right_child < (*min_bucket)[0] || num_samples_left_child < (*min_bucket)[0]) {
      continue;
    }

    double decrease = computeSplitStatistic(num_samples_left_child, num_samples_node);
    if (decrease <= 0) {
      continue;
    }

    // Regularization
    regularize(decrease, varID);

    if (decrease > best_decrease) {
      best_value = splitID;
      best_varID = varID;
      best_decrease = decrease;
    }
  }
}

double TreeSurvival::computeBrierDecrease(size_t num_samples_left, size_t num_samples_node) {

  // Decrease of the Brier score by the split, summed over all causes k and timepoints t:
  //   sum_t N_left(t) * N_right(t) / (N_left(t) + N_right(t)) * sum_k (F_k,left(t) - F_k,right(t))^2,
  // where F_k is the Aalen-Johansen estimate of the cumulative incidence function of cause k in a child node
  // (one minus the Kaplan-Meier estimate for a single cause) and N(t) the effective sample size of a child node.
  //
  // Effective sample size: N(t) = n * G(t), with n the number of samples and G(t) the Kaplan-Meier estimate of the
  // probability to be uncensored at t in the child node. This is the number of samples still under observation
  // after t divided by the event-free survival S(t). Censoring increases the variance of the estimated curves,
  // weighting with the plain sample sizes would favor splits by variables related to censoring.
  // Without censoring N(t) = n and the statistic is the decrease of the summed variances (Gini impurities) of the
  // event indicators 1(T <= t, cause = k), i.e. of the empirical Brier score.

  size_t num_node_timepoints = node_timepointIDs.size();
  size_t num_samples_right = num_samples_node - num_samples_left;

  // Use the stack for the common small numbers of causes
  const size_t max_causes_stack = 8;
  double stack_left[max_causes_stack] = { 0 };
  double stack_right[max_causes_stack] = { 0 };
  std::vector<double> heap;
  double* cif_left = stack_left;
  double* cif_right = stack_right;
  if (num_causes > max_causes_stack) {
    heap.assign(2 * num_causes, 0);
    cif_left = heap.data();
    cif_right = heap.data() + num_causes;
  }

  double survival_left = 1;
  double survival_right = 1;
  double effective_size_left = (double) num_samples_left;
  double effective_size_right = (double) num_samples_right;
  size_t num_at_risk_left = num_samples_left - left_num_exits[0];
  double sum_squares = 0;
  double sum = 0;

  for (size_t j = 0; j < num_node_timepoints; ++j) {
    size_t num_at_risk_right = node_num_at_risk[j] - num_at_risk_left;

    // Update cumulative incidences and event-free survival in both children
    size_t num_events_left = 0;
    size_t num_events_right = 0;
    for (size_t k = 0; k < num_causes; ++k) {
      size_t events_left = left_num_events[k * num_node_timepoints + j];
      size_t events_right = node_num_events[k * num_node_timepoints + j] - events_left;
      if (events_left > 0) {
        cif_left[k] += survival_left * (double) events_left / (double) num_at_risk_left;
        num_events_left += events_left;
      }
      if (events_right > 0) {
        cif_right[k] += survival_right * (double) events_right / (double) num_at_risk_right;
        num_events_right += events_right;
      }
    }
    if (num_events_left > 0) {
      // Exactly zero if all remaining samples had an event
      survival_left = (num_events_left == num_at_risk_left) ? 0 : survival_left * (1 - (double) num_events_left
          / (double) num_at_risk_left);
    }
    if (num_events_right > 0) {
      survival_right = (num_events_right == num_at_risk_right) ? 0 : survival_right * (1 - (double) num_events_right
          / (double) num_at_risk_right);
    }
    if (num_events_left > 0 || num_events_right > 0) {
      sum_squares = 0;
      for (size_t k = 0; k < num_causes; ++k) {
        double diff = cif_left[k] - cif_right[k];
        sum_squares += diff * diff;
      }
    }

    // Effective sample sizes from the samples still under observation after this timepoint.
    // Keep the last value if the survival dropped to zero, the censoring distribution is not identified after.
    num_at_risk_left -= left_num_exits[j + 1];
    num_at_risk_right = (j + 1 < num_node_timepoints) ? node_num_at_risk[j + 1] - num_at_risk_left : 0;
    if (survival_left > 0) {
      effective_size_left = (double) num_at_risk_left / survival_left;
    }
    if (survival_right > 0) {
      effective_size_right = (double) num_at_risk_right / survival_right;
    }

    // Nothing to compare as soon as one child is not under observation anymore
    if (effective_size_left <= 0 || effective_size_right <= 0) {
      break;
    }

    // Curves are constant until the next timepoint of the node, count all timepoints until then
    // (none if this is the ID after the last timepoint)
    size_t next_timepointID = (j + 1 < num_node_timepoints) ? node_timepointIDs[j + 1] : num_timepoints;
    if (next_timepointID <= node_timepointIDs[j]) {
      break;
    }
    sum += sum_squares * (double) (next_timepointID - node_timepointIDs[j]) * effective_size_left
        * effective_size_right / (effective_size_left + effective_size_right);
  }

  return sum / (double) num_timepoints;
}

double TreeSurvival::computeLogRankCompetingRisks(size_t num_samples_left) {

  // Log-rank statistic for competing risks: Sum over the causes k of the squared standardized log-rank statistics
  //   sum_k U_k^2 / V_k,
  // with the score U_k and variance V_k of the log-rank test for the cause-specific hazard of cause k (events of
  // other causes are censored). All causes are weighted equally. In contrast to a composite of the summed scores,
  // |sum_k U_k| / sqrt(sum_k V_k), opposite effects on the causes do not cancel out.
  // For a single cause this is the squared log-rank statistic.

  size_t num_node_timepoints = node_timepointIDs.size();
  double sum_squares = 0;
  bool has_variance = false;

  for (size_t k = 0; k < num_causes; ++k) {
    double numerator = 0;
    double denominator_squared = 0;
    size_t num_at_risk_left = num_samples_left - left_num_exits[0];

    for (size_t j = 0; j < num_node_timepoints; ++j) {
      double di = (double) node_num_events[k * num_node_timepoints + j];
      if (di > 0) {
        double di1 = (double) left_num_events[k * num_node_timepoints + j];
        double Yi = (double) node_num_at_risk[j];
        double Yi1 = (double) num_at_risk_left;
        numerator += di1 - Yi1 * (di / Yi);
        if (node_num_at_risk[j] >= 2) {
          denominator_squared += (Yi1 / Yi) * (1.0 - Yi1 / Yi) * ((Yi - di) / (Yi - 1)) * di;
        }
      }

      // Reduce number of samples at risk for next timepoint
      num_at_risk_left -= left_num_exits[j + 1];
    }

    if (denominator_squared > 0) {
      sum_squares += numerator * numerator / denominator_squared;
      has_variance = true;
    }
  }

  if (!has_variance) {
    return -1;
  }
  return sum_squares;
}

void TreeSurvival::computeChildDeathCounts(size_t nodeID, size_t varID, std::vector<double>& possible_split_values,
    std::vector<size_t>& num_samples_right_child, std::vector<size_t>& delta_samples_at_risk_right_child,
    std::vector<size_t>& num_deaths_right_child, size_t num_splits) {

  // Count deaths in right child per timepoint and possbile split
  for (size_t pos = start_pos[nodeID]; pos < end_pos[nodeID]; ++pos) {
    size_t sampleID = sampleIDs[pos];
    double value = data->get_x(sampleID, varID);
    size_t survival_timeID = (*response_timepointIDs)[sampleID];

    // Count deaths until split_value reached
    for (size_t i = 0; i < num_splits; ++i) {

      if (value > possible_split_values[i]) {
        ++num_samples_right_child[i];
        ++delta_samples_at_risk_right_child[i * num_timepoints + survival_timeID];
        if (data->get_y(sampleID, 1) == 1) {
          ++num_deaths_right_child[i * num_timepoints + survival_timeID];
        }
      } else {
        break;
      }
    }
  }
}

void TreeSurvival::findBestSplitValueLogRank(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
    double& best_logrank) {

  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];

  // Create possible split values
  std::vector<double> possible_split_values;
  data->getAllValues(possible_split_values, sampleIDs, varID, start_pos[nodeID], end_pos[nodeID]);

  // Try next variable if all equal for this
  if (possible_split_values.size() < 2) {
    return;
  }

  // -1 because no split possible at largest value
  size_t num_splits = possible_split_values.size() - 1;

  // Initialize
  std::vector<size_t> num_deaths_right_child(num_splits * num_timepoints);
  std::vector<size_t> delta_samples_at_risk_right_child(num_splits * num_timepoints);
  std::vector<size_t> num_samples_right_child(num_splits);

  computeChildDeathCounts(nodeID, varID, possible_split_values, num_samples_right_child,
      delta_samples_at_risk_right_child, num_deaths_right_child, num_splits);

  // Compute logrank test for all splits and use best
  for (size_t i = 0; i < num_splits; ++i) {
    double numerator = 0;
    double denominator_squared = 0;

    // Stop if minimal bucket size reached
    size_t num_samples_left_child = num_samples_node - num_samples_right_child[i];
    if (num_samples_right_child[i] < (*min_bucket)[0] || num_samples_left_child < (*min_bucket)[0]) {
      continue;
    }

    // Compute logrank test statistic for this split
    size_t num_samples_at_risk_right_child = num_samples_right_child[i];
    for (size_t t = 0; t < num_timepoints; ++t) {
      if (num_samples_at_risk[t] < 2 || num_samples_at_risk_right_child < 1) {
        break;
      }

      if (num_deaths[t] > 0) {
        // Numerator and demoninator for log-rank test, notation from Ishwaran et al.
        double di = (double) num_deaths[t];
        double di1 = (double) num_deaths_right_child[i * num_timepoints + t];
        double Yi = (double) num_samples_at_risk[t];
        double Yi1 = (double) num_samples_at_risk_right_child;
        numerator += di1 - Yi1 * (di / Yi);
        denominator_squared += (Yi1 / Yi) * (1.0 - Yi1 / Yi) * ((Yi - di) / (Yi - 1)) * di;
      }

      // Reduce number of samples at risk for next timepoint
      num_samples_at_risk_right_child -= delta_samples_at_risk_right_child[i * num_timepoints + t];

    }
    double logrank = -1;
    if (denominator_squared != 0) {
      logrank = fabs(numerator / sqrt(denominator_squared));
    }

    // Regularization
    regularize(logrank, varID);

    if (logrank > best_logrank) {
      best_value = (possible_split_values[i] + possible_split_values[i + 1]) / 2;
      best_varID = varID;
      best_logrank = logrank;

      // Use smaller value if average is numerically the same as the larger value
      if (best_value == possible_split_values[i + 1]) {
        best_value = possible_split_values[i];
      }
    }
  }
}

void TreeSurvival::findBestSplitValueLogRankUnordered(size_t nodeID, size_t varID, double& best_value,
    size_t& best_varID, double& best_logrank) {

  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];

  // Create possible split values
  std::vector<double> factor_levels;
  data->getAllValues(factor_levels, sampleIDs, varID, start_pos[nodeID], end_pos[nodeID]);

  // Try next variable if all equal for this
  if (factor_levels.size() < 2) {
    return;
  }

  // Number of possible splits is 2^num_levels
  size_t num_splits = (1ULL << factor_levels.size());

  // Compute logrank test statistic for each possible split
  // Split where all left (0) or all right (1) are excluded
  // The second half of numbers is just left/right switched the first half -> Exclude second half
  for (size_t local_splitID = 1; local_splitID < num_splits / 2; ++local_splitID) {

    // Compute overall splitID by shifting local factorIDs to global positions
    size_t splitID = 0;
    for (size_t j = 0; j < factor_levels.size(); ++j) {
      if ((local_splitID & (1ULL << j))) {
        double level = factor_levels[j];
        size_t factorID = floor(level) - 1;
        splitID = splitID | (1ULL << factorID);
      }
    }

    // Initialize
    std::vector<size_t> num_deaths_right_child(num_timepoints);
    std::vector<size_t> delta_samples_at_risk_right_child(num_timepoints);
    size_t num_samples_right_child = 0;
    double numerator = 0;
    double denominator_squared = 0;

    // Count deaths in right child per timepoint
    for (size_t pos = start_pos[nodeID]; pos < end_pos[nodeID]; ++pos) {
      size_t sampleID = sampleIDs[pos];
      size_t survival_timeID = (*response_timepointIDs)[sampleID];
      double value = data->get_x(sampleID, varID);
      size_t factorID = floor(value) - 1;

      // If in right child, count
      // In right child, if bitwise splitID at position factorID is 1
      if ((splitID & (1ULL << factorID))) {
        ++num_samples_right_child;
        ++delta_samples_at_risk_right_child[survival_timeID];
        if (data->get_y(sampleID, 1) == 1) {
          ++num_deaths_right_child[survival_timeID];
        }
      }

    }

    // Stop if minimal bucket size reached
    size_t num_samples_left_child = num_samples_node - num_samples_right_child;
    if (num_samples_right_child < (*min_bucket)[0] || num_samples_left_child < (*min_bucket)[0]) {
      continue;
    }

    // Compute logrank test statistic for this split
    size_t num_samples_at_risk_right_child = num_samples_right_child;
    for (size_t t = 0; t < num_timepoints; ++t) {
      if (num_samples_at_risk[t] < 2 || num_samples_at_risk_right_child < 1) {
        break;
      }

      if (num_deaths[t] > 0) {
        // Numerator and demoninator for log-rank test, notation from Ishwaran et al.
        double di = (double) num_deaths[t];
        double di1 = (double) num_deaths_right_child[t];
        double Yi = (double) num_samples_at_risk[t];
        double Yi1 = (double) num_samples_at_risk_right_child;
        numerator += di1 - Yi1 * (di / Yi);
        denominator_squared += (Yi1 / Yi) * (1.0 - Yi1 / Yi) * ((Yi - di) / (Yi - 1)) * di;
      }

      // Reduce number of samples at risk for next timepoint
      num_samples_at_risk_right_child -= delta_samples_at_risk_right_child[t];
    }
    double logrank = -1;
    if (denominator_squared != 0) {
      logrank = fabs(numerator / sqrt(denominator_squared));
    }

    // Regularization
    regularize(logrank, varID);

    if (logrank > best_logrank) {
      best_value = splitID;
      best_varID = varID;
      best_logrank = logrank;
    }
  }
}

void TreeSurvival::findBestSplitValueAUC(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
    double& best_auc) {

  // Create possible split values
  std::vector<double> possible_split_values;
  data->getAllValues(possible_split_values, sampleIDs, varID, start_pos[nodeID], end_pos[nodeID]);

  // Try next variable if all equal for this
  if (possible_split_values.size() < 2) {
    return;
  }

  size_t num_node_samples = end_pos[nodeID] - start_pos[nodeID];
  size_t num_splits = possible_split_values.size() - 1;
  size_t num_possible_pairs = num_node_samples * (num_node_samples - 1) / 2;

  // Initialize
  std::vector<double> num_count(num_splits, num_possible_pairs);
  std::vector<double> num_total(num_splits, num_possible_pairs);
  std::vector<size_t> num_samples_left_child(num_splits);

  // For all pairs
  for (size_t k = start_pos[nodeID]; k < end_pos[nodeID]; ++k) {
    size_t sample_k = sampleIDs[k];
    double time_k = data->get_y(sample_k, 0);
    double status_k = data->get_y(sample_k, 1);
    double value_k = data->get_x(sample_k, varID);

    // Count samples in left node
    for (size_t i = 0; i < num_splits; ++i) {
      double split_value = possible_split_values[i];
      if (value_k <= split_value) {
        ++num_samples_left_child[i];
      }
    }

    for (size_t l = k + 1; l < end_pos[nodeID]; ++l) {
      size_t sample_l = sampleIDs[l];
      double time_l = data->get_y(sample_l, 0);
      double status_l = data->get_y(sample_l, 1);
      double value_l = data->get_x(sample_l, varID);

      // Compute split
      computeAucSplit(time_k, time_l, status_k, status_l, value_k, value_l, num_splits, possible_split_values,
          num_count, num_total);
    }
  }

  for (size_t i = 0; i < num_splits; ++i) {
    // Do not consider this split point if fewer than min_bucket samples in one node
    size_t num_samples_right_child = num_node_samples - num_samples_left_child[i];
    if (num_samples_left_child[i] < (*min_bucket)[0] || num_samples_right_child < (*min_bucket)[0]) {
      continue;
    } else {
      double auc = fabs((num_count[i] / 2) / num_total[i] - 0.5);

      // Regularization
      regularize(auc, varID);

      if (auc > best_auc) {
        best_value = (possible_split_values[i] + possible_split_values[i + 1]) / 2;
        best_varID = varID;
        best_auc = auc;

        // Use smaller value if average is numerically the same as the larger value
        if (best_value == possible_split_values[i + 1]) {
          best_value = possible_split_values[i];
        }
      }
    }
  }
}

void TreeSurvival::computeAucSplit(double time_k, double time_l, double status_k, double status_l, double value_k,
    double value_l, size_t num_splits, std::vector<double>& possible_split_values, std::vector<double>& num_count,
    std::vector<double>& num_total) {

  bool ignore_pair = false;
  bool do_nothing = false;

  double value_smaller = 0;
  double value_larger = 0;
  double status_smaller = 0;

  if (time_k < time_l) {
    value_smaller = value_k;
    value_larger = value_l;
    status_smaller = status_k;
  } else if (time_l < time_k) {
    value_smaller = value_l;
    value_larger = value_k;
    status_smaller = status_l;
  } else {
    // Tie in survival time
    if (status_k == 0 || status_l == 0) {
      ignore_pair = true;
    } else {
      if (splitrule == AUC_IGNORE_TIES) {
        ignore_pair = true;
      } else {
        if (value_k == value_l) {
          // Tie in survival time and in covariate
          ignore_pair = true;
        } else {
          // Tie in survival time in covariate
          do_nothing = true;
        }
      }
    }
  }

  // Do not count if smaller time censored
  if (status_smaller == 0) {
    ignore_pair = true;
  }

  if (ignore_pair) {
    for (size_t i = 0; i < num_splits; ++i) {
      --num_count[i];
      --num_total[i];
    }
  } else if (do_nothing) {
    // Do nothing
  } else {
    for (size_t i = 0; i < num_splits; ++i) {
      double split_value = possible_split_values[i];

      if (value_smaller <= split_value && value_larger > split_value) {
        ++num_count[i];
      } else if (value_smaller > split_value && value_larger <= split_value) {
        --num_count[i];
      } else if (value_smaller <= split_value && value_larger <= split_value) {
        break;
      }
    }
  }

}

bool TreeSurvival::findBestSplitExtraTrees(size_t nodeID, std::vector<size_t>& possible_split_varIDs) {

  double best_decrease = -1;
  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];
  size_t best_varID = 0;
  double best_value = 0;

  if (!save_node_stats) {
    computeDeathCounts(nodeID);
  }

  // Stop if maximum node size or depth reached
  if (num_samples_node <= (*min_node_size)[0] || (nodeID >= last_left_nodeID && max_depth > 0 && depth >= max_depth)) {
    if (!save_node_stats) {
      computeSurvival(nodeID);
    }
    return true;
  }

  // Stop early if no split posssible
  if (num_samples_node >= 2 * (*min_bucket)[0]) {

    // For all possible split variables
    for (auto& varID : possible_split_varIDs) {

      // Find best split value, if ordered consider all values as split values, else all 2-partitions
      if (data->isOrderedVariable(varID)) {
        findBestSplitValueExtraTrees(nodeID, varID, best_value, best_varID, best_decrease);
      } else {
        findBestSplitValueExtraTreesUnordered(nodeID, varID, best_value, best_varID, best_decrease);
      }

    }
  }

  // Stop and save CHF if no good split found (this is terminal node).
  if (best_decrease < 0) {
    if (!save_node_stats) {
      computeSurvival(nodeID);
    }
    return true;
  } else {
    // If not terminal node save best values
    split_varIDs[nodeID] = best_varID;
    split_values[nodeID] = best_value;
    
    // Save split statistics
    if (save_node_stats) {
      split_stats[nodeID] = best_decrease;
    }

    // Compute decrease of impurity for this node and add to variable importance if needed
    if (importance_mode == IMP_GINI || importance_mode == IMP_GINI_CORRECTED) {
      addImpurityImportance(nodeID, best_varID, best_decrease);
    }

    // Regularization
    saveSplitVarID(best_varID);

    return false;
  }
}

void TreeSurvival::findBestSplitValueExtraTrees(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
    double& best_logrank) {

  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];

  // Get min/max values of covariate in node
  double min;
  double max;
  data->getMinMaxValues(min, max, sampleIDs, varID, start_pos[nodeID], end_pos[nodeID]);

  // Try next variable if all equal for this
  if (min == max) {
    return;
  }

  // Create possible split values: Draw randomly between min and max
  std::vector<double> possible_split_values;
  std::uniform_real_distribution<double> udist(min, max);
  possible_split_values.reserve(num_random_splits);
  for (size_t i = 0; i < num_random_splits; ++i) {
    possible_split_values.push_back(udist(random_number_generator));
  }
  if (num_random_splits > 1) {
    std::sort(possible_split_values.begin(), possible_split_values.end());
  }

  size_t num_splits = possible_split_values.size();

  // Initialize
  std::vector<size_t> num_deaths_right_child(num_splits * num_timepoints);
  std::vector<size_t> delta_samples_at_risk_right_child(num_splits * num_timepoints);
  std::vector<size_t> num_samples_right_child(num_splits);

  computeChildDeathCounts(nodeID, varID, possible_split_values, num_samples_right_child,
      delta_samples_at_risk_right_child, num_deaths_right_child, num_splits);

  // Compute logrank test for all splits and use best
  for (size_t i = 0; i < num_splits; ++i) {
    double numerator = 0;
    double denominator_squared = 0;

    // Stop if minimal node size reached
    size_t num_samples_left_child = num_samples_node - num_samples_right_child[i];
    if (num_samples_right_child[i] < (*min_bucket)[0] || num_samples_left_child < (*min_bucket)[0]) {
      continue;
    }

    // Compute logrank test statistic for this split
    size_t num_samples_at_risk_right_child = num_samples_right_child[i];
    for (size_t t = 0; t < num_timepoints; ++t) {
      if (num_samples_at_risk[t] < 2 || num_samples_at_risk_right_child < 1) {
        break;
      }

      if (num_deaths[t] > 0) {
        // Numerator and demoninator for log-rank test, notation from Ishwaran et al.
        double di = (double) num_deaths[t];
        double di1 = (double) num_deaths_right_child[i * num_timepoints + t];
        double Yi = (double) num_samples_at_risk[t];
        double Yi1 = (double) num_samples_at_risk_right_child;
        numerator += di1 - Yi1 * (di / Yi);
        denominator_squared += (Yi1 / Yi) * (1.0 - Yi1 / Yi) * ((Yi - di) / (Yi - 1)) * di;
      }

      // Reduce number of samples at risk for next timepoint
      num_samples_at_risk_right_child -= delta_samples_at_risk_right_child[i * num_timepoints + t];

    }
    double logrank = -1;
    if (denominator_squared != 0) {
      logrank = fabs(numerator / sqrt(denominator_squared));
    }

    // Regularization
    regularize(logrank, varID);

    if (logrank > best_logrank) {
      best_value = possible_split_values[i];
      best_varID = varID;
      best_logrank = logrank;
    }
  }
}

void TreeSurvival::findBestSplitValueExtraTreesUnordered(size_t nodeID, size_t varID, double& best_value,
    size_t& best_varID, double& best_logrank) {

  size_t num_samples_node = end_pos[nodeID] - start_pos[nodeID];
  size_t num_unique_values = data->getNumUniqueDataValues(varID);

  // Get all factor indices in node
  std::vector<bool> factor_in_node(num_unique_values, false);
  for (size_t pos = start_pos[nodeID]; pos < end_pos[nodeID]; ++pos) {
    size_t sampleID = sampleIDs[pos];
    size_t index = data->getIndex(sampleID, varID);
    factor_in_node[index] = true;
  }

  // Vector of indices in and out of node
  std::vector<size_t> indices_in_node;
  std::vector<size_t> indices_out_node;
  indices_in_node.reserve(num_unique_values);
  indices_out_node.reserve(num_unique_values);
  for (size_t i = 0; i < num_unique_values; ++i) {
    if (factor_in_node[i]) {
      indices_in_node.push_back(i);
    } else {
      indices_out_node.push_back(i);
    }
  }

  // Generate num_random_splits splits
  for (size_t i = 0; i < num_random_splits; ++i) {
    std::vector<size_t> split_subset;
    split_subset.reserve(num_unique_values);

    // Draw random subsets, sample all partitions with equal probability
    if (indices_in_node.size() > 1) {
      size_t num_partitions = (2ULL << (indices_in_node.size() - 1ULL)) - 2ULL; // 2^n-2 (don't allow full or empty)
      std::uniform_int_distribution<size_t> udist(1, num_partitions);
      size_t splitID_in_node = udist(random_number_generator);
      for (size_t j = 0; j < indices_in_node.size(); ++j) {
        if ((splitID_in_node & (1ULL << j)) > 0) {
          split_subset.push_back(indices_in_node[j]);
        }
      }
    }
    if (indices_out_node.size() > 1) {
      size_t num_partitions = (2ULL << (indices_out_node.size() - 1ULL)) - 1ULL; // 2^n-1 (allow full or empty)
      std::uniform_int_distribution<size_t> udist(0, num_partitions);
      size_t splitID_out_node = udist(random_number_generator);
      for (size_t j = 0; j < indices_out_node.size(); ++j) {
        if ((splitID_out_node & (1ULL << j)) > 0) {
          split_subset.push_back(indices_out_node[j]);
        }
      }
    }

    // Assign union of the two subsets to right child
    size_t splitID = 0;
    for (auto& idx : split_subset) {
      splitID |= 1ULL << idx;
    }

    // Initialize
    std::vector<size_t> num_deaths_right_child(num_timepoints);
    std::vector<size_t> delta_samples_at_risk_right_child(num_timepoints);
    size_t num_samples_right_child = 0;
    double numerator = 0;
    double denominator_squared = 0;

    // Count deaths in right child per timepoint
    for (size_t pos = start_pos[nodeID]; pos < end_pos[nodeID]; ++pos) {
      size_t sampleID = sampleIDs[pos];
      size_t survival_timeID = (*response_timepointIDs)[sampleID];
      double value = data->get_x(sampleID, varID);
      size_t factorID = floor(value) - 1;

      // If in right child, count
      // In right child, if bitwise splitID at position factorID is 1
      if ((splitID & (1ULL << factorID))) {
        ++num_samples_right_child;
        ++delta_samples_at_risk_right_child[survival_timeID];
        if (data->get_y(sampleID, 1) == 1) {
          ++num_deaths_right_child[survival_timeID];
        }
      }

    }

    // Stop if minimal node size reached
    size_t num_samples_left_child = num_samples_node - num_samples_right_child;
    if (num_samples_right_child < (*min_bucket)[0] || num_samples_left_child < (*min_bucket)[0]) {
      continue;
    }

    // Compute logrank test statistic for this split
    size_t num_samples_at_risk_right_child = num_samples_right_child;
    for (size_t t = 0; t < num_timepoints; ++t) {
      if (num_samples_at_risk[t] < 2 || num_samples_at_risk_right_child < 1) {
        break;
      }

      if (num_deaths[t] > 0) {
        // Numerator and demoninator for log-rank test, notation from Ishwaran et al.
        double di = (double) num_deaths[t];
        double di1 = (double) num_deaths_right_child[t];
        double Yi = (double) num_samples_at_risk[t];
        double Yi1 = (double) num_samples_at_risk_right_child;
        numerator += di1 - Yi1 * (di / Yi);
        denominator_squared += (Yi1 / Yi) * (1.0 - Yi1 / Yi) * ((Yi - di) / (Yi - 1)) * di;
      }

      // Reduce number of samples at risk for next timepoint
      num_samples_at_risk_right_child -= delta_samples_at_risk_right_child[t];
    }
    double logrank = -1;
    if (denominator_squared != 0) {
      logrank = fabs(numerator / sqrt(denominator_squared));
    }

    // Regularization
    regularize(logrank, varID);

    if (logrank > best_logrank) {
      best_value = splitID;
      best_varID = varID;
      best_logrank = logrank;
    }
  }
}

void TreeSurvival::addImpurityImportance(size_t nodeID, size_t varID, double decrease) {

  // No variable importance for no split variables
  size_t tempvarID = data->getUnpermutedVarID(varID);

  // Subtract if corrected importance and permuted variable, else add
  if (importance_mode == IMP_GINI_CORRECTED && varID >= data->getNumCols()) {
    (*variable_importance)[tempvarID] -= decrease;
  } else {
    (*variable_importance)[tempvarID] += decrease;
  }
}

} // namespace ranger
