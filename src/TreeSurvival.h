/*-------------------------------------------------------------------------------
 This file is part of ranger.

 Copyright (c) [2014-2018] [Marvin N. Wright]

 This software may be modified and distributed under the terms of the MIT license.

 Please note that the C++ core of ranger is distributed under MIT license and the
 R package "ranger" under GPL3 license.
 #-------------------------------------------------------------------------------*/

#ifndef TREESURVIVAL_H_
#define TREESURVIVAL_H_

#include <vector>

#include "globals.h"
#include "Tree.h"

namespace ranger {

class TreeSurvival: public Tree {
public:
  TreeSurvival(std::vector<double>* unique_timepoints, std::vector<size_t>* response_timepointIDs,
      size_t num_causes = 1);

  // Create from loaded forest
  TreeSurvival(std::vector<std::vector<size_t>>& child_nodeIDs, std::vector<size_t>& split_varIDs,
      std::vector<double>& split_values, std::vector<std::vector<double>> chf, std::vector<double>* unique_timepoints,
      std::vector<size_t>* response_timepointIDs, size_t num_causes = 1);

  TreeSurvival(const TreeSurvival&) = delete;
  TreeSurvival& operator=(const TreeSurvival&) = delete;

  virtual ~TreeSurvival() override = default;

  void allocateMemory() override;

  void appendToFileInternal(std::ofstream& file) override;
  void computePermutationImportanceInternal(std::vector<std::vector<size_t>>* permutations);

  const std::vector<std::vector<double>>& getChf() const {
    return chf;
  }

  const std::vector<double>& getPrediction(size_t sampleID) const {
    size_t terminal_nodeID = prediction_terminal_nodeIDs[sampleID];
    return chf[terminal_nodeID];
  }

  size_t getPredictionTerminalNodeID(size_t sampleID) const {
    return prediction_terminal_nodeIDs[sampleID];
  }

private:

  void createEmptyNodeInternal() override;
  void computeSurvival(size_t nodeID);
  double computePredictionAccuracyInternal(std::vector<double>* prediction_error_casewise) override;
  
  bool splitNodeInternal(size_t nodeID, std::vector<size_t>& possible_split_varIDs) override;

  bool findBestSplit(size_t nodeID, std::vector<size_t>& possible_split_varIDs);
  bool findBestSplitMaxstat(size_t nodeID, std::vector<size_t>& possible_split_varIDs);

  void findBestSplitValueLogRank(size_t nodeID, size_t varID, std::vector<double>& possible_split_values,
      double& best_value, size_t& best_varID, double& best_logrank);
  void findBestSplitValueLogRankUnordered(size_t nodeID, size_t varID, std::vector<double>& factor_levels,
      double& best_value, size_t& best_varID, double& best_logrank);
  void findBestSplitValueAUC(size_t nodeID, size_t varID, double& best_value, size_t& best_varID, double& best_auc);

  void computeDeathCounts(size_t nodeID);
  void computeChildDeathCounts(size_t nodeID, size_t varID, std::vector<double>& possible_split_values,
      std::vector<size_t>& num_samples_right_child, std::vector<size_t>& num_samples_at_risk_right_child,
      std::vector<size_t>& num_deaths_right_child, size_t num_splits);

  void computeAucSplit(double time_k, double time_l, double status_k, double status_l, double value_k, double value_l,
      size_t num_splits, std::vector<double>& possible_split_values, std::vector<double>& num_count,
      std::vector<double>& num_total);

  void findBestSplitValueLogRank(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
      double& best_logrank);
  void findBestSplitValueLogRankUnordered(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
      double& best_logrank);

  // Brier score and competing risks: Splitting on the event table of a node
  bool usesEventTable() const {
    return splitrule == BRIER || (splitrule == LOGRANK && num_causes > 1);
  }
  void computeNodeEventTable(size_t nodeID);
  void resetLeftChild();
  void addToLeftChild(size_t node_pos);
  void findBestSplitValueEventTable(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
      double& best_decrease);
  void findBestSplitValueEventTableUnordered(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
      double& best_decrease);
  double computeSplitStatistic(size_t num_samples_left, size_t num_samples_node) {
    if (splitrule == BRIER) {
      return computeBrierDecrease(num_samples_left, num_samples_node);
    } else {
      return computeLogRankCompetingRisks(num_samples_left);
    }
  }
  double computeBrierDecrease(size_t num_samples_left, size_t num_samples_node);
  double computeLogRankCompetingRisks(size_t num_samples_left);

  bool findBestSplitExtraTrees(size_t nodeID, std::vector<size_t>& possible_split_varIDs);
  void findBestSplitValueExtraTrees(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
      double& best_logrank);
  void findBestSplitValueExtraTreesUnordered(size_t nodeID, size_t varID, double& best_value, size_t& best_varID,
      double& best_logrank);

  void addImpurityImportance(size_t nodeID, size_t varID, double decrease);

  void cleanUpInternal() override {
    num_deaths.clear();
    num_deaths.shrink_to_fit();
    num_samples_at_risk.clear();
    num_samples_at_risk.shrink_to_fit();
    for (auto* v : { &node_timepointIDs, &node_num_at_risk, &node_num_events, &sample_timepointID, &sample_exit,
        &sample_event, &left_num_exits, &left_num_events }) {
      v->clear();
      v->shrink_to_fit();
    }
  }

  // Unique time points for all individuals (not only this bootstrap), sorted
  const std::vector<double>* unique_timepoints;
  size_t num_timepoints;
  const std::vector<size_t>* response_timepointIDs;

  // Number of event types. 1 for standard survival, >1 for competing risks.
  size_t num_causes;

  // For all terminal nodes CHF for all unique timepoints. For other nodes empty vector (except if save_node_stats).
  // With competing risks the cumulative incidence functions of all causes, one after the other (cause-major).
  std::vector<std::vector<double>> chf;

  // Fields to save to while tree growing
  // Number of events per cause and timepoint (cause-major) and number at risk per timepoint
  std::vector<size_t> num_deaths;
  std::vector<size_t> num_samples_at_risk;

  // Event table of the current node (Brier and competing risks splitting). Restricted to the timepoints of the
  // samples in the node, because the number at risk and the estimated curves only change there.
  static constexpr size_t NO_EVENT = static_cast<size_t>(-1);
  bool node_has_events { false };
  std::vector<size_t> node_timepointIDs;  // Timepoint IDs of the samples in node, unique and increasing
  std::vector<size_t> node_num_at_risk;   // Number at risk in node, per node timepoint
  std::vector<size_t> node_num_events;    // Number of events in node, per cause and node timepoint (cause-major)
  std::vector<size_t> sample_timepointID; // Per sample in node: Timepoint ID of the observed time, num_timepoints if after
  std::vector<size_t> sample_exit;        // Per sample in node: Number of node timepoints the sample is at risk at
  std::vector<size_t> sample_event;       // Per sample in node: Index in node_num_events or NO_EVENT
  std::vector<size_t> left_num_exits;     // Left child: Number of samples per value of sample_exit
  std::vector<size_t> left_num_events;    // Left child: Same layout as node_num_events
};

} // namespace ranger

#endif /* TREESURVIVAL_H_ */
