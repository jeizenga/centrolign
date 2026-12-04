#ifndef centrolign_downsample_log_hpp
#define centrolign_downsample_log_hpp

#include <vector>
#include <string>
#include <fstream>
#include <memory>
#include <cstdint>

#include "centrolign/graph.hpp"
#include "centrolign/step_index.hpp"
#include "centrolign/match_finder.hpp"
#include "centrolign/score_function.hpp"
#include "centrolign/anchorer.hpp"

namespace centrolign {

/*
 * TEMPORARY: records the data needed to evaluate downsampling that prioritizes sequences by scoring their
 * unchained matches. enabled by setting the environment variable CENTROLIGN_DOWNSAMPLE_LOG to a file prefix,
 * in which case each main subproblem writes the file <prefix>_<n>.tsv, with lines:
 *
 *   P   side  path_id  path_name  path_length  node_runs
 *       every path in each graph (side 1 or 2), where node_runs gives the node ID at each step of the path as
 *       comma-separated runs of consecutive IDs, written first_id+run_length
 *   N   side  node_count
 *   S   name  value
 *       the scoring parameters and limits that the chaining used
 *   M   match_id  count1  count2  length
 *       every minimal rare match with count at most max_count on both sides, regardless of its score, where
 *       the counts are its number of distinct walks in each graph
 *   W   match_id  side  walk_idx  occurrences
 *       each of the match's walks, with its occurrences on paths as comma-separated path_id:offset (the walk is
 *       the path's nodes starting at the offset), from which the sequences that contain a match and their copy
 *       numbers can be recovered
 *   A   anchor_idx  count1  count2  length  full_length  score  gap_score_before  gap_score_after
 *       each anchor in the optimal chain, in chain order
 *   AW  anchor_idx  side  occurrences
 *       the occurrences of the anchor's walk on paths, in the same format
 */
class DownsampleLog {
public:

    // the log for the next subproblem, or null if logging is not enabled
    static std::unique_ptr<DownsampleLog> open(const BaseGraph& graph1, const BaseGraph& graph2);

    DownsampleLog(const std::string& file_name, const BaseGraph& graph1, const BaseGraph& graph2);
    DownsampleLog() = delete;
    ~DownsampleLog() = default;

    void log_parameters(const ScoreFunction& score_function, size_t max_count, size_t max_num_match_pairs);

    void log_matches(const std::vector<match_set_t>& matches);

    void log_chain(const std::vector<anchor_t>& anchors);

private:

    // the (path ID, offset) of each occurrence of the walk on a path
    static std::vector<std::pair<uint64_t, size_t>> occurrences(const BaseGraph& graph, const StepIndex& step_index,
                                                                const std::vector<uint64_t>& walk);

    // write the occurrences of a walk as path_id:offset,...
    void write_occurrences(const BaseGraph& graph, const StepIndex& step_index, const std::vector<uint64_t>& walk);
    
    std::ofstream out;

    const BaseGraph& graph1;
    const BaseGraph& graph2;

    StepIndex step_index1;
    StepIndex step_index2;

};

}

#endif /* centrolign_downsample_log_hpp */
