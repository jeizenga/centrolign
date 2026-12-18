#ifndef centrolign_downsample_eval_hpp
#define centrolign_downsample_eval_hpp

#include <vector>
#include <string>
#include <utility>
#include <cstdint>

#include "centrolign/graph.hpp"
#include "centrolign/match_finder.hpp"
#include "centrolign/anchorer.hpp"
#include "centrolign/score_function.hpp"
#include "centrolign/subgraph_extraction.hpp"
#include "centrolign/alignment.hpp"

namespace centrolign {

/*
 * TEMPORARY: instrumentation to evaluate downsampling the sequences of a subproblem, enabled by setting the
 * environment variable CENTROLIGN_DOWNSAMPLE_EVAL to a file prefix. it has two parts:
 *
 * 1. evaluate_downsampling uses the matches, chain, and partition that were computed with the full set of
 * sequences to order all of the sequences in several ways, and writes <prefix>_<n>.tsv. each order repeatedly
 * chooses the sequence with the highest blended gain, which is the sum of:
 *   own:        the increase in the coverage of s's graph by matches that are unlocked for s's side, i.e. that
 *               occur on a chosen sequence on the other side
 *   unlock:     the increase in the coverage of the other graph from the matches that choosing s would unlock
 *               on the chosen sequences of the other side
 *   potential:  lambda times the increase in the coverage of s's graph by all of its matches, regardless of
 *               whether they are unlocked
 * where the coverage of a node is the maximum density (positive anchor weight per base) of the matches that
 * cover it. the orders are:
 *   dynamic_c<c>: choose from either side by the gain per marginal cost, where the cost is the increase in
 *                 (k1 + c) * (k2 + c) for k1 and k2 sequences chosen on each side, until both sides are exhausted.
 *                 one order for each offset c in CENTROLIGN_DOWNSAMPLE_OFFSETS, given as multiples of
 *                 sqrt(budget) (default 0,0.1,0.2,0.5)
 *   ratio_<r>:    choose one sequence from each side and then keep the fraction of side 1 that has been chosen
 *                 near r times the fraction of side 2, choosing the highest gain on the scheduled side. one order
 *                 for each ratio in CENTROLIGN_DOWNSAMPLE_RATIOS (default 0.5,1,2)
 *   budget_c<c>:  the dynamic order with offset CENTROLIGN_DOWNSAMPLE_STITCH_OFFSET (a multiple of sqrt(budget),
 *                 default 0.2), stopping when no more sequences can be chosen with k1 * k2 within the budget
 *                 CENTROLIGN_DOWNSAMPLE_BUDGET (default 2500). only when the subproblem exceeds the budget
 * for each prefix of each order, it reports the number of node pairs in the partitioned chain that are contained in
 * some match whose walks occur on the chosen sequences, along with the same measure for random orders that choose
 * from the sides in the same sequence as the first dynamic order. it returns the budgeted selection.
 *
 * 2. if the subproblem exceeds the budget, Core aligns the budgeted selection's sequences (matching and chaining on
 * the graphs of only those sequences, then partitioning and stitching on the full graphs) and calls
 * compare_downsampled_alignment to compare the result to the full alignment, which writes
 * <prefix>_<n>_stitched.tsv
 */

// the sequences chosen within the budget, for the alignment comparison
struct DownsampleSelection {
    bool active = false;
    std::string file_name;
    std::vector<uint64_t> path_ids1;
    std::vector<uint64_t> path_ids2;
    double budget = 0.0;
    double offset = 0.0;
};

DownsampleSelection evaluate_downsampling(const BaseGraph& graph1, const BaseGraph& graph2,
                                          const std::vector<match_set_t>& matches,
                                          const std::vector<std::vector<anchor_t>>& anchor_segments,
                                          const ScoreFunction& score_function, uint64_t threads);

// the graph of the nodes and edges visited by some paths, with a translation to the parent's node IDs
SubGraphInfo path_subgraph(const BaseGraph& graph, const std::vector<uint64_t>& path_ids);

// compare the induced pairwise alignments of a sample of sequence pairs and the aligned node pairs, and write
// the results along with some summary statistics
void compare_downsampled_alignment(const DownsampleSelection& selection,
                                   const BaseGraph& graph1, const BaseGraph& graph2,
                                   const Alignment& full_alignment, const Alignment& downsampled_alignment,
                                   const std::vector<std::pair<std::string, double>>& stats);

}

#endif /* centrolign_downsample_eval_hpp */
