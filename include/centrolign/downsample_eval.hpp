#ifndef centrolign_downsample_eval_hpp
#define centrolign_downsample_eval_hpp

#include <vector>
#include <cstdint>

#include "centrolign/graph.hpp"
#include "centrolign/match_finder.hpp"
#include "centrolign/anchorer.hpp"
#include "centrolign/score_function.hpp"

namespace centrolign {

/*
 * TEMPORARY: evaluates a greedy procedure for downsampling the sequences of a subproblem, using the matches,
 * chain, and partition that were computed with the full set of sequences. enabled by setting the environment
 * variable CENTROLIGN_DOWNSAMPLE_EVAL to a file prefix, in which case each main subproblem writes the file
 * <prefix>_<n>.tsv. the weight of the potential gain can be set with CENTROLIGN_DOWNSAMPLE_LAMBDA (default 0.1).
 *
 * the procedure orders all of the sequences on both sides by repeatedly choosing the sequence with the highest
 * blended gain per unit of marginal cost, where the cost is the increase in the product of the number of chosen
 * sequences on each side. the gain of choosing a sequence s is the sum of:
 *   own:        the increase in the coverage of s's graph by matches that are unlocked for s's side, i.e. that
 *               occur on a chosen sequence on the other side
 *   unlock:     the increase in the coverage of the other graph from the matches that choosing s would unlock
 *               on the chosen sequences of the other side
 *   potential:  lambda times the increase in the coverage of s's graph by all of its matches, regardless of
 *               whether they are unlocked
 * where the coverage of a node is the maximum density (positive anchor weight per base) of the matches that
 * cover it. for comparison, it also orders the sequences with fixed schedules, which choose one sequence from each
 * side and then keep the fraction of side 1 that has been chosen near a ratio times the fraction of side 2, choosing
 * the sequence with the highest blended gain on the scheduled side. the ratios can be set as a comma-separated list
 * with CENTROLIGN_DOWNSAMPLE_RATIOS (default 0.25,0.5,1,2,4). for each prefix of each order, the evaluation reports
 * the number of node pairs in the partitioned chain that are contained in some match whose walks occur on the
 * chosen sequences, along with the same measure for random orders that choose from the sides in the same sequence
 * as the dynamic order.
 */
void evaluate_downsampling(const BaseGraph& graph1, const BaseGraph& graph2,
                           const std::vector<match_set_t>& matches,
                           const std::vector<std::vector<anchor_t>>& anchor_segments,
                           const ScoreFunction& score_function, uint64_t threads);

}

#endif /* centrolign_downsample_eval_hpp */
