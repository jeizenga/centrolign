#ifndef centrolign_core_hpp
#define centrolign_core_hpp

#include <vector>
#include <string>
#include <memory>
#include <cmath>
#include <chrono>

#include "centrolign/anchorer.hpp"
#include "centrolign/stitcher.hpp"
#include "centrolign/tree.hpp"
#include "centrolign/simplifier.hpp"
#include "centrolign/match_finder.hpp"
#include "centrolign/partitioner.hpp"
#include "centrolign/score_function.hpp"
#include "centrolign/utility.hpp"
#include "centrolign/memory.hpp"
#include "centrolign/bonder.hpp"
#include "centrolign/inconsistency_identifier.hpp"
#include "centrolign/execution.hpp"
#include "centrolign/path_merge.hpp"
#include "centrolign/packed_path_merge.hpp"
#include "centrolign/chain_merge.hpp"
#include "centrolign/fuse.hpp"
#include "centrolign/downsample_eval.hpp"

namespace centrolign {

/*
 * The core runner for centrolign
 */
class Core {
public:
    
    Core();
    ~Core() = default;
    
    // parse files to construct core (either may be - for stdin)
    void initialize(const std::string& fasta_file, const std::string& tree_file);
    
    // construct core from already-parsed inputs (consumes the inputs)
    void initialize(std::vector<std::pair<std::string, std::string>>&& names_and_sequences,
                    Tree&& tree);
    
    // trigger the MSA
    void execute();
    
    /*
     * Configurable submodules
     */
    
    // a function for scoring anchors
    ScoreFunction score_function;
    // queries matches between the input graphs
    PathMatchFinder path_match_finder;
    // makes a chain of alignment anchors using matches
    Anchorer anchorer;
    // partitions anchor chains into well-anchored and poorly-anchored portions
    Partitioner partitioner;
    // aligns in between anchors to them stitch into a base-level alignment
    Stitcher stitcher;
    // identifies sequences to bond together as cycles (if cyclizing)
    Bonder bonder;
    // flags graph regions with potential cyclization-induced artifacts for normalization
    InconsistencyIdentifier inconsistency_identifier;
    // the structure of the primary MSA problem
    MainExecution main_execution;
    
    // don't calibrate the scale of the scoring function before executing
    bool skip_calibration = false;
    
    // merge tandem duplications into cycles in the final graph
    bool cyclize_tandem_duplications = false;
    
    // switch to slower, more memory-efficient data structures when the (graph size * num sequences) or
    // (num sequences 1 * num sequences 2 * max matches * log(max matches)) totaled across concurrently
    // executing subproblems hits this amount
    size_t memory_restraint_size = 1 << 30;
    
    // the maximum number of overlapping duplications that will be found
    size_t max_tandem_duplication_search_rounds = 3;
    
    // if non-empty, write a file for each induced pairwise alignment after completion
    std::string induced_pairwise_prefix;
    
    // if non-empty, write a file for each bond alignment after identifying them
    std::string bonds_prefix;
    
    // load alignments from the prefix and start where they left off
    void restart();
    
    // the root subproblem
    const Subproblem& root_subproblem() const;
    
    // the leaf subproblem that corresponds to a sequences
    Subproblem& leaf_subproblem(const std::string& name);
    const Subproblem& leaf_subproblem(const std::string& name) const;
    
protected:
        
    template<class MFinder>
    void do_execution(Execution& execution, const MFinder& match_finder, bool is_main_execution) const;
    
    std::string subproblem_bond_file_name() const;
    
    std::string get_subpath_name(const std::string& path_name, size_t begin, size_t end) const;
    
    std::tuple<std::string, size_t, size_t> parse_subpath_name(const std::string& subpath_name) const;
        
    void emit_restart_bonds(const std::vector<std::pair<std::string, Alignment>>& bond_alignments) const;
    
    void restart_bonds();
    
    std::vector<match_set_t> get_matches(Subproblem& subproblem1, Subproblem& subproblem2,
                                         bool suppress_verbose_logging) const;
    
    std::vector<match_set_t> query_matches(ExpandedGraph& expanded1,
                                           ExpandedGraph& expanded2) const;
    
    template<class XMerge>
    Alignment align(std::vector<match_set_t>& matches,
                    const Subproblem& subproblem1, const Subproblem& subproblem2,
                    XMerge& xmerge1, XMerge& xmerge2, const std::atomic<uint64_t>& threads,
                    bool restrain_memory, bool is_main_execution) const;
    
    // TEMPORARY: align the sequences chosen by downsampling and compare the result to the full alignment
    template<class XMerge>
    void evaluate_downsampled_alignment(const DownsampleSelection& selection,
                                        const BaseGraph& graph1, const BaseGraph& graph2,
                                        const SentinelTableau& tableau1, const SentinelTableau& tableau2,
                                        XMerge& xmerge1, XMerge& xmerge2, const Alignment& full_alignment,
                                        uint64_t threads, bool restrain_memory) const;
    
    // the approximate memory use of chaining between graphs with these numbers of sequences, in the
    // same units as the memory restraint size
    double chaining_memory_units(size_t num_paths1, size_t num_paths2) const;
    
    // should chaining use memory-efficient data structures, assuming that this many similarly-sized
    // chaining problems are executing concurrently
    bool restrain_chaining_memory(size_t num_paths1, size_t num_paths2, size_t concurrency = 1) const;
    
    std::unordered_set<std::tuple<size_t, size_t, size_t>> generate_diagonal_mask(const std::vector<match_set_t>& matches) const;
    
    void update_mask(const std::vector<match_set_t>& matches, const std::vector<anchor_t>& chain,
                     std::unordered_set<std::tuple<size_t, size_t, size_t>>& masked_matches, bool mask_reciprocal = false) const;
    
    template<class BGraph>
    std::vector<anchor_t> bonds_to_chain(const BGraph& graph, const bond_interval_t& bond_interval) const;
    
    void apply_bonds(std::vector<std::pair<std::string, Alignment>>& bond_alignments);
    
    void polish_cyclized_graph(Subproblem& subproblem) const;
    
    Tree make_copy_expanded_tree(const std::vector<std::tuple<uint64_t, size_t, size_t>>& subpath_intervals,
                                 const std::vector<std::pair<std::string, std::string>>& subpaths) const;
    
    void integrate_polished_subgraphs(Subproblem& subproblem, const std::vector<Subproblem>& realigned_graphs) const;
    
    void output_pairwise_alignments(bool cyclic) const;
    
    template<class BGraph>
    void output_bond_alignment(const Alignment& bond_alignment, const BGraph& graph, uint64_t path_id, size_t bond_number) const;
    
    // learn the intrinsic scale of the anchor scoring function on these sequences
    std::vector<std::pair<std::string, Alignment>> calibrate_anchor_scores_and_identify_bonds();
    
    // TODO: ugly
    std::unique_ptr<std::vector<std::pair<std::string, Alignment>>> restarted_bond_alignments;
};





/*
 * Template and inline implementations
 */

template<class XMerge>
Alignment Core::align(std::vector<match_set_t>& matches,
                      const Subproblem& subproblem1, const Subproblem& subproblem2,
                      XMerge& xmerge1, XMerge& xmerge2, const std::atomic<uint64_t>& threads,
                      bool restrain_memory, bool is_main_execution) const {
    
    const auto& graph1 = subproblem1.graph.get_base_graph();
    const auto& graph2 = subproblem2.graph.get_base_graph();
    const auto& tableau1 = subproblem1.graph.get_tableau();
    const auto& tableau2 = subproblem2.graph.get_tableau();
    
    if (logging::level >= logging::Debug) {
        size_t merge_size = xmerge1.memory_size() + xmerge2.memory_size();
        logging::log(logging::Debug, "Merge data structures of type " + std::string(typeid(XMerge).name()) + " are consuming " + format_memory_usage(merge_size) + " of memory.");
        log_memory_usage(logging::Debug);
    }
    
    // note: the thread allocation can increase while we execute, so we check it at each parallel section
    uint64_t anchoring_threads = threads.load();
    logging::log(logging::Debug, "Anchoring with " + std::to_string(anchoring_threads) + " threads.");
    
    // get the best anchor chain
    auto anchors = anchorer.anchor_chain(matches, graph1, graph2,
                                         tableau1, tableau2,
                                         xmerge1, xmerge2, anchoring_threads, restrain_memory);
    
    if (is_main_execution) {
        // the chaining data structures have been freed, so we can return their memory
        trim_allocator("after chaining");
    }
    
    log_memory_usage(logging::Debug);
    
    static const bool output_anchors = false;
    if (output_anchors) {
        std::cerr << "outputting anchors\n";
        for (const auto& a : anchors) {
            std::cout << a.walk1.front() << '\t' << a.walk2.front() << '\t' << a.walk1.size() << '\t' << 0 << '\n';
        }
        
        std::cerr << "making initial mask\n";
        
        std::unordered_set<std::tuple<size_t, size_t, size_t>> mask;
        update_mask(matches, anchors, mask);
        
        size_t num_reanchors = 1;
        bool mask_reciprocal = true;
        for (size_t i = 1; i <= num_reanchors; ++i) {
            
            auto anchors_secondary = anchorer.anchor_chain(matches, graph1, graph2,
                                                           tableau1, tableau2,
                                                           xmerge1, xmerge2, threads.load(), false, &mask);
            update_mask(matches, anchors_secondary, mask, mask_reciprocal);
            
            for (const auto& a : anchors_secondary) {
                std::cout << a.walk1.front() << '\t' << a.walk2.front() << '\t' << a.walk1.size() << '\t' << i << '\n';
            }
            
            auto bonds = bonder.identify_bonds(graph1, graph2,
                                               tableau1, tableau2,
                                               xmerge1, xmerge2, anchors, anchors_secondary);
        }
        
        exit(0);
    }
        
    // partition the anchor chain into good and bad segments
    auto anchor_segments = partitioner.partition_anchors(anchors, graph1, graph2,
                                                         tableau1, tableau2,
                                                         xmerge1, xmerge2,
                                                         !is_main_execution); // assume significant boundaries for fill-in problems
    
    DownsampleSelection downsample_selection;
    if (is_main_execution) {
        // TEMPORARY: evaluate downsampling against the chain from the full set of sequences
        downsample_selection = evaluate_downsampling(graph1, graph2, matches, anchor_segments, score_function,
                                                     threads.load());
    }
    
    log_memory_usage(logging::Debug);
    
    logging::log(logging::Verbose, "Stitching anchors into alignment.");
    
    for (auto& anchor_segment : anchor_segments) {
        stitcher.despecify_indel_breakpoints(anchor_segment);
    }
    
    // form a base-level alignment
    Alignment alignment = stitcher.stitch(anchor_segments, graph1, graph2,
                                          tableau1, tableau2,
                                          xmerge1, xmerge2, threads.load());
    
    if (downsample_selection.active) {
        evaluate_downsampled_alignment(downsample_selection, graph1, graph2, tableau1, tableau2, xmerge1, xmerge2,
                                       alignment, threads.load(), restrain_memory);
    }
    
    return alignment;
}

template<class XMerge>
void Core::evaluate_downsampled_alignment(const DownsampleSelection& selection,
                                          const BaseGraph& graph1, const BaseGraph& graph2,
                                          const SentinelTableau& tableau1, const SentinelTableau& tableau2,
                                          XMerge& xmerge1, XMerge& xmerge2, const Alignment& full_alignment,
                                          uint64_t threads, bool restrain_memory) const {
    
    logging::log(logging::Verbose, "Aligning " + std::to_string(selection.path_ids1.size()) + " and " + std::to_string(selection.path_ids2.size()) + " downsampled sequences for evaluation.");
    
    std::vector<std::pair<std::string, double>> stats;
    auto lap_start = std::chrono::steady_clock::now();
    auto lap = [&](const std::string& name) {
        auto now = std::chrono::steady_clock::now();
        stats.emplace_back(name, std::chrono::duration<double>(now - lap_start).count());
        lap_start = now;
    };
    
    // match and chain on the graphs of only the chosen sequences
    auto subgraph1 = path_subgraph(graph1, selection.path_ids1);
    auto subgraph2 = path_subgraph(graph2, selection.path_ids2);
    auto subtableau1 = add_sentinels(subgraph1.subgraph, tableau1.src_sentinel, tableau1.snk_sentinel);
    auto subtableau2 = add_sentinels(subgraph2.subgraph, tableau2.src_sentinel, tableau2.snk_sentinel);
    stats.emplace_back("subgraph_nodes1", subgraph1.back_translation.size());
    stats.emplace_back("subgraph_nodes2", subgraph2.back_translation.size());
    lap("subgraph_seconds");
    
    auto matches = path_match_finder.find_matches(subgraph1.subgraph, subgraph2.subgraph,
                                                  subtableau1, subtableau2, threads);
    stats.emplace_back("num_matches", matches.size());
    lap("match_seconds");
    
    std::vector<anchor_t> anchors;
    {
        PathMerge<uint64_t, uint16_t> merge1(subgraph1.subgraph, subtableau1, threads);
        PathMerge<uint64_t, uint16_t> merge2(subgraph2.subgraph, subtableau2, threads);
        anchors = anchorer.anchor_chain(matches, subgraph1.subgraph, subgraph2.subgraph,
                                        subtableau1, subtableau2, merge1, merge2, threads, restrain_memory);
    }
    std::vector<match_set_t>().swap(matches);
    stats.emplace_back("num_anchors", anchors.size());
    lap("chain_seconds");
    
    // translate the chain into the full graphs, and then partition and stitch there
    for (size_t i = 0; i < anchors.size(); ++i) {
        auto& anchor = anchors[i];
        for (auto walk_and_subgraph : {std::make_pair(&anchor.walk1, &subgraph1), std::make_pair(&anchor.walk2, &subgraph2)}) {
            if (walk_and_subgraph.first->empty()) {
                logging::log(logging::Minimal, "Skipping downsampled alignment comparison: anchor " + std::to_string(i) + " of " + std::to_string(anchors.size()) + " has an empty walk.");
                return;
            }
            for (auto& node_id : *walk_and_subgraph.first) {
                if (node_id >= walk_and_subgraph.second->back_translation.size()) {
                    logging::log(logging::Minimal, "Skipping downsampled alignment comparison: anchor " + std::to_string(i) + " of " + std::to_string(anchors.size()) + " contains node " + std::to_string(node_id) + ", but the subgraph only has " + std::to_string(walk_and_subgraph.second->back_translation.size()) + " non-sentinel nodes.");
                    return;
                }
                node_id = walk_and_subgraph.second->back_translation[node_id];
            }
        }
    }
    // the chain should still be colinear in the full graphs
    for (size_t i = 1; i < anchors.size(); ++i) {
        const auto& prev = anchors[i - 1];
        const auto& anchor = anchors[i];
        if (!xmerge1.reachable(prev.walk1.back(), anchor.walk1.front()) ||
            !xmerge2.reachable(prev.walk2.back(), anchor.walk2.front())) {
            logging::log(logging::Minimal, "Skipping downsampled alignment comparison: anchors " + std::to_string(i - 1) + " and " + std::to_string(i) + " of " + std::to_string(anchors.size()) + " are not colinear in the full graphs (" + std::to_string(prev.walk1.back()) + " -> " + std::to_string(anchor.walk1.front()) + ", " + std::to_string(prev.walk2.back()) + " -> " + std::to_string(anchor.walk2.front()) + ").");
            return;
        }
    }
    logging::log(logging::Debug, "Translated and validated " + std::to_string(anchors.size()) + " downsampled anchors.");
    auto anchor_segments = partitioner.partition_anchors(anchors, graph1, graph2, tableau1, tableau2,
                                                         xmerge1, xmerge2, false);
    stats.emplace_back("num_segments", anchor_segments.size());
    size_t num_partitioned_anchors = 0;
    for (auto& anchor_segment : anchor_segments) {
        num_partitioned_anchors += anchor_segment.size();
        stitcher.despecify_indel_breakpoints(anchor_segment);
    }
    stats.emplace_back("num_partitioned_anchors", num_partitioned_anchors);
    lap("partition_seconds");
    
    Alignment downsampled_alignment = stitcher.stitch(anchor_segments, graph1, graph2, tableau1, tableau2,
                                                      xmerge1, xmerge2, threads);
    lap("stitch_seconds");
    
    compare_downsampled_alignment(selection, graph1, graph2, full_alignment, downsampled_alignment, stats);
}

template<class MFinder>
void Core::do_execution(Execution& execution, const MFinder& match_finder, bool is_main_execution) const {
    
    // reduce the logging for non-main executions
    // TODO: very ugly
    logging::LoggingLevel current_log_level = logging::level;
    if (!is_main_execution) {
        if (current_log_level != logging::Silent && logging::level != logging::Debug) {
            logging::level = logging::Minimal;
        }
    }
    
    // convert the memory restraint size into the scheduler's units of (num sequences 1 * num sequences 2)
    double unit_memory = chaining_memory_units(1, 1);
    execution.memory_restraint_budget = unit_memory > 0.0 ? memory_restraint_size / unit_memory : std::numeric_limits<double>::max();
    
    auto do_subproblem = [&](const ProgressiveStep& progressive_step) {
        
        auto& next_problem = *progressive_step.parent;
        
        if ((is_main_execution && logging::level >= logging::Verbose) || logging::level == logging::Debug) {
            std::stringstream strm;
            strm << "Next subproblem contains sequences:\n";
            for (auto leaf_name : execution.leaf_descendents(*progressive_step.parent)) {
                strm << '\t' << leaf_name << '\n';
            }
            logging::log(logging::Verbose, strm.str());
        }
        
        const auto& live_threads = *progressive_step.live_thread_budget;
                
        auto& subproblem1 = *progressive_step.child1;
        auto& subproblem2 = *progressive_step.child2;
        auto& graph1 = subproblem1.graph.get_base_graph();
        auto& graph2 = subproblem2.graph.get_base_graph();
        auto& tableau1 = subproblem1.graph.get_tableau();
        auto& tableau2 = subproblem2.graph.get_tableau();
        
        // restrain memory if either this subproblem is large enough by itself or the scheduler decided
        // that it is large enough in combination with the other concurrently executing subproblems
        bool restrain_alone = restrain_chaining_memory(graph1.path_size(), graph2.path_size());
        bool restrain_memory = (progressive_step.restrain_memory || restrain_alone);
        
        if (logging::level >= logging::Debug) {
            logging::log(logging::Debug, "Subproblem is currently allocated " + std::to_string(live_threads.load()) + " thread(s).");
            logging::log(logging::Debug, std::string("Subproblem memory restraint is ") + (restrain_alone ? "enabled." : (restrain_memory ? "enabled due to concurrent subproblems." : "disabled.")));
            logging::log(logging::Debug, "In-memory graphs and alignments are occupying " + format_memory_usage(execution.memory_size()) + ".");
            logging::log(logging::Debug, "Current memory use is " + format_memory_usage(current_memory_usage()));
        }
        
        reassign_sentinels(graph1, tableau1, 5, 6);
        reassign_sentinels(graph2, tableau2, 7, 8);
        auto matches = match_finder.find_matches(graph1, graph2,
                                                 tableau1, tableau2, live_threads.load());
        
        log_memory_usage(logging::Debug);
        
        logging::log(logging::Verbose, "Computing reachability.");
        
        if (anchorer.chaining_algorithm == Anchorer::SparseAffine) {
            // use all paths for reachability to get better distance estimates
            
//#define __FAST_BUILD
#ifdef __FAST_BUILD
            PathMerge<size_t, size_t> path_merge1(graph1, tableau1);
            PathMerge<size_t, size_t> path_merge2(graph2, tableau2);
            next_problem.alignment = std::move(align(matches, subproblem1, subproblem2,
                                                     path_merge1, path_merge2, live_threads, restrain_memory, is_main_execution));
#else
            size_t max_nodes = std::max(graph1.node_size(), graph2.node_size());
            size_t max_paths = std::max(graph1.path_size(), graph2.path_size());
            size_t total_size = (graph1.node_size() * graph1.path_size()
                                 + graph2.node_size() * graph2.path_size());
            if (restrain_memory || total_size > memory_restraint_size) {
                #define _gen_packed_path_merge(UIntSize, UIntChain) \
                    PackedPathMerge<UIntSize, UIntChain, 2048, 127> path_merge1(graph1, tableau1, live_threads.load()); \
                    PackedPathMerge<UIntSize, UIntChain, 2048, 127> path_merge2(graph2, tableau2, live_threads.load()); \
                    next_problem.alignment = std::move(align(matches, subproblem1, subproblem2, \
                                                             path_merge1, path_merge2, live_threads, restrain_memory, is_main_execution))
                
                if (max_nodes < std::numeric_limits<uint32_t>::max() && max_paths < std::numeric_limits<uint8_t>::max()) {
                    _gen_packed_path_merge(uint32_t, uint8_t);
                }
                else if (max_nodes < std::numeric_limits<uint32_t>::max() && max_paths < std::numeric_limits<uint16_t>::max()) {
                    _gen_packed_path_merge(uint32_t, uint16_t);
                }
                else {
                    _gen_packed_path_merge(uint64_t, uint16_t);
                }
                #undef _gen_packed_path_merge
            }
            else {
                #define _gen_path_merge(UIntSize, UIntChain) \
                    PathMerge<UIntSize, UIntChain> path_merge1(graph1, tableau1, live_threads.load()); \
                    PathMerge<UIntSize, UIntChain> path_merge2(graph2, tableau2, live_threads.load()); \
                    next_problem.alignment = std::move(align(matches, subproblem1, subproblem2, \
                                                             path_merge1, path_merge2, live_threads, restrain_memory, is_main_execution))
                
                if (max_nodes < std::numeric_limits<uint32_t>::max() && max_paths < std::numeric_limits<uint8_t>::max()) {
                    _gen_path_merge(uint32_t, uint8_t);
                }
                else if (max_nodes < std::numeric_limits<uint32_t>::max()) {
                    _gen_path_merge(uint32_t, uint16_t);
                }
                else {
                    _gen_path_merge(uint64_t, uint16_t);
                }
                
                #undef _gen_path_merge
            }
#endif
        }
        else {
            // use non-overlapping chains for reachability for more efficiency
            ChainMerge chain_merge1(graph1, tableau1);
            ChainMerge chain_merge2(graph2, tableau2);
            
            next_problem.alignment = std::move(align(matches, subproblem1, subproblem2,
                                                     chain_merge1, chain_merge2, live_threads, restrain_memory, is_main_execution));
        }
        
        log_memory_usage(logging::Debug);
        
        logging::log(logging::Verbose, "Fusing MSAs along the alignment.");
        
        // fuse either in place or in a copy
        BaseGraph fused_graph = graph1;
        
        fuse(fused_graph, graph2,
             tableau1, tableau2,
             next_problem.alignment);
        
        next_problem.graph = CompressibleGraph(std::move(fused_graph), tableau1);
    };
    
    execution.execute(do_subproblem);
    
    if (!is_main_execution) {
        logging::level = current_log_level;
    }
}

template<class BGraph>
std::vector<anchor_t> Core::bonds_to_chain(const BGraph& graph, const bond_interval_t& bond_interval) const {
    
    std::vector<anchor_t> chain(bond_interval.size());
    for (size_t i = 0; i < bond_interval.size(); ++i) {
        const auto& bond = bond_interval[i];
        auto& anchor = chain[i];
        
        auto path_id1 = graph.path_id(bond.path1);
        auto path_id2 = graph.path_id(bond.path2);
        
        for (size_t j = 0; j < bond.length; ++j) {
            anchor.walk1.push_back(graph.path(path_id1)[bond.offset1 + j]);
            anchor.walk2.push_back(graph.path(path_id2)[bond.offset2 + j]);
        }
        anchor.score = bond.score;
    }
    
    return chain;
}


template<class BGraph>
void Core::output_bond_alignment(const Alignment& bond_alignment, const BGraph& graph, uint64_t path_id, size_t bond_number) const {
    
    std::string bond_aln_filename = bonds_prefix + "_" + graph.path_name(path_id) + "_cigar_" + std::to_string(bond_number) + ".txt";
    std::ofstream out(bond_aln_filename);
    if (!out) {
        throw std::runtime_error("Could not write bond alignment to " + bond_aln_filename);
    }
    
    // find the boundaries
    uint64_t first1 = -1, first2 = -1, last1 = -1, last2 = -1;
    for (size_t i = 0; i < bond_alignment.size() && (first1 == -1 || first2 == -1); ++i) {
        if (first1 == -1 && bond_alignment[i].node_id1 != AlignedPair::gap) {
            first1 = bond_alignment[i].node_id1;
        }
        if (first2 == -1 && bond_alignment[i].node_id2 != AlignedPair::gap) {
            first2 = bond_alignment[i].node_id2;
        }
    }
    for (size_t i = bond_alignment.size() - 1; i < bond_alignment.size() && (last1 == -1 || last2 == -1); --i) {
        if (last1 == -1 && bond_alignment[i].node_id1 != AlignedPair::gap) {
            last1 = bond_alignment[i].node_id1;
        }
        if (last2 == -1 && bond_alignment[i].node_id2 != AlignedPair::gap) {
            last2 = bond_alignment[i].node_id2;
        }
    }
    
    if (first1 == -1) {
        // the alignment is empty
        out << '\n';
        return;
    }
    
    // add the leading indels to a full-sequence alignment
    Alignment indel_padded;
    for (size_t i = 0; i < graph.path(path_id).size(); ++i) {
        if (graph.path(path_id)[i] == first1) {
            break;
        }
        indel_padded.emplace_back(graph.path(path_id)[i], AlignedPair::gap);
    }
    for (size_t i = 0; i < graph.path(path_id).size(); ++i) {
        if (graph.path(path_id)[i] == first2) {
            break;
        }
        indel_padded.emplace_back(AlignedPair::gap, graph.path(path_id)[i]);
    }
    
    // add the actual aligned portion
    for (const auto& aln_pair : bond_alignment) {
        indel_padded.emplace_back(aln_pair);
    }
    
    // add the lagging indels (in reverse)
    size_t to_reverse = 0;
    for (size_t i = graph.path(path_id).size() - 1; i < graph.path(path_id).size(); --i) {
        if (graph.path(path_id)[i] == last2) {
            break;
        }
        indel_padded.emplace_back(AlignedPair::gap, graph.path(path_id)[i]);
        ++to_reverse;
    }
    for (size_t i = graph.path(path_id).size() - 1; i < graph.path(path_id).size(); --i) {
        if (graph.path(path_id)[i] == last1) {
            break;
        }
        indel_padded.emplace_back(graph.path(path_id)[i], AlignedPair::gap);
        ++to_reverse;
    }
    
    // put the lagging indels in forward order
    std::reverse(indel_padded.end() - to_reverse, indel_padded.end());
    
    out << explicit_cigar(indel_padded, graph, graph) << '\n';
}

}

#endif /* centrolign_core_hpp */
