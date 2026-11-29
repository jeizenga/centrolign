#include <cstdio>
#include <cstdlib>
#include <cstdlib>
#include <unordered_set>
#include <vector>
#include <list>
#include <string>
#include <random>

#include "centrolign/alignment.hpp"
#include "centrolign/utility.hpp"
#include "centrolign/graph.hpp"
#include "centrolign/test_util.hpp"

using namespace std;
using namespace centrolign;

void reverse_alignment(Alignment& aln) {
    for (auto& p : aln) {
        std::swap(p.node_id1, p.node_id2);
    }
}


int rescore(const Alignment& aln, const BaseGraph& graph1, const BaseGraph& graph2,
            const AlignmentParameters<1>& params, bool wfa_style) {
    
    auto local_params = params;
    
    if (wfa_style) {
        local_params.match = 0;
        local_params.mismatch = 2 * (params.match + params.mismatch);
        local_params.gap_open[0] = 2 * params.gap_open[0];
        local_params.gap_extend[0] = 2 * params.gap_extend[0] + params.match;
    }
    
    int score = 0;
    for (size_t i = 0; i < aln.size(); ++i) {
        if (aln[i].node_id1 != AlignedPair::gap && aln[i].node_id2 != AlignedPair::gap) {
            if (graph1.label(aln[i].node_id1) == graph2.label(aln[i].node_id2)) {
                score += local_params.match;
            }
            else {
                score -= local_params.mismatch;
            }
        }
    }
    
    for (size_t i = 0; i < aln.size();) {
        if (aln[i].node_id1 == AlignedPair::gap) {
            size_t j = i + 1;
            while (j < aln.size() && aln[j].node_id1 == AlignedPair::gap) {
                ++j;
            }
            score -= local_params.gap_open[0] + (j - i) * local_params.gap_extend[0];
            i = j;
        }
        else {
            ++i;
        }
    }
    
    for (size_t i = 0; i < aln.size();) {
        if (aln[i].node_id2 == AlignedPair::gap) {
            size_t j = i + 1;
            while (j < aln.size() && aln[j].node_id2 == AlignedPair::gap) {
                ++j;
            }
            score -= local_params.gap_open[0] + (j - i) * local_params.gap_extend[0];
            i = j;
        }
        else {
            ++i;
        }
    }
    
    return score;
}

bool alignment_is_valid(const Alignment& aln, const BaseGraph& graph1, const BaseGraph& graph2,
                        const std::vector<uint64_t>& sources1,
                        const std::vector<uint64_t>& sources2,
                        const std::vector<uint64_t>& sinks1,
                        const std::vector<uint64_t>& sinks2) {
    
    for (int i = 0; i < aln.size(); ++i) {
        if (aln[i].node_id1 != AlignedPair::gap) {
            if (find(sources1.begin(), sources1.end(), aln[i].node_id1) == sources1.end()) {
                cerr << "alignment starts with non-source on graph 1\n";
                return false;
            }
            break;
        }
    }
    for (int i = 0; i < aln.size(); ++i) {
        if (aln[i].node_id2 != AlignedPair::gap) {
            if (find(sources2.begin(), sources2.end(), aln[i].node_id2) == sources2.end()) {
                cerr << "alignment starts with non-source on graph 2\n";
                return false;
            }
            break;
        }
    }
    for (int i = aln.size() - 1; i >= 0; --i) {
        if (aln[i].node_id1 != AlignedPair::gap) {
            if (find(sinks1.begin(), sinks1.end(), aln[i].node_id1) == sinks1.end()) {
                cerr << "alignment starts with non-source on graph 1\n";
                return false;
            }
            break;
        }
    }
    for (int i = aln.size() - 1; i >= 0; --i) {
        if (aln[i].node_id2 != AlignedPair::gap) {
            if (find(sinks2.begin(), sinks2.end(), aln[i].node_id2) == sinks2.end()) {
                cerr << "alignment starts with non-source on graph 2\n";
                return false;
            }
            break;
        }
    }
    uint64_t prev_id1 = -1, prev_id2 = -1;
    for (auto aln_pair : aln) {
        if (aln_pair.node_id1 != AlignedPair::gap) {
            if (prev_id1 != -1) {
                auto next = graph1.next(prev_id1);
                if (find(next.begin(), next.end(), aln_pair.node_id1) == next.end()) {
                    cerr << "alignments takes non existent graph 1 edge " << prev_id1 << " " << aln_pair.node_id1 << '\n';
                    return false;
                }
            }
            prev_id1 = aln_pair.node_id1;
        }
        if (aln_pair.node_id2 != AlignedPair::gap) {
            if (prev_id2 != -1) {
                auto next = graph2.next(prev_id2);
                if (find(next.begin(), next.end(), aln_pair.node_id2) == next.end()) {
                    cerr << "alignments takes non existent graph 2 edge " << prev_id2 << " " << aln_pair.node_id2 << '\n';
                    return false;
                }
            }
            prev_id2 = aln_pair.node_id2;
        }
    }
    return true;
}

bool linear_alignment_is_valid(const string& seq1, const string& seq2,
                               const Alignment& aln) {
    unordered_set<size_t> seen1, seen2;
    size_t prev1 = -1, prev2 = -1;
    for (auto aln_pair : aln) {
        if (aln_pair.node_id1 != AlignedPair::gap) {
            if (seen1.count(aln_pair.node_id1)) {
                return false;
            }
            if (prev1 != -1 && aln_pair.node_id1 <= prev1) {
                return false;
            }
            seen1.insert(aln_pair.node_id1);
            prev1 = aln_pair.node_id1;
        }
        if (aln_pair.node_id2 != AlignedPair::gap) {
            if (seen2.count(aln_pair.node_id2)) {
                return false;
            }
            if (prev2 != -1 && aln_pair.node_id2 <= prev2) {
                return false;
            }
            seen2.insert(aln_pair.node_id2);
            prev2 = aln_pair.node_id2;
        }
    }
    if (prev1 != seq1.size() - 1 || prev2 != seq2.size() - 1) {
        return false;
    }
    if (seen1.size() != seq1.size() || seen2.size() != seq2.size()) {
        return false;
    }
    return true;
}

bool linear_alignment_is_nonrepeating(const string& seq1, const string& seq2,
                                      const Alignment& aln) {
    
    if (aln.empty()) {
        return true;
    }
    if (aln.front().node_id1 == AlignedPair::gap || aln.front().node_id2 == AlignedPair::gap
        || aln.back().node_id1 == AlignedPair::gap || aln.back().node_id2 == AlignedPair::gap) {
        // TODO: this isn't really a non-repeating requirement...
        return false;
    }
    std::unordered_set<char> chars1, chars2;
    for (auto ap : aln) {
        if (ap.node_id1 != AlignedPair::gap) {
            if (chars1.count(seq1[ap.node_id1])) {
                return false;
            }
            chars1.insert(seq1[ap.node_id1]);
        }
        if (ap.node_id2 != AlignedPair::gap) {
            if (chars2.count(seq2[ap.node_id2])) {
                return false;
            }
            chars2.insert(seq2[ap.node_id2]);
        }
    }
    return true;
}

void verify_wfa_po_poa(const BaseGraph& graph1, const BaseGraph& graph2,
                       const std::vector<uint64_t>& sources1,
                       const std::vector<uint64_t>& sources2,
                       const std::vector<uint64_t>& sinks1,
                       const std::vector<uint64_t>& sinks2,
                       const AlignmentParameters<1>& params) {
    // TODO: copypasta
    bool reachable1 = false;
    for (auto r : sources1) {
        for (auto n : sinks1) {
            if (is_reachable(graph1, r, n)) {
                reachable1 = true;
                break;
            }
        }
    }
    bool reachable2 = false;
    for (auto r : sources2) {
        for (auto n : sinks2) {
            if (is_reachable(graph2, r, n)) {
                reachable2 = true;
                break;
            }
        }
    }
    
    // for now i'm not interested in the unreachable case
    if (!reachable1 || !reachable2) {
        return;
    }
    
    auto dump_data = [&]() {
        cerr << "graph1:\n";
        cerr << cpp_representation(graph1, "graph1");
        cerr << "graph2:\n";
        cerr << cpp_representation(graph2, "graph2");
        std::cerr << "sources on 1:\n";
        for (auto s : sources1) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "sources on 2:\n";
        for (auto s : sources2) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "sinks on 1:\n";
        for (auto s : sinks1) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "sinks on 2:\n";
        for (auto s : sinks2) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
    };
    
    auto po_poa_alignment = po_poa(graph1, graph2, sources1, sources2,
                                   sinks1, sinks2, params);
    if (!alignment_is_valid(po_poa_alignment, graph1, graph2, sources1, sources2,
                            sinks1, sinks2)) {
        cerr << "invalid po-poa alignment\n";
        dump_data();
        exit(1);
    }
    
    auto min_params = to_wfa_params(params).first;
    auto min_po_poa_alignment = min_po_poa(graph1, graph2, sources1, sources2,
                                           sinks1, sinks2, min_params);
    if (!alignment_is_valid(min_po_poa_alignment, graph1, graph2, sources1, sources2,
                            sinks1, sinks2)) {
        cerr << "invalid min po-poa alignment\n";
        dump_data();
        exit(1);
    }
    
    auto wfa_po_poa_alignment = wfa_po_poa(graph1, graph2, sources1, sources2,
                                           sinks1, sinks2, params);
    if (!alignment_is_valid(wfa_po_poa_alignment, graph1, graph2, sources1, sources2,
                            sinks1, sinks2)) {
        cerr << "invalid wfa alignment\n";
        dump_data();
        exit(1);
    }
    // these don't have guarantees, but we want to make sure they runs
    auto pwfa_po_poa_alignment = pwfa_po_poa(graph1, graph2, sources1, sources2,
                                             sinks1, sinks2, params, 5);
    if (!alignment_is_valid(pwfa_po_poa_alignment, graph1, graph2, sources1, sources2,
                            sinks1, sinks2)) {
        cerr << "invalid pwfa alignment\n";
        dump_data();
        exit(1);
    }
    auto del_wfa_alignment = deletion_wfa_po_poa(graph1, graph2, sources1, sources2,
                                                 sinks1, sinks2, params);
    if (!alignment_is_valid(del_wfa_alignment, graph1, graph2, sources1, sources2,
                            sinks1, sinks2)) {
        cerr << "invalid deletion wfa alignment\n";
        dump_data();
        exit(1);
    }
    auto greedy_alignment = greedy_partial_alignment(graph1, graph2, sources1, sources2,
                                                     sinks1, sinks2, params);
    if (!alignment_is_valid(greedy_alignment, graph1, graph2, sources1, sources2,
                            sinks1, sinks2)) {
        cerr << "invalid greedy partial alignment\n";
        dump_data();
        exit(1);
    }
    
    // TODO: it's possible for WFA to prefer solutions with lower WFA scores
    // but higher standard scores (because the lengths of the aligned paths are not
    // necessarily constant)
    int score_po_poa = rescore(po_poa_alignment, graph1, graph2, params, true);
    int score_min_po_poa = rescore(min_po_poa_alignment, graph1, graph2, params, true);
    int score_wfa_po_poa = rescore(wfa_po_poa_alignment, graph1, graph2, params, true);
    if (score_po_poa > score_wfa_po_poa) {
        cerr << "failed to find optimal WFA-scoring alignment, got " << score_wfa_po_poa << ", but could have gotten " << score_po_poa << "\n";
        dump_data();
        check_alignment(wfa_po_poa_alignment, po_poa_alignment);
        exit(1);
    }
    if (score_min_po_poa != score_wfa_po_poa) {
        cerr << "scores do not match between WFA and min-POPOA, got WFA " << score_wfa_po_poa << " and min-POPOA " << score_min_po_poa << "\n";
        dump_data();
        check_alignment(wfa_po_poa_alignment, min_po_poa_alignment);
        exit(1);
    }
}

void verify_po_poa(const BaseGraph& graph1, const BaseGraph& graph2,
                   const std::vector<uint64_t>& sources1,
                   const std::vector<uint64_t>& sources2,
                   const std::vector<uint64_t>& sinks1,
                   const std::vector<uint64_t>& sinks2,
                   const AlignmentParameters<1>& params) {
    
    bool reachable1 = false;
    for (auto r : sources1) {
        for (auto n : sinks1) {
            if (is_reachable(graph1, r, n)) {
                reachable1 = true;
                break;
            }
        }
    }
    bool reachable2 = false;
    for (auto r : sources2) {
        for (auto n : sinks2) {
            if (is_reachable(graph2, r, n)) {
                reachable2 = true;
                break;
            }
        }
    }
    
    // for now i'm not interested in the unreachable case
    if (!reachable1 || !reachable2) {
        return;
    }
    
    auto po_poa_alignment = po_poa(graph1, graph2, sources1, sources2,
                                   sinks1, sinks2, params);
    
    
    vector<vector<uint64_t>> paths1, paths2;
    for (auto r : sources1) {
        for (auto n : sinks1) {
            for (auto& p : all_paths(graph1, r, n)) {
                paths1.emplace_back(std::move(p));
            }
        }
    }
    for (auto r : sources2) {
        for (auto n : sinks2) {
            for (auto& p : all_paths(graph2, r, n)) {
                paths2.emplace_back(std::move(p));
            }
        }
    }
    
    int best_score = -100000000;
    Alignment best_aln;
    
    for (auto& p1 : paths1) {
        
        auto seq1 = path_to_string(graph1, p1);
        for (auto& p2 : paths2) {
            auto seq2 = path_to_string(graph2, p2);
            auto aln = align_nw(seq1, seq2, params);

            for (auto& ap : aln) {
                if (ap.node_id1 != AlignedPair::gap) {
                    ap.node_id1 = p1[ap.node_id1];
                }
                if (ap.node_id2 != AlignedPair::gap) {
                    ap.node_id2 = p2[ap.node_id2];
                }
            }
            
            int s = rescore(aln, graph1, graph2, params, false);
            if (s > best_score) {
                best_score = s;
                best_aln = aln;
            }
        }
    }
    
    int popoa_score = rescore(po_poa_alignment, graph1, graph2, params, false);
    if (best_score != popoa_score) {
        cerr << "failed to find optimal alignment with PO-POA: score " << popoa_score << " vs best score " << best_score << "\n";
        std::cerr << cpp_representation(graph1, "graph1") << '\n';
        std::cerr << cpp_representation(graph2, "graph2") << '\n';
        std::cerr << "sources on 1:\n";
        for (auto s : sources1) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "sources on 2:\n";
        for (auto s : sources2) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "sinks on 1:\n";
        for (auto s : sinks1) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "sinks on 2:\n";
        for (auto s : sinks2) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        check_alignment(po_poa_alignment, best_aln);
    }
}

tuple<size_t, size_t, size_t, size_t>
subdivide_and_check_greedy_alignment(const BaseGraph& graph1, const BaseGraph& graph2,
                                     const std::vector<uint64_t>& sources1,
                                     const std::vector<uint64_t>& sources2,
                                     const std::vector<uint64_t>& sinks1,
                                     const std::vector<uint64_t>& sinks2,
                                     const AlignmentParameters<1>& params) {
    
    auto aln = greedy_partial_alignment(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
    
    tuple<size_t, size_t, size_t, size_t> lens(0, 0, 0, 0);
    
    auto dump_data = [&]() {
        cerr << "graphs:\n";
        cerr << cpp_representation(graph1, "graph1");
        cerr << cpp_representation(graph2, "graph2");
        std::cerr << "sources on 1:\n";
        for (auto s : sources1) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "sources on 2:\n";
        for (auto s : sources2) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "sinks on 1:\n";
        for (auto s : sinks1) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "sinks on 2:\n";
        for (auto s : sinks2) {
            std::cerr << ' ' << s;
        }
        std::cerr << '\n';
        std::cerr << "alignment:\n";
        for (auto ap : aln) {
            cerr << '\t' << (int64_t) ap.node_id1 << '\t' << (int64_t) ap.node_id2 << '\n';
        }
    };
    
    size_t i = 0;
    while (i < aln.size() && aln[i].node_id1 != AlignedPair::gap &&
           aln[i].node_id2 != AlignedPair::gap) {
        ++i;
    }
    
    get<0>(lens) = i;
    
    size_t j = aln.size();
    while (j > 0 && aln.size() && aln[j - 1].node_id1 != AlignedPair::gap &&
           aln[j - 1].node_id2 != AlignedPair::gap) {
        --j;
    }
    
    get<3>(lens) = aln.size() - j;
    
    int switches = 0;
    for (size_t k = i; k < j; ++k) {
        if (k > i) {
            switches += ((aln[k].node_id1 == AlignedPair::gap) != (aln[k - 1].node_id1 == AlignedPair::gap) ||
                         (aln[k].node_id2 == AlignedPair::gap) != (aln[k - 1].node_id2 == AlignedPair::gap));
        }
        if (aln[k].node_id1 == AlignedPair::gap) {
            get<1>(lens)++;
        }
        else if (aln[k].node_id2 == AlignedPair::gap) {
            get<2>(lens)++;
        }
        else {
            cerr << "greedy alignment does not partition into a double deletion in the middle portion\n";
            dump_data();
            exit(1);
        }
    }
    if (switches > 1) {
        cerr << "greedy alignment has more than one switch in its double deletion\n";
        dump_data();
        exit(1);
    }
    
    if (!alignment_is_valid(aln, graph1, graph2, sources1, sources2, sinks1, sinks2)) {
        cerr << "greedy alignment is not valid\n";
        dump_data();
        exit(1);
    }
    
    return lens;
}

void test_induced_alignment(const BaseGraph& graph, uint64_t path_id1, uint64_t path_id2,
                            const Alignment& correct) {
    
    auto aln = induced_pairwise_alignment(graph, path_id1, path_id2);
    check_alignment(aln, correct);
    
    auto flipped_correct = correct;
    for (auto& aln_pair : flipped_correct) {
        std::swap(aln_pair.node_id1, aln_pair.node_id2);
    }
    auto flipped_aln = induced_pairwise_alignment(graph, path_id2, path_id1);
    // a pain because of the ordering of gaps
//    check_alignment(flipped_aln, flipped_correct);
}


// score with each gap run taking its best piecewise component
template<int NumPW>
int64_t rescore_piecewise(const Alignment& aln, const BaseGraph& graph1, const BaseGraph& graph2,
                          const AlignmentParameters<NumPW>& params) {
    auto gap_penalty = [&](int64_t len) {
        int64_t penalty = numeric_limits<int64_t>::max();
        for (int pw = 0; pw < NumPW; ++pw) {
            penalty = min<int64_t>(penalty, params.gap_open[pw] + params.gap_extend[pw] * len);
        }
        return penalty;
    };
    int64_t score = 0;
    for (size_t i = 0; i < aln.size();) {
        if (aln[i].node_id1 != AlignedPair::gap && aln[i].node_id2 != AlignedPair::gap) {
            score += (graph1.label(aln[i].node_id1) == graph2.label(aln[i].node_id2) ? int64_t(params.match) : -int64_t(params.mismatch));
            ++i;
        }
        else {
            bool ins = (aln[i].node_id2 == AlignedPair::gap);
            size_t j = i + 1;
            while (j < aln.size() && (ins ? (aln[j].node_id1 != AlignedPair::gap && aln[j].node_id2 == AlignedPair::gap)
                                          : (aln[j].node_id1 == AlignedPair::gap && aln[j].node_id2 != AlignedPair::gap))) {
                ++j;
            }
            score -= gap_penalty(j - i);
            i = j;
        }
    }
    return score;
}

// a linear graph with some random skip edges
template<class Generator>
BaseGraph random_skip_graph(const string& seq, double skip_prob, Generator& gen) {
    BaseGraph graph;
    for (auto c : seq) {
        graph.add_node(c);
    }
    uniform_real_distribution<double> prob_distr(0.0, 1.0);
    for (size_t i = 0; i + 1 < seq.size(); ++i) {
        graph.add_edge(i, i + 1);
        for (size_t k = 2; k <= 3 && i + k < seq.size(); ++k) {
            if (prob_distr(gen) < skip_prob) {
                graph.add_edge(i, i + k);
            }
        }
    }
    return graph;
}

template<int NumPW, class Generator>
void test_ends_anchored_deletion(const AlignmentParameters<NumPW>& params, Generator& gen,
                                 size_t& num_certified, size_t& num_computed) {
    
    uniform_int_distribution<size_t> short_len_distr(4, 20);
    uniform_int_distribution<size_t> mid_len_distr(30, 200);
    uniform_real_distribution<double> prob_distr(0.0, 1.0);
    
    string short_seq = random_sequence(short_len_distr(gen), gen);
    size_t split = uniform_int_distribution<size_t>(0, short_seq.size())(gen);
    string middle = random_sequence(mid_len_distr(gen), gen);
    if (prob_distr(gen) < 0.25) {
        // put a copy of the short sequence in the middle so that the best alignment might be there
        size_t at = uniform_int_distribution<size_t>(0, middle.size())(gen);
        middle = middle.substr(0, at) + mutate_sequence(short_seq, 0.05, 0.0, gen) + middle.substr(at);
    }
    string long_seq = mutate_sequence(short_seq.substr(0, split), 0.1, 0.05, gen) + middle + mutate_sequence(short_seq.substr(split), 0.1, 0.05, gen);
    
    BaseGraph short_graph = random_skip_graph(short_seq, 0.1, gen);
    BaseGraph long_graph = random_skip_graph(long_seq, 0.05, gen);
    
    vector<uint64_t> sources_short{0}, sinks_short{short_graph.node_size() - 1};
    vector<uint64_t> sources_long{0}, sinks_long{long_seq.size() - 1};
    if (prob_distr(gen) < 0.25) {
        sources_long.push_back(1);
    }
    if (prob_distr(gen) < 0.25) {
        sinks_long.push_back(long_seq.size() - 2);
    }
    
    // add some bypassing branches, like structural variants, which can make the frontiers between the ends
    // wider and create edges that drop to a lower distance from the sources
    size_t num_bypasses = uniform_int_distribution<size_t>(0, 3)(gen);
    for (size_t k = 0; k < num_bypasses; ++k) {
        size_t from = uniform_int_distribution<size_t>(0, long_seq.size() - 2)(gen);
        size_t to = uniform_int_distribution<size_t>(from + 1, long_seq.size() - 1)(gen);
        size_t branch_len = uniform_int_distribution<size_t>(0, 40)(gen);
        uint64_t prev_id = from;
        for (auto c : random_sequence(branch_len, gen)) {
            uint64_t node_id = long_graph.add_node(c);
            long_graph.add_edge(prev_id, node_id);
            prev_id = node_id;
        }
        long_graph.add_edge(prev_id, to);
    }
    
    double flank_ratio = vector<double>{1.0, 1.5, 3.0}[uniform_int_distribution<size_t>(0, 2)(gen)];
    
    EndsAnchoredInfo info;
    auto aln = ends_anchored_deletion_alignment(short_graph, long_graph, sources_short, sources_long,
                                                sinks_short, sinks_long, params, flank_ratio, -1, info);
    if (info.status != EndsAnchoredInfo::Certified && info.status != EndsAnchoredInfo::Uncertified) {
        if (!aln.empty()) {
            cerr << "ends-anchored deletion alignment returned an alignment with status " << EndsAnchoredInfo::status_string(info.status) << '\n';
            exit(1);
        }
        return;
    }
    ++num_computed;
    num_certified += (info.status == EndsAnchoredInfo::Certified);
    
    int64_t po_poa_score = 0;
    po_poa(short_graph, long_graph, sources_short, sources_long, sinks_short, sinks_long, params, &po_poa_score);
    
    int64_t rescore = rescore_piecewise(aln, short_graph, long_graph, params);
    
    bool valid = alignment_is_valid(aln, short_graph, long_graph, sources_short, sources_long, sinks_short, sinks_long);
    if (!valid || rescore < info.score || rescore > po_poa_score || info.score > po_poa_score ||
        (info.status == EndsAnchoredInfo::Certified && info.score != po_poa_score)) {
        cerr << "failed ends-anchored deletion alignment test with status " << EndsAnchoredInfo::status_string(info.status) << ", valid " << valid << ", score " << info.score << ", rescore " << rescore << ", PO-POA score " << po_poa_score << ", excluded bound " << info.excluded_bound << ", flank " << info.flank_length << '\n';
        cerr << "short: " << short_seq << '\n';
        cerr << "long: " << long_seq << '\n';
        cerr << cpp_representation(short_graph, "short_graph");
        cerr << cpp_representation(long_graph, "long_graph");
        exit(1);
    }
}

// write an alignment of random runs along the graphs' paths and check that it reads back the same
template<class Generator>
void test_path_alignment_io(const BaseGraph& graph1, const BaseGraph& graph2, Generator& gen) {
    
    uniform_real_distribution<double> prob_distr(0.0, 1.0);
    uniform_int_distribution<size_t> length_distr(0, 40);
    
    // a cursor that mostly walks along a path, but sometimes jumps to a random node
    auto next_node = [&](const BaseGraph& graph, uint64_t& path_id, size_t& step) {
        if (prob_distr(gen) < 0.1) {
            return uniform_int_distribution<uint64_t>(0, graph.node_size() - 1)(gen);
        }
        if (step + 1 >= graph.path(path_id).size() || prob_distr(gen) < 0.1) {
            path_id = uniform_int_distribution<uint64_t>(0, graph.path_size() - 1)(gen);
            step = uniform_int_distribution<size_t>(0, graph.path(path_id).size() - 1)(gen);
        }
        else {
            ++step;
        }
        return graph.path(path_id)[step];
    };
    
    uint64_t path_id1 = 0, path_id2 = 0;
    size_t step1 = 0, step2 = 0;
    Alignment alignment;
    size_t length = length_distr(gen);
    for (size_t i = 0; i < length; ++i) {
        double r = prob_distr(gen);
        uint64_t node_id1 = r < 0.2 ? AlignedPair::gap : next_node(graph1, path_id1, step1);
        uint64_t node_id2 = r >= 0.2 && r < 0.4 ? AlignedPair::gap : next_node(graph2, path_id2, step2);
        alignment.emplace_back(node_id1, node_id2);
    }
    
    stringstream strm;
    write_path_alignment(strm, alignment, graph1, graph2);
    auto reread = read_path_alignment(strm, graph1, graph2);
    if (reread != alignment) {
        cerr << "failed path alignment I/O test\n";
        cerr << "written:\n" << strm.str();
        check_alignment(reread, alignment);
        exit(1);
    }
}

int main(int argc, char* argv[]) {
     
    uint64_t gap = AlignedPair::gap;
        
//    {
//        string seq1 = "AGGCCTTCGTTGGAAACGGGATTTCTTCATAGAACGCTAGAAAGAAGAATACTGAGTAAG"
//        "TTCTTTGTGTTGCCTCTATTCAACTCACAGAGGTGAACTGTCCTTTAGACAGAGCAGATG"
//        "TGAAACCCTCTTTTTGTGATATTTGCAGGTGGAGATTTCAAGCGCTTTTAGGCCAAATGT"
//        "AGAAAAGGAAATATCTTCGTATAAAAACTAGACAGAATCATTCTCAGAAACTACTTTGTG"
//        "ATGTGTGCGTTCAATTCACAGAGTAGAACCTTTCTTTTGATGGAGGAGTTTGGAGACACT"
//        "GTCTTTGTAAAGTCTGCAAGTGGATATTTGGACCTCTTTGAGGCCTTCGTTGGAAACGGG"
//        "ATTTCCTCATATAATGTTACACAGAAGAATTCTCAGTAACTTATTTGTGGTGTGTGTATT"
//        "CAACTCACAGAGTTGAACCTTCCTTCAGAAAGAGCAGATTTGAAACACTCTTTTTGTGGA"
//        "GTTTCCATGTGGAGATTTCAATCGCTTTGAGACCAAAGGTAGAAAAGGAAACATCTTCGT"
//        "ATAAAAACTAGACAGAATCATTCACAGAAACTACTTTGTGATGTGTGTGTTCAACTCAAG"
//        "GAGTTTAACCTTTCTTTTGATGGAGCAGTTTGGAAACACTCTGTCTGTAAAGTCTGCAAG"
//        "CAGATATTTGGACCTCTTTGAGGCCTTCGTTGCAAACGGGATTTCTTCATATAATCTTTG"
//        "ATAGGAGAAGTCTCAGTAACTTCTTTGTGCTGTGTGTATTCAACTCATAGAGTTGAACTT"
//        "TCCTTTAGAAGAGCCGATCTTAAACACCCTTTTTGTGGAATTAGCAGCTGGAGATTTCAA"
//        "GCGCTTTGAGGCTTACGGTAGAAAAGGAAACATCTTCGTATAAAATCTAGACAGAATCAT"
//        "TCACAGAAACTTCTCTTTGATGTGTGTGTTCAGCTCACAGAGTTTAACCTTTCTTTTGAT"
//        "GGGGCAGTTTGGAAACACACTGTTTGTAATGTCTGCAAGTGGATATTTGGACCTCTTTGA"
//        "GGCCTTCGTTGGAAACGGGATTTCTTCCTGTAATGTTCGACAGAAGAATTCTCAGTAACT"
//        "TATTTGTGGTGTGTGTATTCAACTCACAGAGTTGAACCTTCCTTTAGACAGAGCAGATTC"
//        "GAAACACCCTATTTGTGCAGTTTCCAGTTGGAGATTTCAATCGCTTTGAGACGAAATGTA"
//        "GAAAAGGAAACATCTTCGTATAAAAACTAGACAGAATCATTCTCAGAAACTACTTTGTGA"
//        "TGTGTGCGTTCAACTCAAGGAGTTTAAGCTTTCTTTTCATATAGTAGTTTGGAAACACTC"
//        "TGTAAAGTCTGCAAGCAGATATTTGGACCTCTTTGAGGCCTTCGTTGGAAAAGGGATTTC"
//        "TTCATAGAACGCTAGAAAGAAGAATACTGAGTAAGTTCTTTGTGTTGCCTCTATTCAACT"
//        "CACAGAGGTGAACTGTCCTTTAGACAGAGCAGATGTGAAACCCTCTTTTTGTGATATTTG"
//        "CAGGTGGAGATTTCAAGCGCTTTTAGGCCAAATGTAGAAAAGGAAATATCTTCGTATAAA"
//        "AACTAGACAGAATCATTCTCAGAAACTACTTTGTGATGTGTGCGTTCAATTCACAGAGTA"
//        "TAACCTTTCTTTTGATGGAGGAGTTTGGAGACACTGTCTTTGTAAAGTCTACAAGTGCAT"
//        "ATTTCGACCTCTTTGAGGCCTTCGTTGGAAACGGGATTTCCTCATATAATGTTACACTGA"
//        "AGAATTCTCAGTAACTTATTTGTGGTGTGTGTATTCAACTCACAGAGTTGAACCTTCCTT"
//        "CAGAAAGAGCAGATGTGAAACACTCTTTTTGTGGAGTTTCCATGTGGAGATTTCAATCGC"
//        "TTTGAGACCAAATGTAGAAAAGGAAACATCTTCGTATAAAAACTAGACAGAATCATTCTC"
//        "AGAAACTACTTTGTGATGTGTGCGTTCAACTCAAGGAGTTTAAGCTTTCTTTTCATAGAG"
//        "TAGTTTGGAAACACTCTGTCTGTAAAGTCTGCAAGCAGATATTTGGACCTCTTTGAGGCC"
//        "TTCGTTGGAAACGGGATTTCTTCATATAATGTTTGATAGGAGAAGTCTCAGTAACTTCTT"
//        "TGTGCTGTGTGAATTCAACTCATAGACTTGAACTTTCCTTTAGAAGAGCAGATGTTAAAC"
//        "ACCCTTTTTGTGGAATTTGCAGCTGGAGATTTCAAGCGCTTTGAGGCCTACGGTAGAAAA"
//        "GGAAACATCTTCTTATAAAATCTAGACAGAATCATTCACAGAAACTTCTCTTTGATGTGT"
//        "GTGTTCAGCTCACAGAGTTTAACCTTTCTTTTGATGGAGCAGTTTGGAAACACTCTGTTT"
//        "GTAATGTCTGCAAGTGGATATTTGGACCCCTTGATGCCTTCTTTGGAAACGGGATTTCTT"
//        "CATGTAATGTTCGACAGAAGAATTCTCAGTAACTTATTTGTGGTGTGTGTATTCAACTCA"
//        "CAGAGTTGAACCTTCCTTTAGACAGAGCAGATTTGAAACACCCTATTTGTGCAGTTTCCA"
//        "GTTGGAGATTTCAATCGCTTTGAGACCAAATGTAGAAAAGGAAACATCTTAGTATAAAAA"
//        "CTAGACAGAATCATTCTCAGAAACTACTTTGTGATGTGTGCATTCAACTCACGGAGTTTA"
//        "AGCTTTCTTTTCATAGAGTAGTTTGGAAACACTCTGTCTGTAAAGTCTGCAAGCAGATAT"
//        "TTGGACCTCTTTGAGGCCTTCGTTGGAAACGGGATTTCTTCATAGAACGCTGGAAAGAAG"
//        "AATCCTGAGTAAGTTCTTTGTGTTGCCTCTATTCAACTCACAGAGGTGAACTGTCCTTTA"
//        "GACAGAGCAGATGTGAAACCCTCTTTTTGTGATATTTGCAGGTGGAGATTTCAAGCGCTT"
//        "TTAGGCCAAATGTAGAAAAGGAAATATCTTCGTATTAAAACTAGACAGAATCATTCTCAG"
//        "AAACTACTTTGTGATGTGTGCCTTCAATTCACAGAGTATAACCTTTCTTTTGATGGACGA"
//        "GTTTGGAGACACTGTCTTTGTAAAGTCTGCAAGTGGATATTTGGACCTCTTTGAGGCCTT"
//        "CGTTGGAAACGGGATTTCCTCATATAATGTTACACAGAAGAATTCTCAGTAACTTATTTG"
//        "TGGTGTGTGTATTCAACTCACAGAGTTGAACCTTCCTTCAGAAAGAGCAGATTTGAAACT"
//        "CTCTTTTTGTGGAGTTTCCATGTGGAGATTTCAATCGCTTTGAGACCAAAGGTAGAAAAG"
//        "GAAACATCTTCGTATAAAAACTAGACAGAATCATTCACAGAAACTACTTTGTGATGTGTG"
//        "TGTTCAACTCAAGGAGTTTAACCTTTCTTTTGATGGAGCAGTTTGGAAACACTCTGTCTG"
//        "TAAAGTCTGCAAGCAGATATTTGGACCTCTTTGAGGCCTTCGTTGGAAACGGGATTTCTT"
//        "CATATAATGTTTGATAGGAGAAGTCTCAGTAACTTCTTTGTGCTGTGTGTATTCAACTCA"
//        "TAGAGTTGATCTTTCCTTTAGAAGAGCAGATGATAAACACCCTTTTTGTGGAATTTGCAG"
//        "CTGGAGATTTCAAGCGCTTTGAGGCCTACGGTAGAAAAGGAAACATCTTCTTATAAAATC"
//        "TAGACAGAATCATTCAAAGAAACTTCTTTTTGATGTGTGTGTTCAGCTCACAGAGTTTAA"
//        "CCTTTCTTTTGATGGAGCAGTTTGGAAACACTCTGTAATGTCTGCAAGTGGATATTTGGA"
//        "CCTCTTTGAGGCCTT";
//        
//        string seq2 = "AGGCCTTCGTTGGAAACGGGATTTCTTCATAGAACGCTAGAAAGAAGAATAGTGAGTAAG"
//        "TTCTTTGTGTTGCCTCTATTCAACTCACAGAGGTGAACTGTCCTTTAGACAGAGCAGATG"
//        "TGAAACCCTCTTTTTGTGATATTTGCAGGTGGAGATTTCAAGCGCTTTTAGGCCAAATGT"
//        "AGAAAAGGAAATATCTTCGTATAAAAACTAGACAGAATCATTCTCAGAAACTACTTTGTG"
//        "ATGTGTGCGTTCAATTCACAGAGTATAACCTTTCTTTTGATGGAGGAGTTTGGAGACACT"
//        "GTCTTTGTAAAGTCTGCAAGTGGATATTTGGACCTCTTTGTGGCCTTTGTTGGAAACGGG"
//        "ATTTCCTCATATAATGTTACACAGAAGAATTCTCAGTAACTTATTTGTGGTGTGTGTATT"
//        "CAACTCACAGAGTTGAACCTTCCTTCAGAAAGAGCAGATTTGAAACACTCTTTTTGTGGA"
//        "GTTTCCATGTGGAGATTTCAATCGCTTTGAGACCAAAGGTAGAAAAGGAAACATCTTTGT"
//        "ATAAAAACTAGACAGAATCATTCACAGAAACTACTTTGTGATGTGTGTGTTCAACTCAAG"
//        "GAGTTTAACCTTTCTTTTGATGGAGCAGTTTGGAAACACTCTGTCTGTAAAGTCTGCAAG"
//        "CAGATATTTGGACCTCTTTGAGGCCTTCGTTGGAAATGGGATTTCTTCATATAATGTTTG"
//        "ATAGGAGAAGTCTCAGTAACTTCTTTGTGCTGTGTGTATTCAACTCATAGAGTTGAACTT"
//        "TCCTTTAGAAGAGCAGATGATAAACACCCTTTTTGTGGAATTTGCAGCTGGAGATTTCAA"
//        "GCGCTTTGAGGCCTACGGTAGAAAAGGAAACATCTTCTTATAAAATCTAGACAGAATCAT"
//        "TCACAGAAACTTCTTTTTGTTGTGTGTGTTCAGCTCACAGAGTTTAACCTTTCTTTTGAT"
//        "GGAGCAGTTTGGAAACACTCTGTGATGTCTGCAAGTGGATATTTGGACCTCTTTGAGGCC"
//        "TTCGTTGGAAACGGGATTTCTTCATGTAATGTTCGACAGAAGAATTCTCAGTAACTTATT"
//        "TGTGGTGTGTGTATTCAACTCACAGAGTTGACCCTTCCTTTAGACAGATCAGATTTGAAA"
//        "CTCCCTATTTGTGCAGTTTCCAGTTGGAGACTTCAATCGCTTTGAGACCAAATGTAGAAA"
//        "AGGAAACATCTTCGTATAAAAACTAGACAGAATCATTCTCAGAAACTACTTTGTGATGTG"
//        "TGCGTTCAACTCAAGGAGTTTAAGCTTTCTTTTCATAGAGTAGTTTGGAAACACTCTGTC"
//        "TGTAAAGTCTGCAAGCAGATATTTGGACCTCTTTGAGGCCTTCGTTGGAAACGGGATTTC"
//        "TTCATAGAACGCTAGAAAGAAGAATACTGAGTAAGTTCTTTGTGTTGCCTCTATTCAACT"
//        "CACAGAGGTGAACTGTCCTTTAGACAGAGCAGATGTGAAACCCTCTTTTTGTGATATTTG"
//        "CAGGTGGAGATTTCAAGCGCTTTTAGGCCAAATGTAGAAAAGGAAATATCTTCGTATAAA"
//        "AACTAGACAGAATCATTCTCAGAAACTACTTTGTGATGTGTGCGTTCAATTCACAGAGTA"
//        "TAACCTTTCTTTTGATGGACGAGTTTGGAGACACTGTCTTTGTAAAGTCTGCAAGTGGAT"
//        "ATTTGGACCTCTTTGAGGCCTTCGTTGGAAACGGGATTTCCTCATATAATGTTACACAGA"
//        "AGAATTCTCAGTAACTTATTTGTGGTGTGTGTATTCAACTCACAGAGTTGAACCTTCCTT"
//        "CAGAAAGAGCAGATTTGAAACACTCTTTTTGTGGAGTTTCCATGTGGAGATTTCAATCGC"
//        "TTTGAGACCAAAGGTAGAAAAGGAAACATCTTCGTATAAAAACTAGACAGAATCATTCAC"
//        "AGAAACTACTTTGTGATGTGTGTGTTCAACTCAAGGAGTTTAACCTTTCTTTTGATGGAG"
//        "CAGTTTGGAAACACTCTGTCTGTAAAGTCTGCAAGCAGATATTTGGACCTCTTTGAGGCC"
//        "TTCGTTGCAAACGGGATTTCTTCATATAATGTTTGATAGGAGAAGTCTCAGTAACTTCTT"
//        "TGTGCTGTGTGTATTCAACTCATAGAGTTGAACTTTCCTTTAGAAGAGCCGATGTTAAAC"
//        "ACCCTTTTTGTGGAATTTGCAGCTGGAGATTTCAAGCGCTTTGAGGCTTACGGTAGAAAA"
//        "GGAAACATCTTCGTATAAAATCTAGACAGAATCATTCACAGAAACTTCTCTTTGATGTGT"
//        "GTGTTCAGCTCACAGAGTTTAACCTTTCTTTTGATGGAGCAGTTTGGAAACACTCTGTGA"
//        "TGTCTGCAAGTGGATATTTGGACCTCTTTGAGGCCTT";
//        
//        AlignmentParameters<3> alignment_params;
//        alignment_params.match = 20;
//        alignment_params.mismatch = 80;
//        alignment_params.gap_open[0] = 60;
//        alignment_params.gap_extend[0] = 30;
//        alignment_params.gap_open[1] = 800;
//        alignment_params.gap_extend[1] = 5;
//        alignment_params.gap_open[2] = 2500;
//        alignment_params.gap_extend[2] = 1;
//        
//        auto aln = align_nw(seq1, seq2, alignment_params);
//        
//        std::cerr << pretty_alignment(aln, seq1, seq2) << '\n';
//        
//        assert(false);
//    }
    
    
    BaseGraph graph1;
    for (char c : "ACGTGCA") {
        if (c != '\0') {
            graph1.add_node(c);
        }
    }

    BaseGraph graph2;
    for (char c : "AGTTTGA") {
        if (c != '\0') {
            graph2.add_node(c);
        }
    }

    // both graphs will have the same topology (two bubbles)
    for (auto gp : {&graph1, &graph2}) {
        auto& g = *gp;
        g.add_edge(0, 1);
        g.add_edge(0, 2);
        g.add_edge(1, 3);
        g.add_edge(2, 3);
        g.add_edge(3, 4);
        g.add_edge(3, 5);
        g.add_edge(4, 6);
        g.add_edge(5, 6);
    }

    AlignmentParameters<1> params;
    params.match = 1;
    params.mismatch = 1;
    params.gap_extend[0] = 1;
    params.gap_open[0] = 1;

    {
        Alignment alignment = po_poa(graph1, graph2, {0}, {0}, {6}, {6}, params);
        Alignment alignment_wfa = wfa_po_poa(graph1, graph2, {0}, {0}, {6}, {6}, params);
        Alignment alignment_pwfa = pwfa_po_poa(graph1, graph2, {0}, {0}, {6}, {6}, params, 4);
        Alignment expected;
        expected.emplace_back(0, 0);
        expected.emplace_back(2, 1);
        expected.emplace_back(3, 3);
        expected.emplace_back(4, 5);
        expected.emplace_back(6, 6);

        check_alignment(alignment, expected);
        check_alignment(alignment_wfa, expected);
        check_alignment(alignment_pwfa, expected);
    }

    graph1.add_node('T');
    graph1.add_edge(7, 0);
    graph2.add_node('T');
    graph2.add_edge(6, 7);

    {
        Alignment alignment = po_poa(graph1, graph2, {7}, {0}, {6}, {7}, params);
        Alignment alignment_wfa = wfa_po_poa(graph1, graph2, {7}, {0}, {6}, {7}, params);
        Alignment alignment_pwfa = pwfa_po_poa(graph1, graph2, {7}, {0}, {6}, {7}, params, 4);
        Alignment expected;
        expected.emplace_back(7, gap);
        expected.emplace_back(0, 0);
        expected.emplace_back(2, 1);
        expected.emplace_back(3, 3);
        expected.emplace_back(4, 5);
        expected.emplace_back(6, 6);
        expected.emplace_back(gap, 7);

        check_alignment(alignment, expected);
        check_alignment(alignment_wfa, expected);
        check_alignment(alignment_pwfa, expected);
    }

    // flipped
    {
        Alignment alignment = po_poa(graph2, graph1, {0}, {7}, {7}, {6}, params);
        Alignment alignment_wfa = wfa_po_poa(graph2, graph1, {0}, {7}, {7}, {6}, params);
        Alignment alignment_pwfa = pwfa_po_poa(graph2, graph1, {0}, {7}, {7}, {6}, params, 4);
        Alignment expected;
        expected.emplace_back(gap, 7);
        expected.emplace_back(0, 0);
        expected.emplace_back(1, 2);
        expected.emplace_back(3, 3);
        expected.emplace_back(5, 4);
        expected.emplace_back(6, 6);
        expected.emplace_back(7, gap);

        check_alignment(alignment, expected);
        check_alignment(alignment_wfa, expected);
        check_alignment(alignment_pwfa, expected);
    }

    // test standard alignment
    {
        AlignmentParameters<1> params;
        params.match = 2;
        params.mismatch = 2;
        params.gap_open[0] = 0;
        params.gap_extend[0] = 3;
        string seq1 = "AAAGGAGAGT";
        string seq2 = "GAATCTATAT";
        auto aln = align_nw(seq1, seq2, params);
        bool valid = linear_alignment_is_valid(seq1, seq2, aln);
        assert(valid);
    }
    {
        string seq1 = "ATGGCCTGCCGGA";
        string seq2 = "TATGGTCTGAACCGG";

        // -ATGGCCTG--CCGGA
        // TATGGTCTGAACCGG-

        auto alignment = align_nw(seq1, seq2, params);
        Alignment expected;
        expected.emplace_back(gap, 0);
        expected.emplace_back(0, 1);
        expected.emplace_back(1, 2);
        expected.emplace_back(2, 3);
        expected.emplace_back(3, 4);
        expected.emplace_back(4, 5);
        expected.emplace_back(5, 6);
        expected.emplace_back(6, 7);
        expected.emplace_back(7, 8);
        expected.emplace_back(gap, 9);
        expected.emplace_back(gap, 10);
        expected.emplace_back(8, 11);
        expected.emplace_back(9, 12);
        expected.emplace_back(10, 13);
        expected.emplace_back(11, 14);
        expected.emplace_back(12, gap);

        check_alignment(alignment, expected);
    }

    // deletion wfa
    {
        BaseGraph short_graph;
        for (auto c : std::string("ACTGCA")) {
            short_graph.add_node(c);
        }

        std::vector<std::pair<int, int>> short_graph_edges{
            {0, 1},
            {0, 2},
            {1, 3},
            {2, 3},
            {3, 4},
            {3, 5},
            {4, 5}
        };

        for (auto e : short_graph_edges) {
            short_graph.add_edge(e.first, e.second);
        }

        BaseGraph long_graph;
        for (auto c : std::string("ACG") + string(50, 'T') + string("CA")) {
            long_graph.add_node(c);
        }

        for (size_t i = 0; i + 1 < long_graph.node_size(); ++i) {
            long_graph.add_edge(i, i + 1);
        }


        vector<uint64_t> sources_short{0};
        vector<uint64_t> sources_long{0};
        vector<uint64_t> sinks_short{5};
        vector<uint64_t> sinks_long{long_graph.node_size() - 1};

        AlignmentParameters<1> params;
        params.match = 1;
        params.mismatch = 1;
        params.gap_open[0] = 1;
        params.gap_extend[0] = 1;

        auto aln = deletion_wfa_po_poa(short_graph, long_graph, sources_short, sources_long,
                                       sinks_short, sinks_long, params);
        if (!alignment_is_valid(aln, short_graph, long_graph, sources_short, sources_long,
                                sinks_short, sinks_long)) {
            std::cerr << "failed deletion wfa test\n";
            exit(1);
        }

    }
    
    // greedy partial alignment
    {
        BaseGraph graph1;
        for (auto c : string("ACAA") + string(40, 'G') + string("ATAA")) {
            graph1.add_node(c);
        }
        
        BaseGraph graph2;
        for (auto c : string("ATAA") + string(40, 'C') + string("ACAA")) {
            graph2.add_node(c);
        }
        
        std::vector<std::pair<int, int>> edges{
            {0, 1},
            {0, 2},
            {1, 3},
            {2, 3},
            {44, 45},
            {44, 46},
            {45, 47},
            {46, 47}
        };
        for (int n = 4; n <= 44; ++n) {
            edges.emplace_back(n - 1, n);
        }
        
        
        for (auto e : edges) {
            graph1.add_edge(e.first, e.second);
        }
        for (auto e : edges) {
            graph2.add_edge(e.first, e.second);
        }
        
        
        vector<uint64_t> sources1{0};
        vector<uint64_t> sources2{0};
        vector<uint64_t> sinks1{47};
        vector<uint64_t> sinks2{47};
        
        verify_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        verify_wfa_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        
        auto lens = subdivide_and_check_greedy_alignment(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        assert(get<0>(lens) == 3);
        assert(get<1>(lens) == 40);
        assert(get<2>(lens) == 40);
        assert(get<3>(lens) == 3);
    }
    {
        
        BaseGraph graph1;
        for (auto c : string("AAA") + string(10, 'G') + string("AAA")) {
            graph1.add_node(c);
        }
        
        BaseGraph graph2;
        for (auto c : string("AAA")) {
            graph2.add_node(c);
        }
        
        for (size_t i = 1; i < graph1.node_size(); ++i) {
            graph1.add_edge(i - 1, i);
        }
        for (size_t i = 1; i < graph2.node_size(); ++i) {
            graph2.add_edge(i - 1, i);
        }
        
        
        vector<uint64_t> sources1{0};
        vector<uint64_t> sources2{0};
        vector<uint64_t> sinks1{graph1.node_size() - 1};
        vector<uint64_t> sinks2{graph2.node_size() - 1};
        
        auto lens = subdivide_and_check_greedy_alignment(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        assert(get<0>(lens) + get<3>(lens) == 3);
        assert(get<1>(lens) == 0);
        assert(get<2>(lens) == 13);
    }
    
    // edit distance alignment
    {
        std::string seq1 = "AGAGA";
        std::string seq2 = "AGGAG";
        auto alignment = align_ond(seq1, seq2);
        bool valid = linear_alignment_is_valid(seq1, seq2, alignment);
        assert(valid);
    }
    {
        std::string seq1 = "CAAAA";
        std::string seq2 = "CCCTG";
        auto alignment = align_ond(seq1, seq2);
        bool valid = linear_alignment_is_valid(seq1, seq2, alignment);
        assert(valid);
    }
    {
        std::string seq1 = "T";
        std::string seq2 = "ACGT";
        auto alignment = align_ond(seq1, seq2);

        Alignment expected;
        expected.emplace_back(gap, 0);
        expected.emplace_back(gap, 1);
        expected.emplace_back(gap, 2);
        expected.emplace_back(0, 3);

        check_alignment(alignment, expected);
    }
    {
        std::string seq1 = "A";
        std::string seq2 = "ACGT";
        auto alignment = align_ond(seq1, seq2);

        Alignment expected;
        expected.emplace_back(0, 0);
        expected.emplace_back(gap, 1);
        expected.emplace_back(gap, 2);
        expected.emplace_back(gap, 3);

        check_alignment(alignment, expected);
    }
    {
        std::string seq1 = "ACGT";
        std::string seq2 = "T";
        auto alignment = align_ond(seq1, seq2);
        
        Alignment expected;
        expected.emplace_back(0, gap);
        expected.emplace_back(1, gap);
        expected.emplace_back(2, gap);
        expected.emplace_back(3, 0);
        
        check_alignment(alignment, expected);
    }
    {
        std::string seq1 = "ACGT";
        std::string seq2 = "A";
        auto alignment = align_ond(seq1, seq2);
        
        Alignment expected;
        expected.emplace_back(0, 0);
        expected.emplace_back(1, gap);
        expected.emplace_back(2, gap);
        expected.emplace_back(3, gap);
        
        check_alignment(alignment, expected);
    }
    {
        std::string seq1 = "ACGT";
        std::string seq2 = "ACTGT";
        auto alignment = align_ond(seq1, seq2);
        
        Alignment expected;
        expected.emplace_back(0, 0);
        expected.emplace_back(1, 1);
        expected.emplace_back(gap, 2);
        expected.emplace_back(2, 3);
        expected.emplace_back(3, 4);
        
        check_alignment(alignment, expected);
    }
    {
        std::string seq1 = "ACGT";
        std::string seq2 = "ACGT";
        auto alignment = align_ond(seq1, seq2);
        
        Alignment expected;
        expected.emplace_back(0, 0);
        expected.emplace_back(1, 1);
        expected.emplace_back(2, 2);
        expected.emplace_back(3, 3);
        
        check_alignment(alignment, expected);
    }
    
    // LCS alignment
    {
        std::string seq1 = "CT";
        std::string seq2 = "ACGT";
        auto alignment = align_hs(seq1, seq2);
        
        Alignment expected;
        expected.emplace_back(gap, 0);
        expected.emplace_back(0, 1);
        expected.emplace_back(gap, 2);
        expected.emplace_back(1, 3);
        
        check_alignment(alignment, expected);
    }
    {
        std::string seq1 = "ACGT";
        std::string seq2 = "CT";
        auto alignment = align_hs(seq1, seq2);
        
        Alignment expected;
        expected.emplace_back(0, gap);
        expected.emplace_back(1, 0);
        expected.emplace_back(2, gap);
        expected.emplace_back(3, 1);
        
        check_alignment(alignment, expected);
    }
    {
        std::string seq1 = "ACGT";
        std::string seq2 = "ACGT";
        auto alignment = align_hs(seq1, seq2);
        
        Alignment expected;
        expected.emplace_back(0, 0);
        expected.emplace_back(1, 1);
        expected.emplace_back(2, 2);
        expected.emplace_back(3, 3);
        
        check_alignment(alignment, expected);
    }


    // cases that came up in randomized testing
    {
        BaseGraph graph1;
        for (auto c : std::string("AAAAAAAAAAAAACAGGT")) {
            graph1.add_node(c);
        }
        
        std::vector<std::pair<int, int>> graph1_edges{
            {0, 1},
            {1, 2},
            {2, 3},
            {2, 17},
            {2, 4},
            {2, 15},
            {3, 4},
            {3, 15},
            {4, 5},
            {4, 7},
            {5, 6},
            {5, 9},
            {6, 7},
            {7, 8},
            {8, 9},
            {8, 14},
            {9, 10},
            {9, 16},
            {10, 11},
            {11, 12},
            {11, 13},
            {12, 13},
            {13, 14},
            {15, 5},
            {16, 11},
            {17, 4},
            {17, 15}
        };
        
        for (auto e : graph1_edges) {
            graph1.add_edge(e.first, e.second);
        }

        BaseGraph graph2;
        for (auto c : std::string("AAAAAAAAAGAAAAAAAAAATAGA")) {
            graph2.add_node(c);
        }
        
        std::vector<std::pair<int, int>> graph2_edges{
            {0, 1},
            {1, 2},
            {2, 3},
            {3, 4},
            {4, 5},
            {4, 22},
            {5, 6},
            {6, 7},
            {7, 8},
            {8, 9},
            {9, 10},
            {9, 22},
            {10, 11},
            {11, 12},
            {12, 13},
            {12, 21},
            {12, 18},
            {12, 14},
            {13, 14},
            {14, 15},
            {14, 23},
            {14, 16},
            {14, 17},
            {15, 16},
            {16, 17},
            {17, 18},
            {18, 19},
            {18, 20},
            {21, 14},
            {22, 11},
            {23, 16}
        };
        
        for (auto e : graph2_edges) {
            graph2.add_edge(e.first, e.second);
        }
        
        vector<uint64_t> sources1{4, 15};
        vector<uint64_t> sources2{3};
        vector<uint64_t> sinks1{2, 7};
        vector<uint64_t> sinks2{9};
        
        verify_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        verify_wfa_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
    }
    {
        BaseGraph graph1;
        for (auto c : std::string("ACACACACACACGGC")) {
            graph1.add_node(c);
        }

        std::vector<std::pair<int, int>> graph1_edges{
            {0, 1},
            {0, 12},
            {0, 2},
            {1, 2},
            {2, 3},
            {2, 4},
            {2, 13},
            {2, 5},
            {3, 4},
            {3, 13},
            {3, 5},
            {4, 5},
            {5, 6},
            {5, 6},
            {6, 7},
            {6, 14},
            {7, 8},
            {8, 9},
            {8, 11},
            {8, 11},
            {10, 1},
            {10, 12},
            {10, 2},
            {10, 6},
            {12, 2},
            {13, 5},
            {14, 8}
        };

        for (auto e : graph1_edges) {
            graph1.add_edge(e.first, e.second);
        }

        BaseGraph graph2;
        for (auto c : std::string("ACCACCACCACCACCGAAC")) {
            graph2.add_node(c);
        }

        std::vector<std::pair<int, int>> graph2_edges{
            {0, 1},
            {1, 2},
            {1, 18},
            {2, 3},
            {3, 4},
            {4, 5},
            {5, 6},
            {6, 7},
            {6, 10},
            {7, 8},
            {7, 12},
            {8, 9},
            {9, 10},
            {9, 15},
            {10, 11},
            {11, 12},
            {12, 13},
            {13, 14},
            {13, 17},
            {15, 11},
            {16, 1},
            {18, 3}
        };

        for (auto e : graph2_edges) {
            graph2.add_edge(e.first, e.second);
        }


        vector<uint64_t> sources1{3, 12};
        vector<uint64_t> sources2{0};
        vector<uint64_t> sinks1{13};
        vector<uint64_t> sinks2{13, 16};

        verify_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        verify_wfa_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
    }

    {
        BaseGraph graph1;
        for (auto c : std::string("AACAACAACAACAACTTCGTC")) {
            graph1.add_node(c);
        }

        std::vector<std::pair<int, int>> graph1_edges{
            {0, 1},
            {0, 19},
            {1, 2},
            {2, 3},
            {2, 4},
            {3, 4},
            {4, 5},
            {5, 6},
            {5, 18},
            {6, 7},
            {7, 8},
            {7, 20},
            {8, 9},
            {8, 15},
            {9, 10},
            {9, 16},
            {10, 11},
            {11, 12},
            {12, 13},
            {13, 14},
            {13, 14},
            {15, 10},
            {15, 16},
            {16, 11},
            {16, 14},
            {17, 1},
            {17, 19},
            {18, 7},
            {19, 2},
            {19, 4},
            {20, 9},
            {20, 15}
        };
        for (auto e : graph1_edges) {
            graph1.add_edge(e.first, e.second);
        }

        BaseGraph graph2;
        for (auto c : std::string("AAAAGAAAAAAAATACTGG")) {
            graph2.add_node(c);
        }

        std::vector<std::pair<int, int>> graph2_edges{
            {0, 1},
            {1, 2},
            {1, 17},
            {2, 3},
            {2, 4},
            {3, 4},
            {4, 5},
            {4, 18},
            {4, 6},
            {5, 6},
            {5, 16},
            {6, 7},
            {7, 8},
            {8, 9},
            {9, 10},
            {9, 16},
            {9, 12},
            {10, 11},
            {10, 15},
            {10, 12},
            {11, 12},
            {12, 13},
            {13, 14},
            {15, 12},
            {16, 11},
            {16, 15},
            {16, 12},
            {17, 3},
            {17, 4},
            {18, 6}
        };

        for (auto e : graph2_edges) {
            graph2.add_edge(e.first, e.second);
        }

        vector<uint64_t> sources1{3};
        vector<uint64_t> sources2{4, 9};
        vector<uint64_t> sinks1{10, 19};
        vector<uint64_t> sinks2{12};

        verify_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        verify_wfa_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
    }
    
    {
        BaseGraph graph1;
        for (auto c : std::string("AAAAAAAAAGCTT")) {
            graph1.add_node(c);
        }
        
        std::vector<std::pair<int, int>> graph1_edges{
            {0, 1},
            {0, 2},
            {1, 2},
            {2, 3},
            {3, 4},
            {3, 5},
            {3, 10},
            {3, 12},
            {3, 6},
            {3, 7},
            {3, 6},
            {4, 5},
            {4, 10},
            {4, 12},
            {4, 6},
            {5, 6},
            {6, 7},
            {7, 8},
            {7, 11},
            {8, 9},
            {10, 6},
            {11, 9},
            {12, 6}
        };
        
        for (auto e : graph1_edges) {
            graph1.add_edge(e.first, e.second);
        }

        BaseGraph graph2;
        for (auto c : std::string("ATCAAACAAACAACCAAACACCAAG")) {
            graph2.add_node(c);
        }
        
        std::vector<std::pair<int, int>> graph2_edges{
            {0, 1},
            {1, 2},
            {1, 5},
            {2, 3},
            {2, 20},
            {3, 4},
            {3, 5},
            {4, 5},
            {5, 6},
            {5, 21},
            {5, 7},
            {6, 7},
            {7, 8},
            {8, 9},
            {8, 23},
            {8, 24},
            {9, 10},
            {10, 11},
            {11, 12},
            {12, 13},
            {13, 14},
            {14, 15},
            {15, 16},
            {16, 17},
            {16, 22},
            {16, 19},
            {17, 18},
            {17, 19},
            {18, 19},
            {20, 4},
            {21, 7},
            {22, 18},
            {22, 19},
            {23, 10},
            {24, 10}
        };
        
        for (auto e : graph2_edges) {
            graph2.add_edge(e.first, e.second);
        }

        vector<uint64_t> sources1{1};
        vector<uint64_t> sources2{0, 6};
        vector<uint64_t> sinks1{11};
        vector<uint64_t> sinks2{7};
        
        verify_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        verify_wfa_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
    }

    {
        BaseGraph graph1, graph2;

        string seq1 = "GAGCGCA";
        string seq2 = "AATAACC";
        vector<pair<int, int>> edges1{
            {0, 5},
            {1, 6},
            {1, 3},
            {1, 2},
            {1, 4},
            {2, 3},
            {2, 5},
            {3, 6},
            {3, 5},
            {4, 6},
            {5, 6}
        };
        vector<pair<int, int>> edges2{
            {0, 3},
            {0, 4},
            {0, 6},
            {1, 3},
            {1, 4},
            {2, 6},
            {3, 5},
            {3, 6},
            {4, 6},
            {5, 6}
        };
        for (int i = 0; i < seq1.size(); ++i) {
            graph1.add_node(seq1[i]);
        }
        for (int i = 0; i < seq2.size(); ++i) {
            graph2.add_node(seq2[i]);
        }
        for (auto e : edges1) {
            graph1.add_edge(e.first, e.second);
        }
        for (auto e : edges2) {
            graph2.add_edge(e.first, e.second);
        }

        vector<uint64_t> sources1{3, 6};
        vector<uint64_t> sources2{0};
        vector<uint64_t> sinks1{3, 6};
        vector<uint64_t> sinks2{5};

        verify_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        verify_wfa_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
    }

    {
        BaseGraph graph1;
        for (auto c : std::string("CCACCCCCCCACT")) {
            graph1.add_node(c);
        }

        std::vector<std::pair<int, int>> graph1_edges{
            {0, 1},
            {0, 4},
            {1, 2},
            {2, 3},
            {3, 4},
            {3, 6},
            {3, 11},
            {4, 5},
            {5, 6},
            {5, 10},
            {6, 7},
            {6, 12},
            {7, 8},
            {8, 9},
            {8, 11},
            {10, 7},
            {10, 12},
            {12, 8}
        };

        for (auto e : graph1_edges) {
            graph1.add_edge(e.first, e.second);
        }

        BaseGraph graph2;
        for (auto c : std::string("CCCCCCTTCCCCCCA")) {
            graph2.add_node(c);
        }

        std::vector<std::pair<int, int>> graph2_edges{
            {0, 1},
            {0, 10},
            {0, 2},
            {1, 2},
            {2, 3},
            {3, 4},
            {3, 11},
            {4, 5},
            {4, 7},
            {4, 12},
            {5, 6},
            {6, 7},
            {7, 8},
            {7, 12},
            {7, 14},
            {8, 9},
            {8, 13},
            {10, 2},
            {11, 5},
            {12, 9},
            {12, 13},
            {14, 9},
            {14, 13}
        };

        for (auto e : graph2_edges) {
            graph2.add_edge(e.first, e.second);
        }

        vector<uint64_t> sources1{1, 2};
        vector<uint64_t> sources2{1, 7};
        vector<uint64_t> sinks1{1, 3};
        vector<uint64_t> sinks2{5, 14};

        verify_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        verify_wfa_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
    }
    

    // randomized tests

    random_device rd;
    default_random_engine gen(rd());
    
    // O(ND) and LCS tests
    
    // parameters that are equivalent to edit distance, solved from my set of equations
    AlignmentParameters<1> edit_dist_equiv_params;
    edit_dist_equiv_params.match = 2;
    edit_dist_equiv_params.mismatch = 2;
    edit_dist_equiv_params.gap_open[0] = 0;
    edit_dist_equiv_params.gap_extend[0] = 3;
    // parameters that are equivalent to LCS
    AlignmentParameters<1> lcs_equiv_params;
    lcs_equiv_params.match = 1;
    lcs_equiv_params.mismatch = 0;
    lcs_equiv_params.gap_open[0] = 0;
    lcs_equiv_params.gap_extend[0] = 0;
    for (int size1 : {5, 10, 20, 40}) {
        for (int size2 : {5, 10, 20, 40}) {
            for (size_t rep = 0; rep < 20; ++rep) {
                
                auto seq1 = random_low_entropy_sequence(size1, gen);
                auto seq_indep = random_low_entropy_sequence(size2, gen);
                auto seq_dep = mutate_sequence(seq1, .1, .1, gen);
                
                for (auto seq2 : {seq_indep, seq_dep}) {
                    
                    auto aln_ond = align_ond(seq1, seq2);
                    auto aln_nw = align_nw(seq1, seq2, edit_dist_equiv_params);
                    
                    auto aln_hs = align_hs(seq1, seq2);
                    auto aln_lcs = align_nw(seq1, seq2, lcs_equiv_params);
                    
                    auto aln_lcsn = long_common_subsequence_nonrepeating(seq1, seq2);
                    
                    if (!linear_alignment_is_valid(seq1, seq2, aln_ond)) {
                        cerr << "O(ND) alignment invalid on sequences:\n";
                        cerr << seq1 << '\n';
                        cerr << seq2 << '\n';
                        exit(1);
                    }
                    
                    if (!linear_alignment_is_valid(seq1, seq2, aln_hs)) {
                        cerr << "Hunt-Szymanski alignment invalid on sequences:\n";
                        cerr << seq1 << '\n';
                        cerr << seq2 << '\n';
                        exit(1);
                    }
                    
                    if (!linear_alignment_is_nonrepeating(seq1, seq2, aln_lcsn)) {
                        cerr << "Long non-repeating common subsequence repeats on sequences:\n";
                        cerr << seq1 << '\n';
                        cerr << seq2 << '\n';
                        exit(1);
                    }
                    
                    auto graph1 = make_base_graph("name1", seq1);
                    auto graph2 = make_base_graph("name2", seq2);
                    if (rescore(aln_ond, graph1, graph2, edit_dist_equiv_params, false) !=
                        rescore(aln_ond, graph1, graph2, edit_dist_equiv_params, false)) {
                        cerr << "O(ND) alignment suboptimal on sequences:\n";
                        cerr << seq1 << '\n';
                        cerr << seq2 << '\n';
                        exit(1);
                    }
                    if (rescore(aln_hs, graph1, graph2, lcs_equiv_params, false) !=
                        rescore(aln_lcs, graph1, graph2, lcs_equiv_params, false)) {
                        cerr << "Hunt-Szymanski alignment suboptimal on sequences:\n";
                        cerr << seq1 << '\n';
                        cerr << seq2 << '\n';
                        exit(1);
                    }
                }
            }
        }
    }

    uniform_int_distribution<int> nodes_distr(5, 10);
    uniform_int_distribution<int> edges_distr(8, 18);
    uniform_int_distribution<int> source_sink_distr(1, 2);
    uniform_int_distribution<int> challenge_nodes_distr(10, 25);

    size_t num_trials = 500;
    for (size_t i = 0; i < num_trials; ++i) {
        BaseGraph graph1, graph2;
        if (i % 2 == 0) {
            graph1 = random_graph(nodes_distr(gen), edges_distr(gen), true, gen);
            graph2 = random_graph(nodes_distr(gen), edges_distr(gen), true, gen);
        }
        else {
            graph1 = random_challenge_graph(challenge_nodes_distr(gen), gen);
            graph2 = random_challenge_graph(challenge_nodes_distr(gen), gen);
        }

        uniform_int_distribution<int> graph1_distr(0, graph1.node_size() - 1);
        uniform_int_distribution<int> graph2_distr(0, graph2.node_size() - 1);

        std::vector<uint64_t> sources1, sources2, sinks1, sinks2;

        for (auto r : {
            make_pair(&sources1, &graph1_distr),
            make_pair(&sinks1, &graph1_distr),
            make_pair(&sources2, &graph2_distr),
            make_pair(&sinks2, &graph2_distr)
        }) {
            int size = source_sink_distr(gen);
            for (int j = 0; j < size; ++j) {
                r.first->push_back((*r.second)(gen));
            }
            sort(r.first->begin(), r.first->end());
            r.first->resize(unique(r.first->begin(), r.first->end()) - r.first->begin());
        }

        verify_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
        verify_wfa_po_poa(graph1, graph2, sources1, sources2, sinks1, sinks2, params);
    }

    // tests for writing and reading path alignments
    for (size_t i = 0; i < 500; ++i) {
        uniform_int_distribution<int> path_graph_nodes_distr(1, 25);
        auto graph1 = random_challenge_graph(path_graph_nodes_distr(gen), gen);
        auto graph2 = random_challenge_graph(path_graph_nodes_distr(gen), gen);
        add_random_path_cover(graph1, gen);
        add_random_path_cover(graph2, gen);
        test_path_alignment_io(graph1, graph2, gen);
    }
    
    // tests for induced pairwise alignments

    {
        BaseGraph graph;
        for (auto c : string("AAACAA")) {
            graph.add_node(c);
        }
        vector<pair<int, int>> edges{
            {0, 1},
            {0, 5},
            {1, 2},
            {1, 3},
            {2, 4},
            {3, 4},
            {4, 5}
        };
        for (auto e : edges) {
            graph.add_edge(e.first, e.second);
        }

        vector<vector<int>> paths{
            {0, 1, 2, 4, 5},
            {0, 1, 3, 4, 5},
            {0, 5}
        };

        int p = 0;
        for (auto& path : paths) {
            auto path_id = graph.add_path(to_string(p++));
            for (auto n : path) {
                graph.extend_path(path_id, n);
            }
        }

        Alignment aln01{
            {0, 0},
            {1, 1},
            {2, 2},
            {3, 3},
            {4, 4}
        };

        Alignment aln02_12{
            {0, 0},
            {1, gap},
            {2, gap},
            {3, gap},
            {4, 1}
        };

        test_induced_alignment(graph, 0, 1, aln01);
        test_induced_alignment(graph, 0, 2, aln02_12);
        test_induced_alignment(graph, 1, 2, aln02_12);
    }

    {
        BaseGraph graph;
        for (auto c : string("AACCTAA")) {
            graph.add_node(c);
        }
        vector<pair<int, int>> edges{
            {0, 1},
            {1, 2},
            {1, 4},
            {2, 3},
            {3, 5},
            {4, 5},
            {5, 6}
        };
        for (auto e : edges) {
            graph.add_edge(e.first, e.second);
        }

        vector<vector<int>> paths{
            {0, 1, 2, 3, 5, 6},
            {1, 4, 5}
        };

        int p = 0;
        for (auto& path : paths) {
            auto path_id = graph.add_path(to_string(p++));
            for (auto n : path) {
                graph.extend_path(path_id, n);
            }
        }

        Alignment aln01{
            {0, gap},
            {1, 0},
            {2, gap},
            {3, gap},
            {gap, 1},
            {4, 2},
            {5, gap}
        };

        test_induced_alignment(graph, 0, 1, aln01);
    }
    
    {
        std::vector<uint64_t> path1{1, 2, 3, 4};
        std::vector<uint64_t> path2{1, 2, 5, 3, 1, 4};
        auto aln = long_common_subsequence_nonrepeating(path1, path2);
        
        Alignment expected{
            {0, 0},
            {1, 1},
            {gap, 2},
            {2, 3}
        };
        
        assert(aln == expected);
    }
    
    {
        std::vector<uint64_t> path1{1, 6, 4, 5, 7, 1, 2, 6, 7};
        std::vector<uint64_t> path2{1, 3, 4, 5, 1, 2, 4, 5};
        auto aln = long_common_subsequence_nonrepeating(path1, path2);
        
        Alignment expected{
            {2, 2},
            {3, 3},
            {4, gap},
            {5, 4},
            {6, 5}
        };
        
        assert(aln == expected);
    }
    
    {
        //                               ----------------     ----------------
        //                            ----------------     -------------          -----
        //                                  #######              ####             #####
        //                         0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17
        std::vector<uint64_t> path{8, 3, 4, 8, 1, 6, 2, 3, 1, 5, 7, 3, 2, 1, 4, 2, 2, 6};
        std::vector<std::pair<size_t, size_t>> intervals{
            {3, 6},
            {16, 18},
            {10, 12}
        };
        
        std::vector<std::pair<size_t, size_t>> expected{
            {2, 8},
            {16, 18},
            {8, 13}
        };
        
        auto expanded = maximum_noncyclic_extension(path, intervals);
        
        if (expanded != expected) {
            std::cerr << "got wrong expanded intervals:\n";
            for (auto interval : expanded) {
                std::cerr << interval.first << '\t' << interval.second << '\n';
            }
            exit(1);
        }
    }
    
    {
        // make sure we get non-overlapping intervals
        
        //                            ####     #######        #####
        std::vector<uint64_t> path{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};
        std::vector<std::pair<size_t, size_t>> intervals{
            {4, 7},
            {9, 11},
            {1, 3}
        };
        
        auto expanded = maximum_noncyclic_extension(path, intervals);
        
        assert(expanded.size() == intervals.size());
        for (size_t i = 0; i < expanded.size(); ++i) {
            assert(expanded[i].first <= intervals[i].first && expanded[i].second >= intervals[i].second);
        }
        std::sort(expanded.begin(), expanded.end());
        for (size_t i = 1; i < expanded.size(); ++i) {
            assert(expanded[i - 1].second == expanded[i].first);
        }
    }
    
    {
        //                             0  1  2  3  4  5   6    7     8  9  10 11 12    13
        std::vector<uint64_t> path1{   1, 6, 2, 8, 3, 9,  4,   8,    6, 12, 2, 9, 3,    6};
        std::vector<uint64_t> path2{5, 1, 7, 2,    3, 10, 4,      5, 6,     2,    3,    6};
        //                          0  1  2  3     4  5   6       7  8      9    10    11
        
        
        // make the paths into a graph
        auto num_nodes = std::max(*std::max_element(path1.begin(), path1.end()),
                                  *std::max_element(path2.begin(), path2.end())) + 1;
        BaseGraph graph;
        for (size_t i = 0; i < num_nodes; ++i) {
            graph.add_node("ACGTCGTA"[i % 8]);
        }
        std::unordered_set<std::pair<uint64_t, uint64_t>> edges;
        for (auto& path : {path1, path2}) {
            for (size_t i = 1; i < path.size(); ++i) {
                edges.emplace(path[i - 1], path[i]);
            }
        }
        for (auto edge : edges) {
            graph.add_edge(edge.first, edge.second);
        }
        auto p1 = graph.add_path("1");
        auto p2 = graph.add_path("2");
        for (auto p : {p1, p2}) {
            for (auto n : p == p1 ? path1 : path2) {
                graph.extend_path(p, n);
            }
        }
        
        std::vector<Alignment> expected{
            {
                {gap, 0},
                {0, 1},
                {1, 2},
                {2, 3},
                {3, gap},
                {4, 4},
                {5, 5},
                {6, 6}
            },
            {
                {7, gap}, // TODO: the order of these gaps shouldn't actually matter
                {gap, 7},
                {8, 8},
                {9, gap},
                {10, 9},
                {11, gap},
                {12, 10}
            },
            {
                {13, 11}
            }
        };
        
        
        auto got = induced_cyclic_pairwise_alignment(graph, p1, p2);
        
        std::sort(got.begin(), got.end());
        std::sort(expected.begin(), expected.end());
        
        if (got != expected) {
            std::cerr << "did not get expected cyclic induced alignment\n";
            for (auto aln_set : {got, expected}) {
                if (aln_set == got) {
                    std::cerr << "got:\n";
                }
                else {
                    std::cerr << "expected\n";
                }
                for (size_t i = 0; i < aln_set.size(); ++i) {
                    std::cerr << "\talignment " << i << ":\n";
                    for (auto ap : aln_set[i]) {
                        std::cerr << "\t\t" << (int64_t) ap.node_id1 << "\t" << (int64_t) ap.node_id2 << '\n';
                    }
                }
            }
            
            exit(1);
        }
    }
    
    // ends-anchored deletion alignment
    {
        size_t num_certified = 0, num_computed = 0;
        for (size_t rep = 0; rep < 2000; ++rep) {
            AlignmentParameters<1> params1;
            params1.match = 1;
            params1.mismatch = 3;
            params1.gap_open[0] = 2;
            params1.gap_extend[0] = 1;
            test_ends_anchored_deletion(params1, gen, num_certified, num_computed);
            
            AlignmentParameters<2> params2;
            params2.match = 2;
            params2.mismatch = 4;
            params2.gap_open[0] = 1;
            params2.gap_extend[0] = 3;
            params2.gap_open[1] = 8;
            params2.gap_extend[1] = 1;
            test_ends_anchored_deletion(params2, gen, num_certified, num_computed);
            
            AlignmentParameters<3> params3;
            params3.match = 2;
            params3.mismatch = 4;
            params3.gap_open[0] = 1;
            params3.gap_extend[0] = 4;
            params3.gap_open[1] = 6;
            params3.gap_extend[1] = 2;
            params3.gap_open[2] = 12;
            params3.gap_extend[2] = 1;
            test_ends_anchored_deletion(params3, gen, num_certified, num_computed);
        }
        if (num_computed == 0 || num_certified == 0 || num_certified == num_computed) {
            cerr << "ends-anchored deletion tests did not cover both outcomes: " << num_certified << " certified of " << num_computed << " computed\n";
            exit(1);
        }
    }
    
    cerr << "passed all tests!" << endl;
}
