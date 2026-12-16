#include "centrolign/downsample_eval.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <memory>
#include <mutex>
#include <random>
#include <sstream>
#include <tuple>
#include <set>

#include "centrolign/logging.hpp"
#include "centrolign/memory.hpp"
#include "centrolign/utility.hpp"

namespace centrolign {

using namespace std;

namespace {

const uint32_t never = numeric_limits<uint32_t>::max();

const size_t num_random_orders = 10;

// an occurrence of one of a match's walks on a path
struct Occurrence {
    uint32_t offset; // the walk's first step on the path
    uint32_t match;
    uint32_t walk;   // index of the walk among the match's walks on this side
};

// the state of the selection on one side
struct Side {
    Side(const BaseGraph& graph) : graph(graph) {}

    const BaseGraph& graph;
    // the occurrences on each path, sorted by decreasing density
    vector<vector<Occurrence>> path_occs;
    // the distinct matches with positive density on each path
    vector<vector<uint32_t>> path_matches;
    // the occurrences of each match as (path ID, index in path_occs), in CSR format
    vector<uint64_t> match_occ_begin;
    vector<pair<uint32_t, uint32_t>> match_occs;
    // the index of each match's first walk on this side in a numbering of all of the walks
    vector<uint64_t> walk_begin;
    // whether each match is unlocked for this side, i.e. occurs on a chosen sequence on the other side
    vector<char> unlocked;
    // the max density of the unlocked matches on the chosen sequences at each node
    vector<float> covered;
    // the max density of all matches on the chosen sequences at each node
    vector<float> claimed;
    // the step at which each path was chosen
    vector<uint32_t> choice_step;
    size_t num_chosen = 0;
};

struct Gain {
    double own = 0.0;
    double unlock = 0.0;
    double potential = 0.0;
};

// buffers that are reused across gain computations
struct Scratch {
    vector<float> value;
    vector<uint32_t> next;
    vector<float> best;
    vector<uint64_t> touched;
};

class ScratchPool {
public:
    unique_ptr<Scratch> get() {
        lock_guard<mutex> lock(mtx);
        if (pool.empty()) {
            return unique_ptr<Scratch>(new Scratch());
        }
        auto scratch = std::move(pool.back());
        pool.pop_back();
        return scratch;
    }
    void put(unique_ptr<Scratch> scratch) {
        lock_guard<mutex> lock(mtx);
        pool.emplace_back(std::move(scratch));
    }
private:
    mutex mtx;
    vector<unique_ptr<Scratch>> pool;
};

void index_occurrences(Side& side, const vector<match_set_t>& matches, bool first,
                       const vector<float>& density, uint64_t threads) {

    const auto& graph = side.graph;

    // the (path ID, step) pairs on each node, in CSR format
    vector<uint64_t> step_begin(graph.node_size() + 1, 0);
    for (uint64_t path_id = 0; path_id < graph.path_size(); ++path_id) {
        for (auto node_id : graph.path(path_id)) {
            ++step_begin[node_id + 1];
        }
    }
    for (size_t i = 1; i < step_begin.size(); ++i) {
        step_begin[i] += step_begin[i - 1];
    }
    vector<pair<uint32_t, uint32_t>> steps(step_begin.back());
    {
        auto fill = step_begin;
        for (uint64_t path_id = 0; path_id < graph.path_size(); ++path_id) {
            uint32_t i = 0;
            for (auto node_id : graph.path(path_id)) {
                steps[fill[node_id]++] = make_pair(path_id, i++);
            }
        }
    }

    // find the occurrences of each walk
    vector<vector<pair<uint32_t, Occurrence>>> occs_of_match(matches.size());
    parallel_for(matches.size(), threads, [&](uint64_t m) {
        const auto& walks = first ? matches[m].walks1 : matches[m].walks2;
        for (uint32_t w = 0; w < walks.size(); ++w) {
            const auto& walk = walks[w];
            if (walk.empty()) {
                continue;
            }
            for (uint64_t k = step_begin[walk.front()], end = step_begin[walk.front() + 1]; k < end; ++k) {
                const auto& path = graph.path(steps[k].first);
                if (steps[k].second + walk.size() <= path.size() &&
                    equal(walk.begin() + 1, walk.end(), path.begin() + steps[k].second + 1)) {
                    Occurrence occ;
                    occ.offset = steps[k].second;
                    occ.match = m;
                    occ.walk = w;
                    occs_of_match[m].emplace_back(steps[k].first, occ);
                }
            }
        }
    });
    vector<pair<uint32_t, uint32_t>>().swap(steps);
    vector<uint64_t>().swap(step_begin);

    side.path_occs.resize(graph.path_size());
    side.match_occ_begin.resize(matches.size() + 1, 0);
    for (size_t m = 0; m < matches.size(); ++m) {
        side.match_occ_begin[m + 1] = side.match_occ_begin[m] + occs_of_match[m].size();
        for (const auto& occ : occs_of_match[m]) {
            side.path_occs[occ.first].push_back(occ.second);
        }
        vector<pair<uint32_t, Occurrence>>().swap(occs_of_match[m]);
    }

    side.path_matches.resize(graph.path_size());
    parallel_for(side.path_occs.size(), threads, [&](uint64_t path_id) {
        auto& occs = side.path_occs[path_id];
        stable_sort(occs.begin(), occs.end(), [&](const Occurrence& a, const Occurrence& b) {
            return density[a.match] > density[b.match];
        });
        auto& path_matches = side.path_matches[path_id];
        for (const auto& occ : occs) {
            if (density[occ.match] > 0.0f) {
                path_matches.push_back(occ.match);
            }
        }
        sort(path_matches.begin(), path_matches.end());
        path_matches.resize(unique(path_matches.begin(), path_matches.end()) - path_matches.begin());
        path_matches.shrink_to_fit();
    });

    side.match_occs.resize(side.match_occ_begin.back());
    {
        auto fill = side.match_occ_begin;
        for (uint32_t path_id = 0; path_id < side.path_occs.size(); ++path_id) {
            for (uint32_t i = 0; i < side.path_occs[path_id].size(); ++i) {
                side.match_occs[fill[side.path_occs[path_id][i].match]++] = make_pair(path_id, i);
            }
        }
    }

    side.walk_begin.resize(matches.size() + 1, 0);
    for (size_t m = 0; m < matches.size(); ++m) {
        side.walk_begin[m + 1] = side.walk_begin[m] + (first ? matches[m].walks1.size() : matches[m].walks2.size());
    }

    side.unlocked.resize(matches.size(), 0);
    side.covered.resize(graph.node_size(), 0.0f);
    side.claimed.resize(graph.node_size(), 0.0f);
    side.choice_step.resize(graph.path_size(), never);
}

// set each position of a path to the max density among the included occurrences that cover it
template<class Include>
void paint(const vector<Occurrence>& occs, size_t path_length, const vector<float>& density,
           const vector<uint32_t>& length, const Include& include, Scratch& scratch) {

    auto& value = scratch.value;
    auto& next = scratch.next;
    value.assign(path_length, 0.0f);
    next.resize(path_length + 1);
    for (uint32_t i = 0; i <= path_length; ++i) {
        next[i] = i;
    }
    // the next unpainted position, with path halving
    auto find = [&](uint32_t i) {
        while (next[i] != i) {
            next[i] = next[next[i]];
            i = next[i];
        }
        return i;
    };
    // the occurrences are in decreasing order of density, so the first paint is the max
    for (const auto& occ : occs) {
        float d = density[occ.match];
        if (d <= 0.0f) {
            break;
        }
        if (!include(occ.match)) {
            continue;
        }
        uint32_t end = occ.offset + length[occ.match];
        for (uint32_t i = find(occ.offset); i < end; i = find(i + 1)) {
            value[i] = d;
            next[i] = i + 1;
        }
    }
}

// collect the max density at each node of the other side's chosen sequences from the matches that choosing
// this path would unlock for the other side, into scratch.best at the nodes in scratch.touched
void collect_unlocks(const Side& side, const Side& other, uint64_t path_id, const vector<float>& density,
                     const vector<uint32_t>& length, Scratch& scratch) {

    scratch.touched.clear();
    if (other.num_chosen == 0) {
        return;
    }
    if (scratch.best.size() < other.graph.node_size()) {
        scratch.best.resize(other.graph.node_size(), 0.0f);
    }
    for (auto m : side.path_matches[path_id]) {
        if (other.unlocked[m]) {
            continue;
        }
        for (uint64_t k = other.match_occ_begin[m], end = other.match_occ_begin[m + 1]; k < end; ++k) {
            const auto& loc = other.match_occs[k];
            if (other.choice_step[loc.first] == never) {
                continue;
            }
            const auto& path = other.graph.path(loc.first);
            uint32_t offset = other.path_occs[loc.first][loc.second].offset;
            for (uint32_t i = offset, n = offset + length[m]; i < n; ++i) {
                float& best = scratch.best[path[i]];
                if (best == 0.0f) {
                    scratch.touched.push_back(path[i]);
                }
                best = max(best, density[m]);
            }
        }
    }
}

Gain compute_gain(const Side& side, const Side& other, uint64_t path_id, const vector<float>& density,
                  const vector<uint32_t>& length, Scratch& scratch) {

    Gain gain;
    const auto& path = side.graph.path(path_id);
    const auto& occs = side.path_occs[path_id];

    paint(occs, path.size(), density, length, [&](uint32_t m) { return side.unlocked[m]; }, scratch);
    for (size_t i = 0; i < path.size(); ++i) {
        gain.own += max(0.0f, scratch.value[i] - side.covered[path[i]]);
    }
    paint(occs, path.size(), density, length, [](uint32_t m) { return true; }, scratch);
    for (size_t i = 0; i < path.size(); ++i) {
        gain.potential += max(0.0f, scratch.value[i] - side.claimed[path[i]]);
    }
    collect_unlocks(side, other, path_id, density, length, scratch);
    for (auto node_id : scratch.touched) {
        gain.unlock += max(0.0f, scratch.best[node_id] - other.covered[node_id]);
        scratch.best[node_id] = 0.0f;
    }
    return gain;
}

void choose(Side& side, Side& other, uint64_t path_id, uint32_t step, const vector<float>& density,
            const vector<uint32_t>& length, Scratch& scratch) {

    const auto& path = side.graph.path(path_id);
    const auto& occs = side.path_occs[path_id];

    paint(occs, path.size(), density, length, [&](uint32_t m) { return side.unlocked[m]; }, scratch);
    for (size_t i = 0; i < path.size(); ++i) {
        side.covered[path[i]] = max(side.covered[path[i]], scratch.value[i]);
    }
    paint(occs, path.size(), density, length, [](uint32_t m) { return true; }, scratch);
    for (size_t i = 0; i < path.size(); ++i) {
        side.claimed[path[i]] = max(side.claimed[path[i]], scratch.value[i]);
    }
    collect_unlocks(side, other, path_id, density, length, scratch);
    for (auto node_id : scratch.touched) {
        other.covered[node_id] = max(other.covered[node_id], scratch.best[node_id]);
        scratch.best[node_id] = 0.0f;
    }
    for (auto m : side.path_matches[path_id]) {
        other.unlocked[m] = 1;
    }
    side.choice_step[path_id] = step;
    ++side.num_chosen;
}

// the first step at which each of a side's walks occurs on a chosen sequence
vector<uint32_t> walk_steps(const Side& side, const vector<uint32_t>& choice_step) {
    vector<uint32_t> steps(side.walk_begin.back(), never);
    for (uint64_t path_id = 0; path_id < side.path_occs.size(); ++path_id) {
        for (const auto& occ : side.path_occs[path_id]) {
            auto& s = steps[side.walk_begin[occ.match] + occ.walk];
            s = min(s, choice_step[path_id]);
        }
    }
    return steps;
}

// the first step at which each target node pair is contained in a match whose walks occur on chosen sequences
vector<uint32_t> target_steps(const Side& side1, const Side& side2,
                              const vector<uint32_t>& choice_step1, const vector<uint32_t>& choice_step2,
                              const vector<match_set_t>& matches,
                              const vector<uint32_t>& target_of1, const vector<uint32_t>& target_of2,
                              size_t num_targets, uint64_t threads) {

    auto walk_steps1 = walk_steps(side1, choice_step1);
    auto walk_steps2 = walk_steps(side2, choice_step2);

    vector<atomic<uint32_t>> steps(num_targets);
    for (auto& s : steps) {
        s.store(never);
    }

    parallel_for(matches.size(), threads, [&](uint64_t m) {
        const auto& match = matches[m];
        // (index in walk, target, step) for the target nodes on side 2
        vector<tuple<uint32_t, uint32_t, uint32_t>> hits;
        for (size_t w = 0; w < match.walks2.size(); ++w) {
            uint32_t step2 = walk_steps2[side2.walk_begin[m] + w];
            if (step2 == never) {
                continue;
            }
            const auto& walk = match.walks2[w];
            for (uint32_t i = 0; i < walk.size(); ++i) {
                if (target_of2[walk[i]] != never) {
                    hits.emplace_back(i, target_of2[walk[i]], step2);
                }
            }
        }
        if (hits.empty()) {
            return;
        }
        // sorting puts the earliest step first among hits with the same index and target
        sort(hits.begin(), hits.end());
        for (size_t w = 0; w < match.walks1.size(); ++w) {
            uint32_t step1 = walk_steps1[side1.walk_begin[m] + w];
            if (step1 == never) {
                continue;
            }
            const auto& walk = match.walks1[w];
            for (uint32_t i = 0; i < walk.size(); ++i) {
                uint32_t target = target_of1[walk[i]];
                if (target == never) {
                    continue;
                }
                auto it = lower_bound(hits.begin(), hits.end(), make_tuple(i, target, uint32_t(0)));
                if (it != hits.end() && get<0>(*it) == i && get<1>(*it) == target) {
                    uint32_t s = max(step1, get<2>(*it));
                    uint32_t current = steps[target].load();
                    while (s < current && !steps[target].compare_exchange_weak(current, s)) {
                        // try again
                    }
                }
            }
        }
    });

    vector<uint32_t> result(num_targets);
    for (size_t t = 0; t < num_targets; ++t) {
        result[t] = steps[t].load();
    }
    return result;
}

// the number of targets that are contained in available matches after each step
vector<size_t> retention_curve(const vector<uint32_t>& steps, size_t num_steps) {
    vector<size_t> curve(num_steps, 0);
    for (auto s : steps) {
        if (s != never) {
            ++curve[s];
        }
    }
    for (size_t i = 1; i < curve.size(); ++i) {
        curve[i] += curve[i - 1];
    }
    return curve;
}

vector<double> parse_ratios(const string& str) {
    vector<double> ratios;
    for (const auto& token : tokenize(str, ',')) {
        ratios.push_back(parse_double(token));
    }
    return ratios;
}

// clear the selection state so that another order can be selected
void reset_selection(Side& side) {
    fill(side.unlocked.begin(), side.unlocked.end(), 0);
    fill(side.covered.begin(), side.covered.end(), 0.0f);
    fill(side.claimed.begin(), side.claimed.end(), 0.0f);
    fill(side.choice_step.begin(), side.choice_step.end(), never);
    side.num_chosen = 0;
}

// an order of all of the sequences on both sides
struct Selection {
    string name;
    vector<int> side;
    vector<uint64_t> path;
    vector<Gain> gain;
    vector<double> score;
    double seconds = 0.0;
};

// greedily order all of the sequences, either choosing from the side given at each step by the schedule, or,
// if there is no schedule, from either side using the gain per marginal cost of the product budget
Selection select_order(Side& side1, Side& side2, const vector<int>* schedule, double lambda,
                       const vector<float>& density, const vector<uint32_t>& length, uint64_t threads) {
    
    auto start = chrono::steady_clock::now();
    reset_selection(side1);
    reset_selection(side2);
    
    size_t num_steps = side1.choice_step.size() + side2.choice_step.size();
    Selection selection;
    selection.side.resize(num_steps);
    selection.path.resize(num_steps);
    selection.gain.resize(num_steps);
    selection.score.resize(num_steps);
    ScratchPool scratch_pool;
    for (uint32_t step = 0; step < num_steps; ++step) {
        
        vector<pair<int, uint64_t>> candidates;
        for (int s = 0; s < 2; ++s) {
            if (schedule && schedule->at(step) != s) {
                continue;
            }
            const auto& side = s == 0 ? side1 : side2;
            for (uint64_t path_id = 0; path_id < side.choice_step.size(); ++path_id) {
                if (side.choice_step[path_id] == never) {
                    candidates.emplace_back(s, path_id);
                }
            }
        }
        
        vector<Gain> gains(candidates.size());
        parallel_for(candidates.size(), threads, [&](uint64_t i) {
            auto scratch = scratch_pool.get();
            if (candidates[i].first == 0) {
                gains[i] = compute_gain(side1, side2, candidates[i].second, density, length, *scratch);
            }
            else {
                gains[i] = compute_gain(side2, side1, candidates[i].second, density, length, *scratch);
            }
            scratch_pool.put(std::move(scratch));
        });
        
        size_t best = 0;
        double best_score = -1.0;
        for (size_t i = 0; i < candidates.size(); ++i) {
            double score = gains[i].own + gains[i].unlock + lambda * gains[i].potential;
            if (!schedule) {
                // the marginal cost is the increase in the product of the number of sequences chosen on each side
                const auto& other = candidates[i].first == 0 ? side2 : side1;
                score /= max<double>(1.0, other.num_chosen);
            }
            if (score > best_score) {
                best = i;
                best_score = score;
            }
        }
        
        selection.side[step] = candidates[best].first;
        selection.path[step] = candidates[best].second;
        selection.gain[step] = gains[best];
        selection.score[step] = best_score;
        auto scratch = scratch_pool.get();
        if (selection.side[step] == 0) {
            choose(side1, side2, selection.path[step], step, density, length, *scratch);
        }
        else {
            choose(side2, side1, selection.path[step], step, density, length, *scratch);
        }
        scratch_pool.put(std::move(scratch));
    }
    selection.seconds = chrono::duration<double>(chrono::steady_clock::now() - start).count();
    return selection;
}

// a schedule that chooses one sequence from each side and then keeps the fraction of side 1 that has been chosen
// near ratio times the fraction of side 2, until one side is exhausted
vector<int> ratio_schedule(size_t num_paths1, size_t num_paths2, double ratio) {
    vector<int> schedule;
    size_t k1 = 0, k2 = 0;
    while (k1 < num_paths1 || k2 < num_paths2) {
        int s;
        if (k1 == num_paths1) {
            s = 1;
        }
        else if (k2 == num_paths2 || k1 == 0) {
            s = 0;
        }
        else if (k2 == 0) {
            s = 1;
        }
        else {
            s = (double(k1) * num_paths2 < ratio * double(k2) * num_paths1) ? 0 : 1;
        }
        schedule.push_back(s);
        if (s == 0) {
            ++k1;
        }
        else {
            ++k2;
        }
    }
    return schedule;
}

double seconds_since(const chrono::steady_clock::time_point& start) {
    return chrono::duration<double>(chrono::steady_clock::now() - start).count();
}

}

void evaluate_downsampling(const BaseGraph& graph1, const BaseGraph& graph2,
                           const vector<match_set_t>& matches,
                           const vector<vector<anchor_t>>& anchor_segments,
                           const ScoreFunction& score_function, uint64_t threads) {

    static const char* prefix_env = getenv("CENTROLIGN_DOWNSAMPLE_EVAL");
    static const char* lambda_env = getenv("CENTROLIGN_DOWNSAMPLE_LAMBDA");
    // copy the values, since later changes to the environment could invalidate the pointers
    static const string prefix = prefix_env ? prefix_env : "";
    static const double lambda = lambda_env ? parse_double(lambda_env) : 0.1;
    static const char* ratios_env = getenv("CENTROLIGN_DOWNSAMPLE_RATIOS");
    static const vector<double> ratios = parse_ratios(ratios_env ? ratios_env : "0.25,0.5,1,2,4");
    static atomic<uint64_t> next_id(0);
    if (prefix.empty()) {
        return;
    }
    string file_name = prefix + "_" + to_string(next_id++) + ".tsv";

    logging::log(logging::Verbose, "Evaluating downsampling into " + file_name + ".");

    auto start = chrono::steady_clock::now();

    // the length and positive density of each match
    vector<uint32_t> length(matches.size(), 0);
    vector<float> density(matches.size(), 0.0f);
    for (size_t m = 0; m < matches.size(); ++m) {
        const auto& match = matches[m];
        if (match.walks1.empty() || match.walks2.empty() || match.walks1.front().empty()) {
            continue;
        }
        length[m] = match.walks1.front().size();
        double weight = score_function.anchor_weight(match.count1, match.count2, length[m],
                                                     max<size_t>(match.full_length, length[m]));
        density[m] = max(0.0, weight / length[m]);
    }

    Side side1(graph1), side2(graph2);
    index_occurrences(side1, matches, true, density, threads);
    index_occurrences(side2, matches, false, density, threads);
    double index_time = seconds_since(start);
    log_memory_usage(logging::Debug);

    // the node pairs in the partitioned chain
    vector<uint32_t> target_of1(graph1.node_size(), never), target_of2(graph2.node_size(), never);
    size_t num_targets = 0, num_conflicts = 0;
    for (const auto& segment : anchor_segments) {
        for (const auto& anchor : segment) {
            for (size_t i = 0; i < anchor.walk1.size(); ++i) {
                uint64_t node_id1 = anchor.walk1[i], node_id2 = anchor.walk2[i];
                if (target_of1[node_id1] != never || target_of2[node_id2] != never) {
                    // should not happen in a chain, but we can only index one pair per node
                    ++num_conflicts;
                    continue;
                }
                target_of1[node_id1] = num_targets;
                target_of2[node_id2] = num_targets;
                ++num_targets;
            }
        }
    }

    // greedily order all of the sequences, using the product budget and then each fixed schedule
    size_t num_steps = graph1.path_size() + graph2.path_size();
    vector<Selection> selections;
    selections.emplace_back(select_order(side1, side2, nullptr, lambda, density, length, threads));
    selections.back().name = "dynamic";
    vector<vector<uint32_t>> curves;
    curves.emplace_back(target_steps(side1, side2, side1.choice_step, side2.choice_step, matches,
                                     target_of1, target_of2, num_targets, threads));
    set<vector<int>> schedules_done;
    for (auto ratio : ratios) {
        auto schedule = ratio_schedule(graph1.path_size(), graph2.path_size(), ratio);
        if (!schedules_done.insert(schedule).second) {
            // e.g. when one side has a single sequence, all of the ratios give the same schedule
            continue;
        }
        selections.emplace_back(select_order(side1, side2, &schedule, lambda, density, length, threads));
        stringstream strm;
        strm << "ratio_" << ratio;
        selections.back().name = strm.str();
        curves.emplace_back(target_steps(side1, side2, side1.choice_step, side2.choice_step, matches,
                                         target_of1, target_of2, num_targets, threads));
    }
    vector<vector<size_t>> retained;
    for (const auto& steps : curves) {
        retained.emplace_back(retention_curve(steps, num_steps));
    }
    
    // random orders that choose from the same side at each step as the dynamic order
    auto random_start = chrono::steady_clock::now();
    const auto& chosen_side = selections.front().side;
    vector<double> random_mean(num_steps, 0.0);
    vector<double> random_min(num_steps, numeric_limits<double>::max());
    mt19937 gen(17);
    for (size_t r = 0; r < num_random_orders; ++r) {
        auto order1 = range_vector(graph1.path_size());
        auto order2 = range_vector(graph2.path_size());
        shuffle(order1.begin(), order1.end(), gen);
        shuffle(order2.begin(), order2.end(), gen);
        vector<uint32_t> choice_step1(graph1.path_size()), choice_step2(graph2.path_size());
        size_t i1 = 0, i2 = 0;
        for (uint32_t step = 0; step < num_steps; ++step) {
            if (chosen_side[step] == 0) {
                choice_step1[order1[i1++]] = step;
            }
            else {
                choice_step2[order2[i2++]] = step;
            }
        }
        auto curve = retention_curve(target_steps(side1, side2, choice_step1, choice_step2, matches,
                                                  target_of1, target_of2, num_targets, threads), num_steps);
        for (size_t step = 0; step < num_steps; ++step) {
            random_mean[step] += double(curve[step]) / num_random_orders;
            random_min[step] = min<double>(random_min[step], curve[step]);
        }
    }
    double random_time = seconds_since(random_start);
    
    vector<string> ratio_strs;
    for (auto ratio : ratios) {
        stringstream strm;
        strm << ratio;
        ratio_strs.push_back(strm.str());
    }
    size_t num_occs1 = side1.match_occs.size(), num_occs2 = side2.match_occs.size();
    // this is only instrumentation, so a failure to write it should not end the run
    try {
        write_file_atomically(file_name, [&](ostream& out) {
            out << "#num_paths1\t" << graph1.path_size() << '\n';
            out << "#num_paths2\t" << graph2.path_size() << '\n';
            out << "#num_nodes1\t" << graph1.node_size() << '\n';
            out << "#num_nodes2\t" << graph2.node_size() << '\n';
            out << "#num_matches\t" << matches.size() << '\n';
            out << "#num_occurrences1\t" << num_occs1 << '\n';
            out << "#num_occurrences2\t" << num_occs2 << '\n';
            out << "#num_target_pairs\t" << num_targets << '\n';
            out << "#num_target_conflicts\t" << num_conflicts << '\n';
            out << "#lambda\t" << lambda << '\n';
            out << "#ratios\t" << join(ratio_strs, ",") << '\n';
            out << "#num_random_orders\t" << num_random_orders << '\n';
            out << "#index_seconds\t" << index_time << '\n';
            for (const auto& selection : selections) {
                out << "#select_seconds_" << selection.name << '\t' << selection.seconds << '\n';
            }
            out << "#random_seconds\t" << random_time << '\n';
            out << "schedule\tstep\tside\tpath_id\tpath_name\tpath_length\tchosen1\tchosen2\tbases1\tbases2\town_gain\tunlock_gain\tpotential_gain\tscore\tretained_pairs\tretained_fraction\trandom_mean_fraction\trandom_min_fraction\n";
            double denom = max<size_t>(num_targets, 1);
            for (size_t i = 0; i < selections.size(); ++i) {
                const auto& selection = selections[i];
                size_t chosen1 = 0, chosen2 = 0, bases1 = 0, bases2 = 0;
                for (size_t step = 0; step < num_steps; ++step) {
                    const auto& graph = selection.side[step] == 0 ? graph1 : graph2;
                    size_t path_length = graph.path(selection.path[step]).size();
                    if (selection.side[step] == 0) {
                        ++chosen1;
                        bases1 += path_length;
                    }
                    else {
                        ++chosen2;
                        bases2 += path_length;
                    }
                    out << selection.name << '\t' << step << '\t' << selection.side[step] + 1 << '\t' << selection.path[step] << '\t' << graph.path_name(selection.path[step]) << '\t' << path_length << '\t' << chosen1 << '\t' << chosen2 << '\t' << bases1 << '\t' << bases2 << '\t' << selection.gain[step].own << '\t' << selection.gain[step].unlock << '\t' << selection.gain[step].potential << '\t' << selection.score[step] << '\t' << retained[i][step] << '\t' << retained[i][step] / denom << '\t';
                    if (i == 0) {
                        out << random_mean[step] / denom << '\t' << random_min[step] / denom << '\n';
                    }
                    else {
                        out << "NA\tNA\n";
                    }
                }
            }
        });
    }
    catch (const exception& ex) {
        logging::log(logging::Minimal, "Warning: skipping downsampling evaluation output. " + string(ex.what()));
    }

    stringstream strm;
    strm << "Finished downsampling evaluation in " << seconds_since(start) << " seconds (indexing " << index_time;
    for (const auto& selection : selections) {
        strm << ", " << selection.name << " " << selection.seconds;
    }
    strm << ", random " << random_time << ").";
    logging::log(logging::Verbose, strm.str());
}

}
