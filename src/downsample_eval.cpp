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
#include <cmath>
#include <unordered_map>
#include <set>

#include "centrolign/logging.hpp"
#include "centrolign/memory.hpp"
#include "centrolign/utility.hpp"
#include "centrolign/topological_order.hpp"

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

// greedily order the sequences, either choosing from the side given at each step by the schedule, or, if there
// is no schedule, from either side using the gain per marginal cost of the product (k1 + offset) * (k2 + offset).
// if the budget is positive, only sequences that keep k1 * k2 within it are chosen (counting an empty side as 1)
Selection select_order(Side& side1, Side& side2, const vector<int>* schedule, double offset, double budget,
                       double lambda, const vector<float>& density, const vector<uint32_t>& length,
                       uint64_t threads) {
    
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
            const auto& other = s == 0 ? side2 : side1;
            if (budget > 0.0 && double(side.num_chosen + 1) * max<size_t>(other.num_chosen, 1) > budget) {
                continue;
            }
            for (uint64_t path_id = 0; path_id < side.choice_step.size(); ++path_id) {
                if (side.choice_step[path_id] == never) {
                    candidates.emplace_back(s, path_id);
                }
            }
        }
        if (candidates.empty()) {
            // we've hit the budget
            selection.side.resize(step);
            selection.path.resize(step);
            selection.gain.resize(step);
            selection.score.resize(step);
            break;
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
                // the marginal cost is the increase in the offset product of the number of sequences chosen
                const auto& other = candidates[i].first == 0 ? side2 : side1;
                score /= max<double>(1.0, other.num_chosen + offset);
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

// gaps in pairwise alignments at least this long are compared as events
const size_t min_event_size = 1000;
// events match if their starts are within this distance or this fraction of their size
const size_t min_event_window = 2000;
const double event_window_fraction = 0.5;
// events match if their lengths on each sequence differ by at most this fraction of their size
const double event_size_tolerance = 0.3;
// thresholds for the displacement between the alignments
const vector<size_t> displacement_thresholds{0, 100, 1000, 10000, 100000};

// a maximal unaligned interval between aligned positions in a pairwise alignment
struct Event {
    size_t start1, length1, start2, length2;
    size_t size() const {
        return max(length1, length2);
    }
};

// the aligned positions of a pairwise alignment induced by an alignment between two graphs
struct InducedAlignment {
    vector<pair<uint32_t, uint32_t>> aligned;
    size_t num_crossing = 0;
};

// the position of each node on a path, or never
struct PathIndex {
    PathIndex(const BaseGraph& graph) : graph(graph), position(graph.node_size(), never) {}
    void set(uint64_t path_id) {
        clear();
        this->path_id = path_id;
        const auto& path = graph.path(path_id);
        for (size_t i = 0; i < path.size(); ++i) {
            position[path[i]] = i;
        }
    }
    void clear() {
        if (path_id != -1) {
            for (auto node_id : graph.path(path_id)) {
                position[node_id] = never;
            }
        }
    }
    const BaseGraph& graph;
    vector<uint32_t> position;
    uint64_t path_id = -1;
};

InducedAlignment induce_alignment(const Alignment& alignment, const PathIndex& index1, const PathIndex& index2) {
    InducedAlignment induced;
    for (const auto& aligned_pair : alignment) {
        if (aligned_pair.node_id1 == AlignedPair::gap || aligned_pair.node_id2 == AlignedPair::gap) {
            continue;
        }
        uint32_t i = index1.position[aligned_pair.node_id1], j = index2.position[aligned_pair.node_id2];
        if (i != never && j != never) {
            induced.aligned.emplace_back(i, j);
        }
    }
    sort(induced.aligned.begin(), induced.aligned.end());
    // remove any pairs that cross the ones before them, so that the alignment is colinear
    size_t kept = 0;
    for (size_t k = 0; k < induced.aligned.size(); ++k) {
        if (kept != 0 && (induced.aligned[k].second <= induced.aligned[kept - 1].second ||
                          induced.aligned[k].first == induced.aligned[kept - 1].first)) {
            ++induced.num_crossing;
            continue;
        }
        induced.aligned[kept++] = induced.aligned[k];
    }
    induced.aligned.resize(kept);
    return induced;
}

// the position on the other sequence for each position on the first (if first) or second sequence, using the
// position of the preceding aligned base for unaligned positions
vector<uint32_t> position_map(const InducedAlignment& induced, size_t length, bool first) {
    vector<pair<uint32_t, uint32_t>> aligned = induced.aligned;
    if (!first) {
        for (auto& p : aligned) {
            swap(p.first, p.second);
        }
        sort(aligned.begin(), aligned.end());
    }
    vector<uint32_t> mapped(length, 0);
    size_t k = 0;
    uint32_t prev = 0;
    for (size_t i = 0; i < length; ++i) {
        if (k < aligned.size() && aligned[k].first == i) {
            prev = aligned[k].second;
            ++k;
        }
        mapped[i] = prev;
    }
    return mapped;
}

vector<Event> find_events(const InducedAlignment& induced, size_t length1, size_t length2) {
    vector<Event> events;
    auto add = [&](size_t start1, size_t end1, size_t start2, size_t end2) {
        Event event{start1, end1 - start1, start2, end2 - start2};
        if (event.size() >= min_event_size) {
            events.push_back(event);
        }
    };
    size_t next1 = 0, next2 = 0;
    for (const auto& p : induced.aligned) {
        add(next1, p.first, next2, p.second);
        next1 = p.first + 1;
        next2 = p.second + 1;
    }
    add(next1, length1, next2, length2);
    return events;
}

// returns the number of matched events and the matched size of each set, matching greedily by distance
tuple<size_t, size_t, size_t> match_events(const vector<Event>& events1, const vector<Event>& events2) {
    vector<tuple<size_t, size_t, size_t>> candidates;
    for (size_t i = 0; i < events1.size(); ++i) {
        for (size_t j = 0; j < events2.size(); ++j) {
            const auto& e1 = events1[i];
            const auto& e2 = events2[j];
            size_t size = max(e1.size(), e2.size());
            size_t window = max<size_t>(min_event_window, event_window_fraction * size);
            size_t dist1 = e1.start1 > e2.start1 ? e1.start1 - e2.start1 : e2.start1 - e1.start1;
            size_t dist2 = e1.start2 > e2.start2 ? e1.start2 - e2.start2 : e2.start2 - e1.start2;
            size_t diff1 = e1.length1 > e2.length1 ? e1.length1 - e2.length1 : e2.length1 - e1.length1;
            size_t diff2 = e1.length2 > e2.length2 ? e1.length2 - e2.length2 : e2.length2 - e1.length2;
            if (dist1 <= window && dist2 <= window &&
                diff1 <= event_size_tolerance * size && diff2 <= event_size_tolerance * size) {
                candidates.emplace_back(dist1 + dist2, i, j);
            }
        }
    }
    sort(candidates.begin(), candidates.end());
    vector<bool> used1(events1.size(), false), used2(events2.size(), false);
    size_t num_matched = 0, matched_size1 = 0, matched_size2 = 0;
    for (const auto& c : candidates) {
        size_t i = get<1>(c), j = get<2>(c);
        if (!used1[i] && !used2[j]) {
            used1[i] = used2[j] = true;
            ++num_matched;
            matched_size1 += events1[i].size();
            matched_size2 += events2[j].size();
        }
    }
    return make_tuple(num_matched, matched_size1, matched_size2);
}

size_t total_size(const vector<Event>& events) {
    size_t total = 0;
    for (const auto& event : events) {
        total += event.size();
    }
    return total;
}

// the sorted, aligned node pairs of an alignment
vector<pair<uint64_t, uint64_t>> aligned_node_pairs(const Alignment& alignment) {
    vector<pair<uint64_t, uint64_t>> pairs;
    for (const auto& aligned_pair : alignment) {
        if (aligned_pair.node_id1 != AlignedPair::gap && aligned_pair.node_id2 != AlignedPair::gap) {
            pairs.emplace_back(aligned_pair.node_id1, aligned_pair.node_id2);
        }
    }
    sort(pairs.begin(), pairs.end());
    pairs.resize(unique(pairs.begin(), pairs.end()) - pairs.begin());
    return pairs;
}

double seconds_since(const chrono::steady_clock::time_point& start) {
    return chrono::duration<double>(chrono::steady_clock::now() - start).count();
}

}

DownsampleSelection evaluate_downsampling(const BaseGraph& graph1, const BaseGraph& graph2,
                                          const vector<match_set_t>& matches,
                                          const vector<vector<anchor_t>>& anchor_segments,
                                          const ScoreFunction& score_function, uint64_t threads) {

    static const char* prefix_env = getenv("CENTROLIGN_DOWNSAMPLE_EVAL");
    static const char* lambda_env = getenv("CENTROLIGN_DOWNSAMPLE_LAMBDA");
    // copy the values, since later changes to the environment could invalidate the pointers
    static const string prefix = prefix_env ? prefix_env : "";
    static const double lambda = lambda_env ? parse_double(lambda_env) : 0.1;
    static const char* ratios_env = getenv("CENTROLIGN_DOWNSAMPLE_RATIOS");
    static const vector<double> ratios = parse_ratios(ratios_env ? ratios_env : "0.5,1,2");
    static const char* budget_env = getenv("CENTROLIGN_DOWNSAMPLE_BUDGET");
    static const double budget = budget_env ? parse_double(budget_env) : 2500.0;
    static const char* offsets_env = getenv("CENTROLIGN_DOWNSAMPLE_OFFSETS");
    static const vector<double> offset_multiples = parse_ratios(offsets_env ? offsets_env : "0,0.1,0.2,0.5");
    static const char* stitch_offset_env = getenv("CENTROLIGN_DOWNSAMPLE_STITCH_OFFSET");
    static const double stitch_offset_multiple = stitch_offset_env ? parse_double(stitch_offset_env) : 0.2;
    static atomic<uint64_t> next_id(0);
    
    DownsampleSelection downsample_selection;
    if (prefix.empty()) {
        return downsample_selection;
    }
    string file_base = prefix + "_" + to_string(next_id++);
    string file_name = file_base + ".tsv";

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

    // greedily order all of the sequences with each offset, then with each fixed schedule, and then within the budget
    size_t num_steps = graph1.path_size() + graph2.path_size();
    vector<Selection> selections;
    vector<vector<uint32_t>> curves;
    auto add_curve = [&]() {
        curves.emplace_back(target_steps(side1, side2, side1.choice_step, side2.choice_step, matches,
                                         target_of1, target_of2, num_targets, threads));
    };
    for (auto multiple : offset_multiples.empty() ? vector<double>(1, 0.0) : offset_multiples) {
        double offset = multiple * sqrt(budget);
        selections.emplace_back(select_order(side1, side2, nullptr, offset, 0.0, lambda, density, length, threads));
        stringstream strm;
        strm << "dynamic_c" << offset;
        selections.back().name = strm.str();
        add_curve();
    }
    set<vector<int>> schedules_done;
    for (auto ratio : ratios) {
        auto schedule = ratio_schedule(graph1.path_size(), graph2.path_size(), ratio);
        if (!schedules_done.insert(schedule).second) {
            // e.g. when one side has a single sequence, all of the ratios give the same schedule
            continue;
        }
        selections.emplace_back(select_order(side1, side2, &schedule, 0.0, 0.0, lambda, density, length, threads));
        stringstream strm;
        strm << "ratio_" << ratio;
        selections.back().name = strm.str();
        add_curve();
    }
    if (double(graph1.path_size()) * graph2.path_size() > budget) {
        double offset = stitch_offset_multiple * sqrt(budget);
        selections.emplace_back(select_order(side1, side2, nullptr, offset, budget, lambda, density, length, threads));
        stringstream strm;
        strm << "budget_c" << offset;
        selections.back().name = strm.str();
        add_curve();
        
        downsample_selection.active = true;
        downsample_selection.file_name = file_base + "_stitched.tsv";
        downsample_selection.budget = budget;
        downsample_selection.offset = offset;
        for (size_t i = 0; i < selections.back().side.size(); ++i) {
            if (selections.back().side[i] == 0) {
                downsample_selection.path_ids1.push_back(selections.back().path[i]);
            }
            else {
                downsample_selection.path_ids2.push_back(selections.back().path[i]);
            }
        }
    }
    vector<vector<size_t>> retained;
    for (const auto& steps : curves) {
        retained.emplace_back(retention_curve(steps, num_steps));
    }
    
    // random orders that choose from the same side at each step as the first dynamic order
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
            out << "#budget\t" << budget << '\n';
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
                for (size_t step = 0; step < selection.side.size(); ++step) {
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
    
    return downsample_selection;
}


SubGraphInfo path_subgraph(const BaseGraph& graph, const vector<uint64_t>& path_ids) {
    
    vector<bool> on_path(graph.node_size(), false);
    for (auto path_id : path_ids) {
        for (auto node_id : graph.path(path_id)) {
            on_path[node_id] = true;
        }
    }
    
    // add the nodes in topological order
    SubGraphInfo subgraph;
    vector<uint64_t> forward_translation(graph.node_size(), -1);
    for (auto node_id : topological_order(graph)) {
        if (on_path[node_id]) {
            forward_translation[node_id] = subgraph.subgraph.add_node(graph.label(node_id));
            subgraph.back_translation.push_back(node_id);
        }
    }
    
    for (auto path_id : path_ids) {
        const auto& path = graph.path(path_id);
        auto subpath_id = subgraph.subgraph.add_path(graph.path_name(path_id));
        for (size_t i = 0; i < path.size(); ++i) {
            auto node_id = forward_translation[path[i]];
            if (i != 0) {
                auto prev_id = forward_translation[path[i - 1]];
                const auto& next = subgraph.subgraph.next(prev_id);
                if (find(next.begin(), next.end(), node_id) == next.end()) {
                    subgraph.subgraph.add_edge(prev_id, node_id);
                }
            }
            subgraph.subgraph.extend_path(subpath_id, node_id);
        }
    }
    
    return subgraph;
}

void compare_downsampled_alignment(const DownsampleSelection& selection,
                                   const BaseGraph& graph1, const BaseGraph& graph2,
                                   const Alignment& full_alignment, const Alignment& downsampled_alignment,
                                   const vector<pair<string, double>>& stats) {
    
    auto start = chrono::steady_clock::now();
    
    // the node pairs that are aligned in each
    size_t num_full_pairs = 0, num_downsampled_pairs = 0, num_shared_pairs = 0;
    {
        auto full_pairs = aligned_node_pairs(full_alignment);
        auto downsampled_pairs = aligned_node_pairs(downsampled_alignment);
        num_full_pairs = full_pairs.size();
        num_downsampled_pairs = downsampled_pairs.size();
        size_t i = 0, j = 0;
        while (i < full_pairs.size() && j < downsampled_pairs.size()) {
            if (full_pairs[i] < downsampled_pairs[j]) {
                ++i;
            }
            else if (downsampled_pairs[j] < full_pairs[i]) {
                ++j;
            }
            else {
                ++num_shared_pairs;
                ++i;
                ++j;
            }
        }
    }
    
    // sample pairs of sequences, stratified by how many of them were chosen
    vector<bool> chosen1(graph1.path_size(), false), chosen2(graph2.path_size(), false);
    for (auto path_id : selection.path_ids1) {
        chosen1[path_id] = true;
    }
    for (auto path_id : selection.path_ids2) {
        chosen2[path_id] = true;
    }
    vector<vector<pair<uint64_t, uint64_t>>> strata(3);
    for (uint64_t path_id1 = 0; path_id1 < graph1.path_size(); ++path_id1) {
        for (uint64_t path_id2 = 0; path_id2 < graph2.path_size(); ++path_id2) {
            strata[int(chosen1[path_id1]) + int(chosen2[path_id2])].emplace_back(path_id1, path_id2);
        }
    }
    static const size_t max_pairs_per_stratum = 10;
    mt19937 gen(29);
    for (auto& stratum : strata) {
        shuffle(stratum.begin(), stratum.end(), gen);
        if (stratum.size() > max_pairs_per_stratum) {
            stratum.resize(max_pairs_per_stratum);
        }
        // group by the first path so that we index each one fewer times
        sort(stratum.begin(), stratum.end());
    }
    
    PathIndex index1(graph1), index2(graph2);
    stringstream rows;
    for (int num_chosen = 2; num_chosen >= 0; --num_chosen) {
        for (const auto& path_pair : strata[num_chosen]) {
            if (index1.path_id != path_pair.first) {
                index1.set(path_pair.first);
            }
            index2.set(path_pair.second);
            size_t length1 = graph1.path(path_pair.first).size();
            size_t length2 = graph2.path(path_pair.second).size();
            
            auto full = induce_alignment(full_alignment, index1, index2);
            auto downsampled = induce_alignment(downsampled_alignment, index1, index2);
            
            // the shared aligned positions
            size_t num_shared = 0;
            {
                size_t i = 0, j = 0;
                while (i < full.aligned.size() && j < downsampled.aligned.size()) {
                    if (full.aligned[i] < downsampled.aligned[j]) {
                        ++i;
                    }
                    else if (downsampled.aligned[j] < full.aligned[i]) {
                        ++j;
                    }
                    else {
                        ++num_shared;
                        ++i;
                        ++j;
                    }
                }
            }
            size_t num_union = full.aligned.size() + downsampled.aligned.size() - num_shared;
            
            // the displacement of the positions that each base maps to in both directions
            vector<size_t> within(displacement_thresholds.size(), 0);
            double total_displacement = 0.0;
            for (bool first : {true, false}) {
                size_t length = first ? length1 : length2;
                auto full_map = position_map(full, length, first);
                auto downsampled_map = position_map(downsampled, length, first);
                for (size_t i = 0; i < length; ++i) {
                    size_t d = full_map[i] > downsampled_map[i] ? full_map[i] - downsampled_map[i] : downsampled_map[i] - full_map[i];
                    total_displacement += d;
                    for (size_t k = 0; k < displacement_thresholds.size(); ++k) {
                        within[k] += (d <= displacement_thresholds[k]);
                    }
                }
            }
            
            auto full_events = find_events(full, length1, length2);
            auto downsampled_events = find_events(downsampled, length1, length2);
            auto matched = match_events(full_events, downsampled_events);
            
            static const char* stratum_names[] = {"neither_chosen", "one_chosen", "both_chosen"};
            rows << stratum_names[num_chosen] << '\t' << graph1.path_name(path_pair.first) << '\t' << graph2.path_name(path_pair.second) << '\t' << length1 << '\t' << length2 << '\t' << full.aligned.size() << '\t' << downsampled.aligned.size() << '\t' << (num_union == 0 ? 1.0 : double(num_shared) / num_union) << '\t' << total_displacement / (length1 + length2);
            for (auto count : within) {
                rows << '\t' << double(count) / (length1 + length2);
            }
            rows << '\t' << full.num_crossing << '\t' << downsampled.num_crossing << '\t' << full_events.size() << '\t' << downsampled_events.size() << '\t' << get<0>(matched) << '\t' << total_size(full_events) << '\t' << total_size(downsampled_events) << '\t' << get<1>(matched) << '\t' << get<2>(matched) << '\n';
        }
    }
    index1.clear();
    index2.clear();
    
    double compare_time = seconds_since(start);
    
    try {
        write_file_atomically(selection.file_name, [&](ostream& out) {
            out << "#budget\t" << selection.budget << '\n';
            out << "#offset\t" << selection.offset << '\n';
            out << "#num_paths1\t" << graph1.path_size() << '\n';
            out << "#num_paths2\t" << graph2.path_size() << '\n';
            out << "#chosen1\t" << selection.path_ids1.size() << '\n';
            out << "#chosen2\t" << selection.path_ids2.size() << '\n';
            for (const auto& stat : stats) {
                out << '#' << stat.first << '\t' << stat.second << '\n';
            }
            out << "#full_aligned_pairs\t" << num_full_pairs << '\n';
            out << "#downsampled_aligned_pairs\t" << num_downsampled_pairs << '\n';
            out << "#shared_aligned_pairs\t" << num_shared_pairs << '\n';
            out << "#aligned_pair_jaccard\t" << double(num_shared_pairs) / max<size_t>(num_full_pairs + num_downsampled_pairs - num_shared_pairs, 1) << '\n';
            out << "#min_event_size\t" << min_event_size << '\n';
            out << "#compare_seconds\t" << compare_time << '\n';
            out << "stratum\tpath1\tpath2\tlength1\tlength2\tfull_aligned\tdownsampled_aligned\taligned_jaccard\tmean_displacement";
            for (auto threshold : displacement_thresholds) {
                out << "\tdisplacement_le_" << threshold;
            }
            out << "\tfull_crossing\tdownsampled_crossing\tfull_events\tdownsampled_events\tmatched_events\tfull_event_size\tdownsampled_event_size\tmatched_full_event_size\tmatched_downsampled_event_size\n";
            out << rows.str();
        });
    }
    catch (const exception& ex) {
        logging::log(logging::Minimal, "Warning: skipping downsampled alignment comparison output. " + string(ex.what()));
    }
    
    logging::log(logging::Verbose, "Compared downsampled alignment in " + to_string(compare_time) + " seconds.");
}

}
