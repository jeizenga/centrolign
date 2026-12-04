#include "centrolign/downsample_log.hpp"

#include <atomic>
#include <cstdlib>
#include <stdexcept>
#include <iomanip>

#include "centrolign/logging.hpp"

namespace centrolign {

using namespace std;

unique_ptr<DownsampleLog> DownsampleLog::open(const BaseGraph& graph1, const BaseGraph& graph2) {

    static const char* prefix = getenv("CENTROLIGN_DOWNSAMPLE_LOG");
    static atomic<uint64_t> next_id(0);

    unique_ptr<DownsampleLog> log;
    if (prefix) {
        string file_name = string(prefix) + "_" + to_string(next_id++) + ".tsv";
        logging::log(logging::Debug, "Recording downsampling data in " + file_name + ".");
        log.reset(new DownsampleLog(file_name, graph1, graph2));
    }
    return log;
}

DownsampleLog::DownsampleLog(const string& file_name, const BaseGraph& graph1, const BaseGraph& graph2) :
    out(file_name), graph1(graph1), graph2(graph2), step_index1(graph1), step_index2(graph2) {

    if (!out) {
        throw runtime_error("Failed to open downsampling log " + file_name);
    }
    out << setprecision(17);

    int side = 1;
    for (auto graph : {&graph1, &graph2}) {
        out << "N\t" << side << '\t' << graph->node_size() << '\n';
        for (uint64_t path_id = 0; path_id < graph->path_size(); ++path_id) {
            const auto& path = graph->path(path_id);
            out << "P\t" << side << '\t' << path_id << '\t' << graph->path_name(path_id) << '\t' << path.size() << '\t';
            for (size_t i = 0; i < path.size();) {
                size_t j = i + 1;
                while (j < path.size() && path[j] == path[j - 1] + 1) {
                    ++j;
                }
                out << (i == 0 ? "" : ",") << path[i] << '+' << (j - i);
                i = j;
            }
            out << '\n';
        }
        ++side;
    }
}

void DownsampleLog::log_parameters(const ScoreFunction& score_function, size_t max_count, size_t max_num_match_pairs) {
    out << "S\tanchor_score_function\t" << int(score_function.anchor_score_function) << '\n';
    out << "S\tpair_count_power\t" << score_function.pair_count_power << '\n';
    out << "S\tlength_intercept\t" << score_function.length_intercept << '\n';
    out << "S\tlength_decay_power\t" << score_function.length_decay_power << '\n';
    out << "S\tscore_scale\t" << score_function.score_scale << '\n';
    out << "S\tmax_count\t" << max_count << '\n';
    out << "S\tmax_num_match_pairs\t" << max_num_match_pairs << '\n';
}

vector<pair<uint64_t, size_t>> DownsampleLog::occurrences(const BaseGraph& graph, const StepIndex& step_index,
                                                          const vector<uint64_t>& walk) {
    vector<pair<uint64_t, size_t>> occs;
    if (walk.empty()) {
        return occs;
    }
    for (const auto& step : step_index.path_steps(walk.front())) {
        const auto& path = graph.path(step.first);
        if (step.second + walk.size() > path.size()) {
            continue;
        }
        bool matches = true;
        for (size_t i = 1; i < walk.size() && matches; ++i) {
            matches = (path[step.second + i] == walk[i]);
        }
        if (matches) {
            occs.push_back(step);
        }
    }
    return occs;
}

void DownsampleLog::write_occurrences(const BaseGraph& graph, const StepIndex& step_index, const vector<uint64_t>& walk) {
    bool first = true;
    for (const auto& occ : occurrences(graph, step_index, walk)) {
        out << (first ? "" : ",") << occ.first << ':' << occ.second;
        first = false;
    }
}

void DownsampleLog::log_matches(const vector<match_set_t>& matches) {
    for (size_t i = 0; i < matches.size(); ++i) {
        const auto& match = matches[i];
        size_t length = match.walks1.empty() ? 0 : match.walks1.front().size();
        out << "M\t" << i << '\t' << match.count1 << '\t' << match.count2 << '\t' << length << '\n';
        int side = 1;
        for (auto walks : {&match.walks1, &match.walks2}) {
            const auto& graph = (side == 1 ? graph1 : graph2);
            const auto& step_index = (side == 1 ? step_index1 : step_index2);
            for (size_t j = 0; j < walks->size(); ++j) {
                out << "W\t" << i << '\t' << side << '\t' << j << '\t';
                write_occurrences(graph, step_index, walks->at(j));
                out << '\n';
            }
            ++side;
        }
    }
}

void DownsampleLog::log_chain(const vector<anchor_t>& anchors) {
    for (size_t i = 0; i < anchors.size(); ++i) {
        const auto& anchor = anchors[i];
        out << "A\t" << i << '\t' << anchor.count1 << '\t' << anchor.count2 << '\t' << anchor.walk1.size() << '\t' << anchor.full_length << '\t' << anchor.score << '\t' << anchor.gap_score_before << '\t' << anchor.gap_score_after << '\n';
        out << "AW\t" << i << "\t1\t";
        write_occurrences(graph1, step_index1, anchor.walk1);
        out << "\nAW\t" << i << "\t2\t";
        write_occurrences(graph2, step_index2, anchor.walk2);
        out << '\n';
    }
    out.flush();
}

}
