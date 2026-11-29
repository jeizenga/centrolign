#include "centrolign/execution.hpp"

#include <stdexcept>
#include <cstdio>

#include "centrolign/logging.hpp"
#include "centrolign/gfa.hpp"
#include "centrolign/step_index.hpp"
#include "centrolign/utility.hpp"

namespace centrolign {

using namespace std;

Execution::Execution(bool suppress_logging) : suppress_logging(suppress_logging) {
    
}

void Execution::init(std::vector<std::pair<std::string, std::string>>&& names_and_sequences,
                     Tree&& tree_in) {
    
    // TODO: get rid of tree as a member
    
    auto sequences = std::move(names_and_sequences);
    tree = std::move(tree_in);
        
    unordered_map<string, size_t> name_to_idx;
    for (size_t i = 0; i < sequences.size(); ++i) {
        auto& name = sequences[i].first;
        if (name_to_idx.count(name)) {
            throw runtime_error("FASTA contains duplicate name " + name);
        }
        name_to_idx[name] = i;
    }
    
    // check the match between the fasta and the tree
    {
        std::vector<uint64_t> sequence_leaf_ids;
        for (size_t i = 0; i < sequences.size(); ++i) {
            
            const string& name = sequences[i].first;
            if (!tree.has_label(name)) {
                throw runtime_error("Guide tree does not include sequence " + name);
            }
            auto node_id = tree.get_id(name);
            if (!tree.is_leaf(node_id)) {
                throw runtime_error("Sequence " + name + " is not a leaf in the guide tree");
            }
            sequence_leaf_ids.push_back(node_id);
        }
        
        // get rid of samples we don't have the sequence for
        tree.prune(sequence_leaf_ids);
    }
    
    // get rid of non-branching paths
    tree.compact();
    
    if (logging::level >= logging::Debug) {
        Tree polytomized = tree;
        polytomized.polytomize();
        logging::log(logging::Debug, "Simplified and subsetted tree:\n" + polytomized.to_newick());
    }
    
    // convert into a binary tree
    tree.binarize();
    
    logging::log(logging::Debug, "Fully processed tree:\n" + tree.to_newick());
    
    log_memory_usage(logging::Debug);
    
    logging::log(suppress_logging ? logging::Debug : logging::Basic, "Initializing leaf subproblems.");
    
    // collect leaf nodes
    std::vector<uint64_t> leaves;
    leaves.reserve(tree.node_size() / 2 + 1);
    subproblems.resize(tree.node_size());
    for (uint64_t node_id = 0; node_id < tree.node_size(); ++node_id) {
        if (tree.is_leaf(node_id)) {
            leaves.emplace_back(node_id);
        }
    }
    
    // parallelizable init of subproblems in a loop
    parallel_for(leaves.size(), threads, [&](uint64_t idx) {
        uint64_t node_id = leaves[idx];
        
        const auto& name = tree.label(node_id);
        const auto& sequence = sequences[name_to_idx[name]].second;
        
        auto& subproblem = subproblems[node_id];
        
        BaseGraph graph = make_base_graph(name, sequence);
        auto tableau = add_sentinels(graph, 5, 6);
        subproblem.graph = CompressibleGraph(std::move(graph), tableau);
        if (node_id != tree.get_root()) {
            subproblem.graph.compress();
        }
        subproblem.name = name;
    });
    
    log_memory_usage(logging::Debug);
}


std::vector<Subproblem*> Execution::leaf_subproblems() {
    
    std::vector<Subproblem*> leaves;
    leaves.reserve(tree.node_size() / 2);
    
    for (uint64_t tree_id = 0; tree_id < tree.node_size(); ++tree_id) {
        if (tree.is_leaf(tree_id)) {
            leaves.push_back(&subproblems[tree_id]);
        }
    }
    
    return leaves;
}

uint64_t Execution::get_tree_id(const Subproblem& subproblem) const {
    // compute the index in the subproblem vector
    // TODO: very hacky
    return (&subproblem - subproblems.data());
}

SubproblemScheduler* Execution::get_scheduler() {
    
    if (!scheduler.get()) {
        // the scheduler has not been initialized

        // measure sequence size to calibrate a safe thread wait in the parallel scheduler
        size_t max_size = 0;
        if (task_parallel) {
            for (const auto& subproblem : subproblems) {
                max_size = std::max(max_size, subproblem.graph.node_size());
            }
        }
        
        // init the scheduler once according to the configuration
        if (task_parallel) {
            scheduler.reset(new ParallelScheduler(tree, threads, max_size));
        }
        else {
            scheduler.reset(new SerialScheduler(tree, threads));
        }
    }
    
    return scheduler.get();
}

std::vector<std::string> Execution::leaf_descendents(const Subproblem& subproblem) const {
    
    auto tree_id = get_tree_id(subproblem);
    
    std::vector<std::string> descendents;
    if (tree.is_leaf(tree_id)) {
        descendents.push_back(tree.label(tree_id));
    }
    else {
        std::vector<uint64_t> stack = tree.get_children(tree_id);
        while (!stack.empty()) {
            auto here = stack.back();
            stack.pop_back();
            if (tree.is_leaf(here)) {
                descendents.push_back(tree.label(here));
            }
            else {
                for (auto next : tree.get_children(here)) {
                    stack.push_back(next);
                }
            }
        }
    }
    return descendents;
}

Subproblem& Execution::final_subproblem() {
    return subproblems[tree.get_root()];
}

const Subproblem& Execution::final_subproblem() const {
    return subproblems[tree.get_root()];
}

Subproblem& Execution::leaf_subproblem(const std::string& name) {
    return subproblems[tree.get_id(name)];
}

const Subproblem& Execution::leaf_subproblem(const std::string& name) const {
    return subproblems[tree.get_id(name)];
}


const Tree& Execution::get_tree() const {
    return tree;
}

size_t Execution::memory_size() const {
    size_t size = 0;
    for (const auto& subproblem : subproblems) {
        size += subproblem.graph.memory_size();
        size += subproblem.alignment.capacity() * sizeof(decltype(subproblem.alignment)::value_type);
    }
    return size;
}

void Execution::execute(const std::function<void(const ProgressiveStep&)>& do_subproblem) {
    
    get_scheduler()->memory_restraint_budget = memory_restraint_budget;
    get_scheduler()->suppress_logging = suppress_logging;
    
    while (!get_scheduler()->finished()) {
        
        // let the scheduler decide what comes next
        uint64_t node_id, task_threads;
        bool restrain_memory;
        std::tie(node_id, task_threads, restrain_memory) = get_scheduler()->next();
        
        // convert it into a progression MSA step
        ProgressiveStep next_step;
        next_step.parent = &subproblems[node_id];
        
        const auto& children = tree.get_children(node_id);
        
        if (children.size() != 2) {
            std::cerr << "error invalid tree: " << tree.to_newick() << '\n';
            throw std::runtime_error("Attempting execution with a tree that is not binary");
        }
        
        next_step.child1 = &subproblems[children.front()];
        next_step.child2 = &subproblems[children.back()];
        next_step.thread_budget = task_threads;
        next_step.live_thread_budget = get_scheduler()->thread_grant(node_id);
        next_step.restrain_memory = restrain_memory;
                
        get_scheduler()->handle_task([next_step, node_id, do_subproblem, this]() {
            
            // switch the children into the representation that the subproblem can use
            next_step.child1->graph.get_base_graph();
            next_step.child2->graph.get_base_graph();
            
            do_subproblem(next_step);
            
            if (node_id != this->tree.get_root()) {
                // the parent will be idle until its own parent is executed
                next_step.parent->graph.compress();
            }
            
            if (!this->preserve_subproblems) {
                // clear out the children that we don't need anymore
                auto dummy_graph1 = std::move(next_step.child1->graph);
                auto dummy_graph2 = std::move(next_step.child2->graph);
                auto dummy_aln1 = std::move(next_step.child1->alignment);
                auto dummy_aln2 = std::move(next_step.child2->alignment);
            }
            
            if (!this->suppress_logging) {
                // avoid the overhead in the many small subproblems of minor executions
                trim_allocator("after subproblem");
            }
            
            return node_id;
        });
    }
}

MinorExecution::MinorExecution() : Execution(true) {
    
}

MainExecution::MainExecution() : Execution(false) {
    
}

void MainExecution::restart(bool preserve_leaves) {
    
    // a subproblem's alignment is only kept in memory if we preserve subproblems, and it can only be translated
    // onto its children's graphs if they are leaves, since the internal subproblems below a loaded one aren't loaded
    auto restores_alignment = [&](uint64_t node_id) {
        if (!preserve_subproblems) {
            return false;
        }
        for (auto child_id : tree.get_children(node_id)) {
            if (!tree.is_leaf(child_id)) {
                return false;
            }
        }
        return true;
    };
    
    // identify the subproblems to load in serial, since the traversal depends on which descendents
    // are already accounted for
    int num_pruned = 0;
    // records of (node ID, file name, file size)
    std::vector<std::tuple<uint64_t, std::string, size_t>> to_load;
    for (auto node_id : tree.preorder()) {
        
        if (get_scheduler()->is_complete(node_id)) {
            if (!tree.is_leaf(node_id)) {
                ++num_pruned;
            }
            continue;
        }
        
        auto file_name = subproblem_file_name(subproblems[node_id]);
        
        ifstream gfa_in(file_name, ios::ate);
        
        // if we need the alignment, it must also be saved (which runs from older versions didn't do)
        if (gfa_in && (!restores_alignment(node_id) || ifstream(subproblem_alignment_file_name(subproblems[node_id])))) {
            // we have the results of this alignment problem saved
            to_load.emplace_back(node_id, file_name, size_t(gfa_in.tellg()));
            
            // mark descendents as complete in post-order
            std::vector<std::pair<uint64_t, size_t>> stack;
            stack.emplace_back(node_id, 0);
            while (!stack.empty()) {
                auto& top = stack.back();
                if (top.second == tree.get_children(top.first).size()) {
                    get_scheduler()->mark_complete(top.first);
                    if (top.first != node_id && !preserve_subproblems &&
                        !(preserve_leaves && tree.is_leaf(top.first))) {
                        // clear out descendents
                        CompressibleGraph dummy = std::move(subproblems[top.first].graph);
                    }
                    stack.pop_back();
                }
                else {
                    stack.emplace_back(tree.get_children(top.first)[top.second++], 0);
                }
            }
        }
    }
    
    // do the largest problems first so that they don't end up as stragglers
    std::stable_sort(to_load.begin(), to_load.end(), [](const std::tuple<uint64_t, std::string, size_t>& a,
                                                         const std::tuple<uint64_t, std::string, size_t>& b) {
        return std::get<2>(a) > std::get<2>(b);
    });
    
    // load the subproblems in parallel
    parallel_for(to_load.size(), threads, [&](uint64_t i) {
        uint64_t node_id = std::get<0>(to_load[i]);
        const auto& file_name = std::get<1>(to_load[i]);
        
        logging::log(logging::Debug, "Loading previously completed subproblem " + file_name);
        
        ifstream gfa_in(file_name);
        if (!gfa_in) {
            throw std::runtime_error("Failed to open subproblem file " + file_name);
        }
        
        auto& subproblem = subproblems[node_id];
        
        BaseGraph graph = read_gfa(gfa_in);
        auto tableau = add_sentinels(graph, 5, 6);
        subproblem.graph = CompressibleGraph(std::move(graph), tableau);
        if (node_id != tree.get_root()) {
            subproblem.graph.compress();
        }
        
        if (restores_alignment(node_id)) {
            auto aln_file_name = subproblem_alignment_file_name(subproblem);
            ifstream aln_in(aln_file_name);
            if (!aln_in) {
                throw std::runtime_error("Failed to open subproblem alignment file " + aln_file_name);
            }
            // each child has only this parent, so no other thread is accessing it
            const auto& children = tree.get_children(node_id);
            subproblem.alignment = read_path_alignment(aln_in, subproblems[children.front()].graph.get_base_graph(),
                                                       subproblems[children.back()].graph.get_base_graph());
        }
        log_memory_usage(logging::Debug);
    });
    
    logging::log(logging::Basic, "Loaded results for " + std::to_string(to_load.size()) + " subproblem(s) from previously completed run and pruned " + std::to_string(num_pruned) + " of their children as unnecessary.");
}


uint64_t MainExecution::subproblem_hash(const Subproblem& subproblem) const {
    auto seq_names = leaf_descendents(subproblem);
    sort(seq_names.begin(), seq_names.end());
    
    // create a hash digest of the sample names
    size_t hsh = 660422875706093811ull;
    for (auto& seq_name : seq_names) {
        hash_combine(hsh, size_t(2110260111091729000ull)); // spacer
        for (char c : seq_name) {
            hash_combine(hsh, c);
        }
    }
    return hsh;
}

std::string MainExecution::subproblem_file_name(const Subproblem& subproblem) const {
    return subproblems_prefix + "_" + to_hex(subproblem_hash(subproblem)) + ".gfa";
}

std::string MainExecution::subproblem_alignment_file_name(const Subproblem& subproblem) const {
    return subproblems_prefix + "_" + to_hex(subproblem_hash(subproblem)) + ".aln";
}

std::string MainExecution::subproblem_info_file_name() const {
    return subproblems_prefix + "_info.txt";
}

// write to a temporary file and then rename it, so that a file with the final name is always complete
static void write_file_atomically(const std::string& file_name, const std::function<void(std::ostream&)>& write) {
    
    auto temp_file_name = file_name + ".tmp";
    ofstream out(temp_file_name);
    if (!out) {
        throw std::runtime_error("Failed to write to file " + temp_file_name);
    }
    write(out);
    out.close();
    if (!out) {
        throw std::runtime_error("Failed to write to file " + temp_file_name);
    }
    if (std::rename(temp_file_name.c_str(), file_name.c_str()) != 0) {
        throw std::runtime_error("Failed to rename file " + temp_file_name + " to " + file_name);
    }
}

void MainExecution::emit_subproblem(const ProgressiveStep& step) {
    
    const auto& subproblem = *step.parent;
    auto gfa_file_name = subproblem_file_name(subproblem);
    auto info_file_name = subproblem_info_file_name();
    
    // the alignment goes first, so that the subproblem is only treated as complete once both are written
    write_file_atomically(subproblem_alignment_file_name(subproblem), [&](std::ostream& out) {
        write_path_alignment(out, subproblem.alignment, step.child1->graph.get_base_graph(),
                             step.child2->graph.get_base_graph());
    });
    write_file_atomically(gfa_file_name, [&](std::ostream& out) {
        write_gfa(subproblem.graph.get_base_graph(), subproblem.graph.get_tableau(), out);
    });
    
    auto sequences = leaf_descendents(subproblem);
    sort(sequences.begin(), sequences.end());
    {
        std::lock_guard<std::mutex> lock(subproblem_info_mutex);
        // check if the file already exists
        bool write_header = !(ifstream(info_file_name));
        ofstream info_out(info_file_name, ios_base::app);
        if (!info_out) {
            throw std::runtime_error("Failed to write to subproblem info file " + info_file_name);
        }
        if (write_header) {
            info_out << "filename\tsequences\n";
        }
        info_out << gfa_file_name << '\t' << join(sequences, ",") << '\n';
    }
    
}


void MainExecution::execute(const std::function<void(const ProgressiveStep&)>& do_subproblem) {

    auto do_subproblem_postscript = [do_subproblem, this](const ProgressiveStep& next_step){
        
        do_subproblem(next_step);

        if (!this->subproblems_prefix.empty()) {
            this->emit_subproblem(next_step);
        }
        
        if (!this->subalignments_filepath.empty()) {
            
            const auto& graph1 = next_step.child1->graph.get_base_graph();
            const auto& graph2 = next_step.child2->graph.get_base_graph();
            
            StepIndex step_index1(graph1);
            StepIndex step_index2(graph2);
            
            std::lock_guard<std::mutex> lock(this->subalignments_mutex);
            
            ofstream out(subalignments_filepath, ios_base::app);
            if (!out) {
                throw std::runtime_error("Failed to write to subalignment file " + subalignments_filepath);
            }
            
            out << "# sequence set 1\n";
            for (const auto& seq_name : leaf_descendents(*next_step.child1)) {
                out << seq_name << '\n';
            }
            out << "# sequence set 2\n";
            for (const auto& seq_name : leaf_descendents(*next_step.child2)) {
                out << seq_name << '\n';
            }
            out << "# alignment\n";
            for (const auto& aln_pair : next_step.parent->alignment) {
                if (aln_pair.node_id1 == AlignedPair::gap) {
                    out << "-\t-\t-";
                }
                else {
                    uint64_t path_id;
                    size_t step;
                    tie(path_id, step) = step_index1.path_steps(aln_pair.node_id1).front();
                    out << graph1.path_name(path_id) << '\t' << step << '\t' << decode_base(graph1.label(graph1.path(path_id)[step]));
                }
                out << '\t';
                if (aln_pair.node_id2 == AlignedPair::gap) {
                    out << "-\t-\t-";
                }
                else {
                    uint64_t path_id;
                    size_t step;
                    tie(path_id, step) = step_index2.path_steps(aln_pair.node_id2).front();
                    out << graph2.path_name(path_id) << '\t' << step << '\t' << decode_base(graph2.label(graph2.path(path_id)[step]));
                }
                out << '\n';
            }
        }
    };
    
    Execution::execute(do_subproblem_postscript);
}

SubproblemScheduler::SubproblemScheduler(const Tree& tree, uint64_t threads) : threads(threads), subproblem_finished(tree.node_size(), false) {
    
}

bool SubproblemScheduler::is_complete(uint64_t node_id) const {
    return subproblem_finished[node_id];
}

SerialScheduler::SerialScheduler(const Tree& tree, uint64_t threads) : SubproblemScheduler(tree, threads), all_threads(threads) {
    
    // set up the execution order
    execution_order.reserve(tree.node_size());
    for (auto tree_id : tree.small_first_postorder()) {
        execution_order.push_back(tree_id);
        if (tree.is_leaf(tree_id)) {
            mark_complete(tree_id);
        }
    }
}

bool SerialScheduler::finished() {
    return next_subproblem >= execution_order.size();
}

std::tuple<uint64_t, uint64_t, bool> SerialScheduler::next() {
    // there are no concurrent tasks, so we leave the memory restraint up to the subproblem
    return std::make_tuple(execution_order[next_subproblem], threads, false);
}

void SerialScheduler::handle_task(const std::function<uint64_t(void)>& task) {
    mark_complete(task());
}

const std::atomic<uint64_t>* SerialScheduler::thread_grant(uint64_t node_id) const {
    return &all_threads;
}

void SerialScheduler::mark_complete(uint64_t node_id) {
    subproblem_finished[node_id] = true;
    while (next_subproblem < execution_order.size() &&
           subproblem_finished[execution_order[next_subproblem]]) {
        ++next_subproblem;
    }
}

ParallelScheduler::ParallelScheduler(const Tree& tree, uint64_t threads, size_t problem_size) : SubproblemScheduler(tree, threads), sleep_ms(std::max<uint64_t>(1, problem_size * 0.0002)), target_threads_per_task(1), threads_available(threads), tasks_executing(0), memory_executing(0), restraint_memory_executing(0) {
    
    scheduling_info.resize(tree.node_size(), SchedulingInfo());
    max_concurrent_tasks = threads;
    thread_grants = std::vector<std::atomic<uint64_t>>(tree.node_size());
    for (auto& grant : thread_grants) {
        grant.store(0);
    }
    
    // count the number of sequences in each subtree (and gather some info while we're at it)
    std::vector<uint64_t> subtree_leaves(tree.node_size(), 0);
    for (uint64_t node_id : tree.postorder()) {
        
        scheduling_info[node_id].parent = tree.get_parent(node_id);
        scheduling_info[node_id].children_remaining = tree.get_children(node_id).size();
        scheduling_info[node_id].queue_iter = queue.end();
        
        if (tree.is_leaf(node_id)) {
            subtree_leaves[node_id] = 1;
        }
        else {
            for (uint64_t child_id : tree.get_children(node_id)) {
                subtree_leaves[node_id] += subtree_leaves[child_id];
            }
        }
    }
    
    // approximate memory (in arbitrary units) for each subproblem
    // for large problems, memory is dominated by the k_1 * k_2 sparse DP query structures
    // there is also a factor of N log N in matches, but we hope this is more constant
    // TODO: determine if (k_1 * G_1 + k_2 * G_2) ever dominates from merge and post-switch structs
    for (uint64_t node_id = 0; node_id < tree.node_size(); ++node_id) {
        if (tree.is_leaf(node_id)) {
            continue;
        }
        else {
            const auto& children = tree.get_children(node_id);
            if (children.size() != 2) {
                throw std::runtime_error("Attempted to determine subproblem schedule for a non-binary tree");
            }
            auto& node_info = scheduling_info[node_id];
            node_info.memory = subtree_leaves[children.front()] * subtree_leaves[children.back()];
            node_info.max_threads = std::max(subtree_leaves[children.front()], subtree_leaves[children.back()]);
            memory_limit = std::max(memory_limit, node_info.memory);
        }
    }
    memory_limit = std::max<int64_t>(memory_limit * max_relative_memory, 1);

    // find the minimum memory along the path to the root, which lower bounds the memory of any
    // subproblem that can execute after this one in its lineage
    for (uint64_t node_id : tree.preorder()) {
        if (tree.is_leaf(node_id)) {
            continue;
        }
        auto& node_info = scheduling_info[node_id];
        node_info.min_memory_to_root = node_info.memory;
        if (node_info.parent != -1) {
            node_info.min_memory_to_root = std::min(node_info.min_memory_to_root,
                                                    scheduling_info[node_info.parent].min_memory_to_root);
        }
    }

    // mark all leaves as completed subproblems
    for (uint64_t node_id = 0; node_id < tree.node_size(); ++node_id) {
        if (tree.is_leaf(node_id)) {
//            std::cerr << "marking complete leaf node " << node_id << '\n';
            mark_complete(node_id);
        }
    }
}

bool ParallelScheduler::finished() {
    
    auto check_queue_empty = [&]() -> bool {
        std::lock_guard<std::mutex> lock(queue_mutex);
        return queue.empty();
    };
//    std::cerr << ("enter finished check with queue size " + std::to_string(queue.size()) + ", tasks executing " + std::to_string(tasks_executing.load()) + "\n");
    
    // note: tasks are added to the executing count before leaving the queue mutex and cleared from
    // the executing count after adding follow-on tasks to the queue, so there is never a time that
    // the queue is accessible and empty while there are still tasks remaining in the execution
    while (check_queue_empty() && tasks_executing.load() != 0) {
        // there are no remaining tasks in the queue, but there might be more added if we wait
        std::this_thread::sleep_for(std::chrono::milliseconds(sleep_ms));
    }
    
    return check_queue_empty();
}

std::tuple<uint64_t, uint64_t, bool> ParallelScheduler::next() {
    
    // wait until there is a thread available to execute
    while (threads_available.load() <= 0) {
        std::this_thread::sleep_for(std::chrono::milliseconds(sleep_ms));
    }
    
    uint64_t node_id, weight;
    bool got_next = false;
    while (!got_next) {

        {
            std::lock_guard<std::mutex> lock(queue_mutex);
            update_target_threads();
        }
        
        if (target_threads_per_task < threads) {
            // early phase of the scheduling when there are many small problems that use not-so-much memory
            // so we can devote threads to task parallelism
            queue_mutex.lock();
            auto next_iter = queue.begin();
            if (next_iter->first + memory_executing.load() < memory_limit || tasks_executing.load() == 0) {
                // the task fits in the memory limit (or it can never fit, but this is the best opportunity)
                std::tie(weight, node_id) = *next_iter;
                queue.erase(next_iter);
                ++tasks_executing;
                queue_mutex.unlock();
                got_next = true;
            }
            else {
                // we have hit a memory limit
                queue_mutex.unlock();
                
                // wait until a task can fit in the memory limit (or we are as unconstrained as possible)
                auto can_fit_in_memory_limit = [this]() {
                    std::lock_guard<std::mutex> lock(this->queue_mutex);
                    auto mem_executing_now = this->memory_executing.load();
                    return this->queue.begin()->first < (this->memory_limit - mem_executing_now) || mem_executing_now == 0;
                };
                while (!can_fit_in_memory_limit()) {
                    std::this_thread::sleep_for(std::chrono::milliseconds(sleep_ms));
                }
            }
        }
        else if (tasks_executing.load() == 0) {
            // we will never have a better opportunity to execute the largest task, regardless of
            // its memory contribution
            queue_mutex.lock();
            auto next_iter = queue.end();
            --next_iter;
            std::tie(weight, node_id) = *next_iter;
            queue.erase(next_iter);
            ++tasks_executing;
            queue_mutex.unlock();
            got_next = true;
        }
        else {
            // find the largest task we can schedule within the budget
            int64_t memory_budget = memory_limit - memory_executing.load();
            queue_mutex.lock();
            auto next_iter = queue.upper_bound(memory_budget);
            if (next_iter != queue.begin()) {
                --next_iter;
                std::tie(weight, node_id) = *next_iter;
                queue.erase(next_iter);
                ++tasks_executing;
                queue_mutex.unlock();
                got_next = true;
            }
            else {
                // none are small enough, have to wait
                queue_mutex.unlock();
                std::this_thread::sleep_for(std::chrono::milliseconds(sleep_ms));
            }
        }
    }
    
    auto& task_info = scheduling_info[node_id];
    
    uint64_t threads_assigned;
    {
        std::lock_guard<std::mutex> lock(queue_mutex);
        
        task_info.queue_iter = queue.end();
        
        int64_t available = std::max<int64_t>(threads_available.load(), 1);
        if (tasks_executing.load() == 1 && queue.empty()) {
            // the chosen task is the only one that can run, so give it all threads, irrespective of
            // full ability to utilize them
            threads_assigned = available;
        }
        else {
            // give the target threads per task, up to the task's ability to use them and thread availability
            threads_assigned = std::min<uint64_t>(target_threads_per_task.load(), std::min<uint64_t>(task_info.max_threads, available));
        }
        thread_grants[node_id].store(threads_assigned);
        threads_available -= threads_assigned;
        memory_executing += weight;
        executing_tasks.insert(node_id);
        
        // if there are leftover threads, the other executing tasks may be able to use them
        raise_thread_grants();
    }
    
    // restrain memory if running this task unrestrained alongside the currently executing tasks would exceed
    // the budget, measured in units where the budget applies to unrestrained memory use (so that a task that
    // executes alone is restrained exactly when it is larger than the budget)
    // note: tasks are only added from this thread, so the executing memory can only decrease in the meantime
    int64_t unrestrained_charge = unrestrained_memory_ratio * int64_t(weight);
    bool restrain_memory = (restraint_memory_executing.load() + unrestrained_charge > unrestrained_memory_ratio * memory_restraint_budget);
    task_info.restraint_charge = restrain_memory ? int64_t(weight) : unrestrained_charge;
    restraint_memory_executing += task_info.restraint_charge;
    return std::make_tuple(node_id, threads_assigned, restrain_memory);
}

const std::atomic<uint64_t>* ParallelScheduler::thread_grant(uint64_t node_id) const {
    return &thread_grants[node_id];
}

void ParallelScheduler::update_target_threads() {
    
    // get an upper bound on the number of tasks that can execute concurrently in the future: tasks
    // that execute concurrently are ancestors of distinct frontier tasks, so their memory is at least
    // the sum of those tasks' minimum memory to the root, which must fit in the memory limit
    // note: this bound can only decrease as the execution proceeds
    max_concurrent_tasks = 0;
    int64_t total_memory = 0;
    for (int64_t min_memory : frontier_min_memory) {
        total_memory += min_memory;
        if (total_memory > memory_limit) {
            break;
        }
        ++max_concurrent_tasks;
    }
    // a task that is larger than the memory limit can still execute alone
    max_concurrent_tasks = std::max<uint64_t>(max_concurrent_tasks, 1);
    
    // choose a safe number of threads per task that will not leave threads idle in the future
    uint64_t target = threads / max_concurrent_tasks;
    if (target > target_threads_per_task.load()) {
        target_threads_per_task.store(target);
        if (!suppress_logging) {
            logging::log(logging::Debug, "Increased target threads per subproblem to " + std::to_string(target) + " for at most " + std::to_string(max_concurrent_tasks) + " concurrent subproblems.");
        }
    }
}

void ParallelScheduler::raise_thread_grants() {
    
    if (threads_available.load() <= 0) {
        return;
    }
    
    // prioritize the largest tasks, which are likely to take the longest
    std::vector<uint64_t> tasks(executing_tasks.begin(), executing_tasks.end());
    std::stable_sort(tasks.begin(), tasks.end(), [&](uint64_t a, uint64_t b) {
        return scheduling_info[a].memory > scheduling_info[b].memory;
    });
    
    uint64_t num_raised = 0;
    uint64_t total_raised = 0;
    for (auto node_id : tasks) {
        int64_t available = threads_available.load();
        if (available <= 0) {
            break;
        }
        uint64_t desired = std::min<uint64_t>(target_threads_per_task.load(), scheduling_info[node_id].max_threads);
        uint64_t current = thread_grants[node_id].load();
        if (current < desired) {
            uint64_t increase = std::min<uint64_t>(desired - current, available);
            thread_grants[node_id] += increase;
            threads_available -= increase;
            ++num_raised;
            total_raised += increase;
        }
    }
    
    // the threads that would be left over even if the maximum number of concurrent tasks all executed
    // with the target number of threads can be given to the executing tasks beyond the target
    // note: if the maximum concurrency later decreases, these extra threads can exceed the new spare
    // threads, in which case a future task can begin with fewer threads than the target, but it
    // will be raised to the target as soon as threads are freed up
    uint64_t target = target_threads_per_task.load();
    int64_t spare = int64_t(threads) - int64_t(target * max_concurrent_tasks);
    for (auto node_id : tasks) {
        uint64_t current = thread_grants[node_id].load();
        if (current > target) {
            spare -= current - target;
        }
    }
    uint64_t num_extra = 0;
    uint64_t total_extra = 0;
    for (auto node_id : tasks) {
        int64_t available = std::min<int64_t>(spare, threads_available.load());
        if (available <= 0) {
            break;
        }
        uint64_t current = thread_grants[node_id].load();
        uint64_t max_threads = scheduling_info[node_id].max_threads;
        if (current >= target && current < max_threads) {
            uint64_t increase = std::min<uint64_t>(max_threads - current, available);
            thread_grants[node_id] += increase;
            threads_available -= increase;
            spare -= increase;
            ++num_extra;
            total_extra += increase;
        }
    }
    
    if (num_raised != 0 && !suppress_logging) {
        logging::log(logging::Debug, "Increased thread allocation of " + std::to_string(num_raised) + " executing subproblem(s) by a total of " + std::to_string(total_raised) + " threads, leaving " + std::to_string(threads_available.load()) + " threads unallocated.");
    }
    if (num_extra != 0 && !suppress_logging) {
        logging::log(logging::Debug, "Allocated " + std::to_string(total_extra) + " spare thread(s) beyond the target of " + std::to_string(target) + " to " + std::to_string(num_extra) + " executing subproblem(s), leaving " + std::to_string(threads_available.load()) + " threads unallocated.");
    }
}


void ParallelScheduler::handle_task(const std::function<uint64_t(void)>& task) {
    
    // do the task and then do bookkeeping when finished
    auto thread_task = [task, this]() {
        uint64_t node_id = task();
        mark_complete(node_id);
        {
            std::lock_guard<std::mutex> lock(queue_mutex);
            auto& task_info = scheduling_info[node_id];
            executing_tasks.erase(node_id);
            memory_executing -= task_info.memory;
            restraint_memory_executing -= task_info.restraint_charge;
            threads_available += thread_grants[node_id].load();
            // the frontier has changed, so the remaining executing tasks may be able to use more threads
            update_target_threads();
            raise_thread_grants();
        }
        // note: this must be the last access to the scheduler, because the scheduler can be considered
        // finished (and then destroyed) as soon as no tasks are executing
        --tasks_executing;
    };
    
    // launch and release the task
//    std::cerr << "launch task\n";
    std::thread(thread_task).detach();
}



void ParallelScheduler::mark_complete(uint64_t node_id) {

    // note: sibling tasks can complete concurrently, so the shared bookkeeping is all done under the lock
    std::lock_guard<std::mutex> lock(queue_mutex);

    if (subproblem_finished[node_id]) {
        return;
    }
    subproblem_finished[node_id] = true;

    auto& task_info = scheduling_info[node_id];
    if (task_info.queue_iter != queue.end()) {
        queue.erase(task_info.queue_iter);
        task_info.queue_iter = queue.end();
    }
    if (task_info.in_frontier) {
        frontier_min_memory.erase(frontier_min_memory.find(task_info.min_memory_to_root));
        task_info.in_frontier = false;
    }

    auto parent_id = task_info.parent;
    if (parent_id != -1) {
        auto& parent_info = scheduling_info[parent_id];
        --parent_info.children_remaining;
        if (parent_info.children_remaining == 0 && !subproblem_finished[parent_id]) {
//            std::cerr << ("adding " + std::to_string(parent_id) + " to queue\n");
            parent_info.queue_iter = queue.emplace(parent_info.memory, parent_id);
            frontier_min_memory.insert(parent_info.min_memory_to_root);
            parent_info.in_frontier = true;
        }
    }
}

}
