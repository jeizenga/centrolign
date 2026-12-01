#ifndef centrolign_packed_match_bank_hpp
#define centrolign_packed_match_bank_hpp

#include <vector>
#include <tuple>
#include <limits>
#include <utility>
#include <algorithm>

#include "centrolign/match_finder.hpp"
#include "centrolign/packed_vector.hpp"
#include "centrolign/paged_vector.hpp"
#include "centrolign/memory.hpp"

namespace centrolign {

/*
 * A support structure for doing dynamic programming over a match set using bit-packed
 * underlying data structures
 */
template<typename UIntAnchor = size_t, typename ScoreFloat = double>
class PackedMatchBank {
public:
    
    template<class BGraph>
    PackedMatchBank(const BGraph& graph1, const std::vector<match_set_t>& matches, size_t num_match_sets, bool suppress_verbose_logging,
              const std::unordered_set<std::tuple<size_t, size_t, size_t>>* masked_matches = nullptr) noexcept;
    PackedMatchBank() noexcept = default;
    PackedMatchBank(const PackedMatchBank<UIntAnchor, ScoreFloat>& other) noexcept = default;
    PackedMatchBank(PackedMatchBank<UIntAnchor, ScoreFloat>&& other) noexcept = default;
    ~PackedMatchBank() noexcept = default;
    
    PackedMatchBank& operator=(const PackedMatchBank<UIntAnchor, ScoreFloat>& other) noexcept = default;
    PackedMatchBank& operator=(PackedMatchBank<UIntAnchor, ScoreFloat>&& other) noexcept = default;
    
    using match_id_t = UIntAnchor;
    
    inline std::tuple<size_t, size_t, size_t> get_match_indexes(const match_id_t& match_id) const;
    
    inline const std::vector<uint64_t>& walk1(const match_id_t& match_id) const;
    inline const std::vector<uint64_t>& walk2(const match_id_t& match_id) const;
    inline const match_set_t& match_set(const match_id_t& match_id) const;
    
    inline ScoreFloat dp_value(const match_id_t& match_id) const;
    inline match_id_t backpointer(const match_id_t& match_id) const;
    inline void update_dp(const match_id_t& match_id, ScoreFloat value, const match_id_t& traceback_id);
    
    std::vector<match_id_t> starts_on(uint64_t node_id) const;
    std::vector<match_id_t> ends_on(uint64_t node_id) const;
    
    inline static match_id_t max();
    inline static match_id_t min();
    
    
    class iterator {
    public:
        iterator() = default;
        ~iterator() = default;
        
        iterator& operator++();
        const match_id_t& operator*() const;
        const match_id_t* operator->() const;
        bool operator==(const iterator& other) const;
        bool operator!=(const iterator& other) const;
        
        
    private:
        friend class PackedMatchBank<UIntAnchor, ScoreFloat>;
        // internal constructor
        iterator(const PackedMatchBank<UIntAnchor, ScoreFloat>& iteratee, UIntAnchor i);
        
        const PackedMatchBank<UIntAnchor, ScoreFloat>* iteratee = nullptr;
        match_id_t match_id;
    };
    
    iterator begin() const;
    iterator end() const;
    
    // the matches are divided into blocks of consecutive matches in iteration order
    size_t num_blocks() const;
    iterator block_begin(size_t block) const;
    iterator block_end(size_t block) const;
    
    // update the DP value of each match with value_function(match_id) and no backpointer, using up
    // to the given number of threads, returns the number of matches
    template<class ValueFunc>
    size_t initialize_dp(const ValueFunc& value_function, uint64_t threads);
    
private:
    
    friend class iterator;
    
    // at least 64 entries, so that a block of any bit width spans a full 64-bit integer
    static const size_t block_size = 1024;

    const std::vector<match_set_t>* matches = nullptr;

    PagedVector<1028, 1027> set_idx;
    PagedVector<128, 15> walk1_idx;
    PackedVector walk2_idx;
    
    PagedVector<256, 31> start_interval;
    PagedVector<256, 31> end_interval;
    PackedVector start_match_ids;
    PackedVector end_match_ids;
    
    std::vector<ScoreFloat> dp;
    PackedVector backpointer_id;
    
};

/*
 * Template implementations
 */


template<typename UIntAnchor, typename ScoreFloat>
template<class BGraph>
PackedMatchBank<UIntAnchor, ScoreFloat>::PackedMatchBank(const BGraph& graph1, const std::vector<match_set_t>& matches, size_t num_match_sets, bool suppress_verbose_logging, const std::unordered_set<std::tuple<size_t, size_t, size_t>>* masked_matches) noexcept : matches(&matches) {
        
    static const bool debug = false;
    
    size_t num_match_ids = 0;
    std::vector<UIntAnchor> num_starts(graph1.node_size() + 1, 0);
    std::vector<UIntAnchor> num_ends(graph1.node_size() + 1, 0);
    for (size_t i = 0; i < num_match_sets; ++i) {
        const auto& match_set = matches[i];
        for (size_t j = 0; j < match_set.walks1.size(); ++j) {
            const auto& walk1 = match_set.walks1[j];
            for (size_t k = 0; k < match_set.walks2.size(); ++k) {
                if (masked_matches && masked_matches->count(std::make_tuple(i, j, k))) {
                    continue;
                }
                ++num_match_ids;
                ++num_starts[walk1.front() + 1];
                ++num_ends[walk1.back() + 1];
            }
        }
    }
    
    
    dp.resize(num_match_ids, std::numeric_limits<typename decltype(dp)::value_type>::lowest());
    backpointer_id = std::move(decltype(backpointer_id)(num_match_ids));
    
    set_idx = std::move(decltype(set_idx)(num_match_ids));
    walk1_idx = std::move(decltype(walk1_idx)(num_match_ids));
    walk2_idx = std::move(decltype(walk2_idx)(num_match_ids));
    
    start_match_ids = std::move(decltype(start_match_ids)(num_match_ids));
    start_interval = std::move(decltype(start_interval)(graph1.node_size() + 1));
    
    end_match_ids = std::move(decltype(end_match_ids)(num_match_ids));
    end_interval = std::move(decltype(start_interval)(graph1.node_size() + 1));
    for (size_t i = 0; i < graph1.node_size(); ++i) {
        start_interval.set(i, num_starts[i]);
        end_interval.set(i, num_ends[i]);
        num_starts[i + 1] += num_starts[i];
        num_ends[i + 1] += num_ends[i];
    }
    start_interval.set(start_interval.size() - 1, num_starts.back());
    end_interval.set(end_interval.size() - 1, num_ends.back());
    
    size_t match_id = 0;
    for (size_t i = 0; i < num_match_sets; ++i) {
        const auto& match_set = matches[i];
        for (size_t j = 0; j < match_set.walks1.size(); ++j) {
            const auto& walk1 = match_set.walks1[j];
            for (size_t k = 0; k < match_set.walks2.size(); ++k) {
                if (masked_matches && masked_matches->count(std::make_tuple(i, j, k))) {
                    continue;
                }
                set_idx.set(match_id, i);
                walk1_idx.set(match_id, j);
                walk2_idx.set(match_id, k);
                start_match_ids.set(num_starts[walk1.front()]++, match_id);
                end_match_ids.set(num_ends[walk1.back()]++, match_id);
                ++match_id;
            }
        }
    }
    
    if (debug) {
        
        std::cerr << "ID translator\n";
        for (size_t i = 0; i < set_idx.size(); ++i ) {
            std::cerr << i << "\t" << set_idx.at(i) << '\t' << walk1_idx.at(i) << '\t' << walk2_idx.at(i) << '\n';
        }
        std::cerr << "start/end intervals\n";
        for (size_t i = 0; i < start_interval.size(); ++i) {
            std::cerr << i << '\t' << start_interval.at(i) << '\t' << end_interval.at(i) << '\n';
        }
        std::cerr << "start/end IDs\n";
        for (size_t i = 0; i < start_match_ids.size(); ++i) {
            std::cerr << i << '\t' << start_match_ids.at(i) << '\t' << end_match_ids.at(i) << '\n';
        }
    }
    
    if (!suppress_verbose_logging) {
        // dp table
        size_t dp_size = sizeof(dp) + dp.capacity() * sizeof(typename decltype(dp)::value_type) + backpointer_id.memory_size();
        
        // start and end locations
        size_t start_end_size = start_interval.memory_size() + start_match_ids.memory_size() + end_interval.memory_size() + end_match_ids.memory_size();
        
        // ID to match translation
        size_t id_size = set_idx.memory_size() + walk1_idx.memory_size() + walk2_idx.memory_size();
        
        logging::log(logging::Debug, "Dynamic programming table is occupying " + format_memory_usage(dp_size) + ".");
        logging::log(logging::Debug, "Match start and end locations are occupying " + format_memory_usage(start_end_size) + ".");
        logging::log(logging::Debug, "Match IDs are occupying " + format_memory_usage(id_size) + ".");
    }
//    std::cerr << "finish making packed bank\n";
}


template<typename UIntAnchor, typename ScoreFloat>
inline std::tuple<size_t, size_t, size_t> PackedMatchBank<UIntAnchor, ScoreFloat>::get_match_indexes(const match_id_t& match_id) const {
    return std::tuple<size_t, size_t, size_t>(set_idx.at(match_id), walk1_idx.at(match_id), walk2_idx.at(match_id));
}

template<typename UIntAnchor, typename ScoreFloat>
inline const std::vector<uint64_t>& PackedMatchBank<UIntAnchor, ScoreFloat>::walk1(const match_id_t& match_id) const {
    return (*matches)[set_idx.at(match_id)].walks1[walk1_idx.at(match_id)];
}

template<typename UIntAnchor, typename ScoreFloat>
inline const std::vector<uint64_t>& PackedMatchBank<UIntAnchor, ScoreFloat>::walk2(const match_id_t& match_id) const {
    return (*matches)[set_idx.at(match_id)].walks2[walk2_idx.at(match_id)];
}

template<typename UIntAnchor, typename ScoreFloat>
inline const match_set_t& PackedMatchBank<UIntAnchor, ScoreFloat>::match_set(const match_id_t& match_id) const {
    return (*matches)[set_idx.at(match_id)];
}

template<typename UIntAnchor, typename ScoreFloat>
inline ScoreFloat PackedMatchBank<UIntAnchor, ScoreFloat>::dp_value(const match_id_t& match_id) const {
    return dp[match_id];
}

template<typename UIntAnchor, typename ScoreFloat>
inline typename PackedMatchBank<UIntAnchor, ScoreFloat>::match_id_t PackedMatchBank<UIntAnchor, ScoreFloat>::backpointer(const match_id_t& match_id) const {
    auto bp = backpointer_id.at(match_id);
    return bp ? bp - 1 : max();
}

template<typename UIntAnchor, typename ScoreFloat>
inline void PackedMatchBank<UIntAnchor, ScoreFloat>::update_dp(const match_id_t& match_id, ScoreFloat value, const match_id_t& traceback_id) {
    static const bool debug = false;
    auto& dp_entry = dp[match_id];
    if (debug) {
        std::cerr << "checking match id " << match_id << " (" << set_idx.at(match_id) << ", " << walk1_idx.at(match_id) << ", " << walk2_idx.at(match_id) << ") with current value " << dp_entry << " against value " << value << '\n';
    }
    if (value > dp_entry) {
        dp_entry = value;
        // note: counting on -1's to overflow to 0
        backpointer_id.set(match_id, traceback_id + 1);
        if (debug) {
            std::cerr << "is new best\n";
        }
    }
}


template<typename UIntAnchor, typename ScoreFloat>
std::vector<typename PackedMatchBank<UIntAnchor, ScoreFloat>::match_id_t> PackedMatchBank<UIntAnchor, ScoreFloat>::starts_on(uint64_t node_id) const {
    std::vector<match_id_t> start_ids;
    size_t i = start_interval.at(node_id), n = start_interval.at(node_id + 1);
    start_ids.reserve(n - i);
    for (; i < n; ++i) {
        start_ids.push_back(start_match_ids.at(i));
    }
    return start_ids;
}

template<typename UIntAnchor, typename ScoreFloat>
std::vector<typename PackedMatchBank<UIntAnchor, ScoreFloat>::match_id_t> PackedMatchBank<UIntAnchor, ScoreFloat>::ends_on(uint64_t node_id) const {
    std::vector<match_id_t> end_ids;
    size_t i = end_interval.at(node_id), n = end_interval.at(node_id + 1);
    end_ids.reserve(n - i);
    for (; i < n; ++i) {
        end_ids.push_back(end_match_ids.at(i));
    }
    return end_ids;
}

template<typename UIntAnchor, typename ScoreFloat>
size_t PackedMatchBank<UIntAnchor, ScoreFloat>::num_blocks() const {
    return (set_idx.size() + block_size - 1) / block_size;
}

template<typename UIntAnchor, typename ScoreFloat>
typename PackedMatchBank<UIntAnchor, ScoreFloat>::iterator PackedMatchBank<UIntAnchor, ScoreFloat>::block_begin(size_t block) const {
    return iterator(*this, block * block_size);
}

template<typename UIntAnchor, typename ScoreFloat>
typename PackedMatchBank<UIntAnchor, ScoreFloat>::iterator PackedMatchBank<UIntAnchor, ScoreFloat>::block_end(size_t block) const {
    return iterator(*this, std::min<size_t>((block + 1) * block_size, set_idx.size()));
}

template<typename UIntAnchor, typename ScoreFloat>
template<class ValueFunc>
size_t PackedMatchBank<UIntAnchor, ScoreFloat>::initialize_dp(const ValueFunc& value_function, uint64_t threads) {
    // the even blocks and then the odd blocks are filled in two passes, so that blocks that are filled
    // concurrently are separated by a full block and never share an integer in the packed backpointers
    // note: this also relies on every backpointer written here being the null value 0, which fits in any
    // width; a value that required widening would repack the entire PackedVector, which would race with
    // every other thread regardless of the blocks
    size_t blocks = num_blocks();
    for (size_t pass = 0; pass < 2; ++pass) {
        parallel_for((blocks + 1 - pass) / 2, threads, [&](uint64_t i) {
            size_t block = 2 * i + pass;
            for (auto it = block_begin(block), end = block_end(block); it != end; ++it) {
                update_dp(*it, value_function(*it), max());
            }
        });
    }
    return set_idx.size();
}




template<typename UIntAnchor, typename ScoreFloat>
typename PackedMatchBank<UIntAnchor, ScoreFloat>::iterator PackedMatchBank<UIntAnchor, ScoreFloat>::begin() const {
    return iterator(*this, 0);
}

template<typename UIntAnchor, typename ScoreFloat>
typename PackedMatchBank<UIntAnchor, ScoreFloat>::iterator PackedMatchBank<UIntAnchor, ScoreFloat>::end() const {
    return iterator(*this, set_idx.size());
}


template<typename UIntAnchor, typename ScoreFloat>
inline typename PackedMatchBank<UIntAnchor, ScoreFloat>::match_id_t PackedMatchBank<UIntAnchor, ScoreFloat>::max() {
    return match_id_t(-1);
}

template<typename UIntAnchor, typename ScoreFloat>
inline typename PackedMatchBank<UIntAnchor, ScoreFloat>::match_id_t PackedMatchBank<UIntAnchor, ScoreFloat>::min() {
    return match_id_t(0);
}

template<typename UIntAnchor, typename ScoreFloat>
PackedMatchBank<UIntAnchor, ScoreFloat>::iterator::iterator(const PackedMatchBank<UIntAnchor, ScoreFloat>& iteratee, UIntAnchor i) : iteratee(&iteratee), match_id(i) {

}

template<typename UIntAnchor, typename ScoreFloat>
typename PackedMatchBank<UIntAnchor, ScoreFloat>::iterator& PackedMatchBank<UIntAnchor, ScoreFloat>::iterator::operator++() {
    ++match_id;
    return *this;
}

template<typename UIntAnchor, typename ScoreFloat>
const typename PackedMatchBank<UIntAnchor, ScoreFloat>::match_id_t& PackedMatchBank<UIntAnchor, ScoreFloat>::iterator::operator*() const {
    return match_id;
}

template<typename UIntAnchor, typename ScoreFloat>
const typename PackedMatchBank<UIntAnchor, ScoreFloat>::match_id_t* PackedMatchBank<UIntAnchor, ScoreFloat>::iterator::operator->() const {
    return &match_id;
}

template<typename UIntAnchor, typename ScoreFloat>
bool PackedMatchBank<UIntAnchor, ScoreFloat>::iterator::operator==(const iterator& other) const {
    return iteratee == other.iteratee && match_id == other.match_id;
}

template<typename UIntAnchor, typename ScoreFloat>
bool PackedMatchBank<UIntAnchor, ScoreFloat>::iterator::operator!=(const iterator& other) const {
    return !(*this == other);
}


}

#endif /* centrolign_packed_match_bank_hpp */
