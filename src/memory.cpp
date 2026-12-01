#include "centrolign/memory.hpp"

#include <unistd.h>
#include <sys/resource.h>
#include <string>
#include <sstream>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <limits>
#include <chrono>
#include <cstdlib>

#ifdef __APPLE__
#include <mach/mach.h>
#endif

#if defined(__GLIBC__)
#include <malloc.h>
#endif

#if defined(__linux__)
#include <sys/mman.h>
#endif

#include "centrolign/utility.hpp"

namespace centrolign {

using namespace std;

int64_t current_memory_usage() {
#if defined(__APPLE__)
    // from https://en.wikichip.org/wiki/resident_set_size
    struct mach_task_basic_info info;
    mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO, (task_info_t)&info, &count) == KERN_SUCCESS) {
        return info.resident_size;
    }
    return -1; /* query failed */
#elif defined(__linux__)
    string procfp = "/proc/" + to_string(getpid()) + "/stat";
    string rss;
    // this "file" is updated about 1x per second, and it seems that it's sometimes unavailable
    for (int attempt = 0; attempt < 3 && rss.empty(); ++attempt) {
        if (attempt != 0) {
            usleep(50);
        }
        ifstream proc(procfp);
        if (!proc) {
            continue;
        }
        // RSS is the 24th item, according to man PROC(5)
        for (int i = 0; i < 23 && proc.good(); ++i) {
            proc.ignore(numeric_limits<streamsize>::max(), ' ');
        }
        if (proc) {
            getline(proc, rss, ' ');
        }
    }
    if (rss.empty()) {
        return -1;
    }
    else {
        return parse_int(rss) * getpagesize();
    }
#else
    cerr << "Warning: Failed to measure current memory usage. Active memory monitoring only supported on Linux and Apple systems\n";
    return -1;
#endif
}

int64_t max_memory_usage() {
    
    struct rusage usage;
    int code = getrusage(RUSAGE_SELF, &usage);
    if (code != 0) {
        // failed to measure memory usage
        return -1;
    }
    else {
        int64_t max_mem = usage.ru_maxrss;
        // seems that mac and linux do this differently
#ifdef __linux__
        max_mem *= 1024;
#endif
        return max_mem;
    }
}

std::string format_memory_usage(int64_t mem) {
    if (mem < 0) {
        return "N/A";
    }
    std::string unit = "";
    double memd = mem;
    if (memd >= 1024.0) {
        memd /= 1024.0;
        unit = "k";
        if (memd >= 1024.0) {
            memd /= 1024.0;
            unit = "M";
            if (memd >= 1024.0) {
                memd /= 1024.0;
                unit = "G";
            }
            if (memd >= 1024.0) {
                memd /= 1024.0;
                unit = "T";
            }
        }
    }
    
    std::stringstream strm;
    strm << fixed << setprecision(2) << memd << ' ' << unit << 'B';
    return strm.str();
}

void log_memory_usage(logging::LoggingLevel level) {
    if (logging::level >= level) {
        int64_t peak_mem = max_memory_usage();
        if (peak_mem < 0) {
            logging::log(level, "Failed to measure peak memory usage.");
        }
        else {
            logging::log(level, "Peak memory usage so far: " + format_memory_usage(peak_mem) + ".");
        }
        if (level == logging::Debug) {
            int64_t curr_mem = current_memory_usage();
            if (curr_mem < 0) {
                logging::log(level, "Failed to measure current memory usage.");
            }
            else {
                logging::log(level, "Current memory usage: " + format_memory_usage(curr_mem) + ".");
            }
        }
    }
}


void trim_allocator(const std::string& context) {
#if defined(__GLIBC__)
    // glibc retains freed memory in per-thread arenas, which can accumulate to a large share of RSS
    int64_t mem_before = logging::level >= logging::Debug ? current_memory_usage() : -1;
    auto start = std::chrono::steady_clock::now();
    malloc_trim(0);
    if (logging::level >= logging::Debug) {
        double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        logging::log(logging::Debug, "Trimmed allocator " + context + " in " + std::to_string(secs) + " s, reducing memory usage from " + format_memory_usage(mem_before) + " to " + format_memory_usage(current_memory_usage()) + ".");
    }
#endif
}

void configure_allocator() {
#if defined(__GLIBC__)
    if (getenv("MALLOC_TOP_PAD_") == nullptr) {
        // glibc otherwise grows each per-thread arena's heap one page at a time, and each growth takes
        // the kernel's memory map lock, which serializes page faults across all threads (a pad of at
        // least the 64 MB max heap size makes each heap fully usable as soon as it is created)
        mallopt(M_TOP_PAD, 64 * 1024 * 1024);
    }
#endif
}

bool prefetch_enabled = true;
// whether huge pages will be requested for large buffers
static bool huge_pages_enabled = true;

void configure_memory_features() {
    prefetch_enabled = (getenv("CENTROLIGN_NO_PREFETCH") == nullptr);
    huge_pages_enabled = (getenv("CENTROLIGN_NO_HUGE_PAGES") == nullptr);
}

// returns the first line of a file, or an empty string if it can't be read
static string first_line(const string& path) {
    ifstream in(path);
    string line;
    if (in) {
        getline(in, line);
    }
    return line;
}

void log_memory_features() {
    
#if defined(__GNUC__) || defined(__clang__) || (defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86)))
    logging::log(logging::Debug, string("Memory prefetching is ") + (prefetch_enabled ? "enabled." : "disabled by CENTROLIGN_NO_PREFETCH."));
#else
    logging::log(logging::Debug, "Memory prefetching is not supported by this compiler.");
#endif
    
#if defined(__linux__) && defined(MADV_HUGEPAGE)
    if (huge_pages_enabled) {
        // the system settings determine whether the kernel will honor the request
        logging::log(logging::Debug, "Huge pages will be requested for buffers of at least " + format_memory_usage(huge_page_min_buffer_size) + " (transparent huge pages: " + first_line("/sys/kernel/mm/transparent_hugepage/enabled") + "; defrag: " + first_line("/sys/kernel/mm/transparent_hugepage/defrag") + ").");
    }
    else {
        logging::log(logging::Debug, "Huge pages are disabled by CENTROLIGN_NO_HUGE_PAGES.");
    }
#else
    logging::log(logging::Debug, "Huge pages are not supported on this system.");
#endif
}

size_t advise_huge_pages(void* begin, size_t size) {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
    if (!huge_pages_enabled || size < huge_page_min_buffer_size) {
        // small buffers wouldn't benefit much, and advising many of them would contend on the kernel's
        // memory map lock and split the process's memory mappings
        return 0;
    }
    static const uintptr_t huge_page_size = 2 * 1024 * 1024;
    uintptr_t first = (reinterpret_cast<uintptr_t>(begin) + huge_page_size - 1) & ~(huge_page_size - 1);
    uintptr_t last = (reinterpret_cast<uintptr_t>(begin) + size) & ~(huge_page_size - 1);
    if (first >= last) {
        return 0;
    }
    if (madvise(reinterpret_cast<void*>(first), last - first, MADV_HUGEPAGE) != 0) {
        return 0;
    }
    return last - first;
#else
    return 0;
#endif
}

int64_t huge_page_memory_usage() {
#if defined(__linux__)
    ifstream in("/proc/self/smaps_rollup");
    string line;
    while (getline(in, line)) {
        if (line.compare(0, 14, "AnonHugePages:") == 0) {
            // reported in kB
            return 1024 * stoll(line.substr(14));
        }
    }
#endif
    return -1;
}

}
