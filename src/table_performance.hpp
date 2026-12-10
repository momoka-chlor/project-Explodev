#pragma once
#include <cstdint>
#include <functional>
#include <string>
#include <chrono>

namespace star {
enum class PerformanceMode { automatic, low, balanced, high };
enum class TablePhase { loading, eos, thermo, thermo_cache, kap, ready };

struct TableCacheStats {
    std::uint64_t eos_raw=0,eos_interp=0,thermo=0,thermo_interp=0,
                  kap_raw=0,kap_interp=0,eos_covered=0,eos_eligible=0;
};

struct TableProgress {
    TablePhase phase;
    PerformanceMode mode;
    unsigned percent;
    std::uint64_t bytes;
    std::uint64_t budget;
    double seconds;
    std::uint64_t completed=0,total=0;
    PerformanceMode requested=PerformanceMode::automatic;
    std::uint64_t physical=0,available=0,rss=0,commit=0,remaining=0,skipped=0;
    const char* constraint="none";
    TableCacheStats cache;
    std::uint64_t temporary=0;
    double precompute_seconds=0.;
    std::uint64_t allocation_failures=0;
};
struct TableOptions {
    PerformanceMode mode=PerformanceMode::automatic;
    std::function<bool()> cancelled;
    std::function<void(const TableProgress&)> progress;
    std::uint64_t physical_ram=0;
    std::uint64_t available_ram=0;
    bool constrained_device=false;
    bool precompute=true;
};
const char* performance_name(PerformanceMode mode);
PerformanceMode performance_mode(int value);
std::string table_progress_line(const TableProgress& progress);

namespace table_detail {
class Budget {
public:
    explicit Budget(const TableOptions& options);
    void check_cancelled() const;
    void base_allocate(std::uint64_t bytes);
    bool extra_fits(std::uint64_t bytes);
    void extra_allocated(std::uint64_t bytes);
    void release(std::uint64_t bytes);
    void release_precomputed(std::uint64_t bytes);
    void allocate_temporary(std::uint64_t bytes);
    void release_temporary(std::uint64_t bytes);
    TableCacheStats& cache_stats(){return cache_;}
    void note_skip(){++skipped_;}
    void note_allocation_failure(){++allocation_failures_;note_skip();}
    void report(TablePhase phase,unsigned percent,bool force=false,
                std::uint64_t completed=0,std::uint64_t total=0);
    std::uint64_t resident() const {return resident_;}
    std::uint64_t room() const {return budget_-precomputed_;}
    double elapsed() const;
    void finish_loading();
    PerformanceMode mode() const {return mode_;}
    bool enabled() const {return options_.precompute;}
private:
    const TableOptions& options_;
    PerformanceMode mode_;
    std::uint64_t budget_, resident_=0, precomputed_=0, skipped_=0;
    const char* constraint_="none";
    using Clock=std::chrono::steady_clock;
    Clock::time_point started_=Clock::now(), last_report_{};
    std::uint64_t temporary_=0, allocation_failures_=0;
    double loaded_seconds_=-1.;
    TableCacheStats cache_;
};
}
}
