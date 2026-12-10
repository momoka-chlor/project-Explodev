#include "table_performance.hpp"
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#elif defined(__linux__)
#include <unistd.h>
#endif

namespace star {
using U64=std::uint64_t;
constexpr U64 MiB=1024*1024, GiB=1024*MiB;
constexpr U64 unlimited=std::numeric_limits<U64>::max();

const char* performance_name(PerformanceMode mode){
    static constexpr const char* names[]={"Automatic","Low","Balanced","High"};
    return names[static_cast<unsigned>(mode)];
}
PerformanceMode performance_mode(int value){
    if(value<0||value>3)throw std::invalid_argument("Performance Mode must be 0..3");
    return static_cast<PerformanceMode>(value);
}
std::string table_progress_line(const TableProgress& p){
    static constexpr const char* phases[]={"load","eos","thermo","thermo_cache","kap","ready"};
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out<<phases[static_cast<unsigned>(p.phase)]<<'|'<<p.percent<<'|'
       <<p.bytes/MiB<<'|'<<performance_name(p.mode)<<'|'<<p.seconds<<'|'<<p.completed<<'|'<<p.total<<'|'<<p.bytes
       <<'|'<<p.budget/MiB<<'|'<<performance_name(p.requested)
       <<'|'<<(p.rss?std::to_string(p.rss/MiB):"-")<<'|'<<p.available/MiB
       <<'|'<<p.physical/MiB<<'|'<<(p.commit?std::to_string(p.commit/MiB):"-")
       <<'|'<<p.remaining/MiB<<'|'<<p.skipped<<'|'<<p.constraint
       <<'|'<<p.cache.eos_raw/MiB<<'|'<<p.cache.eos_interp/MiB
       <<'|'<<p.cache.thermo/MiB<<'|'<<p.cache.thermo_interp/MiB
       <<'|'<<p.cache.kap_raw/MiB<<'|'<<p.cache.kap_interp/MiB
       <<'|'<<p.temporary/MiB<<"|0|"<<p.cache.eos_covered<<'|'<<p.cache.eos_eligible
       <<'|'<<p.precompute_seconds<<'|'<<p.allocation_failures;
    return out.str();
}

namespace {
struct Memory {U64 total=0, available=unlimited, rss=0, commit=0;};
Memory memory(){
    Memory m;
#if defined(_WIN32)
    MEMORYSTATUSEX status{};
    status.dwLength=sizeof(status);
    if(GlobalMemoryStatusEx(&status)){
        m.total=status.ullTotalPhys;
        m.available=status.ullAvailPhys;
    }
    PROCESS_MEMORY_COUNTERS_EX counters{};
    counters.cb=sizeof(counters);
    if(GetProcessMemoryInfo(GetCurrentProcess(), reinterpret_cast<PROCESS_MEMORY_COUNTERS*>(&counters), counters.cb)){
        m.rss=counters.WorkingSetSize;
        m.commit=counters.PrivateUsage;
    }
#elif defined(__linux__)
    std::ifstream mem("/proc/meminfo");
    for(std::string line;std::getline(mem,line);){
        std::istringstream fields(line);
        std::string key;
        U64 kb;
        if(!(fields>>key>>kb))continue;
        if(key=="MemTotal:")m.total=kb*1024;
        if(key=="MemAvailable:")m.available=kb*1024;
    }
    std::ifstream stat("/proc/self/statm");
    U64 pages=0, resident=0;
    const auto page=sysconf(_SC_PAGESIZE);
    if(page>0&&stat>>pages>>resident)m.rss=resident*static_cast<U64>(page);
#endif
    return m;
}
U64 target(PerformanceMode mode){
    switch(mode){
        case PerformanceMode::low:return 1536*MiB;
        case PerformanceMode::balanced:return 4*GiB;
        case PerformanceMode::high:return 6*GiB;
        default:throw std::logic_error("Unresolved performance mode");
    }
}
}

namespace table_detail {
Budget::Budget(const TableOptions& options):options_(options),mode_(options.mode){
    if(mode_==PerformanceMode::automatic){
        const auto memory_bytes=options.physical_ram?options.physical_ram:memory().total;
        mode_=options.constrained_device||memory_bytes<6*GiB?PerformanceMode::low:
              memory_bytes<12*GiB?PerformanceMode::balanced:PerformanceMode::high;
    }
    budget_=options.precompute?target(mode_):0;
    if(!options.precompute){constraint_="precompute_disabled";return;}
    // Keep the historical key as an optional-table cap only.
    const char* cap=std::getenv("EXPLODEV_MAX_MEMORY_MB");
    if(!cap)cap=std::getenv("POCKETSTAR_MAX_MEMORY_MB");
    if(!cap||*cap<'0'||*cap>'9')return;
    try{
        size_t length=0;
        const std::string value=cap;
        const auto max_mib=std::min(U64(std::stoull(value,&length)),unlimited/MiB);
        if(length==value.size()&&max_mib*MiB<budget_){
            budget_=max_mib*MiB;
            constraint_="environment_cache_cap";
        }
    }catch(const std::exception&){}
}
void Budget::check_cancelled() const{
    if(options_.cancelled&&options_.cancelled())throw std::runtime_error("user stopped during physical table initialization");
}
void Budget::base_allocate(U64 bytes){
    check_cancelled();
    if(bytes>unlimited-resident_)throw std::overflow_error("Table allocation ledger overflow");
    resident_+=bytes;
}
void Budget::allocate_temporary(U64 bytes){
    base_allocate(bytes);
    temporary_+=bytes;
}
void Budget::release_temporary(U64 bytes){
    if(bytes>temporary_)throw std::logic_error("table scratch ledger underflow");
    temporary_-=bytes;
    if(bytes)release(bytes);
}
bool Budget::extra_fits(U64 bytes){
    check_cancelled();
    return bytes<=room();
}
void Budget::extra_allocated(U64 bytes){
    if(bytes>room())throw std::logic_error("table cache admission mismatch");
    if(bytes>unlimited-resident_)throw std::overflow_error("Table allocation ledger overflow");
    resident_+=bytes;
    precomputed_+=bytes;
}
void Budget::release(U64 bytes){
    if(bytes>resident_-precomputed_)throw std::logic_error("table allocation ledger underflow");
    resident_-=bytes;
}
void Budget::release_precomputed(U64 bytes){
    if(bytes>precomputed_)throw std::logic_error("table cache ledger underflow");
    precomputed_-=bytes;
    resident_-=bytes;
}
void Budget::finish_loading(){
    loaded_seconds_=elapsed();
}
double Budget::elapsed() const{
    return std::chrono::duration<double>(Clock::now()-started_).count();
}
void Budget::report(TablePhase phase,unsigned percent,bool force,std::uint64_t completed,std::uint64_t total){
    check_cancelled();
    const auto now=Clock::now();
    if(options_.progress&&(force||now-last_report_>=std::chrono::milliseconds(120))){
        last_report_=now;
        const auto m=memory();
        const auto physical=options_.physical_ram?options_.physical_ram:m.total;
        auto available=options_.available_ram?std::min(options_.available_ram,m.available):m.available;
        if(available==unlimited)available=0;
        options_.progress({phase,mode_,percent,resident_,budget_,
                           std::chrono::duration<double>(now-started_).count(),completed,total,
                           options_.mode,physical,available,m.rss,m.commit,
                           room(),skipped_,constraint_,cache_,
                           temporary_,loaded_seconds_<0.?0.:elapsed()-loaded_seconds_,allocation_failures_});
    }
}
}
}
