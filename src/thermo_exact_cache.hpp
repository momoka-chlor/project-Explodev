#pragma once

#include "physics.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <vector>

namespace star::table_detail {

// Sizes are fixed before publication. Readers and writers share the same
// stripe lock; an eviction can only cause a miss.
class ExactThermoCache {
    struct Entry {
        double rho=0, temperature=0;
        Mix composition{};
        Gas result{};
    };
    static constexpr size_t stripes=64;
    mutable std::array<std::mutex,stripes> locks_;
    std::unique_ptr<Entry[]> entries_;
    size_t size_=0;
    size_t slot(double rho,double temperature,const Mix& composition) const {
        size_t key=0;
        auto add=[&](double value){
            key^=std::hash<double>{}(value)+size_t(0x9e3779b9u)+(key<<6)+(key>>2);
        };
        add(rho);add(temperature);
        for(double value:composition)add(value);
        return key%size_;
    }
public:
    static constexpr size_t entry_bytes(){return sizeof(Entry);}
    void allocate(size_t entries){
        auto allocated=std::make_unique<Entry[]>(entries);
        entries_=std::move(allocated);
        size_=entries;
    }
    bool get(double rho,double temperature,const Mix& composition,Gas& result) const {
        if(!size_||!(rho>0.&&temperature>0.))return false;
        const auto i=slot(rho,temperature,composition);
        const std::lock_guard<std::mutex> guard(locks_[i%stripes]);
        const auto& entry=entries_[i];
        if(entry.rho!=rho||entry.temperature!=temperature||entry.composition!=composition)return false;
        result=entry.result;
        return true;
    }
    void put(double rho,double temperature,const Mix& composition,const Gas& result){
        if(!size_||!(rho>0.&&temperature>0.))return;
        const auto i=slot(rho,temperature,composition);
        const std::lock_guard<std::mutex> guard(locks_[i%stripes]);
        entries_[i]={rho,temperature,composition,result};
    }
};
}
