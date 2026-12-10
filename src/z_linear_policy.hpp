#pragma once
#include <algorithm>
namespace star {
// One policy per evolution workspace. Only scheduling decisions change;
// no Newton, pivot or backward-error tolerance is changed.
struct AdaptiveLinearPolicy {
    int failures=0, successes=0, cooldown=0, backoff=8;
    bool try_schur() noexcept {
        if(cooldown>0){--cooldown;return false;}
        return true;
    }
    bool rejected() noexcept {
        successes=0;
        if(++failures<2)return false;
        failures=0;cooldown=backoff;
        backoff=std::min(128,backoff*2);
        return true;
    }
    void accepted() noexcept {
        if(++successes>=8){failures=0;successes=0;backoff=8;}
    }
};
}
