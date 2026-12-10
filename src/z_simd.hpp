#pragma once
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(__i386__)) && !defined(_MSC_VER)
#include <immintrin.h>
#define EXPLODEV_RUNTIME_AVX 1
#endif
#if defined(__aarch64__) && !defined(_MSC_VER)
#include <arm_neon.h>
#define EXPLODEV_BASELINE_NEON 1
#endif

namespace star::zsimd {
#if defined(_MSC_VER)
#define Z_RESTRICT __restrict
#elif defined(__GNUC__) || defined(__clang__)
#define Z_RESTRICT __restrict__
#else
#define Z_RESTRICT
#endif

#ifdef EXPLODEV_RUNTIME_AVX
__attribute__((target("avx,no-fma")))
inline void subtract_scaled_avx(double* dst,const double* src,int n,double factor){
    const auto f=_mm256_set1_pd(factor);
    int j=0;
    for(;j+3<n;j+=4){
        const auto d=_mm256_loadu_pd(dst+j),s=_mm256_loadu_pd(src+j);
        _mm256_storeu_pd(dst+j,_mm256_sub_pd(d,_mm256_mul_pd(f,s)));
    }
    for(;j<n;++j)dst[j]-=factor*src[j];
}
#endif

// Separate multiply and subtract preserve the scalar elimination arithmetic.
#if defined(EXPLODEV_BASELINE_NEON) && defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
inline void subtract_scaled(double* Z_RESTRICT dst,const double* Z_RESTRICT src,int n,double factor){
#if defined(EXPLODEV_BASELINE_NEON) && defined(__clang__)
#pragma clang fp contract(off)
#endif
#ifdef EXPLODEV_RUNTIME_AVX
    static const bool avx=__builtin_cpu_supports("avx");
    if(n>=12 && avx){subtract_scaled_avx(dst,src,n,factor);return;}
#endif
    int j=0;
#ifdef EXPLODEV_BASELINE_NEON
    const auto coefficient=vdupq_n_f64(factor);
    for(;j+1<n;j+=2)
        vst1q_f64(dst+j,vsubq_f64(vld1q_f64(dst+j),vmulq_f64(coefficient,vld1q_f64(src+j))));
#endif
    for(;j<n;++j)dst[j]-=factor*src[j];
}
#undef Z_RESTRICT
#undef EXPLODEV_RUNTIME_AVX
#undef EXPLODEV_BASELINE_NEON
}
