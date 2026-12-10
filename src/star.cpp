#include "numerics/bcyclic.hpp"
#include "numerics/mesh_planner.hpp"
#include "numerics/solver_metrics.hpp"
#include "numerics/timestep_control.hpp"
#include "numerics/line_search.hpp"
#include "numerics/structure_state.hpp"
#include "numerics/structure_equations.hpp"
#include "numerics/chemistry.hpp"
#include "numerics/energy_scaling.hpp"
#include "numerics/energy_audit.hpp"
#include "numerics/velocity_equations.hpp"
#include "numerics/mlt_face.hpp"
#include "numerics/legacy_mlt_face.hpp"
#include "numerics/tdc.hpp"
#include "adaptive_numerics.hpp"
#include "mixing_boundaries.hpp"
#include "ms_phase_protection.hpp"
#include "rotation_mixing.hpp"
#include "double_diffusive.hpp"
#include "conv_premix.hpp"
#include "conduction.hpp"
#include "tables.hpp"
#include "star.hpp"
#include "checkpoint.hpp"
#include "age_clock.hpp"
#include "physics.hpp"
#include "banded.hpp"
#include "beta1_precision.hpp"
#include "presets.hpp"
#include "pre_ms.hpp"
#include "timestep.hpp"
#include "mesh_functions.hpp"
#include "beta1f_mesh.hpp"
#include "mesh_plan.hpp"
#include "step_recovery.hpp"
#include "conservative_remap.hpp"
#include "energy_step.hpp"
#include "rc0_solver.hpp"
#include "trust_region.hpp"
#include "interp1d.hpp"
#include "zone_physics_cache.hpp"
#include "thermo_results.hpp"
#include "x_dual.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <chrono>
#include <condition_variable>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <limits>
#include <numeric>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <utility>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <cstdlib>
#include <charconv>
#include <locale>
#if defined(EXPLODEV_HAVE_OPENMP)
#include <omp.h>
#endif
#if defined(__linux__) || defined(__ANDROID__)
#include <sched.h>
#endif
namespace star {
    namespace {
        namespace zp = zone_physics;
        // Use the available logical processors by default. The worker pool is persistent
        // for the lifetime of a model; its workers are shared by copied/remeshed models.
        int worker_count(int requested) {
            if (requested <= 0) {
                const char* value = std::getenv("EXPLODEV_THREADS");
                if (!value || !*value) value = std::getenv("POCKETSTAR_THREADS");
                if (value) {
                    try { requested = std::stoi(value); }
                    catch (const std::exception&) {}
                }
            }
            unsigned available=std::max(1u,std::thread::hardware_concurrency());
#if defined(__linux__) || defined(__ANDROID__)
            cpu_set_t mask;
            if(sched_getaffinity(0,sizeof(mask),&mask)==0 && CPU_COUNT(&mask)>0)
                available=static_cast<unsigned>(CPU_COUNT(&mask));
#endif
            const int limit=static_cast<int>(std::min(64u,available));
            return requested<=0?limit:std::clamp(requested,1,limit);
        }

        class ParallelExecutor {
            std::vector<std::thread> workers_;
            std::mutex mutex_;
            std::condition_variable wake_, done_;
            std::atomic<int> next_{ 0 };
            std::atomic<bool> failed_{ false };
            int end_ = 0;
            int grain_ = 1;
            std::size_t generation_ = 0;
            int active_ = 0;
            bool stopping_ = false;
            std::function<void(int)> task_;
            std::exception_ptr error_;
            TableHandle tables_;
            using Clock=std::chrono::steady_clock;
            struct alignas(64) WorkerProfile {double seconds=0.;std::atomic<double> wait_seconds{0.};std::uint64_t jobs=0;};
            std::array<WorkerProfile,64> load_{};
            const bool measure_load_;
            double joining_seconds_=0.;
            int requested_ = 1;
            bool openmp_ = false;
            // Static contiguous home ranges with bounded work stealing; the
            // cache line isolation avoids contending for a single global ticket.
            struct alignas(64) HomeRange {std::atomic<int> next{0};int end=0;};
            std::array<HomeRange,64> home_{};
            bool affinity_schedule_=true;
#if defined(EXPLODEV_HAVE_OPENMP)
            int team_size_ = 1;
            bool session_active_ = false;
            bool session_stop_ = false;
            enum class OmpSchedule { adaptive, dynamic, guided, fixed };
            OmpSchedule omp_schedule_=OmpSchedule::adaptive;
            bool omp_heavy_=false;
            // All participants encounter the same orphaned barrier in order.
            static void dispatch_barrier() {
                #pragma omp barrier
            }
            void omp_block(int block) noexcept {
                if (failed_.load(std::memory_order_acquire)) return;
                try {
                    const int begin=block*grain_;
                    if(measure_load_)load_[omp_get_thread_num()].jobs+=std::min(end_,begin+grain_)-begin;
                    for(int i=begin;i<std::min(end_,begin+grain_);++i) task_(i);
                } catch (...) {
                    bool expected=false;
                    if(failed_.compare_exchange_strong(expected,true,std::memory_order_acq_rel))
                        error_=std::current_exception();
                }
            }
            void omp_batch() noexcept {
                const int blocks = (end_+grain_-1)/grain_;
                const auto begin=measure_load_?Clock::now():Clock::time_point{};
                // Cheap loops have stable contiguous ownership, while expensive
                // EOS/network/Jacobian loops use load-balanced scheduling.
                if(omp_schedule_==OmpSchedule::fixed ||
                   (omp_schedule_==OmpSchedule::adaptive && !omp_heavy_)) {
                    // The team is already persistent. Assign contiguous
                    // cheap blocks directly and avoid invoking a scheduler.
                    const int worker=omp_get_thread_num();
                    const int first=blocks*worker/team_size_;
                    const int last=blocks*(worker+1)/team_size_;
                    for(int block=first;block<last;++block)omp_block(block);
                } else if(omp_schedule_==OmpSchedule::guided || omp_schedule_==OmpSchedule::adaptive) {
                    #pragma omp for schedule(guided,1) nowait
                    for(int block=0;block<blocks;++block) omp_block(block);
                } else {
                    #pragma omp for schedule(dynamic,1) nowait
                    for(int block=0;block<blocks;++block) omp_block(block);
                }
                const auto before_barrier=measure_load_?Clock::now():Clock::time_point{};
                if(measure_load_)
                    load_[omp_get_thread_num()].seconds+=std::chrono::duration<double>(before_barrier-begin).count();
                dispatch_barrier();
                if(measure_load_){
                    auto& wait=load_[omp_get_thread_num()].wait_seconds;
                    wait.store(wait.load(std::memory_order_relaxed)+
                        std::chrono::duration<double>(Clock::now()-before_barrier).count(),std::memory_order_relaxed);
                }
            }
            void omp_worker() noexcept {
                attach_tables(tables_);
                for(;;) {
                    dispatch_barrier();
                    if(session_stop_) break;
                    omp_batch();
                }
                // Runtime workers can outlive the model. Release Full table TLS.
                attach_tables(TableHandle{});
            }
#endif

            void execute(int id) noexcept {
                const auto start=measure_load_?Clock::now():Clock::time_point{};
                auto run_block=[&](int begin){
                    if(measure_load_)load_[id].jobs+=std::min(end_,begin+grain_)-begin;
                    try {for(int i=begin;i<std::min(end_,begin+grain_);++i) task_(i);}
                    catch (...) {
                        bool expected = false;
                        if (failed_.compare_exchange_strong(expected, true, std::memory_order_acq_rel)) {
                            std::lock_guard<std::mutex> lock(mutex_);
                            error_ = std::current_exception();
                        }
                    }
                };
                if(affinity_schedule_){
                    // Visit each queue once. There are no producers or new work
                    // after publish, so an exhausted queue need not be polled.
                    const int team=thread_count();
                    for(int offset=0;offset<team;++offset){
                        auto& h=home_[(id+offset)%team];
                        while(!failed_.load(std::memory_order_acquire)){
                            const int block=h.next.fetch_add(1,std::memory_order_relaxed);
                            if(block>=h.end)break;
                            run_block(block*grain_);
                        }
                    }
                }else while(!failed_.load(std::memory_order_acquire)){
                    const int begin=next_.fetch_add(grain_,std::memory_order_relaxed);
                    if(begin>=end_)break;run_block(begin);
                }
                if(measure_load_)load_[id].seconds+=std::chrono::duration<double>(Clock::now()-start).count();
            }

            void worker_loop(int id) noexcept {
                if (tables_) {
                    try { attach_tables(tables_); }
                    catch (...) {}
                }
                std::size_t seen = 0;
                for (;;) {
                    {
                        std::unique_lock<std::mutex> lock(mutex_);
                        wake_.wait(lock, [&] {return stopping_ || generation_ != seen; });
                        if (stopping_)return;
                        seen = generation_;
                    }
                    execute(id);
                    {
                        std::lock_guard<std::mutex> lock(mutex_);
                        if (--active_ == 0)done_.notify_one();
                    }
                }
            }

        public:
            explicit ParallelExecutor(int total_threads,bool profile=false)
                : tables_(share_tables()),measure_load_(profile||std::getenv("EXPLODEV_W_PROFILE")!=nullptr) {
                total_threads = std::clamp(total_threads, 1, 64);
                requested_=total_threads;
                const char* value=std::getenv("EXPLODEV_PARALLEL_BACKEND");
                const std::string backend=value&&*value?value:"auto";
                if(backend!="auto"&&backend!="openmp"&&backend!="thread")
                    throw std::invalid_argument("EXPLODEV_PARALLEL_BACKEND must be auto, openmp or thread");
#if defined(EXPLODEV_HAVE_OPENMP)
                if(omp_in_parallel()) { requested_=1; return; }
                openmp_=backend=="openmp"; // Stage10Z: measured thread backend is default; OpenMP remains selectable
                if(openmp_) {
                    const char* env=std::getenv("EXPLODEV_OMP_SCHEDULE");
                    const std::string schedule=env&&*env?env:"adaptive";
                    if(schedule=="adaptive") omp_schedule_=OmpSchedule::adaptive;
                    else if(schedule=="dynamic") omp_schedule_=OmpSchedule::dynamic;
                    else if(schedule=="guided") omp_schedule_=OmpSchedule::guided;
                    else if(schedule=="static") omp_schedule_=OmpSchedule::fixed;
                    else throw std::invalid_argument("EXPLODEV_OMP_SCHEDULE must be adaptive, dynamic, guided or static");
                }
#else
                if(backend=="openmp") throw std::runtime_error("OpenMP backend not built");
#endif
                if(openmp_) return;
                if(const char* v=std::getenv("EXPLODEV_THREAD_SCHEDULE")){
                    const std::string mode=v;
                    if(mode=="affinity")affinity_schedule_=true;
                    else if(mode=="dynamic")affinity_schedule_=false;
                    else throw std::invalid_argument("EXPLODEV_THREAD_SCHEDULE must be dynamic or affinity");
                }
                try { workers_.reserve(static_cast<std::size_t>(total_threads - 1)); }
                catch (const std::bad_alloc&) { return; }
                for (int i = 1; i < total_threads; i++) {
                    try { workers_.emplace_back([this,i] {worker_loop(i); }); }
                    catch (const std::system_error&) { break; }
                    catch (const std::bad_alloc&) { break; }
                }
            }

            ParallelExecutor(const ParallelExecutor&) = delete;
            ParallelExecutor& operator=(const ParallelExecutor&) = delete;

            ~ParallelExecutor() {
                {
                    std::lock_guard<std::mutex> lock(mutex_);
                    stopping_ = true;
                }
                wake_.notify_all();
                for (auto& worker : workers_)if (worker.joinable())worker.join();
            }

            int thread_count()const noexcept {
#if defined(EXPLODEV_HAVE_OPENMP)
                if(openmp_) return team_size_;
#endif
                return static_cast<int>(workers_.size()) + 1;
            }
            void profile(std::ostream& out)const{
                out<<"@workers join_seconds="<<joining_seconds_;
                for(int i=0;i<thread_count();++i)
                    out<<" worker_"<<i<<"="<<load_[i].seconds<<"/"<<load_[i].jobs<<"/"<<load_[i].wait_seconds.load(std::memory_order_relaxed);
                out<<'\n';
            }
            const char* backend_name()const noexcept { return openmp_?"openmp":"thread"; }

            const char* schedule_name() const noexcept {
#if defined(EXPLODEV_HAVE_OPENMP)
                if(openmp_) switch(omp_schedule_) {
                    case OmpSchedule::adaptive:return "adaptive";
                    case OmpSchedule::guided:return "guided";
                    case OmpSchedule::fixed:return "static";
                    default:return "dynamic";
                }
#endif
                return affinity_schedule_?"affinity":"dynamic";
            }
            // The primary remains the invoking thread, including JNI callbacks.
            template<class F>
            Result session(F&& fn) {
#if defined(EXPLODEV_HAVE_OPENMP)
                if(openmp_ && requested_>1) {
                    Result result;
                    std::exception_ptr error;
                    session_stop_=false;
                    #pragma omp parallel num_threads(requested_)
                    {
                        if(omp_get_thread_num()==0) {
                            team_size_=omp_get_num_threads();
                            session_active_=true;
                            try { result=fn(); } catch (...) { error=std::current_exception(); }
                            session_active_=false;
                            session_stop_=true;
                            dispatch_barrier();
                        } else {
                            omp_worker();
                        }
                    }
                    if(error) std::rethrow_exception(error);
                    return result;
                }
#endif
                return fn();
            }

            template<class F>
            void for_each(int count, F&& fn, bool heavy=false, bool force=false) {
                if (count <= 0)return;
                // Avoid synchronization overhead for tiny meshes. Larger zone loops
                // are distributed dynamically, so expensive EOS zones do not leave
                // static partitions idle.
                if (thread_count()==1 || count==1 || (!force && count < (heavy ? std::max(4,thread_count()) : std::max(32,thread_count()*4)))) {
                    for (int i = 0; i < count; i++)fn(i);
                    return;
                }
#if defined(EXPLODEV_HAVE_OPENMP)
                if(openmp_) {
                    if(!session_active_) throw std::logic_error("OpenMP batch outside model session");
                    task_=std::forward<F>(fn);
                    end_=count;
                    omp_heavy_=heavy;
                    grain_=std::clamp(count/(thread_count()*(heavy?8:4)),1,heavy?8:32);
                    error_=nullptr;
                    failed_.store(false,std::memory_order_relaxed);
                    dispatch_barrier();
                    omp_batch();
                    auto error=error_;
                    task_={};
                    if(error) std::rethrow_exception(error);
                    return;
                }
#endif
                {
                    std::lock_guard<std::mutex> lock(mutex_);
                    task_ = std::forward<F>(fn);
                    end_ = count;
                    // Small contiguous batches amortize atomic dispatch and retain
                    // nearby table/cache locality; dynamic claiming balances big/LITTLE.
                    grain_ = std::clamp(count/(thread_count()*(heavy?8:4)),1,heavy?8:32);
                    next_.store(0, std::memory_order_relaxed);
                    if(affinity_schedule_){const int blocks=(count+grain_-1)/grain_,team=thread_count();
                        for(int i=0;i<team;++i){home_[i].next.store(blocks*i/team,std::memory_order_relaxed);home_[i].end=blocks*(i+1)/team;}
                    }
                    failed_.store(false, std::memory_order_release);
                    error_ = nullptr;
                    active_ = static_cast<int>(workers_.size());
                    ++generation_;
                }
                wake_.notify_all();
                execute(0);
                std::exception_ptr error;
                {
                    std::unique_lock<std::mutex> lock(mutex_);
                    const auto start=measure_load_?Clock::now():Clock::time_point{};
                    done_.wait(lock, [&] {return active_ == 0; });
                    if(measure_load_)joining_seconds_+=std::chrono::duration<double>(Clock::now()-start).count();
                    error = error_;
                    task_ = {};
                }
                if (error)std::rethrow_exception(error);
            }
        };
        std::string residual_string(double v) { std::ostringstream o; o << std::scientific << v; return o.str(); }
        
        bool experimental_enabled(const char* name) {
            const char* p = std::getenv(name);
            return p && std::string(p) == "1";
        }

        constexpr bool iterate_mixing() { return true; }

        const std::string& grav_mode() {
            static const std::string mode = [] {
                const char* p =
                    std::getenv("EXPLODEV_GRAV_MODE");
                std::string m = p ? p : "dedt";
                if (m != "dedt" && m != "local"
                    && m != "thermal")
                    throw std::invalid_argument(
                        "Invalid EXPLODEV_GRAV_MODE");
                return m;
            }();
            return mode;
        }

        using Row = std::array<double, 4>;
        
        using Grid = std::vector<Row>;
        struct Cell { double r, l, t, rho, p, u, ne, kap, ad, grad, radgrad, cp, dPdrho, dPdT, maxwell_defect;
            double ln_temperature=0.,ln_density=0.,ln_radius=0.,ln_temperature_low=0.,cv=0.,radial_v=0.; };
        struct Block { double a[4][4]{}, b[4][4]{}, c[4][4]{}; };
        // Equidistribute a dimensionless mesh coordinate on the integrated PMS profile.
        std::vector<double> initial_mesh(const PMSSeed& seed, double delta) {
            std::vector<double> q{ 0 }, monitor{ 0 };
            double total = seed.points.back().m;
            auto prev = seed.points.front();
            for (const auto& pt : seed.points) {
                double mass_fraction = pt.m / total, last = q.back();
                if (mass_fraction <= last)continue;
                // Refine in mass, temperature, density and outer-envelope mass decades.
                double weight = std::max({ (mass_fraction - last) / .014,
                    std::abs(std::log(pt.t / prev.t)) / .08,
                    std::abs(std::log(pt.rho / prev.rho)) / .18,
                    std::log((1 - last + 1e-12) / (1 - mass_fraction + 1e-12)) / .22 });
                q.push_back(mass_fraction);
                monitor.push_back(monitor.back() + weight);
                prev = pt;
            }
            int count = static_cast<int>(std::ceil(monitor.back() / delta));
            if (count < 2 || count>4096)throw std::runtime_error("initial mesh outside supported size; adjust mesh_delta_coeff");
            std::vector<double> faces;
            for (int i = 1; i < count; i++) {
                double target = monitor.back() * i / count;
                auto hi = std::lower_bound(monitor.begin() + 1, monitor.end(), target) - monitor.begin();
                double f = (target - monitor[hi - 1]) / (monitor[hi] - monitor[hi - 1]);
                // Integrate the envelope monitor analytically between shooting points.
                double left = 1 - q[hi - 1] + 1e-12, right = 1 - q[hi] + 1e-12;
                faces.push_back(q[hi - 1] - left * std::expm1(f * std::log(right / left)));
            }
            faces.push_back(1);
            return faces;
        }
        void checkpoint_config(checkpoint::Codec& c,Config& v){
            // EXMODEL1 retains its layout. Saved controller settings are consumed
            // into scratch storage on import; the caller's controls stay active.
            Config historical;
            auto& controls=c.reading?historical:v;
            c(v.mass,v.z,v.rotation,v.alpha,v.central_temperature,
              controls.mesh_delta_coeff,controls.max_dt,controls.step_safety,controls.max_growth,
              v.initial_helium,controls.timestep_policy);
            auto& m=controls.mesh;
            c(m.mesh_delta_coeff_for_highT,m.logT_max_for_standard_mesh_delta_coeff,
              m.logT_min_for_highT_mesh_delta_coeff,m.P_function_weight,m.T_function1_weight,
              m.He4_function_weight,m.He4_function_param,m.mesh_dlog_eps_min_for_extra,
              m.mesh_dlog_eps_dlogP_full_off,m.mesh_dlog_eps_dlogP_full_on,m.mesh_dlog_eps_dlogP_extra,
              m.mesh_delta_coeff_factor_smooth_iters,m.max_allowed_nz,m.max_dq,m.min_dq_for_split,
              m.max_center_cell_dq,m.max_surface_cell_dq,m.mesh_max_allowed_ratio,m.max_delta_x_for_merge);
            c(controls.mix.thermohaline,controls.mix.do_conv_premix,controls.mix.alpha_semiconvection,controls.mix.thermohaline_coeff,
              controls.solver.use_gold_tolerances,controls.solver.convergence_ignore_equL_residuals,controls.solver.hydro_mode);
            bool custom=v.custom_star.has_value();c(custom);
            if(custom){if(c.reading)v.custom_star.emplace();auto& a=*v.custom_star;c(a.mass,a.rotation,a.fractions,a.approximate);validate_custom_star(a);}else if(c.reading)v.custom_star.reset();
        }
        void checkpoint_debug_controls(checkpoint::Codec& c,Config& config){
            // Keep the historical wire tag for EXMODEL1 compatibility.
            std::string tag="PREBETA2A_CONTROLS";
            c(tag);
            checkpoint::require(tag=="PREBETA2A_CONTROLS","Unknown EXMODEL controls extension");
            Config historical;
            auto& controls=c.reading?historical:config;
            auto& m=controls.mesh;
            c(m.x_sensitivity,m.eps_sensitivity,m.d_sensitivity,m.boundary_sensitivity,
              m.h_power_fraction,m.h_front_cells,m.h_depletion_abs,m.h_depletion_rel,m.h_lte,
              controls.varcontrol_target);
        }
        void checkpoint_result(checkpoint::Codec& c,Result& r){c(r.summary,r.history,r.profile,r.kipp,r.stop);}
        enum class RetryCause { newton, mixing, physical, temporal };
        struct StepFailure : std::runtime_error {
            RetryCause cause;
            double ratio;
            double thermal_face, spatial_face;
            bool energy_audit_limited;
            StepFailure(RetryCause why,std::string message,double error=0.,double face=-1.,
                        double spatial=-1.,bool energy_limited=false)
                :std::runtime_error(std::move(message)),cause(why),ratio(error),thermal_face(face),
                 spatial_face(spatial),energy_audit_limited(energy_limited){}
        };

        // The EOS exposes free electron density, but not eta. Evaluate the ideal
        // relativistic Fermi gas density at the adopted threshold to classify a zone
        // without inverting the Fermi integral or changing the EOS itself.
        bool degeneracy_requires_temperature_remap(double ne,double temperature) {
            if(!(ne>0.&&temperature>0.&&std::isfinite(ne)&&std::isfinite(temperature)))return false;
            constexpr double eta_limit=-1e-6;
            constexpr double momentum_scale=me*c/h;
            const double theta=kb*temperature/(me*c*c);
            const double coefficient=8*pi*momentum_scale*momentum_scale*momentum_scale*
                theta*std::sqrt(theta);
            // 0.9 is a lower bound on the nonrelativistic dimensionless integral.
            if(ne<.9*coefficient)return false;
            // Integrate in sqrt(kinetic energy / kT) to remove the endpoint root.
            constexpr int intervals=96;
            constexpr double step=7./intervals;
            double sum=0.;
            for(int i=1;i<=intervals;++i){
                const double x=(i*step)*(i*step);
                const double relativistic=theta*x;
                const double integrand=2*x*std::sqrt(2.+relativistic)*(1.+relativistic)/
                    (1.+std::exp(x-eta_limit));
                sum+=(i==intervals?1:i%2?4:2)*integrand;
            }
            return ne>=coefficient*(step/3.)*sum;
        }

        struct Model {
            int newton_iterations = 0; double newton_residual = 0; std::string newton_failure;
            double gold_selected_max=0.,gold_selected_mean=0.,equL_residual=0.,kinetic_remap_rel=0.;
            bool gold_relaxed=false,v_flag=false,kinetic_before=false,velocity_valid=false;
            double inertia_seed_weight=1.;
            std::vector<unsigned char> ledoux_retry_faces;
            rc0::HydroMetrics hydro_metrics;
            int hydro_quiet_steps=0,hydro_switches=0;
            double hydro_quiet_time=0.,velocity_interval=0.;
            double hydro_acceleration_span=0.;
            std::vector<double> velocity,velocity_start;
            // Frozen start-of-step face velocity and accepted endpoint history.
            std::vector<double> tdc_vc,tdc_vc_start;
            int tdc_const_mass_index=-1;
            bool tdc_step=false;
            double tdc_scale_floor=1.;
            bool velocity_time_centered=false,velocity_is_u=false;
            int trial_generation=0;
            int n, remesh_rejected = 0, remesh_accepted = 0; double mass, dt = 0, age = 0, mdot = 0, mlt_boost = 0, initial_heat = 0, shooting_tc = 0, initial_tc = 0, initial_radius = 0, initial_lum = 0; Config cfg;
            double mlt_alpha;
            std::shared_ptr<ParallelExecutor> executor;
            // Model checkpoints copy physical state. This workspace is scratch
            // shared with the checkpoint, just like the serially dispatched executor.
            std::shared_ptr<zp::Workspace> physics;
            double nuclear_drop = 0;
            double shell_drop_ratio=0.; // scratch, recomputed each solve; EXMODEL1 unchanged
            bool prefer_energy_increment=false;
            std::vector<unsigned char> dedt_increments;
            std::vector<double> energy_temperature_low;
            std::vector<double> energy_residual_factor;
            double thermal_mesh_q=-1.,thermal_mesh_halfwidth=0.;
            int thermal_mesh_hold=0;
            bool envelope_plan_trial=false;
            bool scheduled_gold2=false;
            int trial_retries=0;
            bool gold2_active() const {return cfg.solver.use_gold2_tolerances||scheduled_gold2;}
            // A step-start, immutable discretization weight for established core He burning.
            // Not a physical mixing/transport coefficient; never serialized.
            int coupling_iterations = 0, peak_newton_iterations = 0;
            int total_newton_iterations=0, jacobian_builds=0, residual_evaluations=0;
            bool predictor_used = false;
            double coupling_residual = -1.;
            double energy_balance_abs = 0.;
            double energy_balance_rel = -1.;
            double dedt_error_rel = -1., dedt_delta_energy=0., dedt_surface_work=0.;
            double dedt_error_total_norm=0.;
            std::vector<std::array<double,NPOWER>> step_start_power;
            double abundance_balance = -1.;
            double remap_u_error=0.,remap_x_error=0.,remap_thermal_shift=0.;
            double wind_remap_u_error=0.,wind_remap_x_error=0.,wind_remap_thermal_shift=0.;
            double wind_removed_u=0.,wind_removed_mass=0.,wind_removed_binding=0.,wind_remap_binding_delta=0.;
            double local_energy_l1=0.,grav_mechanical_l1=0.,remap_binding_delta=0.,mix_flux_error=-1.;
            std::vector<Mix> solved_flux;
            int nuclear_limit_zone=-1,nuclear_limit_isotope=-1;
            double max_diffusion_stiffness=0., abundance_residual=-1., flux_residual=-1., raw_nuclear_drop=0.;
            static constexpr bool legacy_solver = false;
            std::vector<double> dm, m, pp, cn, he, heavy, D, omega, nu, ledoux, ledoux_face, remapped_heat, eps_neu;
            std::vector<std::array<double, NPOWER>> power_channels;
            std::vector<int> mix_types;
            // Topology edits may force radiative heat transport at the outer face
            // of a zone. Rebuilt by mixing(), copied for in-memory rollback.
            std::vector<unsigned char> radiative_faces;
            bool force_radiative(int i) const {
                return radiative_faces.size()==static_cast<size_t>(n)&&radiative_faces[i];
            }
            // The previous accepted step's start topology, on the current mesh.
            // Run-local state. A restored model builds fresh history in one step.
            std::vector<unsigned char> former_convection;
            int mix_singletons=0,mix_gaps=0,mix_reconstructed=0,mix_fuel_barriers=0;
            // -1: waiting for hydrogen ZAMS; 1..10: accepted spin-up steps.
            // Old imported models default to completed, preserving their rotation.
            int rotation_ramp_steps=rotation_mixing::zams_ramp_length;
            // Decaying chemical transport from previously convective cells.
            std::vector<double> convection_memory;

            Grid x, seed_residual;
            double seed_fraction = 0;
            std::vector<Cell> old, now;
            
            std::vector<Mix> y;
            std::vector<Mix> old_mix;
            double mixing_iteration_error = -1.;
            int premix_cells=0,premix_trials=0;bool premix_limited=false;
            int neutrality_cells=0,neutrality_trials=0; bool neutrality_limited=false,neutrality_flash_skip=false;
        
            explicit Model(int zones, double ms, Config config) :n(zones), mass(ms* Ms), cfg(config), mlt_alpha(config.alpha),
                executor(std::make_shared<ParallelExecutor>(config.threads,config.solver.retry_profile)),
                physics(std::make_shared<zp::Workspace>()),
                dm(n), m(n), pp(n), cn(n), he(n), heavy(n), D(n), omega(n), nu(n), ledoux(n), ledoux_face(n), eps_neu(n), power_channels(n), mix_types(n),
                x(n), old(n), now(n), y(n, config.custom_star ? config.custom_star->molar() : initial(config.z, config.initial_helium)) {
                velocity.assign(n,0.);velocity_start.assign(n,0.);
                bind_physics();
            }
            void update_mlt_alpha(double surface_radius) {
                if (!cfg.gravity_dependent_mlt) return;
                if (!(std::isfinite(surface_radius) && surface_radius > 0. &&
                      std::isfinite(mass) && mass > 0.))
                    throw std::runtime_error("Invalid surface gravity for MLT");
                mlt_alpha=gravity_mlt_alpha(std::log10(G*mass/(surface_radius*surface_radius)));
            }
            void checkpoint_state(checkpoint::Codec& c){
                c(newton_iterations,newton_residual,newton_failure,gold_selected_max,gold_selected_mean,equL_residual,kinetic_remap_rel,gold_relaxed,v_flag,kinetic_before,velocity_valid,hydro_quiet_steps,hydro_switches,hydro_quiet_time,velocity_interval,remesh_rejected,remesh_accepted,mass,dt,age,mdot,mlt_boost,initial_heat,shooting_tc,initial_tc,initial_radius,initial_lum,nuclear_drop,coupling_iterations,peak_newton_iterations,total_newton_iterations,jacobian_builds,residual_evaluations,predictor_used,coupling_residual,energy_balance_abs,energy_balance_rel,dedt_error_rel,dedt_delta_energy,dedt_surface_work,abundance_balance,remap_u_error,remap_x_error,remap_thermal_shift,wind_remap_u_error,wind_remap_x_error,wind_remap_thermal_shift,wind_removed_u,wind_removed_mass,wind_removed_binding,wind_remap_binding_delta,local_energy_l1,grav_mechanical_l1,remap_binding_delta,mix_flux_error,nuclear_limit_zone,nuclear_limit_isotope,max_diffusion_stiffness,abundance_residual,flux_residual,raw_nuclear_drop,seed_fraction,mixing_iteration_error,premix_cells,premix_trials,premix_limited);
                c(hydro_metrics.inertia,hydro_metrics.mach,hydro_metrics.heat_ratio,hydro_metrics.kinetic_ratio,hydro_metrics.pair_inertia,hydro_metrics.pair_mach,hydro_metrics.valid);
                c(velocity,velocity_start,solved_flux,dm,m,pp,cn,he,heavy,D,omega,nu,ledoux,ledoux_face,remapped_heat,eps_neu,power_channels,mix_types,x,seed_residual,y,old_mix);
                for(auto* cells:{&old,&now}){uint64_t size=cells->size();c(size);checkpoint::require(size==static_cast<uint64_t>(n));for(auto& z:*cells)c(z.r,z.l,z.t,z.rho,z.p,z.u,z.ne,z.kap,z.ad,z.grad,z.radgrad,z.cp,z.dPdrho,z.dPdT,z.maxwell_defect);}
                if(c.reading){
                    checkpoint::require(std::isfinite(mass)&&mass>0&&std::isfinite(age)&&age>=0&&std::isfinite(dt)&&dt>=0&&seed_fraction==0,"Invalid checkpoint model state");
                    checkpoint::require(velocity.size()==static_cast<size_t>(n));
                    checkpoint::require(velocity_start.size()==static_cast<size_t>(n));
                    checkpoint::require(dm.size()==static_cast<size_t>(n));
                    checkpoint::require(m.size()==static_cast<size_t>(n));
                    checkpoint::require(pp.size()==static_cast<size_t>(n));
                    checkpoint::require(cn.size()==static_cast<size_t>(n));
                    checkpoint::require(he.size()==static_cast<size_t>(n));
                    checkpoint::require(heavy.size()==static_cast<size_t>(n));
                    checkpoint::require(D.size()==static_cast<size_t>(n));
                    checkpoint::require(omega.size()==static_cast<size_t>(n));
                    checkpoint::require(nu.size()==static_cast<size_t>(n));
                    checkpoint::require(ledoux.size()==static_cast<size_t>(n));
                    checkpoint::require(ledoux_face.size()==static_cast<size_t>(n));
                    checkpoint::require(eps_neu.size()==static_cast<size_t>(n));
                    checkpoint::require(power_channels.size()==static_cast<size_t>(n));
                    checkpoint::require(mix_types.size()==static_cast<size_t>(n));
                    checkpoint::require(x.size()==static_cast<size_t>(n));
                    checkpoint::require(y.size()==static_cast<size_t>(n));
                    checkpoint::require(solved_flux.empty()||solved_flux.size()==static_cast<size_t>(n));
                    checkpoint::require(remapped_heat.empty()||remapped_heat.size()==static_cast<size_t>(n));
                    checkpoint::require(old_mix.empty()||old_mix.size()==static_cast<size_t>(n));
                    checkpoint::require(seed_residual.empty());
                    for(int i=0;i<n;++i){
                        checkpoint::require(std::isfinite(dm[i])&&dm[i]>0&&std::isfinite(m[i])&&m[i]>(i?m[i-1]:0));
                        for(double v:x[i])checkpoint::require(std::isfinite(v));
                        double sum=0;for(int j=0;j<NISO;++j){checkpoint::require(std::isfinite(y[i][j])&&y[i][j]>=0);sum+=A[j]*y[i][j];}checkpoint::require(std::abs(sum-1)<1e-5);
                        for(const auto* z:{&old[i],&now[i]})checkpoint::require(std::isfinite(z->r)&&z->r>0&&std::isfinite(z->t)&&z->t>0&&std::isfinite(z->rho)&&z->rho>0&&std::isfinite(z->p)&&z->p>0);
                    }
                    checkpoint::require(std::abs(m.back()/mass-1)<1e-8);
                }
            }
            void bind_physics() {
                physics->bind(n, table_generation(), opacity_generation());
            }
            zp::Microphysics& cached_micro(int i, double rho, double t, const Mix& mix, bool trial=false)const {
                auto& zone=physics->zones[i];
                const auto inputs=zp::thermal_key(rho,t,mix);
                if(zone.current.eos_result.find(inputs))return zone.current;
                if(!trial&&zone.trial.eos_result.find(inputs)){
                    std::swap(zone.current,zone.trial);
                    return zone.current;
                }
                auto& slot=trial ? zone.trial : zone.current;
                slot.thermo(inputs,rho,t,mix);
                return slot;
            }
            const NeutrinoLosses& cached_cooling(int i,double rho,double t,const Mix& mix,bool trial=false)const {
                auto& zone=physics->zones[i];
                const auto inputs=zp::thermal_key(rho,t,mix);
                return zp::reuse_or_get(zone.rates.cooling,
                    trial ? zone.trial_rates.cooling : zone.rates.cooling,inputs,
                    [&]{return neutrino_components(rho,t,mix);});
            }
            Cell cell(int i, const Row& z, const Cell* fixed_therm = nullptr,
                      const Mix* composition = nullptr, bool trial=false, bool defer_center_mlt=false)const {
                double r = Rs * std::exp(z[0]), l = z[1] * Ls, t = std::exp(z[2]), rho = std::exp(z[3]);
                Gas gas{}; double kap;
                if (fixed_therm) {
                    gas.p = fixed_therm->p; gas.u = fixed_therm->u; gas.ne = fixed_therm->ne;
                    gas.ad = fixed_therm->ad;
                    gas.cp = fixed_therm->cp; gas.cv = fixed_therm->cv;
                    gas.dPdrho = fixed_therm->dPdrho;
                    gas.dPdT = fixed_therm->dPdT;
                    gas.maxwell_defect = fixed_therm->maxwell_defect;
                    kap = fixed_therm->kap;
                }
                else {
                    const Mix& mix=composition ? *composition : y[i];
                    auto& micro=cached_micro(i,rho,t,mix,trial);
                    gas=micro.eos_result.value;
                    kap=micro.opacity_for_thermo(physics->opacity_revision,rho,t,gas,mix);
                }
                auto& zone=physics->zones[i];
                auto& transport=trial ? zone.trial_center : zone.center;
                const double grad=zp::reuse_or_get(zone.center.radiative,transport.radiative,
                    std::array{kap,l,gas.p,m[i],t},
                    [&]{return 3 * kap * l * gas.p / (16 * pi * rad * c * G * m[i] * std::pow(t, 4));});
                double actual = grad;
                if (!force_radiative(i)&&grad > gas.ad + ledoux[i]) {
                    double g = G * m[i] / (r * r);
                    const auto inputs=std::array{grad,gas.p,gas.ad,gas.cp,gas.dPdrho,gas.dPdT,rho,t,kap,g,r,mlt_alpha,ledoux[i]};
                    if(defer_center_mlt){
                        // `grad` is a placeholder only in the coupled residual's
                        // private working state. The outer mixing loop consumes
                        // radgrad and refreshes the real grad before acceptance.
                        // Do not publish the validation-only result in the cache.
                        if(!zone.center.mlt.find(inputs)&&!transport.mlt.find(inputs))
                            (void)cox_mlt(grad,gas,rho,t,kap,g,r,mlt_alpha,ledoux[i],true);
                    }else{
                        actual=zp::reuse_or_get(zone.center.mlt,transport.mlt,inputs,
                            [&]{return cox_mlt(grad,gas,rho,t,kap,g,r,mlt_alpha,ledoux[i]);}).grad;
                        if (mlt_boost>0. && actual - gas.ad > cfg.solver.gradt_excess_f1) {
                            const double weight=gradT_boost_weight(i,t);
                            if(weight>0.)actual = gas.ad + (actual - gas.ad) * (1 - weight*mlt_boost * (1 - cfg.solver.gradt_excess_f2));
                        }
                    }
                }
                return {
                    r,l,t,rho,gas.p,gas.u,gas.ne,kap,
                    gas.ad,actual,grad,gas.cp,
                    gas.dPdrho,gas.dPdT,gas.maxwell_defect,z[2],z[3],z[0],
                    energy_temperature_low.empty()?0.:energy_temperature_low[i],gas.cv, v_flag&&velocity.size()==size_t(n)?velocity[i]:0.
                };
            }
            void prepare() {
                bind_physics();
                executor->for_each(n, [&](int i) {now[i] = cell(i, x[i]); },true);
            }

            void prepare_gradient_only(){
                bind_physics();
                executor->for_each(n,[&](int i){
                    const Cell therm=now[i];
                    now[i]=cell(i,x[i],&therm);
                });
            }
            // Conservative hydrostatic dedt on a face-radius / cell-mass mesh.
            // Trapezoidal quadrature of -G*m/r over each cell.  The origin
            // contributes zero (m/r -> 0).  Pressure work is a shared face flux.
            bool precise_displacement(int i) const {
                return i>=0&&!dedt_increments.empty()&&!v_flag&&!kinetic_before&&
                    (dedt_increments[i]||(i+1<n&&dedt_increments[i+1]));
            }
            long double face_displacement(int i,const Cell& current,bool raw)const {
                if(!raw&&precise_displacement(i)){
                    const long double dlnr=static_cast<long double>(current.ln_radius)-old[i].ln_radius;
                    return static_cast<long double>(old[i].r)*std::expm1(dlnr);
                }
                return static_cast<long double>(current.r)-old[i].r;
            }
            template<class S,class C> S centered_eos_pressure(int k,const C& z,bool before=false)const{
                const auto& ctl=cfg.solver.coupled_newton;
                if(before||dt<=0.||!velocity_time_centered||!ctl.include_P_in_velocity_time_centering||
                    std::log10(xad::value(z.t))>ctl.max_logT_for_include_P_and_L_in_velocity_time_centering)return S(z.p);
                return numerics::theta_value(S(z.p),old[k].p,ctl.P_theta_for_velocity_time_centering);
            }
            template<class S,class Access,class GetVelocity,class Derivatives>
            numerics::RiemannFace<S> u_contact_generic(int k,const Access& at,const GetVelocity& vel,const Derivatives& deriv,bool before=false)const{
                if(k<0)return {S(0.),S(0.)};
                const auto a=at(k);
                if(k+1==n)return numerics::surface_u_face(S(vel(k)),centered_eos_pressure<S>(k,a,before));
                const auto b=at(k+1);
                const auto da=deriv(a),db=deriv(b);
                const S gammaL=a.rho*da.first/a.p/(1.-a.ad*a.t*da.second/a.p);
                const S gammaR=b.rho*db.first/b.p/(1.-b.ad*b.t*db.second/b.p);
                const S r(a.r);
                const S dp=-G*m[k]/(4*pi*r*r*r*r);
                return numerics::riemann_face(S(vel(k)),S(vel(k+1)),centered_eos_pressure<S>(k,a,before),centered_eos_pressure<S>(k+1,b,before),S(a.rho),S(b.rho),gammaL,gammaR,dp,dm[k],dm[k+1]);
            }
            template<class Access>
            numerics::RiemannFace<double> u_contact(int k,const Access& at,bool before=false)const{
                return u_contact_generic<double>(k,at,[&](int j){return before?velocity_start[j]:at(j).radial_v;},
                    [](const Cell& z){return std::make_pair(z.dPdrho,z.dPdT);},before);
            }
            template<class S,class C> S u_surface_pressure(const C& a)const{
                const S g=G*mass/(a.r*a.r),area=4*pi*a.r*a.r;
                const S optical=2./3.+.5*a.kap*dm.back()/area;
                return optical*g/a.kap*(1.+(cfg.mass>=12?preset::pextra_factor:1.)*(a.kap/optical)*(a.l/mass)/(6*pi*c*G));
            }
            template<class S,class Access,class Contact>
            S u_momentum_generic(int i,const Access& at,const Contact& contact)const{
                const auto z=at(i);
                const auto a=contact(i),b=contact(i-1);
                const S Ao=numerics::face_area(S(z.r),old[i].r,velocity_time_centered,4*pi);
                const S Ai=i?numerics::face_area(S(at(i-1).r),old[i-1].r,velocity_time_centered,4*pi):S(0.);
                const S Pout=i+1==n?u_surface_pressure<S>(z):a.pressure;
                const S Pin=b.pressure;
                const S Pcell=centered_eos_pressure<S>(i,z);
                const S force=-.5*dm[i]*G*(m[i]*numerics::inverse_radius_squared(S(z.r),old[i].r,velocity_time_centered)+(i?m[i-1]*numerics::inverse_radius_squared(S(at(i-1).r),old[i-1].r,velocity_time_centered):S(0.)));
                const auto& o=old[i];
                const double cs=rc0::sound_speed(o.rho,o.p,o.t,o.dPdrho,o.dPdT,o.ad);
                const auto& drag=cfg.solver.coupled_newton;
                const double q=m[i]/mass;
                double drag_accel=0.;
                if(drag.v_drag_factor>0.){
                    const double frac=q<drag.q_for_v_drag_full_off?0.:q>drag.q_for_v_drag_full_on?1.:
                        (drag.q_for_v_drag_full_on==drag.q_for_v_drag_full_off?0.:
                         (q-drag.q_for_v_drag_full_off)/(drag.q_for_v_drag_full_on-drag.q_for_v_drag_full_off));
                    const double u=xad::value(z.radial_v),rad=xad::value(z.r),f=drag.v_drag_factor*frac;
                    if(f>0.&&u>drag.v_drag)drag_accel=-f*(u-drag.v_drag)*(u-drag.v_drag)/rad;
                    else if(f>0.&&u< -drag.v_drag)drag_accel=f*(u+drag.v_drag)*(u+drag.v_drag)/rad;
                }
                S viscous(0.);
                if(cfg.solver.coupled_newton.tdc.alpha_M>0.&&tdc_allowed(std::min(i,n-2))){
                    const S rcell=.5*(numerics::face_speed(S(z.r),old[i].r,velocity_time_centered)+
                        (i?numerics::face_speed(S(at(i-1).r),old[i-1].r,velocity_time_centered):S(0.)));
                    viscous=4.*pi*(tdc_u_face_stress<S>(i,at)-tdc_u_face_stress<S>(i-1,at))/rcell;
                }
                return numerics::cell_u_momentum(Pin*Ai,Pout*Ao,Pcell*(Ao-Ai),force,viscous,S(0.),S(z.radial_v),velocity_start[i],dt,dm[i],o.u,cs,i+1==n,drag_accel);
            }
            template<class Access>
            double u_momentum(int i,const Access& at)const{
                return u_momentum_generic<double>(i,at,[&](int k){return u_contact(k,at);});
            }
            template<class S,class Access,class Contact>
            S radius_row_generic(int i,const Access& at,const Contact& contact,S dlnR)const{
                const auto z=at(i);const auto& o=old[i];
                const double cs=rc0::sound_speed(o.rho,o.p,o.t,o.dPdrho,o.dPdT,o.ad);
                const auto& ctl=cfg.solver.coupled_newton;
                const double tau=.5*xad::value(z.kap)*dm[i]/(4*pi*xad::value(z.r)*xad::value(z.r));
                const bool zero=numerics::force_zero_v(ctl,m[i]/mass,tau,std::log10(o.t),dt/year);
                if(zero)return S(z.radial_v)/std::max(cs,1.);
                if(!velocity_is_u)return numerics::radius_residual(false,velocity_time_centered,S(z.radial_v),velocity_start[i],dlnR,o.r,dt,cs);
                auto before=[&](int j)->const Cell& {return old[j];};
                return numerics::radius_residual(false,velocity_time_centered,contact(i).velocity,u_contact(i,before,true).velocity,dlnR,o.r,dt,cs);
            }
            template<class Access>
            double radius_row(int i,const Access& at)const{
                return radius_row_generic<double>(i,at,[&](int k){return u_contact(k,at);},at(i).ln_radius-old[i].ln_radius);
            }
            template<class Access>
            long double face_work(int i,const Access& at,bool raw=false)const {
                if(i<0)return 0.;
                auto pressure=[&](const auto& get)->long double {
                    const auto& a=get(i);
                    if(i+1<n){
                        const auto& b=get(i+1);
                        return (static_cast<long double>(dm[i+1])*a.p+static_cast<long double>(dm[i])*b.p)/(dm[i]+dm[i+1]);
                    }
                    return std::max(0.L,static_cast<long double>(a.p)-static_cast<long double>(G)*m[i]*dm[i]/(8.L*pi*std::pow(static_cast<long double>(a.r),4)));
                };
                auto before=[&](int k)->const Cell& {return old[k];};
                if(v_flag&&dt>0.){
                    const auto& ctl=cfg.solver.coupled_newton;
                    const double theta=velocity_time_centered&&ctl.include_P_in_velocity_time_centering&&std::log10(old[i].t)<=ctl.max_logT_for_include_P_and_L_in_velocity_time_centering?ctl.P_theta_for_velocity_time_centering:1.;
                    if(velocity_is_u){
                        const auto f=u_contact(i,at),f0=u_contact(i,before,true);
                        return numerics::face_area((long double)at(i).r,old[i].r,velocity_time_centered,4*pi)*numerics::face_speed((long double)f.velocity,f0.velocity,velocity_time_centered)*(long double)f.pressure;
                    }
                    return numerics::face_area((long double)at(i).r,old[i].r,velocity_time_centered,4*pi)*numerics::face_speed((long double)at(i).radial_v,velocity_start[i],velocity_time_centered)*numerics::theta_value(pressure(at),double(pressure(before)),theta);
                }
                return energy_step::pressure_work_from_displacement(old[i].r,
                    face_displacement(i,at(i),raw),pressure(before),pressure(at),dt);
            }
            void prepare_energy_increments() {
                dedt_increments.clear();
                if(!prefer_energy_increment||grav_mode()!="dedt")return;
                const double surface=std::max(1e-6*Ls,std::abs(old.back().l));
                dedt_increments.resize(n);
                energy_temperature_low.resize(n,0.);
                executor->for_each(n,[&](int i){
                    const auto& z=old[i];
                    const double nuclear=std::abs(pp[i])+std::abs(cn[i])+std::abs(he[i])+
                        std::abs(heavy[i])+std::abs(eps_neu[i]);
                    if (dm[i]*nuclear>.01*surface) return;
                    if (dm[i]*std::abs(z.u)*std::numeric_limits<double>::epsilon()
                        <1e-7*dt*surface) return;
                    std::array<Gas,2+NISO> derivatives{};
                    if(!(z.cv>0.)||!std::isfinite(z.cv))return;
                    dedt_increments[i]=pure_helm_newton_gradient(z.rho,z.t,old_mix[i],derivatives)?1:2;
                },true);
            }
            long double internal_energy_increment(int i,const Cell& z,const Mix& composition)const {
                const auto& start=old[i];
                const long double direct=static_cast<long double>(z.u)-start.u;
                if (dedt_increments.empty()||!dedt_increments[i]) return direct;
                // Recover just the low part of the log-temperature coordinate
                // with the same EOS dU/dT, including on the blended tables.
                // The independent audit still subtracts the original endpoints.
                const long double corrected=direct+static_cast<long double>(z.cv)*z.t*z.ln_temperature_low-
                    static_cast<long double>(start.cv)*start.t*start.ln_temperature_low;
                const long double endpoint_increment=std::isfinite(corrected)?corrected:direct;
                if(dedt_increments[i]!=1)return endpoint_increment;
                const double dT=(z.ln_temperature-start.ln_temperature)+
                    (z.ln_temperature_low-start.ln_temperature_low);
                const double drho=z.ln_density-start.ln_density;
                if (std::max(std::abs(dT),std::abs(drho))>.02) return endpoint_increment;
                Mix delta_mix{};
                for (int j=0;j<NISO;++j){
                    delta_mix[j]=composition[j]-old_mix[i][j];
                    if (A[j]*std::abs(delta_mix[j])>.001) return endpoint_increment;
                }
                // Integrate the derivative of internal energy along the line
                // segment in ln(T), ln(rho) and composition. Even in a quiet
                // layer, adiabatic expansion can make the separate work and
                // internal-energy increments large compared with their sum.
                constexpr std::array<double,4> point{
                    .06943184420297371,.33000947820757187,.6699905217924281,.9305681557970262};
                constexpr std::array<double,4> weight{
                    .17392742256872693,.32607257743127307,.32607257743127307,.17392742256872693};
                long double increment=0.;
                for (size_t node=0;node<point.size();++node){
                    const double f=point[node];
                    Mix state;
                    for (int j=0;j<NISO;++j) state[j]=std::fma(f,delta_mix[j],old_mix[i][j]);
                    const double t=std::exp(std::fma(f,dT,start.ln_temperature));
                    const double rho=std::exp(std::fma(f,drho,start.ln_density));
                    std::array<Gas,2+NISO> d{};
                    if (!pure_helm_newton_gradient(rho,t,state,d)) return endpoint_increment;
                    long double slope=static_cast<long double>(d[0].u)*dT+
                        static_cast<long double>(d[1].u)*drho;
                    for (int j=0;j<NISO;++j)
                        slope+=static_cast<long double>(d[2+j].u)*A[j]*delta_mix[j];
                    increment+=weight[node]*slope;
                }
                // Use the derivative of the same HELM interpolant only for
                // increments whose discrepancy is on the scale of uncertainty
                // in the rounded endpoints. Audit the direct total independently.
                const double rounding=32.*std::numeric_limits<double>::epsilon()*
                    std::max({1.,std::abs(z.u),std::abs(start.u)});
                return std::abs(increment-direct)<=rounding?increment:endpoint_increment;
            }
            template<class Access>
            long double delta_specific_energy(int i,const Access& at,
                    const Mix* composition=nullptr,bool raw=false)const {
                auto dg=[&](int k)->long double {
                    if(k<0)return 0.;
                    const long double r=at(k).r, r0=old[k].r;
                    const long double dr=face_displacement(k,at(k),raw);
                    return static_cast<long double>(G)*m[k]*dr/(r*r0)+(velocity_is_u?0.L:static_cast<long double>(inertia_seed_weight)*numerics::face_kinetic_change((long double)at(k).radial_v,velocity_start[k],v_flag,kinetic_before));
                };
                const long double du=raw?static_cast<long double>(at(i).u)-old[i].u:
                    internal_energy_increment(i,at(i),composition?*composition:y[i]);
                return du+turbulent_energy_increment<double>(i,at,[](const Cell& z){return std::make_pair(z.dPdrho,z.dPdT);})+.5L*(dg(i-1)+dg(i))+(velocity_is_u?numerics::face_kinetic_change((long double)at(i).radial_v,velocity_start[i],v_flag,kinetic_before):0.L);
            }
            template<class Access>
            
            double heat_at(
                int i, const Access& at,
                const Mix* composition = nullptr,
                zp::HeatCache* scratch = nullptr
            ) const {
        
                if(!remapped_heat.empty())return remapped_heat[i];
                const auto& z=at(i);
                
                if (legacy_solver || grav_mode() == "local") {
                    const long double dv =
                        energy_step::specific_volume_change(old[i].rho,z.rho);
                    const long double du =
                        static_cast<long double>(z.u)
                        - old[i].u;

                    return static_cast<double>(
                        -(du + .5L*(z.p+old[i].p)*dv)/dt
                    );
                }

                const auto& zone=physics->zones[i];
                const auto memo=[&](const zp::HeatCache::Key& inputs,auto compute) {
                    if(const auto* hit=zone.equation.heat.find(inputs))return *hit;
                    return scratch ? scratch->get(inputs,compute) : compute();
                };
                if (grav_mode() == "thermal") {
                    if (old_mix.size() != y.size())
                        throw std::runtime_error(
                            "Missing start-of-step composition");

                    const auto& before = old_mix[i];

                    const auto& after =
                        composition ? *composition : y[i];

                    const auto inputs=zp::key(std::array{1.,old[i].t,old[i].rho,z.t,z.rho,dt},before,after);
                    return memo(inputs,[&]{
                        const double tm =
                            std::sqrt(z.t * old[i].t);

                        const double rhom =
                            std::sqrt(z.rho * old[i].rho);

                        const auto gm = eos(rhom, tm, before);

                        if (!(gm.cv > 0 &&
                              gm.dPdrho > 0))
                            throw std::domain_error(
                                "Invalid thermal energy derivatives");

                        const double dlnT =
                            std::log(z.t / old[i].t);

                        const double dlnRho =
                            std::log(z.rho / old[i].rho);

                        const double thermal =
                            -gm.cv * tm * dlnT
                            + tm * gm.dPdT / rhom * dlnRho;

                        const auto internal_energy=[&](const Mix& mix) {
                            const auto inputs=zp::thermal_key(z.rho,z.t,mix);
                            if(const auto* hit=zone.current.eos_result.find(inputs))return hit->u;
                            return eos(z.rho,z.t,mix).u;
                        };
                        const double composition_heat=internal_energy(before)-internal_energy(after);

                        return
                            (thermal + composition_heat)/dt;
                    });
                }
        
                // Conservative heat depends on present and step-start pressure
                // and radii at both faces. Include the surface/center branch bits.
                const bool inner=i>0,outer=i+1<n;
                const zp::HeatCache::Key inputs{
                    0.,double(inner),double(outer),dt,dm[i],m[i],z.r,old[i].r,z.p,old[i].p,z.u,old[i].u,
                    inner ? dm[i-1] : 0.,inner ? m[i-1] : 0.,
                    inner ? at(i-1).r : 0.,inner ? old[i-1].r : 0.,
                    inner ? at(i-1).p : 0.,inner ? old[i-1].p : 0.,
                    outer ? dm[i+1] : 0.,outer ? at(i+1).p : 0.,outer ? old[i+1].p : 0.,
                    double(v_flag)+2.*double(kinetic_before),(v_flag||kinetic_before) ? velocity_start[i] : 0.,(v_flag||kinetic_before)&&inner ? velocity_start[i-1] : 0.,
                    inertia_seed_weight};
                auto heat=[&]{
                    return static_cast<double>(-delta_specific_energy(i,at,composition)/dt-
                        (face_work(i,at)-face_work(i-1,at))/dm[i]);
                };
                if (cfg.solver.coupled_newton.tdc.include_eturb_in_energy_equation||v_flag||(!dedt_increments.empty()&&dedt_increments[i])||
                    precise_displacement(i)||precise_displacement(i-1))return heat();
                return memo(inputs,heat);
            }
            double grav_heat(int i)const {
                if(!(dt>0))return 0.;
                return heat_at(i,[&](int k)->const Cell& {return now[k];});
            }
            double composition_ledoux(int i,const Cell& a,const Cell& b,
                                      const Mix& inside,const Mix& outside)const{
                // DEG2: suppress unresolved composition noise.
                double composition_signal=0.;
                for(int k=0;k<NISO;k++){
                    const double xl=A[k]*inside[k];
                    const double xr=A[k]*outside[k];
                    const double noise=
                        1e-12+1e-8*std::max(xl,xr);
                    composition_signal=std::max(
                        composition_signal,
                        std::abs(xr-xl)/noise);
                }
                if(composition_signal<=1.)return 0.;
                double w=dm[i]/(dm[i]+dm[i+1]);
                auto interp=[&](double x,double z){return std::exp((1-w)*std::log(x)+w*std::log(z));};
                double rho=interp(a.rho,b.rho),t=interp(a.t,b.t);
                const double chi=(1-w)*a.t*a.dPdT/a.p+w*b.t*b.dPdT/b.p;
                if(!(chi>0&&std::isfinite(chi)))throw std::domain_error("invalid chiT in Ledoux face");
                auto p=eos(rho,t,inside).p,q=eos(rho,t,outside).p;
                double dp=std::log(b.p/a.p);
                if(dp>=-1e-14)dp=-G*m[i]*.5*(dm[i]+dm[i+1])/(4*pi*std::pow(a.r,4)*interp(a.p,b.p));
                const double contrast=(q-p)/p;
                const double log_contrast=
                    std::abs(contrast)<.5
                    ? std::log1p(contrast)
                    : std::log(q/p);

                const double resolved_weight=
                    preset::smooth((composition_signal-1.)/3.);

                const double B=
                    -resolved_weight*log_contrast/(chi*dp);
                if(!std::isfinite(B))throw std::domain_error("invalid Ledoux face composition gradient");
                return B;
            }
            bool live_ledoux(int i)const {
                return i>=0&&i+1<n&&ledoux_retry_faces.size()==static_cast<size_t>(n)&&ledoux_retry_faces[i];
            }
            template<class S> numerics::MltFace<S> face_state(int i,S t0,S t1,S rho0,S rho1,S p0,S p1,S kap0,S kap1,S cp0,S cp1,S ad0,S ad1,S pr0,S pr1,S pt0,S pt1,S e0,S e1,S r,S L,S r_outer,S vel_inner,S vel_outer)const{
                const auto& ctl=cfg.solver.coupled_newton;
                if(ctl.mlt_implementation==0)return numerics::legacy_face(dm[i],dm[i+1],t0,t1,rho0,rho1,p0,p1,kap0,kap1,cp0,cp1,ad0,ad1,pr0,pr1,pt0,pt1,r,L,m[i]);
                const bool have_start=old.size()==size_t(n)&&dt>0.;
                const bool centered=have_start&&ctl.include_mlt_in_velocity_time_centering&&velocity_time_centered;
                const bool temp_ok=std::log10(xad::value(t0))<=ctl.max_logT_for_include_P_and_L_in_velocity_time_centering;
                const double old_rho=have_start?numerics::face_average(old[i].rho,old[i+1].rho,dm[i],dm[i+1]):0.;
                const double old_P=have_start?numerics::face_average(old[i].p,old[i+1].p,dm[i],dm[i+1]):0.;
                auto f=numerics::mlt_face(dm[i],dm[i+1],t0,t1,rho0,rho1,p0,p1,kap0,kap1,cp0,cp1,ad0,ad1,pr0,pr1,pt0,pt1,e0,e1,r,L,G,m[i],rad,c,pi,ctl.alt_scale_height_flag,ctl.use_rsp_form_of_scale_height,old_rho,have_start?old[i].r:0.,have_start?old[i].l:0.,old_P,centered,temp_ok&&ctl.include_L_in_velocity_time_centering?ctl.L_theta_for_velocity_time_centering:1.,temp_ok&&ctl.include_P_in_velocity_time_centering?ctl.P_theta_for_velocity_time_centering:1.);
                if(v_flag&&velocity_is_u&&tdc_allowed(i)&&ctl.tdc.alpha_M>0.&&r>0.&&r_outer>0.){
                    const double dmbar=.5*(dm[i]+dm[i+1]);
                    const S shear=vel_outer/r_outer-vel_inner/r;
                    const S r2=r*r;
                    f.Chi_div_w=(16./3.)*pi*ctl.tdc.alpha_M*mlt_alpha/dmbar*f.rho*f.rho*r2*r2*r2*shear*f.Hp;
                    const S centered_shear=numerics::face_speed(vel_outer,velocity_start[i+1],velocity_time_centered)/
                        numerics::face_speed(r_outer,old[i+1].r,velocity_time_centered)-
                        numerics::face_speed(vel_inner,velocity_start[i],velocity_time_centered)/
                        numerics::face_speed(r,old[i].r,velocity_time_centered);
                    f.Eq_div_w=4.*pi*f.Chi_div_w*centered_shear/dmbar;
                }
                return f;
            }
            bool tdc_allowed(int i) const {
                return cfg.solver.coupled_newton.mlt_implementation!=0 && tdc_step && dt>0. && cfg.solver.coupled_newton.steps_before_use_TDC>=0 && trial_generation>=cfg.solver.coupled_newton.steps_before_use_TDC && tdc_vc_start.size()==size_t(n) &&
                    i>=0 && i+1<n && i<=tdc_const_mass_index;
            }
            template<class S> numerics::MltFaceResult<S> transport_face(int i,const numerics::MltFace<S>& f,S gradL)const {
                const auto& ctl=cfg.solver.coupled_newton;
                // The native TDC gate requires a valid accepted face history.
                // Static MLT is the upstream initialization / mass-change fallback.
                const double cs=std::sqrt(std::max(0.,xad::value(f.P/f.rho*(f.chiRho+f.chiT*f.grada))));
                const double cap=m[i]/mass<=ctl.max_conv_vel_div_csound_maxq?cs*ctl.max_conv_vel_div_csound:1e99;
                numerics::MltFaceResult<S> result{f.gradr,f.gradr-gradL,S(0.),S(0.),S(0.),0};
                if(ctl.mlt_implementation==0)return numerics::legacy_cox_face(f,mlt_alpha,gradL,cap);
                if(f.kap<1e-10||f.P<1e-20||f.T<1e-10||f.rho<1e-20||f.r<1e-10||
                    1.-rad*f.T*f.T*f.T*f.T/(3.*f.P)<1e-10||mlt_alpha<=0.)return result;
                if(tdc_allowed(i)){
                    const double scale=std::max(tdc_scale_floor,std::abs(old[i].l));
                    result=numerics::set_TDC(f,mlt_alpha,gradL,rad,c,pi,G*m[i],dt,tdc_vc_start[i],
                        std::max(1.,scale),ctl.tdc,f.Eq_div_w,cap);
                }else if(f.gradr>gradL)result=numerics::calc_MLT(f,mlt_alpha,gradL,rad,c,cap);
                if(result.D<ctl.remove_small_D_limit)
                    result={f.gradr,f.gradr-gradL,S(0.),S(0.),S(0.),0};
                return result;
            }
            // hydro_energy::setup_d_turbulent_energy_dt. The existing surface
            // adapter has no MLT face state at the photosphere; its speed is zero.
            template<class S,class Access,class Deriv>
            S current_tdc_speed(int k,const Access& at,const Deriv& deriv)const {
                if(k<0||k>=n-1||force_radiative(k)||!mlt_temperature_allowed(k,xad::value(S(at(k).t))))return S(0.);
                const auto z=at(k),b=at(k+1);
                const auto dz=deriv(z),db=deriv(b);
                const auto f=face_state(k,S(z.t),S(b.t),S(z.rho),S(b.rho),S(z.p),S(b.p),S(z.kap),S(b.kap),S(z.cp),S(b.cp),S(z.ad),S(b.ad),S(dz.first),S(db.first),S(dz.second),S(db.second),S(z.u),S(b.u),S(z.r),S(z.l),S(b.r),S(z.radial_v),S(b.radial_v));
                return transport_face(k,f,f.grada+ledoux_face[k]).conv_vel;
            }
            template<class S,class Access>
            S tdc_u_face_stress(int k,const Access& at)const{
                if(k<0||k>=n-1||!tdc_allowed(k)||force_radiative(k)||cfg.solver.coupled_newton.tdc.alpha_M<=0.)return S(0.);
                const auto z=at(k),b=at(k+1);
                auto deriv=[](const auto& a){
                    if constexpr(std::is_same_v<std::decay_t<decltype(a)>,Cell>)return std::make_pair(a.dPdrho,a.dPdT);
                    else return std::make_pair(a.pr,a.pt);
                };
                const auto dz=deriv(z),db=deriv(b);
                const auto f=face_state(k,S(z.t),S(b.t),S(z.rho),S(b.rho),S(z.p),S(b.p),S(z.kap),S(b.kap),S(z.cp),S(b.cp),S(z.ad),S(b.ad),S(dz.first),S(db.first),S(dz.second),S(db.second),S(z.u),S(b.u),S(z.r),S(z.l),S(b.r),S(z.radial_v),S(b.radial_v));
                const S vc=cfg.solver.coupled_newton.tdc.explicit_mlt_vc_in_momentum?S(tdc_vc_start[k]):transport_face(k,f,f.grada+ledoux_face[k]).conv_vel;
                return f.Chi_div_w*vc/std::sqrt(2./3.);
            }
            template<class S,class Access,class Deriv>
            S turbulent_energy_increment(int k,const Access& at,const Deriv& deriv)const {
                if(!cfg.solver.coupled_newton.tdc.include_eturb_in_energy_equation||dt<=0.)return S(0.);
                const S vo=current_tdc_speed<S>(k,at,deriv),vi=current_tdc_speed<S>(k-1,at,deriv);
                const bool have=tdc_vc_start.size()==size_t(n);
                const double v0=have?tdc_vc_start[k]:0.,v1=have&&k>0?tdc_vc_start[k-1]:0.;
                return .75*(vo*vo+vi*vi-v0*v0-v1*v1);
            }
            // On an imported pre-TDC model the first step initializes history
            // with Cox, exactly the native no-have_mlt_vc fallback principle.
            void finish_tdc_history(){
                std::vector<double> vc(n,0.);
                executor->for_each(n-1,[&](int i){
                    if(force_radiative(i)||!mlt_temperature_allowed(i,now[i].t))return;
                    const auto& a=now[i];const auto& b=now[i+1];
                    const auto f=face_state(i,a.t,b.t,a.rho,b.rho,a.p,b.p,a.kap,b.kap,a.cp,b.cp,a.ad,b.ad,a.dPdrho,b.dPdrho,a.dPdT,b.dPdT,a.u,b.u,a.r,a.l,b.r,a.radial_v,b.radial_v);
                    vc[i]=transport_face(i,f,f.grada+ledoux_face[i]).conv_vel;
                });
                tdc_vc=std::move(vc);
            }
            bool gradT_boost_enabled() const {
                const auto& c=cfg.solver;
                return c.okay_to_reduce_gradt_excess && cfg.mass>=c.gradt_excess_min_mass &&
                    !y.empty() && y.front()[0]<=c.gradt_excess_max_center_h1 && y.front()[2]>=c.gradt_excess_min_center_he4;
            }
            double gradT_boost_weight(int i,double t) const {
                const auto& c=cfg.solver;
                if(!gradT_boost_enabled() || t>(c.gradt_excess_max_logt==8.?1e8:std::pow(10.,c.gradt_excess_max_logt)))return 0.;
                if(c.gradt_excess_min_log_tau_full_on<=-99. && c.gradt_excess_max_log_tau_full_off<=-99.)return 1.;
                // Fixed prior-model optical depth during coupled solve.
                if(old.size()!=size_t(n))return 0.;
                double tau=0.;
                for(int j=n-1;j>=i;--j)tau+=(j==i?.5:1.)*old[j].kap*dm[j]/(4*pi*old[j].r*old[j].r);
                const double lt=std::log10(std::max(1e-99,tau));
                if(lt<c.gradt_excess_max_log_tau_full_off)return 0.;
                if(lt>=c.gradt_excess_min_log_tau_full_on)return 1.;
                return std::clamp((lt-c.gradt_excess_max_log_tau_full_off)/(c.gradt_excess_min_log_tau_full_on-c.gradt_excess_max_log_tau_full_off),0.,1.);
            }
            bool mlt_temperature_allowed(int i,double current)const{
                return std::log10(old.size()==size_t(n)&&dt>0.?old[i].t:current)<=cfg.solver.coupled_newton.max_logT_for_mlt;
            }
            double face_gradient(int i,const Cell& z,const Cell& b,double g,zp::FaceCache* scratch,
                                 const Mix* inner=nullptr,const Mix* outer=nullptr)const {
                const bool radiative=force_radiative(i);
                const double composition_gradient=radiative?0.:live_ledoux(i)
                    ?composition_ledoux(i,z,b,inner?*inner:y[i],outer?*outer:y[i+1]):ledoux_face[i];
                const double w=dm[i]/(dm[i]+dm[i+1]);
                const auto inputs=std::array{z.t,z.rho,z.kap,z.p,z.ad,z.cp,z.dPdrho,z.dPdT,
                    b.t,b.rho,b.kap,b.p,b.ad,b.cp,b.dPdrho,b.dPdT,
                    w,g,z.r,mlt_alpha,composition_gradient,z.l,m[i],mlt_boost,cfg.mass,double(radiative)};
                const auto& baseline=physics->zones[i].equation.transport;
                const bool cacheable=cfg.solver.gradt_excess_min_log_tau_full_on<=-99. && cfg.solver.gradt_excess_max_log_tau_full_off<=-99. && cfg.solver.gradt_excess_max_center_h1>=1. && cfg.solver.gradt_excess_min_center_he4<=0. && cfg.solver.coupled_newton.mlt_implementation!=0&&!tdc_step&&!cfg.solver.coupled_newton.include_mlt_in_velocity_time_centering&&cfg.solver.coupled_newton.max_logT_for_mlt>=99.;
                if(cacheable)if(const auto* hit=baseline.find(inputs))return hit->gradient;
                auto compute=[&]{
                    const auto f=face_state(i,z.t,b.t,z.rho,b.rho,z.p,b.p,z.kap,b.kap,z.cp,b.cp,z.ad,b.ad,z.dPdrho,b.dPdrho,z.dPdT,b.dPdT,z.u,b.u,z.r,z.l,b.r,z.radial_v,b.radial_v);
                    const double tf=f.T,rho=f.rho,kap=f.kap;
                    Gas gas{};gas.p=f.P;gas.ad=f.grada;gas.cp=f.Cp;gas.dPdrho=f.chiRho*f.P/rho;gas.dPdT=f.chiT*f.P/tf;
                    double grad=f.gradr;
                    MLTResult mlt{};
                    if (!radiative&&mlt_temperature_allowed(i,z.t)&&(tdc_allowed(i)||grad > gas.ad + composition_gradient)) {
                        const auto native=transport_face(i,f,gas.ad+composition_gradient);
                        mlt={native.gradT,native.conv_vel,native.D,native.Gamma};
                        grad=native.gradT;
                        if (mlt_boost>0. && grad - gas.ad > cfg.solver.gradt_excess_f1) {
                            const double weight=gradT_boost_weight(i,tf);
                            if(weight>0.)grad = gas.ad + (grad - gas.ad) * (1 - weight*mlt_boost * (1 - cfg.solver.gradt_excess_f2));
                        }
                    }
                    return zp::FaceTransport{grad,mlt};
                };
                return cacheable&&scratch ? scratch->get(inputs,compute).gradient : compute().gradient;
            }
            // Integrate the hydrostatic pressure difference between volume
            // centres when a face spans a geometrically coarse shell. A face
            // point quadrature can overestimate the outer half by orders of
            // magnitude when its radius grows by a large factor.
            template<class S> S coarse_pressure_weight(int i,S ri,S rlo,S rhi)const {
                if(i==0)return S(0.);
                const S ratio=std::max(ri/rlo,rhi/ri);
                if(ratio<=S(1.25))return S(0.);
                if(ratio>=S(2.))return S(1.);
                const S x=(ratio-1.25)/.75;
                return x*x*(3.-2.*x);
            }
            // Freeze the regime from the accepted/start-of-step composition to
            // avoid changing the pressure/temperature stencil inside Newton.
            bool shell_over_helium_core() const {
                const auto& a=old_mix.size()==y.size()?old_mix:y;
                return !a.empty()&&a.front()[0]<1e-3&&4.*a.front()[2]>.8&&a.back()[0]>.1;
            }
            template<class S> S gravity_pressure_step(int i,S ri,S rlo,S rhi,S rhoi,S rhoo)const{
                const S ordinary=G*m[i]*.5*(dm[i]+dm[i+1])/(4*pi*ri*ri*ri*ri);
                if(i==0)return ordinary;
                // Local estimate of the outer-half point-quadrature error
                // relative to the complete dual-face weight. Use the R14
                // constant-enclosed-mass correction only when it is resolved
                // above the experimental error window, not by composition.
                const S outer_fraction=rc0::outer_half_cell_gravity_weight(rhi/ri);
                const S error=(1.-outer_fraction)*dm[i+1]/(dm[i]+dm[i+1]);
                const S w=rc0::smooth_outer_pressure_weight(error);
                return ordinary*(1.-w*error);
            }
            template<class S,class C>
            S pressure_jump(int i,const C& z,const C& b,S rlo)const {
                const S r=z.r,v=z.radial_v;
                const S gravity=gravity_pressure_step(i,r,rlo,S(b.r),S(z.rho),S(b.rho));
                const bool centered=v_flag&&velocity_time_centered;
                const S acceleration=v_flag&&dt>0.
                    ?inertia_seed_weight*numerics::face_acceleration(v,velocity_start[i],dt,true):S(0.);
                if(!centered)return gravity+acceleration*.5*(dm[i]+dm[i+1])/(4*pi*r*r);
                const S area=numerics::face_area(r,old[i].r,true,4*pi);
                const S ordinary=G*m[i]*numerics::inverse_radius_squared(r,old[i].r,true)*.5*(dm[i]+dm[i+1])/area;
                const S point=G*m[i]*.5*(dm[i]+dm[i+1])/(4*pi*r*r*r*r);
                return gravity*(ordinary/point)+acceleration*.5*(dm[i]+dm[i+1])/area;
            }
            template<class S,class C> S v_pressure_residual(int i,const C& z,const C& b,S dp)const {
                const S p0=centered_eos_pressure<S>(i,z),p1=centered_eos_pressure<S>(i+1,b);
                const double vc=tdc_vc_start.size()==size_t(n)?tdc_vc_start[i]:0.;
                const S turb=cfg.solver.coupled_newton.tdc.mlt_Pturb_factor>0.&&vc>0.?
                    cfg.solver.coupled_newton.tdc.mlt_Pturb_factor*vc*vc*(z.rho-b.rho)/3.:S(0.);
                if constexpr(std::is_arithmetic_v<S>)
                    return numerics::accurate_sum(p0,-p1,-dp,turb)/numerics::face_average(p0,p1,dm[i],dm[i+1]);
                else return numerics::accurate_ad_sum(p0,-p1,-dp,turb)/numerics::face_average(p0,p1,dm[i],dm[i+1]);
            }
            template<class S,class C> S temperature_residual(int i,const C& z,const C& b,S grad,S rlo)const {
                const auto& ctl=cfg.solver.coupled_newton;
                // R28 ablation: use the explicit gradient control instead of the composition-wide override.
                if(ctl.use_gradT_actual_vs_gradT_MLT_for_T_gradient_eqn)return numerics::gradient_actual(z.t,b.t,z.p,b.p,grad);
                if(ctl.use_dPrad_dm_form_of_T_gradient_eqn&&dt>0.){
                    using std::pow;const S tf=numerics::face_average(z.t,b.t,dm[i],dm[i+1]),kap=numerics::face_average(z.kap,b.kap,dm[i],dm[i+1]),p=numerics::face_average(z.p,b.p,dm[i],dm[i+1]);
                    const S gradr=3*kap*z.l*p/(16*pi*rad*c*G*m[i]*pow(tf,4.));
                    return numerics::gradient_dPrad(ctl,z.t,b.t,z.kap,b.kap,z.l,z.r,grad,gradr,!force_radiative(i)&&mix_types[i]==1,dm[i],dm[i+1],old[i].u*old[i].rho,c,rad,4*pi);
                }
                const S standard=numerics::temperature_gradient_qhse(z.t,b.t,z.p,b.p,grad,z.r,m[i],dm[i],dm[i+1],G,4*pi);
                const S w=coarse_pressure_weight(i,S(z.r),rlo,S(b.r));
                return (1.-w)*standard+w*numerics::gradient_actual(z.t,b.t,z.p,b.p,grad);
            }
            Row equation(int i, int override_zone = -1, const Row* override_row = nullptr,
                const Cell* override_cell = nullptr, 
                const double* override_source=nullptr,
                const Mix* override_mix=nullptr,
                zp::EquationCache* scratch=nullptr)const {
        
                auto row_at = [&](int k)->const Row& {
                    return (k == override_zone && override_row) ? *override_row : x[k];
                    };
                auto cell_at = [&](int k)->const Cell& {
                    return (k == override_zone && override_cell) ? *override_cell : now[k];
                    };
                const auto& z = cell_at(i);
                double rv = i ? cell_at(i - 1).r : 0, lv = i ? row_at(i - 1)[1] : 0;
                
                const double gravitational = dt > 0
                    ? heat_at(i,cell_at,i==override_zone ? override_mix : nullptr,
                        scratch ? &scratch->heat : nullptr)
                    : 0.;
        
                const double source=(i==override_zone && override_source) ? *override_source : pp[i]+cn[i]+he[i]+heavy[i]-eps_neu[i];
                const double energy=dt==0 ? initial_heat : source+gravitational;
                Row f{ std::log(z.r)-std::log(rv*rv*rv+3*dm[i]/(4*pi*z.rho))/3.,
                      static_cast<double>(numerics::accurate_sum(row_at(i)[1],-lv,-source*dm[i]/Ls,-gravitational*dm[i]/Ls)),0,0 };
                // The luminosity equation is in Lsun while the remaining structure
                // equations are logarithmic. Scale it by current luminosity.
                if(dt>0){
                    if(energy_residual_factor.size()==size_t(n))f[1]=numerics::accurate_scaled_scalar(energy_residual_factor[i],row_at(i)[1],-lv,-source*dm[i]/Ls,-gravitational*dm[i]/Ls);
                    else f[1]/=std::max({1e-6,std::abs(old.back().l/Ls),std::abs(row_at(i)[1]),std::abs(lv)});
                }
                if (dt == 0) {
                    f[1] = i ? row_at(i)[1] - row_at(i - 1)[1] * m[i] / m[i - 1]
                        : std::log(z.t / cfg.central_temperature);
                }
                double g = G * m[i] / (z.r * z.r), area = 4 * pi * z.r * z.r;
                if (i + 1 < n) {
                    const auto& b = cell_at(i + 1);
                    const double dp=pressure_jump<double>(i,z,b,rv);
                    f[2] = v_pressure_residual<double>(i,z,b,dp);
                    const double grad=face_gradient(i,z,b,g,scratch ? &scratch->transport : nullptr,
                        override_zone==i?override_mix:nullptr,override_zone==i+1?override_mix:nullptr);
                    // The expected pressure jump is already fixed by the momentum
                    // equation. Removing its defect from the temperature equation
                    // is algebraically equivalent at a converged solution.
                    const double dlnp=std::log(z.p/b.p);
                    f[3] = temperature_residual(i,z,b,grad,rv);

                }
                else {
                    double tau = .5 * z.kap * dm[i] / area;
                    double optical = 2. / 3 + tau;
                    double pe = (cfg.mass >= 12 ? preset::pextra_factor : 1.) * (z.kap / optical) * (z.l / mass) / (6 * pi * c * G);
                    f[2] = std::log(z.p / (optical * g / z.kap * (1 + pe)));
                    f[3] = std::log(std::pow(z.t, 4) * area * 5.670374419e-5 /
                        (z.l * (1 + .75 * tau)));
                }
                if(v_flag&&velocity_is_u&&dt>0.)f[2]=u_momentum(i,cell_at);
                if (seed_fraction > 0)for (int j = 0; j < 4; j++)f[j] -= seed_fraction * seed_residual[i][j];
                return f;
            }
            double original_temperature_residual(int i)const {
                if(i+1==n)return equation(i)[3];
                const auto& a=now[i];const auto& b=now[i+1];
                const double grad=face_gradient(i,a,b,G*m[i]/(a.r*a.r),nullptr);
                return temperature_residual(i,a,b,grad,i?now[i-1].r:0.);
            }
            Row cached_equation(int i)const {
                return equation(i,-1,nullptr,nullptr,nullptr,nullptr,&physics->zones[i].equation);
            }
            Grid residual() {
                prepare(); Grid f(n);
                executor->for_each(n, [&](int i) {f[i] = cached_equation(i); });
                return f;
            }
            static double norm(const Grid& f) {
                double a = 0; for (const auto& row : f)for (double v : row) {
                    if (!std::isfinite(v))return std::numeric_limits<double>::infinity();
                    a = std::max(a, std::abs(v));
                }return a;
            }
            Grid correction(const Grid& f,double* pivot,double* defect) {
                std::vector<Block> b(n);
                executor->for_each(n, [&](int i) {
                    const Cell save = now[i];
                    const Row original = x[i];
                    const int lo = std::max(0, i - 1), hi = std::min(n - 1, i + 1);
                    for (int j = 0; j < 4; j++) {
                        const double orig = original[j];
                        double h = 1e-5 * (j == 1 ? std::max(.001, std::abs(orig)) : 1.);
                        Row plus[3]{}, minus[3]{};
                        bool have_plus = false, have_minus = false;
                        for (int attempt = 0; attempt < 9; attempt++) {
                            Row trial = original;
                            trial[j] = orig + h;
                            try {
                                Cell trial_cell = cell(i, trial, j < 2 ? &save : nullptr,nullptr,true);
                                for (int k = lo; k <= hi; k++)
                                    plus[k - i + 1] = equation(k,i,&trial,&trial_cell,nullptr,nullptr,
                                        &physics->zones[i].trial_equations[k-i+1]);
                                have_plus = true;
                            }
                            catch (const std::exception&) { have_plus = false; }
                            trial = original;
                            trial[j] = orig - h;
                            try {
                                Cell trial_cell = cell(i, trial, j < 2 ? &save : nullptr,nullptr,true);
                                for (int k = lo; k <= hi; k++)
                                    minus[k - i + 1] = equation(k,i,&trial,&trial_cell,nullptr,nullptr,
                                        &physics->zones[i].trial_equations[k-i+1]);
                                have_minus = true;
                            }
                            catch (const std::exception&) { have_minus = false; }
                            if (have_plus || have_minus)break;
                            h *= .5;
                        }
                        if (!have_plus && !have_minus)
                            throw std::domain_error("cannot evaluate structural Jacobian near EOS boundary");
                        for (int k = lo; k <= hi; k++) {
                            Row deriv{};
                            for (int e = 0; e < 4; e++) {
                                if (have_plus && have_minus)deriv[e] = (plus[k - i + 1][e] - minus[k - i + 1][e]) / (2 * h);
                                else if (have_plus)deriv[e] = (plus[k - i + 1][e] - f[k][e]) / h;
                                else deriv[e] = (f[k][e] - minus[k - i + 1][e]) / h;
                            }
                            auto& mat = i<k ? b[k].a : i>k ? b[k].c : b[k].b;
                            for (int e = 0; e < 4; e++)mat[e][j] = deriv[e];
                        }
                    }
                    });
                std::vector<SparseRow> jac(4 * n);
                std::vector<double> rhs(4 * n);
                executor->for_each(n, [&](int i) {
                    for (int j = 0; j < 4; j++) {
                        int row = 4 * i + j; rhs[row] = -f[i][j];
                        for (int k = 0; k < 4; k++) {
                            if (i && b[i].a[j][k] != 0)jac[row][4 * (i - 1) + k] = b[i].a[j][k];
                            if (b[i].b[j][k] != 0)jac[row][4 * i + k] = b[i].b[j][k];
                            if (i + 1 < n && b[i].c[j][k] != 0)jac[row][4 * (i + 1) + k] = b[i].c[j][k];
                        }
                    }
                    });
                std::vector<SparseRow> checked;
                if(defect)checked=jac;
                auto dx = solve_band(std::move(jac), std::move(rhs), 7,pivot);
                if(defect){
                    *defect=0;
                    for(int i=0;i<4*n;i++){
                        long double v=f[i/4][i%4];for(auto [j,a]:checked[i])v+=static_cast<long double>(a)*dx[j];
                        *defect=std::max(*defect,static_cast<double>(std::abs(v)));
                    }
                    *defect/=norm(f);
                }
                Grid d(n);
                executor->for_each(n, [&](int i) {for (int j = 0; j < 4; j++)d[i][j] = dx[4 * i + j]; });
                return d;
            }
            bool solve() {
                newton_failure.clear(); newton_iterations = 0; newton_residual = std::numeric_limits<double>::infinity();
                for (int iter = 0; iter < 60; iter++) {
                    if (cfg.cancelled && cfg.cancelled())throw std::runtime_error("user stopped");
                    Grid f = residual(); double before = norm(f);
                    newton_iterations = iter + 1; newton_residual = before;
                    if (before < 1e-7)return true;
                    Grid base = x, d;
                    const bool trace=std::getenv("EXPLODEV_NEWTON_TRACE")!=nullptr;
                    double pivot=0,defect=0;
                    try { d = correction(f,trace?&pivot:nullptr,trace?&defect:nullptr); }
                    catch (const std::exception& e) {
                        x = base; prepare();
                        newton_failure = std::string("Jacobian/linear solve: ") + e.what(); return false;
                    }
                    bool ok = false;
                    double best_trial=std::numeric_limits<double>::infinity(),best_alpha=0.;
                    int peak=0,eq=0;
                    for(int i=0;i<n;i++)for(int j=0;j<4;j++)
                        if(std::abs(f[i][j])>std::abs(f[peak][eq])){peak=i;eq=j;}
                    int trial_zone=-1,trial_eq=-1;
                    double trial_norm=0;
                    std::string domain_error;
                    double directional=std::numeric_limits<double>::quiet_NaN();
                    double trial_alpha=0.;
                    for (double a = 1; a > 1e-7; a *= .5) {
                        executor->for_each(n, [&](int i) {
                            for (int j = 0; j < 4; j++)x[i][j] = base[i][j] + a * d[i][j];
                            });
                        bool valid = true;
                        for (int i = 0; i < n; i++) {
                            valid = valid && std::isfinite(x[i][2]) && x[i][2]<std::log(4e9)
                                && x[i][3]>-50 && x[i][3]<25 && x[i][0]>-20 && x[i][0] < std::log(1e5)
                                && (!i || x[i][0] > x[i - 1][0]);
                        }
                        if (valid && x.back()[1] > 0) {
                            // Nonphysical trial states must not abort the entire line search.
                            try {
                                auto next=residual();
                                double trial=norm(next);
                                if(trace){
                                    directional=(next[peak][eq]-f[peak][eq])/(a*f[peak][eq]);
                                    trial_zone=0;trial_eq=0;trial_norm=trial;
                                    for(int k=0;k<n;k++)for(int j=0;j<4;j++)
                                        if(std::abs(next[k][j])>std::abs(next[trial_zone][trial_eq])){trial_zone=k;trial_eq=j;}
                                }
                                trial_alpha=a;
                                if(trial<best_trial){best_trial=trial;best_alpha=a;}
                                if (trial < before * (1. - 1e-4 * a) || trial < 1e-7) { ok = true; break; }
                            }
                            catch (const std::domain_error& e) {if(trace)domain_error=e.what();}
                        }
                    }
                    if(trace){
                        const auto state=cell(peak,base[peak]);
                        double metal=0.;
                        for(int k=3;k<NISO;k++)metal+=A[k]*y[peak][k];
                        std::cerr<<std::setprecision(12)<<"pms "<<1-seed_fraction<<' '<<iter+1
                            <<' '<<n<<' '<<peak<<' '<<eq<<' '<<before<<' '<<best_trial
                            <<' '<<best_alpha<<' '<<trial_alpha<<' '<<directional
                            <<' '<<state.t<<' '<<state.rho<<' '<<state.p<<' '<<state.l
                            <<' '<<y[peak][0]<<' '<<metal<<' '<<free_eos_weight(state.rho,state.t,y[peak][0],metal)
                            <<' '<<state.radgrad<<' '<<state.ad<<' '<<ok<<'\n';
                    }
                    if (!ok) {
                        if(trace){
                            std::cerr<<"stall "<<pivot<<' '<<defect<<' '<<trial_zone<<' '<<trial_eq<<' '<<trial_norm
                                <<' '<<domain_error<<'\n';
                            for(int k=std::max(0,trial_zone-1);k<std::min(n,trial_zone+2);k++){
                                std::cerr<<"stencil "<<k<<' '<<std::exp(base[k][2])<<' '<<std::exp(base[k][3])
                                    <<' '<<d[k][2]<<' '<<d[k][3]<<' '<<f[k][0]<<' '<<f[k][1]
                                    <<' '<<f[k][2]<<' '<<f[k][3]<<'\n';
                            }
                        }
                        x = base;
                        newton_failure = "Newton line search stalled (iteration="+std::to_string(iter+1)+
                            ", best_residual="+residual_string(best_trial)+
                            ", best_alpha="+residual_string(best_alpha)+")";
                        return false;
                    }
                }
                newton_failure = "Newton iteration limit";
                return false;
            }
            void initialize(const PMSSeed& seed, const std::vector<double>& faces) {
                if (!tables_active())throw std::runtime_error("Explodev .s4 pack required");
                initial_heat = seed.luminosity / mass; shooting_tc = seed.central_temperature;
                const auto& p = seed.points; const double sm = p.back().m;
                // Radial mesh follows the outward shooting profile; face R,L and midpoint T,rho.
                auto at = [&](double q) {
                    double target = q * sm;
                    auto it = std::lower_bound(p.begin(), p.end(), target, [](const PMSPoint& z, double m) {return z.m < m; });
                    if (it == p.begin()) { auto a = p.front(); a.r *= std::cbrt(target / a.m); a.m = target; return a; }
                    if (it == p.end())return p.back();
                    auto a = *(it - 1), b = *it; double w = (target - a.m) / (b.m - a.m);
                    auto interp = [&](double aa, double bb) {return std::exp((1 - w) * std::log(aa) + w * std::log(bb)); };
                    return PMSPoint{ target,interp(a.r,b.r),interp(a.t,b.t),interp(a.rho,b.rho) };
                    };
                // Resample using a mass grid concentrated at the photosphere, with a well resolved core.
                std::string mesh_failures;
                auto fit_mesh = [&](double exponent) {
                    seed_fraction = 0;
                    double prev = 0;
                    for (int i = 0; i < n; i++) {
                        double u = (i + 1.) / n;
                        double q = faces.empty() ? 1 - std::pow(1 - u, exponent) :
                            exponent == 5.5 ? faces[i] : -std::expm1((exponent / 5.5) * std::log1p(-faces[i]));
                        if (i == n - 1)q = 1;
                        double mid = .5 * (prev + q); auto f = at(q), z = at(mid);
                        m[i] = q * mass; dm[i] = (q - prev) * mass; prev = q;
                        x[i] = { std::log(f.r / Rs),q * seed.luminosity / Ls,std::log(z.t),std::log(z.rho) };
                    }
                    seed_residual = residual();
                    double done = 0, increment = .2;
                    while (done < 1) {
                        auto saved = x;
                        double trial = std::min(1., done + increment);
                        seed_fraction = 1 - trial;
                        if (solve()) {
                            done = trial;
                            increment = std::min(.5, increment * 1.5);
                        }
                        else {
                            x = std::move(saved);
                            if(increment<=.2 && !newton_failure.empty()){
                                if(!mesh_failures.empty())mesh_failures += "; ";
                                mesh_failures += "mesh_delta="+residual_string(exponent)+
                                    ", continuation="+residual_string(trial)+
                                    ", "+newton_failure;
                            }
                            increment *= .5;
                            if (increment < 1e-5)return false;
                        }
                    }
                    return true;
                    };
                if (!fit_mesh(5.5) && !fit_mesh(3.5) && !fit_mesh(3))
                    throw std::runtime_error("PMS discrete relaxation failed: " +
                        (mesh_failures.empty()?newton_failure:mesh_failures) +
                        ", final_residual=" + residual_string(newton_residual));
                seed_residual.clear();
                prepare(); initial_heat = now.back().l / mass; old = now; initial_tc = now.front().t; initial_radius = now.back().r; initial_lum = now.back().l;
                std::fill(omega.begin(),omega.end(),0.);
                if(cfg.rotation>0.)rotation_ramp_steps=-1;
            }

            void trace_mixing_transition(const Model& base)const {
                if(m!=base.m||n<3)return;
                int departed=0,arrived=0,singletons=0,gaps=0,neutral=0;
                for(int i=1;i+1<n;++i){
                    departed+=base.mix_types[i]==1&&mix_types[i]!=1;
                    arrived+=base.mix_types[i]!=1&&mix_types[i]==1;
                    const auto kind=mix_types[i];
                    singletons+=kind!=0&&mix_types[i-1]!=kind&&mix_types[i+1]!=kind;
                    gaps+=mix_types[i-1]!=0&&mix_types[i-1]==mix_types[i+1]&&mix_types[i-1]!=kind;
                    neutral+=kind!=base.mix_types[i]&&std::abs(now[i].radgrad-now[i].ad-ledoux[i])<.01*now[i].ad;
                }
                if(departed||arrived||singletons||gaps)std::cerr<<"@mix_topology departed="<<departed
                    <<" arrived="<<arrived<<" singletons="<<singletons<<" gaps="<<gaps<<" neutral="<<neutral<<'\n';
            }
            double proposal_varcontrol(const Model& base,double)const {
                if(n!=base.n||old.size()!=now.size())return std::numeric_limits<double>::infinity();
                const double v=numerics::eval_varcontrol(n,[&](bool start,int field,int i){
                    const Cell& z=start?old[i]:now[i];
                    switch(field){case 0:return z.ln_radius+std::log(Rs);case 2:return z.ln_temperature;default:return z.ln_density;}
                });
                return v/cfg.varcontrol_target;
            }
            struct ChangeLimits {
                double soft=0.,hard=0.,proposal=0.,hg_response=1.;
                std::string proposal_reason="none",reason="none";
                void suggest(double ratio,const char* label){
                    if(!std::isfinite(ratio)||ratio>proposal){
                        proposal=std::isfinite(ratio)?ratio:std::numeric_limits<double>::infinity();
                        proposal_reason=label;
                    }
                }
            };
            double hydrogen_envelope_convection_fraction() const {
                double total=0.,convective=0.;
                for(int i=0;i<n;++i){
                    const double h=std::clamp((y[i][0]-.05)/.15,0.,1.)*dm[i];
                    total+=h;if(mix_types[i]==1)convective+=h;
                }
                return total>0.?convective/total:0.;
            }
            ChangeLimits physical_limits(const Model& base)const {
                ChangeLimits out;
                const auto& control=cfg.solver;
                if(n!=base.n||old.size()!=now.size()||old_mix.size()!=y.size()){
                    out.hard=std::numeric_limits<double>::infinity();
                    out.reason="incompatible time grid";
                    return out;
                }
                auto hard_ratio=[&](double value,double limit,const char* label){
                    if(!(limit>0.)||out.hard>1.)return;
                    const double ratio=std::abs(value)/limit;
                    if(!std::isfinite(ratio)||ratio>out.hard){
                        out.hard=std::isfinite(ratio)?ratio:std::numeric_limits<double>::infinity();
                        out.reason=label;
                    }
                };
                auto check=[&](double value,StepThreshold limit,const char* label){
                    if(limit.soft>0.){
                        const double ratio=std::abs(value)/limit.soft;
                        if(ratio>1.||!std::isfinite(ratio))out.suggest(ratio,label);
                    }
                    hard_ratio(value,limit.hard,label);
                };
                auto native_change=[&](double value,StepThreshold limit,const char* label){
                    check(value,{limit.soft*control.time_delta_coeff,limit.hard*control.time_delta_coeff},label);
                };
                auto log_change=[](double after,double before){
                    return std::log10(after)-std::log10(before);
                };
                // Supported timestep.f90 predicates run in the source order.
                // Varcontrol is evaluated by the caller before entering this routine.
                auto finish=[&](){out.soft=out.proposal;return out;};
                const double Tmax=std::max_element(now.begin(),now.end(),[](const Cell& a,const Cell& b){return a.t<b.t;})->t;
                const double Tmax0=std::max_element(old.begin(),old.end(),[](const Cell& a,const Cell& b){return a.t<b.t;})->t;
                const auto iterations=control.newton_step_limits[gold2_active()?2:control.use_gold_tolerances?1:0];
                if(iterations.soft>0.&&peak_newton_iterations/iterations.soft-0.05>1.)
                    out.suggest(peak_newton_iterations/iterations.soft-0.05,"solver_iterations");
                hard_ratio(peak_newton_iterations,iterations.hard,"solver_iterations");
                if(out.hard>1.)return finish();
                const bool check_local_nuclear=control.local_nuclear_rate.active()||control.local_nuclear_category.active();
                const bool check_abundance=std::any_of(std::begin(control.abundance_change),std::end(control.abundance_change),
                    [](const AbundanceStepLimits& limit){
                        return (limit.absolute.active()&&limit.absolute_min<=1.)||
                               (limit.relative.active()&&limit.relative_min<=1.);
                    });
                std::vector<int> mix_boundaries,conv_boundaries;
                if(check_abundance||check_local_nuclear){
                    for(int i=0;i+1<n;++i){
                        if(mix_types[i]!=mix_types[i+1])mix_boundaries.push_back(i);
                        if((mix_types[i]==1)!=(mix_types[i+1]==1))conv_boundaries.push_back(i);
                    }
                }
                auto boundary_distance=[&](const std::vector<int>& boundaries,int zone,bool radius){
                    const auto at=std::lower_bound(boundaries.begin(),boundaries.end(),zone);
                    auto coordinate=[&](int i){return radius?now[i].r:m[i];};
                    const double here=coordinate(zone);
                    double distance=std::numeric_limits<double>::infinity();
                    if(at!=boundaries.end())distance=std::abs(coordinate(*at)-here);
                    if(at!=boundaries.begin())distance=std::min(distance,std::abs(here-coordinate(*(at-1))));
                    return distance;
                };
                const auto electron_fraction=[](const Mix& mix){
                    double fraction=0.;
                    for(int k=0;k<NISO;++k)fraction+=ZNUC[k]*mix[k];
                    return fraction;
                };
                // check_dX: surface-first, with the existing network/mixing adapter.
                if(check_abundance)for(int i=n-1;i>=0;--i){
                    const int inner=std::max(0,i-1);
                    if(check_abundance&&D[i]<=0.&&D[inner]<=0.&&(former_convection.empty()||!former_convection[i])&&
                        boundary_distance(mix_boundaries,i,false)>=control.abundance_mix_distance*Ms){
                        constexpr const char* abs_labels[]={"local_dH","local_dHe","local_dHe3","local_dZ"};
                        constexpr const char* rel_labels[]={"local_dH_div_H","local_dHe_div_He","local_dHe3_div_He3","local_dX_div_X"};
                        for(int k=0;k<NISO;++k){
                            const int group=k==0?0:k==2?1:k==1?2:3;
                            const auto& limits=control.abundance_change[group];
                            const double current=A[k]*y[i][k];
                            if(current<std::min(limits.absolute_min,limits.relative_min))continue;
                            double change=A[k]*(old_mix[i][k]-y[i][k]);
                            if(!limits.decreases_only)change=std::abs(change);
                            if(change<=0.)continue;
                            if(current>=limits.absolute_min)native_change(change,limits.absolute,abs_labels[group]);
                            if(current>0.&&current>=limits.relative_min)native_change(change/current,limits.relative,rel_labels[group]);
                        }
                    }
                if(out.hard>1.)return finish();
                }
                if(control.local_luminosity_min>0.&&control.local_luminosity.active()){
                    for(int i=n-1;i>=0;--i){
                        if(now[i].l>0.&&now[i].l/Ls>=control.local_luminosity_min)
                            native_change((now[i].l-old[i].l)/now[i].l,control.local_luminosity,"local_luminosity");
                        if(out.hard>1.)return finish();
                    }
                }
                constexpr double Cell::* local_quantity[]={&Cell::t,&Cell::rho,&Cell::p,&Cell::u,&Cell::r};
                constexpr const char* local_labels[]={"local_T","local_rho","local_P","local_E","local_R"};
                for(int j:{2,1,0,3,4}){
                    const auto& limit=control.local_change[j];
                    if(limit.min_log>=1e90||(limit.soft<=0.&&limit.hard<=0.))continue;
                    for(int i=n-1;i>=0;--i){
                        const double after=now[i].*local_quantity[j],before=old[i].*local_quantity[j];
                        if(after>0.&&before>0.&&std::log10(after)>=limit.min_log)
                            native_change(j==3?(after-before)/after/std::log(10.):log_change(after,before),{limit.soft,limit.hard},local_labels[j]);
                        if(out.hard>1.)return finish();
                    }
                }
                // check_lgL_nuc_cat_change (represented reaction categories only).
                double max_category_change=0.;
                const double min_category=control.local_nuclear_category.active()?std::pow(10.,control.local_category_min_log):0.;
                if(control.local_nuclear_category.active()&&step_start_power.size()==power_channels.size())
                    for(int i=n-1;i>=0;--i){
                        const auto& before=step_start_power[i];const auto& after=power_channels[i];
                    if(control.local_nuclear_category.active()&&
                       boundary_distance(mix_boundaries,i,false)>=control.nuclear_mix_distance*mass){
                        for(int k=0;k<NPOWER;++k){
                            if(!control.limit_nuclear_category[k])continue;
                            const double p0=before[k]*(dm[i]/Ls),p1=after[k]*(dm[i]/Ls);
                            if(p0>=min_category&&p1>=min_category)
                                max_category_change=std::max(max_category_change,std::abs(p1-p0));
                        }
                    }
                    }
                if(max_category_change>0.)
                    check(std::max(0.,std::log10(max_category_change)),control.local_nuclear_category,"local_nuclear_category");
                if(out.hard>1.)return finish();
                auto power=[](const Model& a){
                    std::array<double,4> result{};
                    for(int i=0;i<a.n;++i){
                        result[0]+=a.dm[i]*(a.pp[i]+a.cn[i])/Ls;
                        result[1]+=a.dm[i]*a.he[i]/Ls;
                        result[2]+=a.dm[i]*a.heavy[i]/Ls;
                    }
                    result[3]=result[0]+result[1]+result[2];
                    return result;
                };
                const auto before=power(base),after=power(*this);
                constexpr const char* power_labels[]={"L_nuc_H","L_nuc_He","L_nuc_Z","L_nuc"};
                for(int k=0;k<4;++k){
                    auto limit=control.nuclear_power[k];
                    if(k==3){
                        if(std::log10(Tmax)>control.max_lgT_for_lgL_nuc_limit)continue;
                        if(std::log10(Tmax)>control.delta_lgL_nuc_at_high_T_limit_lgT_min){limit.soft=control.nuclear_power_high_T.soft;limit.hard=control.nuclear_power_high_T.hard;}
                    }
                    if(!(before[k]>0.&&after[k]>0.)||std::log10(after[k])<limit.min_log)continue;
                    if(k<3&&after[k]<std::pow(10.,-limit.relative_dex)*std::max(after[(k+1)%3],after[(k+2)%3]))continue;
                    const double drop=(after[k]<before[k]?limit.drop_factor:1.)*control.time_delta_coeff;
                    const double change=std::abs(log_change(after[k],before[k]));
                    if(limit.soft>0.&&change>limit.soft*drop)
                        out.suggest(std::pow(control.timestep_dt_factor,1.-change/(limit.soft*drop)),power_labels[k]);
                    hard_ratio(change,limit.hard*drop,power_labels[k]);
                    if(out.hard>1.)return finish();
                }
                const double dl=now.back().l>0.&&base.now.back().l>0.
                    ?log_change(now.back().l,base.now.back().l):0.;
                const double dteff=log_change(teff(),base.teff());
                // Core-H exhausted, redward, developing a H-rich convective envelope.
                if(base.y.front()[0]<.01&&4.*base.y.front()[2]>.1&&
                   base.y.back()[0]>.1&&teff()<12000.&&dteff<0.){
                    const double f0=base.hydrogen_envelope_convection_fraction(),f1=hydrogen_envelope_convection_fraction();
                    const double growth=f1-f0;
                    if(growth>.002||(f0>.005&&f0<.95&&f1>.005)){
                        // Boundary jumps receive a soft mass check, while continuous
                        // Teff receives the hard check. Do not let a retreating
                        // boundary in one step cancel the redward resolution guard.
                        const double mass_target=control.hg_convective_growth_soft*control.time_delta_coeff;
                        const double temp_target=control.hg_convective_teff_soft*control.time_delta_coeff;
                        const double temp_ratio=temp_target>0.?-dteff/temp_target:0.;
                        // A topology jump alone must not keep halving a vanishing timestep.
                        const double resolved_growth=std::max(0.,growth)*std::clamp(temp_target>0.?temp_ratio:1.,0.,1.);
                        native_change(resolved_growth,{control.hg_convective_growth_soft,-1.},"HG_envelope_growth");
                        native_change(dteff,{control.hg_convective_teff_soft,control.hg_convective_teff_hard},"HG_envelope_Teff");
                        const double growth_ratio=mass_target>0.?resolved_growth/mass_target:0.;
                        const double hg_ratio=std::max(growth_ratio,temp_ratio);
                        if(hg_ratio>1.)out.hg_response=std::max(.5,1./hg_ratio);
                    }
                }
                if(out.hard>1.)return finish();
                native_change(dteff,control.effective_temperature,"Teff");
                if(out.hard>1.)return finish();
                native_change(log_change(now.front().rho,old.front().rho),control.central_structure[1],"center_rho");
                if(out.hard>1.)return finish();
                if(!control.central_temperature_after_zams||A[0]*y.front()[0]<=.1||
                    (now.back().l>0.&&after[3]*Ls/now.back().l>=control.near_zams_nuclear_ratio))
                    native_change(log_change(now.front().t,old.front().t),control.central_structure[0],"center_T");
                if(out.hard>1.)return finish();
                // check_dlgT_max_change and check_dlgT_max_at_high_T_change.
                if(control.maximum_temperature_min_log>=0.&&std::log10(Tmax)>=control.maximum_temperature_min_log&&
                    (!control.maximum_temperature_after_zams||A[0]*y.front()[0]<=.1||
                     (now.back().l>0.&&after[3]*Ls/now.back().l>=control.near_zams_nuclear_ratio)))
                    native_change(log_change(Tmax,Tmax0),control.maximum_temperature,"max_T");
                if(out.hard>1.)return finish();
                if(control.maximum_temperature_high_min_log>=0.&&std::log10(Tmax)>=control.maximum_temperature_high_min_log)
                    native_change(log_change(Tmax,Tmax0),control.maximum_temperature_high,"max_T_high");
                if(out.hard>1.)return finish();
                native_change(log_change(now.front().p,old.front().p),control.central_structure[2],"center_P");
                if(out.hard>1.)return finish();
                if(control.high_temperature_ye.active())
                    for(int i=n-1;i>=0;--i){
                        if(now[i].t>=control.ye_min_temperature)
                            native_change(electron_fraction(y[i])-electron_fraction(old_mix[i]),control.high_temperature_ye,"local_high_T_Ye");
                        if(out.hard>1.)return finish();
                    }
                if(control.local_nuclear_rate.active()&&step_start_power.size()==power_channels.size())
                    for(int i=n-1;i>=0;--i){
                        const int inner=std::max(0,i-1);
                        const auto& before=step_start_power[i];const auto& after=power_channels[i];
                    if(control.local_nuclear_rate.active()&&mix_types[i]!=1&&mix_types[inner]!=1){
                        const double p0=std::accumulate(before.begin(),before.end(),0.);
                        const double p1=std::accumulate(after.begin(),after.end(),0.);
                        const double hp=now[i].p*now[i].r*now[i].r/(now[i].rho*G*m[i]);
                        if(p0>=1.&&p1>p0&&boundary_distance(conv_boundaries,i,true)>hp)
                            native_change(log_change(p1,p0),control.local_nuclear_rate,"local_nuclear_rate");
                    }
                if(out.hard>1.)return finish();
                    }
                // check_dX_div_X_cntr: upstream compares X directly with min/max,
                // including the default negative minimum (not log10(X)).
                for(int k=0;k<NISO;++k){
                    const double X=A[k]*y.front()[k],dX=X-A[k]*old_mix.front()[k];
                    if(X<=0.||X<control.central_relative_min||X>control.central_relative_max||
                        (control.central_relative_drop_only&&dX>0.))continue;
                    native_change(dX/X,control.central_relative_abundance,"center_dX_div_X");
                    if(out.hard>1.)return finish();
                }
                // Native check_lg_XNe_cntr and check_lg_XSi_cntr
                // both reference io16; preserve the upstream source behavior.
                constexpr int log_isotopes[]={0,2,3,5,5,5};
                constexpr const char* log_labels[]={"center_lg_XH","center_lg_XHe","center_lg_XC","center_lg_XO","center_lg_XNe","center_lg_XSi"};
                double previous_dominant=0.;
                for(int j:{0,1,2,4,3,5}){
                    const int k=log_isotopes[j];
                    const double current=A[k]*y.front()[k];
                    if(current>=std::max(1e-10,previous_dominant)&&control.central_log_abundance[j].active()){
                        const double lx=std::log10(current);
                        const double lx_old=std::log10(std::max(1e-99,A[k]*old_mix.front()[k]));
                        if(lx>=control.central_log_abundance_min[j]&&lx<=control.central_log_abundance_max[j]&&
                           (!control.central_log_abundance_drop_only[j]||lx<lx_old))
                            native_change(lx-lx_old,control.central_log_abundance[j],log_labels[j]);
                    }
                    if(out.hard>1.)return finish();
                    if(j<3)previous_dominant=std::max(previous_dominant,current);
                }
                constexpr int central_isotopes[]={0,2,3,6,5,8};
                constexpr const char* central_labels[]={"center_XH","center_XHe","center_XC","center_XNe","center_XO","center_XSi"};
                for(int j=0;j<6;++j){
                    const int k=central_isotopes[j];
                    native_change(A[k]*(y.front()[k]-old_mix.front()[k]),control.central_abundance[j],central_labels[j]);
                    if(out.hard>1.)return finish();
                }
                native_change(log_change(mass,base.mass),control.mass_change,"stellar_mass");
                if(out.hard>1.)return finish();
                if(control.mass_loss_rate_change.active()){
                    const double diff=std::abs(mdot-base.mdot);
                    const double scale=control.mass_loss_atol+control.mass_loss_rtol*std::max(std::abs(mdot),std::abs(base.mdot));
                    if(diff>0.)native_change(scale>0.?diff/scale:std::numeric_limits<double>::infinity(),
                                    control.mass_loss_rate_change,"mass_loss_rate");
                }
                if(out.hard>1.)return finish();
                if(now.back().l/Ls>=control.surface_luminosity_min)
                    native_change(dl,control.surface_luminosity,"luminosity");
                if(out.hard>1.)return finish();
                // star_utils::eval_min_cell_collapse_time (v layout only).
                if(v_flag&&!velocity_is_u&&control.cell_collapse.active()){
                    double r0=0.,v0=0.,min_time=1e99;
                    bool valid=true;
                    for(int i=0;i<n-1;++i){
                        const double r1=now[i].r,v1=now[i].radial_v;
                        if(r1<=r0){valid=false;break;}
                        if(v0>v1)min_time=std::min(min_time,(r1-r0)/(v0-v1));
                        r0=r1;v0=v1;
                    }
                    if(valid&&min_time>=1e-30)native_change(dt/min_time,control.cell_collapse,"cell_collapse");
                    if(out.hard>1.)return finish();
                }
                // Source gates sound-crossing by the soft limit, not by v_flag.
                if(control.sound_crossing.soft>0.){
                    double min_crossing=1e99;
                    for(int i=n-1;i>=0;--i){
                        const auto& z=now[i];
                        const double width=z.r-(i?now[i-1].r:0.);
                        const double cs=rc0::sound_speed(z.rho,z.p,z.t,z.dPdrho,z.dPdT,z.ad);
                        if(width>0.&&cs>0.)min_crossing=std::min(min_crossing,width/cs);
                    }
                    native_change(dt/min_crossing,control.sound_crossing,"sound_crossing");
                    if(out.hard>1.)return finish();
                }
                if(control.hr_distance.active()&&now.back().l>0.&&base.now.back().l>0.)
                    native_change(std::hypot(control.hr_luminosity_weight*dl,control.hr_temperature_weight*dteff),
                          control.hr_distance,"HR_distance");
                if(out.hard>1.)return finish();
                const double energy_error=std::max(std::abs(dedt_error_rel),std::abs(energy_balance_rel));
                check(energy_error,{control.energy_error_limit,control.energy_error_hard_limit},"energy_error");
                if(control.total_energy_error.active()||control.total_energy_error_rate.active()){
                    check(dedt_error_total_norm,control.total_energy_error,"total_energy_error");
                    check(dedt_error_total_norm/dt,control.total_energy_error_rate,"total_energy_error_rate");
                }
                if(out.hard>1.)return finish();
                hard_ratio(nuclear_drop,control.nuclear_depletion_hard_limit*control.time_delta_coeff,"nuclear_depletion");
                double depletion_limit=control.nuclear_depletion_limit*control.time_delta_coeff;
                const auto hottest=std::max_element(now.begin(),now.end(),[](const Cell& a,const Cell& b){return a.t<b.t;});
                if(hottest->t>=std::pow(10.,9.45)&&control.nuclear_depletion_high_t>0.)
                    depletion_limit=control.nuclear_depletion_high_t;
                const double min_time=control.nuclear_depletion_min_years*year;
                if(depletion_limit>0.&&dt>=min_time){
                    const double ratio=min_time>0.?std::min(dt/min_time,nuclear_drop/depletion_limit):nuclear_drop/depletion_limit;
                    if(ratio>1.)out.suggest(ratio,"nuclear_depletion");
                }
                if(out.hard>1.)return finish();
                return finish();
            }
            void update_ledoux_cell_legacy() {
                // Composition contribution to the Ledoux criterion. Each zone reads
                // immutable neighbouring states and writes only its own coefficient.
                if (n < 2) { std::fill(ledoux.begin(), ledoux.end(), 0.); return; }
                executor->for_each(n, [&](int i) {
                    const auto& a = now[i];
                    const auto& gas=cached_micro(i,a.rho,a.t,y[i]).eos_result.value;
                    const double chi_t = gas.chi_t;
                    if (!(chi_t > 1e-12) || !std::isfinite(chi_t)) {
                        ledoux[i] = 0.; return;
                    }
                    const int left = i ? i - 1 : i;
                    const int right = i + 1 < n ? i + 1 : i;
                    if (left == right) { ledoux[i] = 0.; return; }
                    const double pc = std::log(gas.p);
                    auto composition_pressure=[&](int k,int side){
                        if(k==i)return gas.p;
                        const auto inputs=zp::thermal_key(a.rho,a.t,y[k]);
                        const auto& current=physics->zones[i].current.eos_result;
                        auto& scratch=physics->zones[i].composition[side];
                        return zp::reuse_or_get(current,scratch,inputs,[&]{return eos(a.rho,a.t,y[k]);}).p;
                    };
                    const double pl=composition_pressure(left,0),pr=composition_pressure(right,1);
                    const double xl = std::log(now[left].p), xc = std::log(a.p), xr = std::log(now[right].p);
                    const double fl = std::log(pl), fc = pc, fr = std::log(pr);
                    double slope = 0.;
                    if (i == 0) {
                        const double h = xr - xc;
                        if (std::abs(h) > 1e-12)slope = (fr - fc) / h;
                    }
                    else if (i == n - 1) {
                        const double h = xc - xl;
                        if (std::abs(h) > 1e-12)slope = (fc - fl) / h;
                    }
                    else {
                        const double hl = std::abs(xc - xl), hr = std::abs(xr - xc);
                        if (hl > 1e-12 && hr > 1e-12) {
                            const double dl = (fc - fl) / (xc - xl), dr = (fr - fc) / (xr - xc);
                            if (dl * dr > 0.) {
                                const double w1 = 2 * hr + hl, w2 = hr + 2 * hl;
                                slope = (w1 + w2) / (w1 / dl + w2 / dr);
                            }
                        }
                    }
                    ledoux[i] = -slope / chi_t;
                    if (!std::isfinite(ledoux[i]))ledoux[i] = 0.;
                    });
            }
            void update_ledoux(){
                bind_physics();
                ledoux_face.assign(n,0.);
                const char* mode=std::getenv("EXPLODEV_LEDOUX_DISCRETIZATION");
                if(mode&&std::string(mode)=="cell"){
                    update_ledoux_cell_legacy();
                    for(int i=0;i+1<n;i++){
                        double w=dm[i]/(dm[i]+dm[i+1]);ledoux_face[i]=(1-w)*ledoux[i]+w*ledoux[i+1];
                    }return;
                }
                if(n<2){std::fill(ledoux.begin(),ledoux.end(),0.);return;}
                // MHM-style composition pressure contrast at fixed face rho,T.
                // Hydrostatic derivative replaces an inverted/zero pressure jump.
                executor->for_each(n-1,[&](int i){
                    const auto& a=now[i];const auto& b=now[i+1];
                    const auto inputs=zp::key(std::array{a.rho,a.t,a.p,a.dPdT,b.rho,b.t,b.p,b.dPdT,
                        a.r,dm[i],dm[i+1],m[i]},y[i],y[i+1]);
                    ledoux_face[i]=physics->zones[i].face_ledoux.get(inputs,[&]{
                        return composition_ledoux(i,a,b,y[i],y[i+1]);
                    });
                });
                // Our composition and mixing coefficients are cell-centered.
                // Integrate the two adjacent face derivatives over the local
                // pressure interval; keep the face values for the structure eq.
                ledoux.front()=ledoux_face.front();ledoux.back()=ledoux_face[n-2];
                executor->for_each(n-2,[&](int j){int i=j+1;
                    double l=std::abs(std::log(now[i].p/now[i-1].p)),r=std::abs(std::log(now[i+1].p/now[i].p));
                    if(l+r>1e-30)ledoux[i]=(l*ledoux_face[i-1]+r*ledoux_face[i])/(l+r);
                    else ledoux[i]=.5*(ledoux_face[i-1]+ledoux_face[i]);
                });
            }
            double composition_jump(int a,int b)const {
                double jump=0.;
                for(int k=0;k<NISO;++k)jump=std::max(jump,A[k]*std::abs(y[a][k]-y[b][k]));
                return jump;
            }
            double mixing_margin(int i)const {
                return (now[i].radgrad-now[i].ad-ledoux[i])/std::max(1e-6,now[i].ad);
            }
            bool quiet_mixing_cell(int i)const {
                const auto& z=now[i];
                const double power=std::abs(pp[i])+std::abs(cn[i])+std::abs(he[i])+std::abs(heavy[i]);
                return std::abs(ledoux[i])<=.025*z.ad &&
                    power*dm[i]<=1e-5*std::max(1e-6*Ls,std::abs(z.l)) &&
                    power*dt<=1e-4*z.cp*z.t;
            }

            std::vector<double> reconstruct_convection(double previous_dt) const {
                if(former_convection.empty()||
                   std::none_of(former_convection.begin(),former_convection.end(),[](auto flag){return flag!=0;}))return {};
                std::vector<double> corrections(n-1,0.);
                for(int i=0;i+1<n;++i){
                    const int j=i+1;
                    if(!former_convection[i]||!former_convection[j]||!quiet_mixing_cell(i)||!quiet_mixing_cell(j))continue;
                    const bool departed_left=mix_types[i]==0||mix_types[i]==2;
                    const bool departed_right=mix_types[j]==0||mix_types[j]==2;
                    if(!(departed_left||mix_types[i]==1)||!(departed_right||mix_types[j]==1))continue;
                    const double margin=std::max(departed_left?-mixing_margin(i):0.,
                                                 departed_right?-mixing_margin(j):0.);
                    corrections[i]=mixing_boundary::reconstruct_face(true,departed_left||departed_right,
                        margin,composition_jump(i,j),dm[i],dm[j],dt,previous_dt);
                }
                return corrections;
            }

            double central_fermi_ratio() const {
                if(n<1||!(now.front().ne>0.)||!(now.front().t>0.))
                    return std::numeric_limits<double>::infinity();
                const double xr=h/(2*pi*me*c)*std::cbrt(3*pi*pi*now.front().ne);
                return me*c*c*xr*xr/((std::hypot(1.,xr)+1.)*kb*now.front().t);
            }

            bool strong_h_shell_flash()const {
                if(n<2||y.front()[0]>=1e-3)return false;
                long double lh=0.;double peak=0.;
                for(int i=0;i<n;++i){const double e=std::max(0.,pp[i]+cn[i]);lh+=dm[i]*e;peak=std::max(peak,e);}
                return peak>1.&&pp.front()+cn.front()<.01*peak&&
                    now.back().l>0.&&lh>10.*now.back().l;
            }
            struct FlashControl {double dt_seconds=std::numeric_limits<double>::infinity(); bool strong=false;};
            FlashControl legacy_mixing_flash_control(std::vector<unsigned char>* layers=nullptr) const {
                FlashControl result;
                if(legacy_solver||n<2)return result;
                for(int ch=0;ch<3;++ch){
                    auto power=[&](int i){return std::max(0.,ch==0?pp[i]+cn[i]:ch==1?he[i]:heavy[i]);};
                    long double lum=0.;double peak=0.;
                    for(int i=0;i<n;++i){const double e=power(i);lum+=dm[i]*e;peak=std::max(peak,e);}
                    if(lum<1e-4*Ls||peak<1.)continue;
                    const bool strong=lum>3.*std::max(1e-6*Ls,now.back().l);
                    for(int i=0;i<n;++i){
                        const auto& z=now[i]; const double e=power(i);
                        if(e<std::max(1.,.01*peak)||e<=eps_neu[i]||!(z.cp>0.)||!(z.ne>0.)||!(z.t>0.))continue;
                        // Relativistic Fermi kinetic energy, evaluated without
                        // cancellation in the nonrelativistic limit.
                        const double pf=h/(2*pi)*std::cbrt(3*pi*pi*z.ne);
                        const double xr=pf/(me*c);
                        const double eta=me*c*c*xr*xr/((std::hypot(1.,xr)+1.)*kb*z.t);
                        if(!strong&&eta<2.)continue;
                        if(layers && (strong || z.cp*z.t/e < 1.e4*year)){
                            for(int j=std::max(0,i-2);j<=std::min(n-1,i+2);++j)
                                (*layers)[j]=1;
                        }
                        result.strong|=strong;
                        const double limit=cfg.flash_heating_fraction*z.cp*z.t/e;
                        if(std::isfinite(limit)&&limit>0.)result.dt_seconds=std::min(result.dt_seconds,limit);
                    }
                }
                return result;
            }

            // Shared static/frozen conductance assembly; audit recomputes it at the published state.
            struct FaceMixAudit { double gradr=0.,grada=0.,B=0.,min_D=0.,mlt_D=0.,D=0.,conductance=0.; int mlt_kind=0,branch=0; };
            FaceMixAudit assemble_face_mixing(int i,const std::vector<Cell>& states,const std::vector<double>& diffusion) const {
                const auto& az=states[i];const auto& bz=states[i+1];
                const auto f=face_state(i,az.t,bz.t,az.rho,bz.rho,az.p,bz.p,az.kap,bz.kap,az.cp,bz.cp,az.ad,bz.ad,az.dPdrho,bz.dPdrho,az.dPdT,bz.dPdT,az.u,bz.u,az.r,az.l,bz.r,az.radial_v,bz.radial_v);
                FaceMixAudit a; a.gradr=f.gradr; a.grada=f.grada; a.B=ledoux_face[i];
                double d=std::min(diffusion[i],diffusion[i+1]); a.min_D=d;
                if(cfg.solver.coupled_newton.mlt_implementation!=0&&!force_radiative(i)&&mlt_temperature_allowed(i,az.t)){
                    const auto tr=transport_face(i,f,f.grada+ledoux_face[i]);
                    a.mlt_kind=tr.mixing_type; a.mlt_D=tr.D;
                    if(cfg.solver.coupled_newton.static_mlt_face_chemical_override||tdc_allowed(i)){
                        if(tr.mixing_type==1){d=tr.D;a.branch=1;}
                        else if(mix_types[i]==1&&mix_types[i+1]==1){d=0.;a.branch=2;}
                    }
                }
                const double rho_face=cfg.solver.coupled_newton.mlt_implementation==0?.5*(az.rho+bz.rho):f.rho;
                a.D=d; a.conductance=numerics::diffusion_conductance(d,az.r,rho_face,4*pi,.5*(dm[i]+dm[i+1]));
                return a;
            }
            void mixing() {
                bind_physics();
                auto& work=physics->mixing;
                auto& hp=work.hp; hp.resize(n);
                auto& mid=work.mid; mid.resize(n);
                auto& raw_conv=work.raw_conv; raw_conv.resize(n);
                auto& conv=work.conv; conv.resize(n);
                auto& conv_excess=work.excess; conv_excess.resize(n);
                auto& is_convective=work.convective; is_convective.resize(n);
                work.raw_kind.resize(n); work.raw_diffusion.resize(n);
                executor->for_each(n, [&](int i) {
                    const auto& z=now[i];
                    const double inner_radius=i ? now[i-1].r : 0.;
                    const auto inputs=std::array{z.r,inner_radius,z.p,z.rho,z.t,z.kap,z.ad,z.radgrad,
                        z.cp,z.dPdrho,z.dPdT,m[i],mlt_alpha,ledoux[i],cfg.mix.alpha_semiconvection,
                        cfg.mix.thermohaline_coeff,double(cfg.mix.thermohaline)};
                    const auto& local=physics->zones[i].local_mixing.get(inputs,[&]{
                        zp::MixingLocal result;
                        result.mid=.5*(z.r+inner_radius);
                        const double g=G*m[i]/(z.r*z.r);
                        result.hp=z.p/(z.rho*g);
                        const double len=std::min(mlt_alpha*result.hp,result.mid);
                        result.excess=z.radgrad-z.ad-ledoux[i];
                        result.convective=result.excess>0.;
                        if(result.convective){
                            Gas gas{};
                            gas.p=z.p; gas.u=z.u; gas.ne=z.ne;
                            gas.ad=z.ad; gas.cp=z.cp;
                            gas.dPdrho=z.dPdrho; gas.dPdT=z.dPdT;
                            result.mlt=cox_mlt(z.radgrad,gas,z.rho,z.t,z.kap,
                                g,result.mid,mlt_alpha,ledoux[i]);
                            result.convection=result.mlt.diffusion;
                            result.diffusion=result.convection;
                            result.kind=1;
                        }else{
                            const double K=4*rad*c*z.t*z.t*z.t/(3*z.kap*z.rho*z.rho*z.cp);
                            const double den=1-z.ad*z.t*z.dPdT/z.p;
                            const double cs=std::sqrt(std::max(0.,z.dPdrho/(den>0?den:1.)));
                            const bool thermohaline_active=cfg.mix.thermohaline&&ledoux[i]<0.&&z.radgrad<z.ad;
                            const double th_coeff=thermohaline_active ? cfg.mix.thermohaline_coeff : 0.;
                            const auto dd=double_diffusive(z.radgrad,z.ad,ledoux[i],K,len*cs/3,
                                cfg.mix.alpha_semiconvection,th_coeff);
                            if(!std::isfinite(dd.diffusion)||dd.diffusion<0.)
                                throw std::domain_error("Invalid double-diffusive coefficient, zone "+std::to_string(i));
                            result.diffusion=dd.diffusion;
                            result.kind=dd.kind;
                        }
                        return result;
                    });
                    mid[i]=local.mid; hp[i]=local.hp; conv_excess[i]=local.excess;
                    raw_conv[i]=conv[i]=local.convection;
                    is_convective[i]=local.convective;
                    D[i]=local.diffusion; mix_types[i]=local.kind;
                    work.raw_kind[i]=local.kind; work.raw_diffusion[i]=local.diffusion;
                    if(tdc_allowed(i)&&mlt_temperature_allowed(i,z.t)){
                        const auto& b=now[i+1];
                        const auto f=face_state(i,z.t,b.t,z.rho,b.rho,z.p,b.p,z.kap,b.kap,z.cp,b.cp,z.ad,b.ad,z.dPdrho,b.dPdrho,z.dPdT,b.dPdT,z.u,b.u,z.r,z.l,b.r,z.radial_v,b.radial_v);
                        const auto tr=transport_face(i,f,f.grada+ledoux_face[i]);
                        if(tr.mixing_type==1){D[i]=raw_conv[i]=conv[i]=tr.D;mix_types[i]=1;is_convective[i]=true;}
                        else if(local.kind==1){D[i]=raw_conv[i]=conv[i]=0.;mix_types[i]=0;is_convective[i]=false;}
                    }
                });

                mix_singletons=mix_gaps=0;
                const bool beta2c=cfg.solver.coupled_newton.mlt_implementation==0;
                std::vector<mixing_boundary::Edit> edits;
                if(beta2c){
                    edits.assign(n,mixing_boundary::Edit::none);
                    for(int i=1;i+1<n;++i){
                        const auto a=mix_types[i-1],b=mix_types[i],c=mix_types[i+1];
                        if(!((b==1&&a!=1&&c!=1)||(b==0&&a==1&&c==1)))continue;
                        const double span=.5*std::abs(std::log(now[i-1].p/now[i+1].p));
                        edits[i]=mixing_boundary::topology({a,b,c},mixing_margin(i),span,
                            std::max(composition_jump(i-1,i),composition_jump(i,i+1)),
                            quiet_mixing_cell(i)&&dm[i]<=2.*std::max(dm[i-1],dm[i+1]));
                    }
                    for(int i=1;i+1<n;++i)if(edits[i]==mixing_boundary::Edit::suppress_singleton){
                        is_convective[i]=false;
                        raw_conv[i]=conv[i]=D[i]=0.;
                        mix_types[i]=0;
                        ++mix_singletons;
                    }

                }else{
                    // mix_info: operate on diffusion conductance for
                    // singleton edits, then fill separately configured gaps in Hp.
                    std::vector<unsigned char> edited_faces(n,0);
                    auto set_mixing=[&](int i,int kind,double diffusion){
                        // mix_info::set_use_gradr clears both transport and
                        // mixing. A later topology edit may restore convection.
                        edited_faces[i]=kind==0 || (kind!=1 && is_convective[i]) ||
                            (kind!=1 && edited_faces[i]);
                        mix_types[i]=kind;D[i]=diffusion;
                        is_convective[i]=kind==1;
                        raw_conv[i]=conv[i]=kind==1?diffusion:0.;
                    };
                    const auto prior_D=D;
                    const auto prior_type=mix_types;
                    auto area_rho=[&](int i){
                        return 4*pi*now[i].r*now[i].r*now[i].rho;
                    };
                    for(int i=0;i<n;++i){
                        const int inner=std::max(0,i-1),outer=std::min(n-1,i+1);
                        if(prior_D[i]==0.&&((i==0&&prior_D[outer]>0.)||(i==n-1&&prior_D[inner]>0.)||
                            (prior_D[inner]>0.&&prior_D[outer]>0.))){
                            const double a=area_rho(inner)/area_rho(i);
                            const double b=area_rho(outer)/area_rho(i);
                            set_mixing(i,std::max(prior_type[inner],prior_type[outer]),
                                i==0?prior_D[outer]:i==n-1?prior_D[inner]:
                                .5*(prior_D[inner]*a*a+prior_D[outer]*b*b));
                            ++mix_singletons;
                        }else if(cfg.mix.remove_mixing_singletons&&prior_D[i]>0.&&
                                 (i==0||prior_D[inner]==0.)&&(i==n-1||prior_D[outer]==0.)){
                            set_mixing(i,0,0.);
                            ++mix_singletons;
                        }
                    }
                    auto close_gap=[&](int kind,double min_gap,bool dropout){
                        if(min_gap<0.)return;
                        int previous=-1;
                        for(int i=0;i<n;++i){
                            if(mix_types[i]!=kind)continue;
                            if(previous>=0&&i>previous+1&&mid[i]-mid[previous]<hp[previous]*min_gap){
                                bool eligible=true;
                                if(dropout)for(int k=previous+1;k<i;++k)
                                    eligible=eligible&&mix_types[k]==0&&ledoux[k]<=1e-3;
                                if(eligible){
                                    for(int k=previous+1;k<i;++k){
                                        const double f=dropout?(m[k]-m[previous])/(m[i]-m[previous]):.5;
                                        set_mixing(k,kind,(1.-f)*D[previous]+f*D[i]);
                                    }
                                    ++mix_gaps;
                                }
                            }
                            previous=i;
                        }
                    };
                    close_gap(1,cfg.mix.min_convective_gap,false);
                    close_gap(4,cfg.mix.min_thermohaline_gap,false);
                    close_gap(4,cfg.mix.min_thermohaline_dropout,true);
                    close_gap(3,cfg.mix.min_semiconvection_gap,false);
                }
                // Cell-centred singleton/gap edits control chemical mixing only.
                // The face MLT stability calculation supplies heat transport;
                // do not force a distinct face radiative from a cell edit.
                const auto previous_radiative=radiative_faces;
                radiative_faces.assign(n,0);
                executor->for_each(n,[&](int i){
                    if(i<int(previous_radiative.size())&&previous_radiative[i]){
                        const Cell thermo=now[i];
                        now[i]=cell(i,x[i],&thermo);
                    }
                });

                // Only targets in convective zones are smoothed. Each task reads
                // the immutable raw diffusion values from the preceding pass.
                executor->for_each(n, [&](int i) {
                    if (!is_convective[i])return;
                    double sum = 2 * raw_conv[i], weight = 2.;
                    if (i > 0 && is_convective[i - 1]) { sum += raw_conv[i - 1]; weight += 1.; }
                    if (i + 1 < n && is_convective[i + 1]) { sum += raw_conv[i + 1]; weight += 1.; }
                    conv[i] = sum / weight;
                    D[i] = conv[i];
                    });

                // The original outward overshoot profile is evaluated per target
                // stable zone. Each target can receive at most one contribution from
                // the nearest convective boundary on either side; this removes write
                // races while preserving the same boundary-to-envelope construction.
                auto& left_conv=work.left; left_conv.resize(n);
                auto& right_conv=work.right; right_conv.resize(n);
                // add_overshooting stops its exponential tail
                // at an unsmoothed composition barrier. For detached H flashes,
                // scale the cutoff by the local gradients so weak stabilizing
                // interfaces and ordinary envelope overshoot remain eligible.
                const bool protect_fuel_barrier=beta2c&&strong_h_shell_flash();
                double peak_h=0.;
                if (protect_fuel_barrier)
                    for (int i=0;i<n;++i) peak_h=std::max(peak_h,pp[i]+cn[i]);
                auto fuel_barrier=[&](int i) {
                    if(!protect_fuel_barrier||i<0||i+1>=n||std::abs(y[i+1][0]-y[i][0])<=.01)
                        return false;
                    const auto& inner=now[i];
                    const auto& outer=now[i+1];
                    const double ad=std::max(inner.ad,outer.ad);
                    if(ledoux_face[i]<=ad)return false;
                    const double radgrad=std::max(inner.radgrad,outer.radgrad);
                    if(std::max(pp[i]+cn[i],pp[i+1]+cn[i+1])>=.01*peak_h&&ledoux_face[i]>radgrad)
                        return true;
                    // A detached pulse can move a second, cooler boundary above
                    // the nuclear maximum. Test the actual face stratification.
                    if(is_convective[i]==is_convective[i+1])return false;
                    const double w=dm[i]/(dm[i]+dm[i+1]);
                    const double tf=std::exp((1.-w)*std::log(inner.t)+w*std::log(outer.t));
                    const double pf=std::exp((1.-w)*std::log(inner.p)+w*std::log(outer.p));
                    const double kf=std::exp((1.-w)*std::log(inner.kap)+w*std::log(outer.kap));
                    const double adf=(1.-w)*inner.ad+w*outer.ad;
                    const double radf=3.*kf*inner.l*pf/(16.*pi*rad*c*G*m[i]*std::pow(tf,4));
                    return radf<adf+ledoux_face[i];
                };
                mix_fuel_barriers=0;
                int last_conv = -1;
                for (int i = 0; i < n; i++) {
                    if (fuel_barrier(i-1)) {
                        last_conv=-1;
                        ++mix_fuel_barriers;
                    }
                    left_conv[i] = last_conv;
                    if (is_convective[i])last_conv = i;
                }
                last_conv = -1;
                for (int i = n - 1; i >= 0; i--) {
                    if (fuel_barrier(i)) last_conv=-1;
                    right_conv[i] = last_conv;
                    if (is_convective[i])last_conv = i;
                }
                // Precompute each boundary once; no interpolation across a different convective zone.
                auto& outward_ref=work.outward_ref; outward_ref.resize(n);
                auto& inward_ref=work.inward_ref; inward_ref.resize(n);
                auto& outward_d=work.outward_d; outward_d.resize(n);
                auto& inward_d=work.inward_d; inward_d.resize(n);
                auto& outward_hp=work.outward_hp; outward_hp.assign(n,0.);
                auto& inward_hp=work.inward_hp; inward_hp.assign(n,0.);
                for(int a=0;a<n;){
                    if(!is_convective[a]){++a;continue;}int b=a;while(b+1<n&&is_convective[b+1])++b;
                    for(int dir:{-1,1}){
                        int source=dir==1?b:a,first=source+dir;
                        if(first<0||first>=n)continue;
                        double den=conv_excess[source]-conv_excess[first];
                        double w=den>0?std::clamp(conv_excess[source]/den,0.,1.):.5;
                        double boundary=mid[source]+w*(mid[first]-mid[source]);
                        double width=now[b].r-(a?now[a-1].r:0.);
                        double H=std::min((1-w)*hp[source]+w*hp[first],width);
                        if(!(H>0))continue;
                        double ref=std::clamp(boundary-dir*cfg.mix.overshoot_f0(mass/Ms)*H,mid[a],mid[b]);
                        auto it=std::lower_bound(mid.begin()+a,mid.begin()+b+1,ref);
                        int j=int(it-mid.begin());double d0=conv[j];
                        if(j>a){double f=(ref-mid[j-1])/(mid[j]-mid[j-1]);d0=(1-f)*conv[j-1]+f*conv[j];}
                        if(dir==1){outward_ref[source]=ref;outward_d[source]=d0;outward_hp[source]=H;}
                        else{inward_ref[source]=ref;inward_d[source]=d0;inward_hp[source]=H;}
                    }a=b+1;
                }
                executor->for_each(n,[&](int k){
                    if(is_convective[k])return;
                    auto boundary=[](int source,const auto& ref,const auto& d0,const auto& H){
                        return source<0||!(H[source]>0)
                            ? std::array{0.,0.,0.} : std::array{ref[source],d0[source],H[source]};
                    };
                    const auto outward=boundary(left_conv[k],outward_ref,outward_d,outward_hp);
                    const auto inward=boundary(right_conv[k],inward_ref,inward_d,inward_hp);
                    const auto inputs=zp::key(std::array{mid[k],mass},outward,inward);
                    const double best=physics->zones[k].overshoot.get(inputs,[&]{
                        const auto contribution=[&](const std::array<double,3>& b){
                            const auto& [ref,d0,H]=b;
                            if(!(H>0.)||cfg.mix.overshoot_f(mass/Ms)<=0.)return 0.;
                            const double v=d0*std::exp(-2*std::abs(mid[k]-ref)/(cfg.mix.overshoot_f(mass/Ms)*H));
                            return v>=100?v:0.;
                        };
                        return std::max(contribution(outward),contribution(inward));
                    });
                    if(best>D[k]){D[k]=best;mix_types[k]=2;}
                });

                if(beta2c&&dt>0.)for(int i=1;i+1<n;++i){
                    if(edits[i]!=mixing_boundary::Edit::connect_gap||!is_convective[i-1]||!is_convective[i+1])continue;
                    const double width=now[i].r-now[i-1].r;
                    const double bridge=std::min(.1*std::min(conv[i-1],conv[i+1]),.1*width*width/dt);
                    if(bridge>D[i]){D[i]=bridge;++mix_gaps;}
                }
                work.rotation_components.assign(n,{});work.rot_D.assign(n,0.);work.mu2.assign(n,0.);
                if(std::none_of(omega.begin(),omega.end(),[](double value){return value!=0.;})){
                    std::fill(nu.begin(),nu.end(),0.);
                    return;
                }
                auto& hyd=work.hydro; hyd.resize(n);
                auto& magD=work.magnetic_d; magD.resize(n);
                auto& magNu=work.magnetic_nu; magNu.resize(n);
                auto& chem=work.chemical; chem.resize(n);
                executor->for_each(n, [&](int i) {
                    const auto& z = now[i];
                    const double om = std::abs(omega[i]);
                    if (om == 0 || conv[i] > 0) {
                        hyd[i]=magD[i]=magNu[i]=0.;
                        return;
                    }
                    const int j = i ? i - 1 : 1;
                    const auto& gas=cached_micro(i,z.rho,z.t,y[i]).eos_result.value;
                    const auto inputs=std::array{omega[i],omega[j],mid[i],mid[j],z.r,m[i],gas.delta,
                        z.ad,z.radgrad,ledoux[i],hp[i],z.t,z.kap,z.rho,gas.cp,mlt_alpha,z.l};
                    const auto& local=physics->zones[i].rotation.get(inputs,[&]{
                        zp::RotationalDiffusion result;
                        const double r=mid[i],g=G*m[i]/(z.r*z.r);
                        const double shear = r * (omega[i] - omega[j]) / (mid[i] - mid[j]);
                        const double delta = gas.delta;
                        const double nt2 = g * delta / hp[i] * (z.ad - z.radgrad), nm2 = g * delta / hp[i] * ledoux[i];
                        const double buoy = std::max(0., nt2 + nm2);
                        const double epicycle = 2 * omega[i] * (2 * omega[i] + shear);
                        const double len = std::min(r, mlt_alpha * hp[i]);
                        const double K = 16 * 5.670374419e-5 * std::pow(z.t, 3) / (3 * z.kap * z.rho * z.rho * gas.cp);
                        if (!(K > 0))throw std::domain_error("invalid thermal diffusivity");
                        const double dsi = len * len / 3 * std::sqrt(std::max(0., .25 * shear * shear - buoy));
                        const double sh = len * len / 3 * std::sqrt(std::max(0., -epicycle - buoy));
                        const double ssi = K * std::clamp((.25 * shear * shear - std::max(0., nm2)) / std::max(nt2, 1e-30), 0., 1.);
                        const double gs = K * std::clamp((-epicycle - std::max(0., nm2)) / std::max(nt2, 1e-30), 0., 1.);
                        const double es=rotation_mixing::es(K,om*om,r,g,m[i],z.l,G,cfg.mix.rotation_es_thermal_limit_factor,cfg.mix.rotation_mu_barrier_factor,nm2,cfg.mix.rotational_mixing_scheme==0);
                        result.mu2=nm2;
                        result.components={cfg.mix.D_DSI_factor*dsi,cfg.mix.D_SH_factor*sh,cfg.mix.D_SSI_factor*ssi,cfg.mix.D_ES_factor*es,cfg.mix.D_GSF_factor*gs};
                        result.hydro=result.components[0]+result.components[1]+result.components[2]+result.components[4]+result.components[3];
                        if (z.t < 1e6 || buoy == 0 || shear == 0)return result;
                        const double eta = 1e13 / std::pow(z.t, 1.5), q = std::abs(shear) / om;
                        const double nt = std::sqrt(std::max(0., nt2)), nm = std::sqrt(std::max(0., nm2));
                        auto threshold = [&](double N) {return std::pow(N, 1.5) * std::pow(eta / (r * r), .25) / std::pow(om, 1.75); };
                        const double qmin = threshold(nm) + threshold(nt) * std::pow(eta / K, .75);
                        if (q <= qmin)return result;
                        const double scale = r * r * om;
                        auto harmonic = [](double a, double b) {return 1 / (1 / a + 1 / b); };
                        const double u = om / std::max(nm, 1e-20), v = om / std::max(nt, 1e-20);
                        const double thermal = v * K / (r * r * std::max(nt, 1e-20));
                        const double nu0 = q * q * std::pow(u, 4), nu1 = std::max(std::sqrt(thermal), q * q * std::pow(v, 4));
                        const double d0 = std::pow(q, 4) * std::pow(u, 6), d1 = std::max(q * std::pow(thermal, .75), std::pow(q, 4) * std::pow(v, 6));
                        result.viscosity = scale * (1 - qmin / q) * harmonic(nu0, nu1) * cfg.mix.D_ST_factor;
                        result.magnetic = scale * (1 - qmin / q) * harmonic(d0, d1) * cfg.mix.D_ST_factor;
                        return result;
                    });
                    hyd[i]=local.hydro; magD[i]=local.magnetic; magNu[i]=local.viscosity;
                    work.mu2[i]=local.mu2;
                    for(int j=0;j<5;++j)work.rotation_components[i][j]=local.components[j];
                    work.rotation_components[i][5]=local.magnetic;
                    });
                auto smooth_zones = [&](std::vector<double>& a, int width) {
                    auto& original=work.smoothing;
                    original.assign(a.begin(),a.end());
                    executor->for_each(n, [&](int i) {
                        const int lo = std::max(0, i - width / 2), hi = std::min(n - 1, i + width / 2);
                        double sum = 0;
                        for (int j = lo; j <= hi; j++)sum += original[j];
                        a[i] = sum / (hi - lo + 1);
                        });
                    };
                work.raw_rotation.resize(n);
                for(int i=0;i<n;++i)work.raw_rotation[i]=hyd[i]+magD[i];
                smooth_zones(magD, cfg.mix.smooth_D_ST);
                smooth_zones(magNu, cfg.mix.smooth_nu_ST);
                executor->for_each(n, [&](int i) {chem[i] = hyd[i] + magD[i]; nu[i] = hyd[i] + magNu[i]; });
                smooth_zones(chem, cfg.mix.smooth_D_omega);
                smooth_zones(nu, cfg.mix.smooth_am_nu_rot);
                executor->for_each(n, [&](int i) {
                    if(cfg.mix.rotational_mixing_scheme!=0)chem[i]=rotation_mixing::protect_smoothed(work.raw_rotation[i],chem[i],omega[i]*omega[i],work.mu2[i],cfg.mix.rotation_mu_barrier_factor);
                    work.rot_D[i]=cfg.mix.am_D_mix_factor*chem[i];
                    D[i]+=work.rot_D[i];nu[i]*=cfg.mix.am_nu_visc_factor;
                });
            }
            double gamma()const {
                double tau = 2. / 3, weight = 0, total = 0;
                for (int i = n - 1; i >= 0 && tau < 100; i--) {
                    double dtau = now[i].kap * dm[i] / (4 * pi * now[i].r * now[i].r);
                    double part = std::max(0., std::min(100., tau + dtau) - std::max(1., tau));
                    if (part > 0) {
                        double w = dm[i] * part / dtau;
                        total += w * 4 * pi * c * G * m[i] / now[i].kap; weight += w;
                    }
                    tau += dtau;
                }
                return weight > 0 ? now.back().l / (total / weight) : now.back().l * now.back().kap / (4 * pi * c * G * mass);
            }
            double teff()const { auto z = now.back(); return std::pow(z.l / (4 * pi * z.r * z.r * 5.670374419e-5), .25); }
            double wind()const {
                const auto& z=now.back();
                const double temp=teff(), opacity_gamma=gamma();
                if(!cfg.winds.active())
                    return preset::wind(cfg.mass,mass/Ms,z.l/Ls,z.r/Rs,temp,cfg.z,y.back()[0],
                        4.*y.back()[2],y.front()[0],4.*y.front()[2],opacity_gamma);
                double he_power=0.,central_he=0.,h_power=0.;
                const int center_end=helium_core_boundary();
                for(int i=0;i<n;++i){
                    he_power+=dm[i]*he[i];
                    h_power+=dm[i]*(pp[i]+cn[i]);
                    if(i<center_end)central_he+=dm[i]*he[i];
                }
                const double period=std::abs(omega.back())>0.?2.*pi/(86400.*std::abs(omega.back())):0.;
                double wr_temperature=0.;
                if(temp>=cfg.winds.hot_start&&std::any_of(cfg.winds.slots.begin(),cfg.winds.slots.end(),
                   [](const preset::WindSlot& slot){return slot.scheme==preset::WindScheme::grafener;})){
                    double tau=2./3.;
                    for(int i=n-1;i>0;--i){
                        const auto& zone=now[i];
                        const double kappa=opacity(zone.rho,zone.t,zone.ne,y[i]);
                        const double delta=kappa*dm[i]/(4.*pi*zone.r*zone.r);
                        if(delta>0.&&tau+delta>=20.){
                            const double fraction=(20.-tau)/delta;
                            const double r20=zone.r+fraction*(now[i-1].r-zone.r);
                            wr_temperature=temp*std::sqrt(z.r/r20);
                            break;
                        }
                        tau+=delta;
                    }
                }
                const double carbon_oxygen=y.back()[5]>0.?y.back()[3]/y.back()[5]:
                    (y.back()[3]>0.?std::numeric_limits<double>::infinity():0.);
                return preset::configured_wind(cfg.winds,
                    {cfg.mass,mass/Ms,z.l/Ls,z.r/Rs,temp,cfg.z,y.back()[0],4.*y.back()[2],
                     y.front()[0],4.*y.front()[2],core(1)*Ms/mass,h_power/Ls,he_power/Ls,
                     central_he/Ls,opacity_gamma,period,carbon_oxygen,wr_temperature});
            }
            // Split high-gradient shells and merge smooth pairs; remap extensive quantities by mass.

            int helium_core_boundary() const {
                if(mix_types.front()!=1 || y.front()[0]>=1e-3 || 4*y.front()[2]<=1e-3 ||
                   he.front()<1. || he.front()<=pp.front()+cn.front()+heavy.front())return 0;
                return static_cast<int>(std::find_if(mix_types.begin(),mix_types.end(),
                    [](int kind){return kind!=1;})-mix_types.begin());
            }
            double ms_policy_weight() const {
                if(y.empty()||now.empty()||!(now.back().l>0.))return 0.;
                long double h_power=0.;
                for(int i=0;i<n;++i)h_power+=static_cast<long double>(dm[i])*(pp[i]+cn[i]);
                return ms_phase::weight(y.front()[0],pp.front()+cn.front(),he.front()+heavy.front(),double(h_power/now.back().l));
            }
            void convective_boundary_monitor(std::vector<double>& tolerance,
                    std::vector<unsigned char>& keep,const MeshControls& controls)const {
                for(int first=0;first<n;){
                    if(mix_types[first]!=1){++first;continue;}
                    int last=first, peak=first;
                    auto total=[&](int i){return pp[i]+cn[i]+he[i]+heavy[i];};
                    while(last+1<n&&mix_types[last+1]==1){
                        ++last;
                        if(total(last)>total(peak))peak=last;
                    }
                    const double max_eps=total(peak);
                    const int kind=max_eps<1.?0:pp[peak]+cn[peak]>.5*max_eps?1:he[peak]>.5*max_eps?2:3;
                    for(int upper=0;upper<2;++upper){
                        const int face=upper?last+1:first;
                        if(face==0||face==n)continue;
                        keep[face-1]=1;
                        const double r=now[face-1].r;
                        const auto& cell=now[upper?last:first];
                        const double g=G*m[face-1]/(r*r);
                        const double hp=std::min(cell.p/(cell.rho*g),
                            std::sqrt(cell.p/(4*pi*G))/cell.rho);
                        for(int above=0;above<2;++above){
                            const auto& profile=controls.conv_boundary[kind][2*upper+above];
                            const double span=hp*profile.distance*controls.boundary_sensitivity*(upper&&above?2.:1.);
                            if(!(span>0.)||profile.factor>=1.)continue;
                            for(int i=above?face:face-1;i>=0&&i<n;i+=above?1:-1){
                                // Use the nearest cell face so a coarse cell that
                                // intersects the window still samples refinement.
                                const double dist=above?now[i-1].r-r:r-now[i].r;
                                if(dist>=span)break;
                                const double blend=std::max(0.,2.*dist/span-1.);
                                tolerance[i]=std::min(tolerance[i],effective_mesh_delta(
                                    cfg.mesh_delta_coeff,std::log10(now.front().t),cfg.mesh)*
                                    (profile.factor+(1.-profile.factor)*blend));
                            }
                        }
                    }
                    first=last+1;
                }
            }
            bool coalesce_tiny_cells(const std::vector<unsigned char>& keep,
                                     const std::vector<double>& cap){
                const auto& c=cfg.mesh;
                if(n<8||n>c.max_allowed_nz||keep.size()!=size_t(n-1)||cap.size()!=size_t(n))return false;
                const double tiny=.25*c.min_dq_for_split;
                if(std::none_of(dm.begin(),dm.end(),[&](double width){return width/mass<tiny;}))return false;
                const auto inactive=[&](int i){
                    return std::abs(pp[i])+std::abs(cn[i])+std::abs(he[i])+std::abs(heavy[i])<1.;
                };
                std::vector<double> faces{0.};
                faces.reserve(n+1);
                for(int i=0;i<n;++i){
                    const int j=i+1;
                    if(i>0&&j<n-1&&!keep[i]&&std::min(dm[i],dm[j])/mass<tiny&&
                       mix_types[i]==mix_types[j]&&inactive(i)&&inactive(j)&&
                       (dm[i]+dm[j])/mass<=std::min({cap[i],cap[j],c.max_dq})&&
                       std::abs(x[i][2]-x[j][2])<.015&&std::abs(std::log(now[i].p/now[j].p))<.05){
                        bool homogeneous=true;
                        for(int k=0;k<NISO;++k)homogeneous&=A[k]*std::abs(y[i][k]-y[j][k])<5e-4;
                        if(homogeneous){faces.push_back(m[j]);++i;continue;}
                    }
                    faces.push_back(m[i]);
                }
                if(faces.size()==size_t(n+1))return false;
                Model saved=*this;
                try{
                    map_faces(faces,saved,true);
                    ++remesh_accepted;
                    if(experimental_enabled("EXPLODEV_F_TRACE"))
                        std::cerr<<"@mesh_emergency tiny_coalescence removed="<<saved.n-n<<'\n';
                    return true;
                }catch(const std::exception& e){
                    *this=std::move(saved);
                    ++remesh_rejected;
                    if(experimental_enabled("EXPLODEV_F_TRACE"))
                        std::cerr<<"@mesh_emergency rejected "<<e.what()<<'\n';
                    return false;
                }
            }
            void remesh() {
                // Local copy only. Never persist this stage policy in Config or EXMODEL.
                auto c=cfg.mesh;
                const double ms=cfg.solver.ms_gradient_protection?ms_policy_weight():0.;
                if(ms>0.){
                    c.boundary_sensitivity+=ms*(std::max(3.,c.boundary_sensitivity)-c.boundary_sensitivity);
                    // Bound extra abundance-driven refinement at true discontinuities.
                    c.min_dq_for_xa=std::max(c.min_dq_for_xa,ms*1e-6);
                }
                const double delta=effective_mesh_delta(cfg.mesh_delta_coeff,std::log10(now.front().t),c);
                std::vector<double> p(n),t(n),h(n),q(n+1,0.),dq(n);
                for(int i=0;i<n;i++){p[i]=std::log10(now[i].p);t[i]=std::log10(now[i].t);h[i]=4*y[i][2];q[i+1]=m[i]/mass;dq[i]=dm[i]/mass;}
                std::vector<double> gas_fraction(n);
                for(int i=0;i<n;++i)gas_fraction[i]=1.-rad*std::pow(now[i].t,4.)/(3.*now[i].p);
                auto mm=build_mesh_monitor(p,t,h,power_channels,c,gas_fraction);
                std::vector<std::vector<double>> g{mm.p_function,mm.t_function1,mm.he4_function};
                auto add=[&](double weight,auto value){
                    if(!(weight>0.))return;
                    auto& monitor=g.emplace_back(n);
                    for(int i=0;i<n;++i)monitor[i]=weight*value(i);
                };
                add(c.internal_energy_weight,[&](int i){return std::log10(std::max(1e16,now[i].u));});
                const size_t t2_index=g.size();
                add(c.temperature2_weight,[&](int i){return std::log10(now[i].t/(now[i].t+2e4));});
                add(c.radius_weight,[&](int i){return std::log10(1.+now[i].r/(1e-4*Rs));});
                add(c.mass_weight,[&](int i){return std::log10(1.+m[i]/(1e-6*Ms));});
                add(c.gradT_weight,[&](int i){return now[i].grad;});
                add(c.opacity_weight,[&](int i){return std::log10(now[i].kap);});
                add(c.rotation_weight,[&](int i){return std::log10(std::max(1e-99,std::abs(omega[i])));});
                add(c.d_sensitivity,[&](int i){return std::log10(1.+std::max(0.,D[i])/1000.);});
                if(c.optical_depth_weight>0.){
                    std::vector<double> tau(n);
                    double depth=0.;
                    for(int i=n-1;i>=0;--i){
                        const double optical_width=now[i].kap*dm[i]/(4*pi*now[i].r*now[i].r);
                        tau[i]=depth+.5*optical_width;
                        depth+=optical_width;
                    }
                    add(c.optical_depth_weight,[&](int i){return std::log10(std::max(1e-99,tau[i]));});
                }
                const auto first_xa_monitor=g.size();
                for(int j=0;j<NISO;++j)
                    add(c.abundance_weight[j]*c.x_sensitivity,
                        [&](int i){return std::log10(A[j]*y[i][j]+.01);});
                // adjust_mesh_support::smooth_gvals: exactly three passes.
                for(auto& monitor:g)for(int pass=0;pass<3&&n>2;++pass){
                    auto prev=monitor;
                    monitor[0]=(2*prev[0]+prev[1])/3.;
                    for(int i=1;i+1<n;++i)monitor[i]=(prev[i-1]+prev[i]+prev[i+1])/3.;
                    monitor.back()=(2*prev.back()+prev[n-2])/3.;
                }
                // Extra linear monitors deliberately bypass the three smoothing passes.
                if(ms>0.){
                    const double scale=delta*ms/cfg.solver.ms_mesh_dx_target;
                    add(scale,[&](int i){return y[i][0];});
                    add(scale,[&](int i){return 4.*y[i][2];});
                }
                std::vector<double> tol(n);for(int i=0;i<n;i++)tol[i]=delta*mm.delta_gval_max[i];
                std::vector<unsigned char> keep(n-1,0),force(n,0);
                for(int i=0;i+1<n;i++){
                    keep[i]=mix_types[i]!=mix_types[i+1];
                    for(int k=0;k<NISO;k++)
                        if(std::abs(A[k]*(y[i][k]-y[i+1][k]))>c.max_delta_x_for_merge)
                            keep[i]=1;
                    if(ms>0.){
                        const double limit=ms_phase::merge_limit(c.max_delta_x_for_merge,cfg.solver.ms_mesh_merge_dx,ms);
                        if(std::max(std::abs(y[i][0]-y[i+1][0]),4.*std::abs(y[i][2]-y[i+1][2]))>limit)keep[i]=1;
                    }
                }
                if(thermal_mesh_hold>0)for(int i=0;i<n-1;++i)
                    if(std::abs(q[i+1]-thermal_mesh_q)<=thermal_mesh_halfwidth)keep[i]=1;
                convective_boundary_monitor(tol,keep,c);
                std::vector<double> plan;
                try{
                    numerics::mesh::PlanInput input;input.mesh_delta_coeff=delta;
                    input.dq.assign(dq.rbegin(),dq.rend());input.delta_gval_max.assign(tol.rbegin(),tol.rend());
                    input.gvals=g;for(auto& v:input.gvals)std::reverse(v.begin(),v.end());
                    input.is_xa.assign(g.size(),0);input.is_xa[2]=1;for(size_t j=first_xa_monitor;j<g.size();++j)input.is_xa[j]=1;input.is_logT.assign(g.size(),0);input.is_logT[1]=1;if(c.temperature2_weight>0.)input.is_logT[t2_index]=1;
                    input.block_merge.resize(n-1);input.radius.resize(n);input.csound.resize(n);input.gradr.resize(n);input.grada.resize(n);
                    if(v_flag&&velocity.size()==size_t(n))input.velocity.assign(velocity.rbegin(),velocity.rend());
                    for(int k=0;k<n;++k){const int i=n-1-k;const auto& z=now[i];input.radius[k]=z.r;input.csound[k]=rc0::sound_speed(z.rho,z.p,z.t,z.dPdrho,z.dPdT,z.ad);input.gradr[k]=z.radgrad;input.grada[k]=z.ad;
                        if(k>0){auto dominant=[&](int j){int best=0;for(int a=1;a<NISO;++a)if(A[a]*y[j][a]>A[best]*y[j][best])best=a;return best;};input.block_merge[k-1]=keep[i]||dominant(i)!=dominant(i+1);}}
                    const auto result=numerics::mesh::do_mesh_plan(input,c);
                    std::vector<double> old_xq(n+1,0.);for(int k=0;k<n-1;++k)old_xq[k+1]=old_xq[k]+input.dq[k];old_xq.back()=1.;
                    for(auto it=result.xq.rbegin();it!=result.xq.rend();++it){auto match=std::lower_bound(old_xq.begin(),old_xq.end(),*it);plan.push_back(match!=old_xq.end()&&*match==*it?q[n-int(match-old_xq.begin())]:1.-*it);}
                    plan.front()=0.;plan.back()=1.;if(std::adjacent_find(plan.begin(),plan.end(),std::greater_equal<double>())!=plan.end())throw std::domain_error("Converted mass coordinate collapsed");
                }
                catch(const std::domain_error& e){
                    ++remesh_rejected;
                    if(experimental_enabled("EXPLODEV_F_TRACE"))std::cerr<<"@mesh_plan rejected "<<e.what()<<'\n';
                    return;
                }
                if(plan==q)return;
                std::vector<double> faces;faces.reserve(plan.size());
                for(double v:plan){auto it=std::lower_bound(q.begin(),q.end(),v);faces.push_back(it!=q.end()&&*it==v?(it==q.begin()?0.:m[it-q.begin()-1]):v*mass);}
                faces.front()=0;faces.back()=mass;
                Model saved=*this;
                try{
                    map_faces(faces,saved);
                    ++remesh_accepted;
                }catch(const std::exception&){*this=std::move(saved);++remesh_rejected;}
            }

            // Spatial recovery for a stalled, fully convective outer thermal face.
            // Repartition two adjacent cells, preserving the total mass and
            // using the ordinary conservative remap, with unchanged residual gates.
            bool repair_outer_thermal_face(double q){
                if(!(q>.95&&q<1.)||cfg.mass>.35||n+2>cfg.mesh.max_allowed_nz)return false;
                const double at=q*mass;
                auto it=std::lower_bound(m.begin(),m.end(),at);
                int i=int(it-m.begin());
                if(i>0&&i<n&&std::abs(m[i-1]-at)<std::abs(m[i]-at))--i;
                if(i<1||i+2>=n||mix_types[i]!=1||mix_types[i+1]!=1||
                   dm[i]/mass<2*cfg.mesh.min_dq_for_split||dm[i+1]/mass<2*cfg.mesh.min_dq_for_split)return false;
                std::vector<double> faces{0.};faces.reserve(n+3);
                for(int k=0;k<n;++k){
                    if(k==i||k==i+1)faces.push_back(m[k]-.5*dm[k]);
                    faces.push_back(m[k]);
                }
                Model saved=*this;
                try{
                    map_faces(faces,saved);
                    thermal_mesh_q=q;thermal_mesh_halfwidth=3.*std::max(saved.dm[i],saved.dm[i+1])/saved.mass;
                    thermal_mesh_hold=12;++remesh_accepted;
                    return true;
                }catch(const std::bad_alloc&){throw;}
                catch(const std::exception&){*this=std::move(saved);++remesh_rejected;return false;}
            }

            void map_faces(const std::vector<double>& faces,const Model& saved,bool exact_coalescence=false) {
                energy_residual_factor.clear();
                energy_temperature_low.clear();
                energy_residual_factor.clear();
                dedt_increments.clear();
                radiative_faces.clear();
                if(faces.size()<3||faces.size()>size_t(cfg.mesh.max_allowed_nz)+1||
                   faces.front()!=0.||faces.back()>saved.mass)
                    throw std::domain_error("invalid remap dimensions or domain");
                for(size_t face=1;face<faces.size();++face)
                    if(!std::isfinite(faces[face])||!(faces[face]>faces[face-1]))
                        throw std::domain_error("nonmonotonic remap faces");
                int nn = int(faces.size()) - 1;
                n = nn;
                bind_physics();
                dm.resize(n); m.resize(n); pp.resize(n); cn.resize(n); he.resize(n); heavy.resize(n); D.resize(n); omega.resize(n); nu.resize(n); ledoux.assign(n, 0); ledoux_face.assign(n,0); remapped_heat.assign(n, 0); eps_neu.resize(n); power_channels.resize(n); mix_types.resize(n); x.resize(n); old.resize(n); now.resize(n); y.resize(n);
                auto profile=[&](int k,auto value) {
                    if(k==0||k+1==saved.n)return mesh::Profile{};
                    return mesh::reconstruction(value(k-1),value(k),value(k+1),
                        saved.dm[k-1]/saved.dm[k],saved.dm[k+1]/saved.dm[k]);
                };
                auto specific_volume=[&](int k) {
                    const long double a=k?saved.now[k-1].r:0.,b=saved.now[k].r;
                    return double((4.L*pi/3)*(b-a)*(b*b+a*b+a*a)/saved.dm[k]);
                };
                auto specific_energy=[&](int k){return saved.now[k].u;};
                auto ln_temperature=[&](int k){return saved.x[k][2];};
                std::vector<mesh::Profile> energies(saved.n),volumes(saved.n),temperatures(saved.n);
                std::vector<std::array<mesh::Profile,NISO>> abundance(saved.n);
                executor->for_each(saved.n,[&](int k){
                    energies[k]=profile(k,specific_energy);
                    volumes[k]=profile(k,specific_volume);
                    temperatures[k]=profile(k,ln_temperature);
                    if(k==0||k+1==saved.n)return;
                    double total=0.,linear=0.,quadratic=0.;
                    for(int j=0;j<NISO;++j){
                        auto& field=abundance[k][j];
                        field=profile(k,[&](int i){return saved.y[i][j];});
                        total+=A[j]*saved.y[k][j];
                        linear+=A[j]*field.linear;
                        quadratic+=A[j]*field.quadratic;
                    }
                    double scale=1.;
                    for(int j=0;j<NISO;++j){
                        auto& field=abundance[k][j];
                        const double average=saved.y[k][j];
                        field.linear-=linear*average/total;
                        field.quadratic-=quadratic*average/total;
                        scale=std::min(scale,field.bound(
                            std::min({saved.y[k-1][j],average,saved.y[k+1][j]})-average,
                            std::max({saved.y[k-1][j],average,saved.y[k+1][j]})-average));
                    }
                    for(auto& field:abundance[k])field.scale(scale);
                });
                auto perturbation=[&](const mesh::Profile& field,int k,double lo,double hi){
                    const double width=saved.dm[k],right=saved.m[k];
                    return field.average_perturbation(.5+(lo-right)/width,.5+(hi-right)/width);
                };
                // mesh_adjust::do_lnR_and_lnd: interpolate enclosed volume
                // at mass faces (include origin), then obtain density from the
                // shell volume. No independent density interpolation.
                const bool adaptive=faces.back()==saved.mass;
                std::vector<double> new_volume(faces.size()),old_faces{0.},old_volume{0.},old_lum{0.},new_lum(faces.size());
                if(adaptive&&!exact_coalescence){
                    for(int k=0;k<saved.n;k++){
                        old_faces.push_back(saved.m[k]);old_volume.push_back(std::pow(saved.now[k].r/Rs,3));old_lum.push_back(saved.x[k][1]);
                    }
                    executor->for_each(n,[&](int i){
                        const size_t j=static_cast<size_t>(i)+1;
                        new_volume[j]=interp::pchip(old_faces,interp::Jet(faces[j]),[&](size_t k){return interp::Jet(old_volume[k]);},true).v;
                        new_lum[j]=interp::pchip(old_faces,interp::Jet(faces[j]),[&](size_t k){return interp::Jet(old_lum[k]);},true).v;
                        },true);
                    for(size_t j=1;j<faces.size();++j)
                        if(!(new_volume[j]>new_volume[j-1]))throw std::domain_error("nonpositive monotone volume remap");
                }
                const std::vector<double> new_m(faces.begin()+1,faces.end());
                if(saved.v_flag&&saved.velocity_is_u){velocity=numerics::remap_cell_u(saved.m,saved.velocity,new_m);kinetic_remap_rel=numerics::kinetic_remap_error(saved.m,saved.velocity,new_m,velocity);if(!std::isfinite(kinetic_remap_rel)||kinetic_remap_rel>1e-10)throw std::domain_error("u kinetic remap audit failed");}
                else if(saved.v_flag)velocity=rc0::remap_velocity(saved.m,saved.velocity,new_m,kinetic_remap_rel,true);
                else {velocity=rc0::remap_diagnostic_velocity(saved.m,saved.velocity,new_m);kinetic_remap_rel=0.;}
                velocity_start=velocity;
                // Geometry adapter: interpolate the previous accepted face velocity
                // on retained mass coordinates. Native TDC remap energy remains open.
                tdc_vc.clear();tdc_vc_start.clear();tdc_step=false;
                if(saved.tdc_vc.size()==size_t(saved.n)){
                    tdc_vc.resize(n,0.);
                    for(int i=0;i+1<n;++i){
                        auto it=std::lower_bound(saved.m.begin(),saved.m.end(),new_m[i]);
                        size_t k=std::min(size_t(it-saved.m.begin()),saved.m.size()-1);
                        const double ml=k?saved.m[k-1]:0.,vl=k?saved.tdc_vc[k-1]:0.;
                        const double w=(new_m[i]-ml)/(saved.m[k]-ml);
                        tdc_vc[i]=(1.-w)*vl+w*saved.tdc_vc[k];
                    }
                }
                if(!saved.convection_memory.empty())convection_memory.assign(n,0.);
                std::vector<double> thermal_shift(n),heat_correction(n,0.);
                std::vector<unsigned char> degenerate_temperature(n,0);
                auto binding_phi=[](double m_,double r_){
                    return r_>0.?-static_cast<long double>(G)*m_/r_:0.L;
                };
                if(!saved.former_convection.empty())former_convection.assign(n,0);
                const bool trace_remap=experimental_enabled("EXPLODEV_F_TRACE");
                std::vector<adaptive::RemapSource> provenance(trace_remap?n:0);
                executor->for_each(n, [&](int i) {
                    double lo = faces[i], hi = faces[i + 1]; m[i] = hi; dm[i] = hi - lo;
                    int j = static_cast<int>(std::upper_bound(saved.m.begin(), saved.m.end(), lo) - saved.m.begin());
                    j = std::min(j, saved.n - 1);
                    const double parent_lo=j?saved.m[j-1]:0.;
                    if(trace_remap){
                        const auto end=std::lower_bound(saved.m.begin()+j,saved.m.end(),hi);
                        const double end_face=end==saved.m.end()?saved.mass:*end;
                        provenance[i]=adaptive::remap_source(lo,hi,parent_lo,saved.m[j],end_face);
                    }
                    if (lo==parent_lo && hi==saved.m[j]) {
                        dm[i]=saved.dm[j]; x[i]=saved.x[j]; y[i]=saved.y[j];old[i]=saved.old[j];now[i]=saved.now[j];
                        pp[i]=saved.pp[j];cn[i]=saved.cn[j];he[i]=saved.he[j];heavy[i]=saved.heavy[j];eps_neu[i]=saved.eps_neu[j];power_channels[i]=saved.power_channels[j];omega[i]=saved.omega[j];D[i]=saved.D[j];nu[i]=saved.nu[j];mix_types[i]=saved.mix_types[j];
                        if(!convection_memory.empty())convection_memory[i]=saved.convection_memory[j];
                        if(!former_convection.empty())former_convection[i]=saved.former_convection[j];
                        remapped_heat[i]=saved.grav_heat(j);return;
                    }
                    Mix yy{}; double neu = 0; std::array<double, NPOWER> channels{}; double p = 0, q = 0, h0 = 0, z = 0, om = 0, lt = 0, lr = 0, ou = 0, op = 0, ov = 0, energy = 0, volume = 0;
                    long double old_mechanical=0.;
                    bool all_formerly_convective=!former_convection.empty();
                    for (int k = j; k < saved.n; k++) {
                        if(all_formerly_convective&&!saved.former_convection[k])all_formerly_convective=false;
                        double kl = k ? saved.m[k - 1] : 0, kh = saved.m[k]; double w = std::max(0., std::min(hi, kh) - std::max(lo, kl)) / dm[i];
                        const double a=std::max(lo,kl),b=std::min(hi,kh);
                        for(int j=0;j<NISO;++j)
                            yy[j]+=w*(saved.y[k][j]+perturbation(abundance[k][j],k,a,b));
                        neu+=w*saved.eps_neu[k];
                        for(int ch=0;ch<NPOWER;++ch)channels[ch]+=w*saved.power_channels[k][ch];
                        p+=w*saved.pp[k];q+=w*saved.cn[k];h0+=w*saved.he[k];z+=w*saved.heavy[k];
                        om+=w*saved.omega[k]*saved.now[k].r*saved.now[k].r;
                        lt+=w*(saved.x[k][2]+perturbation(temperatures[k],k,a,b));
                        energy+=w*(specific_energy(k)+perturbation(energies[k],k,a,b));
                        volume+=w*(specific_volume(k)+perturbation(volumes[k],k,a,b));
                        if(adaptive){
                            const long double outer=binding_phi(kh,saved.now[k].r);
                            const long double inner=k?binding_phi(kl,saved.now[k-1].r):0.L;
                            const long double mean=outer+(inner-outer)*(.5L*((kh-a)+(kh-b))/saved.dm[k]);
                            const long double kinetic=saved.v_flag?.5L*saved.velocity[k]*saved.velocity[k]:0.L;
                            old_mechanical+=w*(mean+kinetic);
                        }
                        if(!convection_memory.empty())convection_memory[i]+=w*saved.convection_memory[k];
                        remapped_heat[i] += w * saved.grav_heat(k);
                        ou += w * saved.old[k].u; op += w * saved.old[k].p; ov += w / std::max(saved.old[k].rho, 1e-99);
                        if (kh >= hi)break;
                    }
                    if(!former_convection.empty())former_convection[i]=all_formerly_convective;
                    int k = int(std::lower_bound(saved.m.begin(), saved.m.end(), hi) - saved.m.begin()); k = std::min(k, saved.n - 1);
                    double kl = k ? saved.m[k - 1] : 0, w = (hi - kl) / saved.dm[k], r0 = k ? saved.now[k - 1].r : 0, r1 = saved.now[k].r;
                    double partial_volume=(hi-kl)*perturbation(volumes[k],k,kl,hi);
                    double r = std::cbrt((1 - w) * r0 * r0 * r0 + w * r1 * r1 * r1 + 3 * partial_volume / (4 * pi)), l0 = k ? saved.x[k - 1][1] : 0;
                    double lum=l0+w*(saved.x[k][1]-l0);
                    if(adaptive&&!exact_coalescence){
                        r=Rs*std::cbrt(new_volume[i+1]);
                        volume=double((4.L*pi/3)*Rs*Rs*Rs*(static_cast<long double>(new_volume[i+1])-new_volume[i])/dm[i]);
                        lum=new_lum[i+1];
                    }
                    if(exact_coalescence){
                        // Pure merges retain exact old mass faces. Avoid round-trip
                        // R -> R^3 -> R and cancellation of rounded cumulative volumes.
                        if(!adaptive||lo!=(j?saved.m[j-1]:0.)||hi!=saved.m[k])throw std::domain_error("coalescence must retain old faces");
                        const long double inner=j?saved.now[j-1].r:0.,outer=saved.now[k].r;
                        volume=double((4.L*pi/3)*(outer-inner)*(outer*outer+outer*inner+inner*inner)/dm[i]);
                        r=saved.now[k].r;lum=saved.x[k][1];
                    }
                    if(adaptive&&!exact_coalescence){
                        const double inner_r=i?Rs*std::cbrt(new_volume[i]):0.;
                        const long double new_binding=.5L*(binding_phi(lo,inner_r)+binding_phi(hi,r));
                        const long double new_kinetic=saved.v_flag?.5L*velocity[i]*velocity[i]:0.L;
                        const double limit=.05*std::abs(energy);
                        const double shift=std::clamp(double(old_mechanical-new_binding-new_kinetic),-limit,limit);
                        if(energy+shift>0.){heat_correction[i]=shift;energy+=shift;}
                    }
                    // Recover temperature at fixed remapped specific volume and energy.
                    if(!(volume>0&&std::isfinite(volume)))throw std::domain_error("invalid reconstructed volume");
                    lr = -std::log(volume);
                    const double reference_lt=lt;
                    // mesh_adjust::do1_lnT uses the old zone at the
                    // outer mass face (surface-first comes_from). Use the
                    // reconstructed temperature if compatible with the energy
                    // budget, otherwise retain the conservative EOS inversion.
                    if(adaptive&&degeneracy_requires_temperature_remap(saved.now[k].ne,saved.now[k].t)){
                        const auto gas=eos(1/volume,std::exp(lt),yy);
                        constexpr double local_energy_budget=5e-9;
                        if(gas.cv>0.&&std::isfinite(gas.cv)&&std::isfinite(gas.u)&&
                           std::abs(gas.u-energy)<=local_energy_budget*std::abs(energy-heat_correction[i]))
                            degenerate_temperature[i]=1;
                    }
                    for (int it = 0; !degenerate_temperature[i]&&it < 40; it++) {
                        double temp = std::exp(lt);
                        auto gas = eos(1 / volume, temp, yy);
                        if (!(gas.cv>0))throw std::domain_error("remesh nonpositive cv");
                        const double tolerance=std::max(32*std::numeric_limits<double>::epsilon()*std::abs(energy),1e-9*gas.cv*temp);
                        if (std::abs(gas.u - energy) <= tolerance)break;
                        if (it == 39)throw std::domain_error("remesh energy inversion failed");
                        lt -= std::clamp((gas.u - energy) / (gas.cv * temp), -.2, .2);
                    }
                    thermal_shift[i]=std::abs(lt-reference_lt);
                    x[i] = { std::log(r / Rs),lum,lt,lr }; y[i] = yy; pp[i] = p; cn[i] = q; he[i] = h0; heavy[i] = z; omega[i] = om / (r * r);
                    eps_neu[i] = neu; power_channels[i] = channels; old[i] = saved.old[k]; old[i].u = ou; old[i].p = op; old[i].rho = 1 / std::max(ov, 1e-99);
                    });
                prepare();
                // Independent audit of retained matter, internal energy and species.
                adaptive::CompensatedSum old_u,new_u,scale,removed_u,removed_binding,old_binding,new_binding;
                std::array<adaptive::CompensatedSum,NISO> target_x{},new_x{};
                for(int k=0;k<saved.n;k++){
                    double lo=k?saved.m[k-1]:0.,hi=saved.m[k],cut=std::clamp(faces.back(),lo,hi),w=cut-lo;
                    
                    old_u.add(static_cast<long double>(w)*(specific_energy(k)+perturbation(energies[k],k,lo,cut)));
                    scale.add(static_cast<long double>(w)*std::abs(specific_energy(k)+perturbation(energies[k],k,lo,cut)));
                    removed_u.add(static_cast<long double>(hi-cut)*(specific_energy(k)+perturbation(energies[k],k,cut,hi)));
                    const long double phi0=k?-static_cast<long double>(G)*saved.m[k-1]/saved.now[k-1].r:0.L;
                    const long double phi1=-static_cast<long double>(G)*saved.m[k]/saved.now[k].r;
                    const long double phicut=phi0+(phi1-phi0)*w/saved.dm[k];
                    old_binding.add(.5L*w*(phi0+phicut));
                    removed_binding.add(.5L*(hi-cut)*(phicut+phi1));
                    for(int a=0;a<NISO;a++)target_x[a].add(static_cast<long double>(w)*A[a]*(saved.y[k][a]+perturbation(abundance[k][a],k,lo,cut)));
                }
                double map_thermal_shift=0.;for(int i=0;i<n;i++){
                    new_u.add(static_cast<long double>(dm[i])*(static_cast<long double>(now[i].u)-heat_correction[i]));
                    const long double phi0=i?-static_cast<long double>(G)*m[i-1]/now[i-1].r:0.L;
                    const long double phi1=-static_cast<long double>(G)*m[i]/now[i].r;
                    new_binding.add(.5L*dm[i]*(phi0+phi1));
                    map_thermal_shift=std::max(map_thermal_shift,thermal_shift[i]);
                    double baryons=0.;
                    for(int a=0;a<NISO;a++){
                        if(!(std::isfinite(y[i][a])&&y[i][a]>=0.))throw std::domain_error("invalid remapped abundance");
                        baryons+=A[a]*y[i][a];
                        new_x[a].add(static_cast<long double>(dm[i])*A[a]*y[i][a]);
                    }
                    if(std::abs(baryons-1.)>1e-8)throw std::domain_error("invalid remapped abundance sum");
                }
                double map_u_error=double(std::abs(new_u.value()-old_u.value())/std::max(scale.value(),1.L)),map_x_error=0.;
                if(faces.back()<saved.mass)wind_remap_binding_delta=double(new_binding.value()-old_binding.value());else remap_binding_delta=double(new_binding.value()-old_binding.value());
                for(int a=0;a<NISO;a++)map_x_error=std::max(map_x_error,double(std::abs(new_x[a].value()-target_x[a].value())/mass));
                if(!std::isfinite(map_u_error)||!std::isfinite(map_x_error)||map_u_error>1e-8||map_x_error>1e-10)throw std::domain_error("remap conservation failure");
                if(trace_remap){
                    std::array<int,4> counts{};
                    for(auto cell:provenance)++counts[static_cast<size_t>(cell)];
                    std::cerr<<"@mesh_provenance unchanged="<<counts[0]<<" split="<<counts[1]
                        <<" merged="<<counts[2]<<" revised="<<counts[3]
                        <<" degenerate_lnT="<<std::count(degenerate_temperature.begin(),degenerate_temperature.end(),1)
                        <<" species="<<map_x_error<<" energy="<<map_u_error<<'\n';
                }
                if(faces.back()<saved.mass){wind_removed_mass=saved.mass-faces.back();wind_removed_u=double(removed_u.value());wind_removed_binding=double(removed_binding.value());
                    wind_remap_u_error=map_u_error;wind_remap_x_error=map_x_error;wind_remap_thermal_shift=map_thermal_shift;
                }else{remap_u_error=map_u_error;remap_x_error=map_x_error;remap_thermal_shift=map_thermal_shift;}
                update_ledoux();prepare();mixing();
            }
            double integrated_grav()const {
                std::vector<double> partial(n, 0.);
                executor->for_each(n, [&](int i) {partial[i] = dm[i] * grav_heat(i); });
                double power = 0.; for (double v : partial)power += v;
                return power;
            }
            // Discrete first-law closure:
            // L_surface = integral(eps_nuc - eps_nu + eps_dedt) dm.
            // grav_heat() is the conservative finite-step -[Delta u + P_bar Delta(1/rho)]/dt term.
            double local_grav(int i)const {
                if(!(dt>0)||!remapped_heat.empty())return 0.;
                return double(-(static_cast<long double>(now[i].u)-old[i].u+.5L*(now[i].p+old[i].p)*energy_step::specific_volume_change(old[i].rho,now[i].rho))/dt);
            }
            void audit_energy_balance() {
                numerics::FirstLawAudit audit;
                for (int i = 0; i < n; ++i) {
                    audit.add(dm[i],now[i].l,i?now[i-1].l:0.,pp[i],cn[i],he[i],heavy[i],
                              eps_neu[i],grav_heat(i),local_grav(i));
                }
                energy_balance_abs = audit.defect(now.back().l);
                const double scale = std::max({std::abs(now.back().l), std::abs(audit.source.value()), Ls * 1e-30});
                local_energy_l1=audit.local.value()/std::max(scale,audit.absolute_sources.value());
                grav_mechanical_l1=audit.mechanical.value()/scale;
                energy_balance_rel = energy_balance_abs / scale;
            }
            // Experimental strong-flash acceptance: surface-normalized error
            // remains reported unchanged. In the ill-conditioned limit require
            // both a tight global throughput norm and local first-law norm,
            // plus a separate independent total-energy audit. No threshold
            // escalation with retries or model identity.
            bool first_law_pass() {
                if(!std::isfinite(energy_balance_rel)||!std::isfinite(local_energy_l1)||local_energy_l1>1e-4)return false;
                if(std::abs(energy_balance_rel)<=1e-4)return true;
                if(legacy_solver||grav_mode()!="dedt"||!(dt>0.)||local_energy_l1>1e-9)return false;
                long double nuclear=0.,heat=0.,neutrino=0.;
                for(int i=0;i<n;++i){
                    nuclear+=static_cast<long double>(dm[i])*(std::abs(pp[i])+std::abs(cn[i])+std::abs(he[i])+std::abs(heavy[i]));
                    heat+=static_cast<long double>(dm[i])*std::abs(grav_heat(i));
                    neutrino+=static_cast<long double>(dm[i])*std::abs(eps_neu[i]);
                }
                const long double surface=std::max((long double)std::abs(now.back().l),1e-30L*Ls);
                const long double scale=std::max({nuclear,heat,neutrino,surface});
                if(nuclear<1e4L*surface||std::abs((long double)energy_balance_abs)>1e-9L*scale)return false;
                audit_dedt();
                return std::isfinite(dedt_error_rel)&&std::abs(dedt_error_rel)<=1e-9;
            }
            void audit_dedt() {
                dedt_error_rel=-1.; dedt_delta_energy=dedt_surface_work=dedt_error_total_norm=0.;
                if(legacy_solver || !(dt>0) || !remapped_heat.empty())return;
                const auto at=[&](int i)->const Cell& {return now[i];};
                numerics::TotalEnergyAudit audit;
                for(int i=0;i<n;i++){
                    audit.add_delta(dm[i],delta_specific_energy(i,at));
                    if (!dedt_increments.empty())
                        audit.add_raw(dm[i],delta_specific_energy(i,at,nullptr,true));
                    audit.add_nuclear(dm[i],pp[i],cn[i],he[i],heavy[i],eps_neu[i]);
                }
                const long double work=face_work(n-1,at);
                const double lum=now.back().l;
                const double scale=std::max({std::abs(lum),std::abs(audit.nuclear.value()),std::abs(audit.neutrino.value()),std::abs((audit.delta/beta1::DD(dt)).value()),std::abs(double(work)),1e-30*Ls});
                dedt_delta_energy=audit.delta.value();
                dedt_surface_work=static_cast<double>(work);
                const double closure_power=audit.closure(dt,lum,work).value();
                dedt_error_rel=closure_power/scale;
                if(cfg.solver.total_energy_error.active()||cfg.solver.total_energy_error_rate.active()){
                    long double total=0.,inner=0.;
                    for(int i=0;i<n;++i){
                        const auto& z=now[i];
                        const long double radial_speed=v_flag?z.radial_v:0.;
                        const long double outer=-static_cast<long double>(G)*m[i]/z.r+
                            .5L*inertia_seed_weight*radial_speed*radial_speed;
                        total+=static_cast<long double>(dm[i])*(z.u+.5L*(inner+outer));
                        inner=outer;
                    }
                    const long double defect=std::abs(closure_power*dt);
                    dedt_error_total_norm=total!=0.?double(defect/std::abs(total)):
                        defect==0.?0.:std::numeric_limits<double>::infinity();
                }
                if (!dedt_increments.empty()) {
                    const long double raw_work=face_work(n-1,at,true);
                    const double raw_error=audit.closure(dt,lum,raw_work,true).value()/scale;
                    if (!std::isfinite(raw_error)||std::abs(raw_error)>1e-4)
                        throw std::runtime_error("Direct total energy closure exceeds limit");
                }
            }
            double core(int kind)const {
                auto depleted = [&](int i) {if (kind == 0)return y[i][0]; if (kind == 1)return y[i][0] + 3 * y[i][1] + 4 * y[i][2]; return y[i][0] + 3 * y[i][1] + 4 * y[i][2] + 12 * y[i][3]; };
                auto enriched = [&](int i) {if (kind == 0)return 4 * y[i][2] + 12 * y[i][3] + 16 * y[i][5] + 20 * y[i][6] + 24 * y[i][7] + 28 * y[i][8]; if (kind == 1)return 12 * y[i][3] + 16 * y[i][5] + 20 * y[i][6] + 24 * y[i][7] + 28 * y[i][8]; return 20 * y[i][6] + 24 * y[i][7]; };
                double result = 0;
                for (int i = 0; i < n; i++) {
                    if (depleted(i) > preset::core_threshold || enriched(i) < preset::core_threshold) {
                        if (i > 0) {
                            double a = m[i - 1] - .5 * dm[i - 1], b = m[i] - .5 * dm[i], w = 1.;
                            if (depleted(i) > preset::core_threshold)w = std::min(w, (preset::core_threshold - depleted(i - 1)) / (depleted(i) - depleted(i - 1)));
                            if (enriched(i) < preset::core_threshold)w = std::min(w, (preset::core_threshold - enriched(i - 1)) / (enriched(i) - enriched(i - 1)));
                            result = (a + std::clamp(w, 0., 1.) * (b - a)) / Ms;
                        }
                        break;
                    }result = m[i] / Ms;
                }
                return result;
            }
            // Newton unknowns per shell: ln r,L,ln T,ln rho, NISO mass
            // fractions and NISO integrated outward composition face fluxes.
            // Explicit flux unknowns avoid subtracting huge diffusive matrix
            // coefficients when convection is effectively instantaneous.
            static constexpr int velocity_row=4+2*NISO;
            static constexpr int coupled_width=velocity_row+1;
            using CoupledRow=std::array<double,coupled_width>;
            using CoupledGrid=std::vector<CoupledRow>;
            // Stage10X: differentiate the coupled residual in one column-zone
            // bundle. The scalar equation()/full_residual() remain authoritative.
            static constexpr int xcols=4+NISO;
            using XD=xad::Dual<xcols>;
            using XLD=xad::Dual<xcols,long double>;
            struct XCell {XD r,l,t,rho,p,u,ne,kap,ad,cp,pr,pt,radial_v;};
            static XCell xcell(const Cell& z){return {z.r,z.l,z.t,z.rho,z.p,z.u,z.ne,z.kap,z.ad,z.cp,z.dPdrho,z.dPdT,z.radial_v};}
            static bool xfinite(const XCell& a){
                for(const auto* v:{&a.r,&a.l,&a.t,&a.rho,&a.p,&a.u,&a.ne,&a.kap,&a.ad,&a.cp,&a.pr,&a.pt,&a.radial_v})
                    if(!xad::finite(*v))return false;
                return true;
            }
            // Differentiate the Cox cubic implicitly, not its iteration history.
            // The normalized terms below avoid cubing a large or tiny U directly.
            XD xface_gradient(int k,const XCell& z,const XCell& b)const {
                const auto f=face_state(k,z.t,b.t,z.rho,b.rho,z.p,b.p,z.kap,b.kap,z.cp,b.cp,z.ad,b.ad,z.pr,b.pr,z.pt,b.pt,z.u,b.u,z.r,z.l,b.r,z.radial_v,b.radial_v);
                const XD tf=f.T,rho=f.rho,kap=f.kap,p=f.P,ad=f.grada,cp=f.Cp,pr=f.chiRho*p/rho,pt=f.chiT*p/tf,g=f.g;
                XD grad=f.gradr;
                if(force_radiative(k)||!mlt_temperature_allowed(k,z.t.v)||(!tdc_allowed(k)&&grad.v<=ad.v+ledoux_face[k]))return grad;
                const auto native=transport_face(k,f,ad+ledoux_face[k]);
                grad=native.gradT;
                if(mlt_boost>0. && grad.v-ad.v>cfg.solver.gradt_excess_f1){
                    const double weight=gradT_boost_weight(k,tf.v);
                    if(weight>0.)grad=ad+(grad-ad)*(1-weight*mlt_boost*(1-cfg.solver.gradt_excess_f2));
                }
                return grad;
            }
            bool x_microphysics(int i,XCell& z,std::array<Mix,xcols>& rates,XD& src,bool& table_hit,int& hot_mode,bool& reused)const{
                const auto& base=now[i];const auto& mix=y[i];
                z=xcell(base);
                z.r.d[0]=base.r;z.l.d[1]=Ls;z.t.d[2]=base.t;z.rho.d[3]=base.rho;
                // At discontinuous network thresholds, preserve the original stencil.
                if(std::abs(std::log(base.t/1e5))<2e-5||std::abs(std::log(base.t/5e7))<2e-5||std::abs(std::log(base.t/1e7))<2e-5|| (mix[0]>0.&&std::abs(mix[0]/1e-12-1.)<1e-4))return false;
                double metals=0.,ions=0.,charge=0.;for(int k=0;k<NISO;++k){if(k>=3)metals+=A[k]*mix[k];ions+=mix[k];charge+=ZNUC[k]*mix[k];}
                const auto& gas=physics->zones[i].current.eos_result.value;
                constexpr std::array<double Gas::*,7> fields{&Gas::p,&Gas::u,&Gas::ne,&Gas::ad,&Gas::cp,&Gas::dPdrho,&Gas::dPdT};
                const std::array<XD*,7> target{&z.p,&z.u,&z.ne,&z.ad,&z.cp,&z.pr,&z.pt};
                auto& derivative_cache=physics->coupled.derivatives;
                auto* memo=derivative_cache.empty()?nullptr:&derivative_cache[i];
                const auto key=zp::thermal_key(base.rho,base.t,mix);
                if(memo)if(const auto* hit=memo->find(key)){
                    for(size_t k=0;k<target.size();++k)*target[k]=hit->thermo_opacity[k];
                    z.kap=hit->thermo_opacity[7];rates=hit->rates;src=hit->source;
                    table_hit=hit->table_hit;hot_mode=hit->hot_mode;reused=true;return true;
                }
                ThermoResultGradient tg{};
                table_hit=lookup_newton_thermo_gradient(base.rho,base.t,mix[0],metals,tg);
                if(table_hit){
                    for(size_t k=0;k<fields.size();++k){auto f=fields[k];auto& v=*target[k];v.d[2]=tg.partial[0].*f;v.d[3]=tg.partial[1].*f;v.d[4]=tg.partial[2].*f;
                        for(int j=3;j<NISO;++j)v.d[4+j]=tg.partial[3].*f;}
                }else{
                    std::array<Gas,2+NISO> hp{};
                    hot_mode=pure_helm_newton_gradient(base.rho,base.t,mix,hp)?1:0;
                    static const bool use_blend=[](){const char* p=std::getenv("EXPLODEV_Z_BLEND_GRAD");return !p||std::string(p)!="0";}();
                    if(!hot_mode&&use_blend&&blended_helm_newton_gradient(base.rho,base.t,mix,hp))hot_mode=2;
                    if(hot_mode){for(size_t k=0;k<fields.size();++k)for(int j=2;j<xcols;++j)target[k]->d[j]=hp[j-2].*fields[k];}
                    else {
                    // Direct HELM / EOS blend and uncovered table cells: only
                    // finite-difference the EOS leaf, not the complete residual.
                    EosStencil stencil;
                    for(int j=2;j<xcols;++j){
                        const double orig=j<4?x[i][j]:A[j-4]*mix[j-4];
                        double h=j<4?1e-5:std::max(1e-9,1e-5*std::max(orig,1e-3));
                        if(base.t<3.15e6&&j>=7)h=1e-6;
                        Gas a{},b{};bool p=false,mn=false;
                        auto sample=[&](double step,Gas& out){
                            double t=base.t,rho=base.rho;Mix yy=mix;
                            if(j==2)t=std::exp(orig+step);else if(j==3)rho=std::exp(orig+step);else{if(orig+step<0.)return false;yy[j-4]=(orig+step)/A[j-4];}
                            try{out=eos_stencil(rho,t,yy,stencil);return true;}catch(const std::exception&){return false;}
                        };
                        for(int attempt=0;attempt<9;++attempt){p=sample(h,a);mn=sample(-h,b);if(p||mn)break;h*=.5;}
                        if(!p&&!mn)return false;
                        for(size_t k=0;k<fields.size();++k){auto f=fields[k];target[k]->d[j]=p&&mn?((a.*f)-(b.*f))/(2*h):p?((a.*f)-(gas.*f))/h:((gas.*f)-(b.*f))/h;}
                    }
                }
                    }
                auto kap=table_opacity_gradient(base.rho,base.t,mix[0],metals);
                auto cond=conductive_opacity_with_derivatives(base.rho,base.t,mix,true);
                // d ln(k_total) = (k_total/k_rad)d ln(k_rad) + (k_total/k_cond)d ln(k_cond).
                const double kr=base.kap/kap.value,kc=base.kap/cond.kappa,zbar=charge/ions;
                z.kap.d[2]=base.kap*(kr*kap.partial[0]/kap.value+kc*cond.dlogkap_dlogT);
                z.kap.d[3]=base.kap*(kr*kap.partial[1]/kap.value+kc*cond.dlogkap_dlogrho);
                for(int j=0;j<NISO;++j){const double dz=(ZNUC[j]-zbar)/(ions*A[j]);
                    const double dk=j==0?kap.partial[2]:j>=3?kap.partial[3]:0.;
                    z.kap.d[4+j]=base.kap*(kr*dk/kap.value+kc*cond.dlnkap_dzbar*dz);
                }
                const XD ye=z.ne*mu/z.rho;
                const auto jac=network_jacobian(base.rho,base.t,ye.v,mix);
                src.v=pp[i]+cn[i]+he[i]+heavy[i]-eps_neu[i];
                std::array<double,2+NISO> neu_grad{};
                const bool neu_analytic=base.t>=1e7&&neutrino_gradient(base.rho,base.t,mix,neu_grad);
                for(int j=2;j<xcols;++j){
                    const double dT=j==2,dr=j==3;
                    src.d[j]=dT*jac.thermal_power[0]+dr*jac.thermal_power[1]+ye.d[j]*jac.thermal_power[2]+(j>=4?jac.abundance_power[j-4]:0.);
                    for(int k=0;k<NISO;++k)rates[j][k]=dT*jac.thermal_rates[0][k]+dr*jac.thermal_rates[1][k]+ye.d[j]*jac.thermal_rates[2][k]+(j>=4?jac.abundance_rates[j-4][k]:0.);
                    if(neu_analytic)src.d[j]-=neu_grad[j-2];
                    else if(base.t>=1e7){
                        const double orig=j<4?x[i][j]:A[j-4]*mix[j-4];
                        const double h=j<4?1e-5:std::max(1e-9,1e-5*std::max(orig,1e-3));
                        auto sample=[&](double step){double t=base.t,rho=base.rho;Mix yy=mix;if(j==2)t=std::exp(orig+step);else if(j==3)rho=std::exp(orig+step);else yy[j-4]=(orig+step)/A[j-4];return neutrino_components(rho,t,yy).total();};
                        const bool minus=j<4||orig>=h;
                        src.d[j]-=minus?(sample(h)-sample(-h))/(2*h):(sample(h)-eps_neu[i])/h;
                    }
                }
                const bool valid=xfinite(z)&&xad::finite(src);
                if(valid&&memo){zp::JacobianMicroBundle bundle;
                    for(size_t k=0;k<target.size();++k)bundle.thermo_opacity[k]=*target[k];
                    bundle.thermo_opacity[7]=z.kap;bundle.rates=rates;bundle.source=src;
                    bundle.table_hit=table_hit;bundle.hot_mode=hot_mode;
                    memo->get(key,[&]{return bundle;});
                }
                return valid;
            }
            template<class S,class C,class Deriv> S coupled_face_conductance(int k,const C& z,const C& b,const Deriv& deriv,double frozen,const Mix* inner=nullptr,const Mix* outer=nullptr)const{
                if(k<0||k+1>=n||!tdc_allowed(k)||force_radiative(k)||!mlt_temperature_allowed(k,xad::value(S(z.t))))
                    return S(frozen);
                const auto dz=deriv(z),db=deriv(b);
                const auto f=face_state(k,S(z.t),S(b.t),S(z.rho),S(b.rho),S(z.p),S(b.p),S(z.kap),S(b.kap),S(z.cp),S(b.cp),S(z.ad),S(b.ad),
                    S(dz.first),S(db.first),S(dz.second),S(db.second),S(z.u),S(b.u),S(z.r),S(z.l),S(b.r),S(z.radial_v),S(b.radial_v));
                double B=ledoux_face[k];
                if constexpr(std::is_same_v<C,Cell>){
                    if(live_ledoux(k))B=composition_ledoux(k,z,b,inner?*inner:y[k],outer?*outer:y[k+1]);
                }
                const auto tr=transport_face(k,f,f.grada+B);
                if(tr.mixing_type!=1&&!(mix_types[k]==1&&mix_types[k+1]==1))return S(frozen);
                const S Dface=tr.mixing_type==1?tr.D:S(0.);
                return numerics::diffusion_conductance(Dface,S(z.r),f.rho,4*pi,.5*(dm[k]+dm[k+1]));
            }
            bool x_columns(int i,std::array<std::array<XD,4>,3>& eq,std::array<XD,3>& radius_eq,std::array<Mix,xcols>& rates,bool& table_hit,int& hot_mode,bool& reused,bool velocity_only=false,std::array<XD,2>* conductance_ad=nullptr,const std::vector<double>* frozen_conductance=nullptr)const {
                if(!(dt>0.)||grav_mode()!="dedt")return false;
                XCell zi;XD src;
                if(velocity_only){zi=xcell(now[i]);zi.radial_v.d[0]=1.;src=XD(pp[i]+cn[i]+he[i]+heavy[i]-eps_neu[i]);}
                else if(!x_microphysics(i,zi,rates,src,table_hit,hot_mode,reused))return false;
                auto at=[&](int k){return k==i?zi:xcell(now[k]);};
                if(conductance_ad&&frozen_conductance)for(int k=std::max(0,i-1);k<=std::min(n-2,i);++k)
                    (*conductance_ad)[k-i+1]=coupled_face_conductance<XD>(k,at(k),at(k+1),
                        [](const XCell& a){return std::make_pair(a.pr,a.pt);},(*frozen_conductance)[k]);
                auto lum=[&](int k){return k==i&&!velocity_only?XD::variable(x[k][1],1):XD(x[k][1]);};
                auto contact=[&](int k){return u_contact_generic<XD>(k,at,[&](int j){return at(j).radial_v;},
                    [](const XCell& a){return std::make_pair(a.pr,a.pt);});};
                auto before=[&](int j)->const Cell& {return old[j];};
                auto pressure=[&](int k,bool before){
                    const XCell a=before?xcell(old[k]):at(k);
                    if(k+1<n){const auto b=before?xcell(old[k+1]):at(k+1);return (XLD(dm[k+1])*XLD(a.p)+XLD(dm[k])*XLD(b.p))/(dm[k]+dm[k+1]);}
                    return std::max(XLD(0),XLD(a.p)-static_cast<long double>(G)*m[k]*dm[k]/(8.L*pi*xad::pow(XLD(a.r),4)));
                };
                auto work=[&](int k){
                    if(k<0)return XLD(0.);
                    const XLD r0(old[k].r),r1(at(k).r),p0=pressure(k,true),p1=pressure(k,false),dr=r1-r0,dp=p1-p0;
                    if(v_flag){const auto& ctl=cfg.solver.coupled_newton;const double theta=velocity_time_centered&&ctl.include_P_in_velocity_time_centering&&std::log10(old[k].t)<=ctl.max_logT_for_include_P_and_L_in_velocity_time_centering?ctl.P_theta_for_velocity_time_centering:1.;
                        if(velocity_is_u){const auto a=contact(k);const auto a0=u_contact(k,before,true);return numerics::face_area(r1,old[k].r,velocity_time_centered,4*pi)*numerics::face_speed(XLD(a.velocity),a0.velocity,velocity_time_centered)*XLD(a.pressure);}
                        return numerics::face_area(r1,old[k].r,velocity_time_centered,4*pi)*numerics::face_speed(XLD(at(k).radial_v),velocity_start[k],velocity_time_centered)*numerics::theta_value(p1,double(p0.v),theta);}
                    constexpr long double pil=3.1415926535897932384626433832795L;
                    return 4*pil*dr/dt*(p0*(r0*r0+r0*dr+dr*dr/3)+dp*(r0*r0/2+2*r0*dr/3+dr*dr/4));
                };
                auto dg=[&](int k){if(k<0)return XLD(0.);const XLD r(at(k).r),r0(old[k].r);return static_cast<long double>(G)*m[k]*(r-r0)/(r*r0)+(velocity_is_u?XLD(0.):static_cast<long double>(inertia_seed_weight)*numerics::face_kinetic_change(XLD(at(k).radial_v),velocity_start[k],v_flag,kinetic_before));};
                const int face_first=std::max(0,i-1)-1,face_last=std::min(n-1,i+1);
                std::array<XLD,4> work_faces{},gravity_faces{};
                if(remapped_heat.empty())for(int k=face_first;k<=face_last;++k){work_faces[k-face_first]=work(k);gravity_faces[k-face_first]=dg(k);}
                for(int k=std::max(0,i-1);k<=std::min(n-1,i+1);++k){
                    auto& f=eq[k-i+1];const auto z=at(k);const XD rv=k?at(k-1).r:XD(0),lv=k?lum(k-1):XD(0);
                    const XLD ke=velocity_is_u?numerics::face_kinetic_change(XLD(z.radial_v),velocity_start[k],v_flag,kinetic_before):XLD(0.);
                    const XD heat=remapped_heat.empty()?XD(-(XLD(z.u)-old[k].u+XLD(turbulent_energy_increment<XD>(k,at,[](const XCell& z){return std::make_pair(z.pr,z.pt);}))+.5L*(gravity_faces[k-1-face_first]+gravity_faces[k-face_first])+ke)/dt-(work_faces[k-face_first]-work_faces[k-1-face_first])/dm[k]):XD(remapped_heat[k]);
                    const XD source=k==i?src:XD(pp[k]+cn[k]+he[k]+heavy[k]-eps_neu[k]);
                    f[0]=xad::log(z.r)-xad::log(rv*rv*rv+3*dm[k]/(4*pi*z.rho))/3.;
                    const auto l=lum(k);
                    f[1]=numerics::accurate_scaled_sum(XD(energy_residual_factor[k]),l,-lv,-source*dm[k]/Ls,-heat*dm[k]/Ls);
                    {
                        const XD g=G*m[k]/(z.r*z.r),area=4*pi*z.r*z.r;
                        if(k+1<n){const auto b=at(k+1);const XD dp=pressure_jump<XD>(k,z,b,rv);
                            f[2]=v_pressure_residual<XD>(k,z,b,dp);
                            const XD dlnp=xad::log(z.p/b.p);
                            f[3]=temperature_residual(k,z,b,xface_gradient(k,z,b),rv);

                        }else{
                            const XD tau=.5*z.kap*dm[k]/area,optical=2./3+tau;
                            const XD pe=(cfg.mass>=12?preset::pextra_factor:1.)*(z.kap/optical)*(z.l/mass)/(6*pi*c*G);
                            f[2]=xad::log(z.p/(optical*g/z.kap*(1+pe)));
                            f[3]=xad::log(xad::pow(z.t,4)*area*5.670374419e-5/(z.l*(1+.75*tau)));
                        }
                    }
                    if(v_flag&&velocity_is_u)f[2]=u_momentum_generic<XD>(k,at,contact);
                    if(v_flag){
                        XD dlnR(x[k][0]-old[k].ln_radius);
                        if(k==i&&!velocity_only)dlnR.d[0]=1.;
                        radius_eq[k-i+1]=radius_row_generic<XD>(k,at,contact,dlnR);
                        if(!xad::finite(radius_eq[k-i+1]))return false;
                    }
                    for(const auto& q:f)if(!xad::finite(q))return false;
                }
                for(const auto& row:rates)for(double v:row)if(!std::isfinite(v))return false;
                return true;
            }
            void solve_coupled(const std::vector<double>& conduct,
                               const std::vector<Mix>* step_start=nullptr,
                               bool warm_start=false) {
                // Step-start abundances define backward Euler; a previous outer
                // solution is only a Newton guess, never a new integration origin.
                const std::vector<Mix> owned_base=(!step_start||step_start==&y)?y:std::vector<Mix>{};
                const auto& base_y=(!step_start||step_start==&y)?owned_base:*step_start;
                if(!warm_start)ledoux_retry_faces.assign(n,0);
                auto& work=physics->coupled;
                const char* cache_env=std::getenv("EXPLODEV_Z_DERIV_CACHE");
                if(cache_env&&std::string(cache_env)=="1")work.derivatives.resize(n);
                else work.derivatives.clear();
                auto& face_mass=work.face_mass; face_mass.assign(n,0.);
                auto& face_coeff=work.face_coeff; face_coeff.assign(n,0.);
                auto& scales=work.scales; scales.resize(n);
                std::vector<Mix> abundance_scales(n),raw_dx(n),raw_dx_base(n);
                const auto& mc=cfg.solver.coupled_newton;
                long double sum_ie=0.;for(int i=0;i<n;++i)sum_ie+=(long double)old[i].u*dm[i];
                energy_residual_factor.resize(n);
                for(int i=0;i<n;++i)energy_residual_factor[i]=numerics::set_energy_eqn_scal(i==n-1,dt,old[i].u,dm[i],double(sum_ie),mc.dedt_eqn_r_scale)*Ls/dm[i];
                Grid structure_start(n),structure_dx(n),structure_dx_base(n);
                for(int i=0;i<n;++i)structure_start[i]={std::log(old[i].r/Rs),old[i].l/Ls,std::log(old[i].t),std::log(old[i].rho)};
                auto& net=work.rates; net.resize(n);
                auto& source=work.source; source.resize(n);
                auto& q=work.flux;
                std::vector<Mix> qlow(n), bqlow(n);
                if(warm_start && solved_flux.size()==static_cast<size_t>(n))
                    q=solved_flux;
                else q.assign(n,Mix{});
                max_diffusion_stiffness=0.;
                for(int i=0;i<n;i++){
                    for(int k=0;k<NISO;k++){
                        scales[i][k]=std::max(mc.xa_scale,A[k]*base_y[i][k]);
                        abundance_scales[i][k]=numerics::chemistry_scale(dt,A[k]*base_y[i][k],mc.xa_scale,mc.min_chem_eqn_scale);
                    }
                    if(i+1<n){
                        if(!std::isfinite(conduct[i])
                            || conduct[i]<0.)
                            throw std::domain_error(
                                "Invalid mixing conductance");
                        face_mass[i]=std::min(dm[i],dm[i+1]);
                        face_coeff[i]=dt*conduct[i]/face_mass[i];
                        if(!std::isfinite(face_coeff[i]))throw std::runtime_error("nonfinite composition conductance");
                        max_diffusion_stiffness=std::max(max_diffusion_stiffness,face_coeff[i]);
                    }
                }
                const auto face_coeff_start=face_coeff; // keep row scaling frozen during Newton
                auto current_conductance=[&](int i,const Cell& z,const Cell& b,const Mix* inner=nullptr,const Mix* outer=nullptr){
                    return coupled_face_conductance<double>(i,z,b,[](const Cell& a){return std::make_pair(a.dPdrho,a.dPdT);},conduct[i],inner,outer);
                };
                auto evaluate=[&](int i,const Cell& state,const Mix& yy,bool trial=false){
                    const double ye=state.ne*mu/state.rho;
                    auto& zone=physics->zones[i];
                    const auto inputs=zp::key(std::array{state.rho,state.t,ye},yy);
                    const auto& rr=zp::reuse_or_get(zone.rates.nuclear,
                        trial ? zone.trial_rates.nuclear : zone.rates.nuclear,inputs,
                        [&]{return network_rates(state.rho,state.t,ye,yy,yy);});
                    const double neu=cached_cooling(i,state.rho,state.t,yy,trial).total();
                    return std::pair<const NetworkRates&,double>{rr,neu};
                };
                auto get_source=[](const NetworkRates& rr,double neu){
                    return rr.power.pp+rr.power.cn+rr.power.he+rr.power.heavy-neu;
                };
                const char* defer_env=std::getenv("EXPLODEV_E_DEFER_CENTER_MLT");
                const bool defer_center=iterate_mixing()&&(!defer_env||std::strcmp(defer_env,"0")!=0);
                auto evaluate_all=[&](bool luminosity_only=false){
                    bind_physics();
                    executor->for_each(n,[&](int i){
                        now[i]=cell(i,x[i],luminosity_only?&now[i]:nullptr,nullptr,false,defer_center);
                        if(luminosity_only)return;
                        const auto result=evaluate(i,now[i],y[i]);
                        const auto& rr=result.first;const auto& b=rr.power;
                        net[i]=rr.dydt;eps_neu[i]=result.second;
                        pp[i]=b.pp;cn[i]=b.cn;he[i]=b.he;heavy[i]=b.heavy;
                        power_channels[i]=b.channels;source[i]=get_source(rr,result.second);
                    },true);
                };
                const bool profile=cfg.solver.retry_profile||experimental_enabled("EXPLODEV_W_PROFILE");
                using Clock=std::chrono::steady_clock;
                auto stamp=[&]{return profile?Clock::now():Clock::time_point{};};
                auto elapsed=[&](Clock::time_point start){return profile?std::chrono::duration<double>(Clock::now()-start).count():0.;};
                auto& f=work.residual;auto& trial=work.trial_residual;
                f.resize(n);trial.resize(n);work.residual_norm.resize(n);
                auto full_residual=[&](CoupledGrid& f,bool luminosity_only=false){
                    const auto start=stamp();
                    ++residual_evaluations;
                    evaluate_all(luminosity_only);
                    executor->for_each(n-1,[&](int i){
                        face_coeff[i]=dt*current_conductance(i,now[i],now[i+1])/face_mass[i];
                        if(!std::isfinite(face_coeff[i])||face_coeff[i]<0.)throw std::domain_error("invalid live TDC conductance");
                    },true);
                    max_diffusion_stiffness=*std::max_element(face_coeff.begin(),face_coeff.end());
                    executor->for_each(n,[&](int i){
                        const auto f4=cached_equation(i);for(int k=0;k<4;k++)f[i][k]=f4[k];
                        f[i][velocity_row]=v_flag?radius_row(i,[&](int k)->const Cell&{return now[k];}):0.;
                        for(int k=0;k<NISO;k++){
                            // Difference the high parts before adding the compensated low parts.
                            // FMA retains the rounding error of each extensive flux product.
                            const double out_hi=face_mass[i]*q[i][k],in_hi=i?face_mass[i-1]*q[i-1][k]:0.;
                            const double out_lo=std::fma(face_mass[i],q[i][k],-out_hi)+face_mass[i]*qlow[i][k];
                            const double in_lo=i?std::fma(face_mass[i-1],q[i-1][k],-in_hi)+face_mass[i-1]*qlow[i-1][k]:0.;
                            const long double divergence=(static_cast<long double>(out_hi-in_hi)+out_lo-in_lo)/dm[i];
                            f[i][4+k]=static_cast<double>((static_cast<long double>(raw_dx[i][k])-dt*A[k]*static_cast<long double>(net[i][k])+divergence)/abundance_scales[i][k]);
                            const double coeff=face_coeff[i], denom=std::max(1.,face_coeff_start[i]);
                            const double diff=i+1<n?A[k]*(y[i][k]-y[i+1][k]):0.;
                            f[i][4+NISO+k]=(q[i][k]/denom-(coeff/denom)*diff+qlow[i][k]/denom)/scales[i][k];
                            if(std::max(coeff,i?face_coeff[i-1]:0.)>1e12){
                                using beta1::DD;
                                DD outward=DD(face_mass[i])*DD(q[i][k],qlow[i][k]);
                                DD inward=i?DD(face_mass[i-1])*DD(q[i-1][k],qlow[i-1][k]):DD(0.);
                                DD change=DD(raw_dx[i][k]);
                                DD burning=DD(dt)*DD(A[k])*DD(net[i][k]);
                                f[i][4+k]=((change-burning+(outward-inward)/DD(dm[i]))/DD(abundance_scales[i][k])).value();
                                DD gradient=i+1<n?DD(A[k])*(DD(y[i][k])-DD(y[i+1][k])):DD(0.);
                                f[i][4+NISO+k]=((DD(q[i][k],qlow[i][k])-DD(coeff)*gradient)/DD(denom)/DD(scales[i][k])).value();
                            }
                        }
                        double value=0.;
                        for(double v:f[i]){
                            if(!std::isfinite(v)){value=std::numeric_limits<double>::infinity();break;}
                            value=std::max(value,std::abs(v));
                        }
                        work.residual_norm[i]=value;
                    });
                    double value=0.;for(double v:work.residual_norm)value=std::max(value,v);
                    if(profile){work.residual_seconds+=elapsed(start);++work.residual_calls;}return value;
                };
                auto& entries=work.matrix_entries;
                const char* jac_env=std::getenv("EXPLODEV_X_JACOBIAN");
                const std::string jac_mode=jac_env&&*jac_env?jac_env:"analytic";
                if(jac_mode!="analytic"&&jac_mode!="fd")throw std::invalid_argument("EXPLODEV_X_JACOBIAN must be analytic or fd");
                std::vector<unsigned char> xcoverage(n);
                auto y_dispatch=[&](int count,auto&& fn){executor->for_each(count,std::forward<decltype(fn)>(fn),true,true);};
                const bool trust_enabled=false;
                const bool trust_only=false;
                const bool keep_entries=true;
                entries.resize(n);
                double trust_radius=std::min(cfg.solver.trust_region_initial,cfg.solver.trust_region_max);
                bool reuse_jacobian=false;
                int jacobian_age=0;
                numerics::BCyclicFactor factor;
                beta1::LinearAudit checked;
                std::vector<beta1::DD> audit_residual;
                std::vector<double> audit_denom;
                std::vector<beta1::LinearAudit> audit_tiles;
                int recovery_thermal_face=-1;
                auto correction_full=[&](const CoupledGrid& f,double fd_factor,bool use_analytic){
                    if(!reuse_jacobian){
                        ++jacobian_builds;
                        jacobian_age=0;
                        auto start=stamp();

                        // Column-zone ownership: structure/abundance rows are
                        // disjoint by column; flux-equation rows by face owner.
                        executor->for_each(n,[&](int i){
                            if(keep_entries){auto& e=entries[i];e.clear();e.reserve(3*4*(4+NISO)+NISO*(4+NISO+6));}
                            auto put=[&](int row,int col,double v){if(keep_entries&&v!=0.)entries[i].push_back({row,col,v});};
                            const int width=coupled_width,lo=std::max(0,i-1),hi=std::min(n-1,i+1);
                            auto put_conductance=[&](int face,int col,double derivative){
                                if(face<0||face+1>=n||derivative==0.)return;
                                const double scale=dt/face_mass[face]/std::max(1.,face_coeff_start[face]);
                                for(int k=0;k<NISO;++k)
                                    put(face*width+4+NISO+k,col,-scale*derivative*A[k]*(y[face][k]-y[face+1][k])/scales[face][k]);
                            };
                            /* Stage10X: analytic/mixed column-zone bundle; FD fallback is
                               evaluated only when a branch is unsupported. */
                            bool analytic=false,table_hit=false,reused=false;int hot_mode=0;
                            if(use_analytic&&(recovery_thermal_face<0||std::abs(i-recovery_thermal_face)>2)&&!live_ledoux(i-1)&&!live_ledoux(i)){
                                std::array<std::array<XD,4>,3> eq{};std::array<XD,3> radius_eq{};
                                std::array<Mix,xcols> rates{};
                                std::array<XD,2> conductance_ad{};
                                try{analytic=x_columns(i,eq,radius_eq,rates,table_hit,hot_mode,reused,false,&conductance_ad,&conduct);}catch(const std::exception&){analytic=false;}
                                if(analytic){
                                    for(int j=0;j<xcols;++j){
                                        for(int k=lo;k<=hi;++k){for(int z=0;z<4;++z)put(k*width+z,i*width+j,eq[k-i+1][z].d[j]);
                                            if(v_flag)put(k*width+velocity_row,i*width+j,radius_eq[k-i+1].d[j]);}
                                        for(int k=0;k<NISO;++k)put(i*width+4+k,i*width+j,((j==4+k?1.:0.)-dt*A[k]*rates[j][k])/abundance_scales[i][k]);
                                        for(int k=std::max(0,i-1);k<=std::min(n-2,i);++k)
                                            put_conductance(k,i*width+j,conductance_ad[k-i+1].d[j]);
                                    }
                                }
                            }
                            if(profile)xcoverage[i]=analytic?((table_hit?2:hot_mode?hot_mode+2:1)|(reused?8:0)):0;
                            if(!analytic)for(int j=0;j<4+NISO;j++){
                                const double orig=j<4?x[i][j]:A[j-4]*y[i][j-4];
                                double h=j<4?1e-5*(j==1?std::max(1e-5,std::abs(orig)):1.):std::max(1e-9,1e-5*std::max(orig,1e-3));
                                if(now[i].t<3.15e6&&j>=7)h=1e-6;
                                h*=fd_factor;

                                struct Trial{Row f4[3]{};double r5[3]{},cond[2]{};Mix rate{};};Trial plus,minus;
                                auto sample=[&](double delta,Trial& result){
                                    Row xx=x[i];Mix yy=y[i];
                                    if(j<4)xx[j]+=delta;else {if(orig+delta<0.)return false;yy[j-4]=(orig+delta)/A[j-4];}
                                    try{
                                        const Cell cc=cell(i,xx,j<2?&now[i]:nullptr,&yy,true);
                                        double ss=source[i];
                                        if(j>=2){auto rr=evaluate(i,cc,yy,true);result.rate=rr.first.dydt;ss=get_source(rr.first,rr.second);}else result.rate=net[i];
                                        for(int k=std::max(0,i-1);k<=std::min(n-2,i);++k)
                                            result.cond[k-i+1]=current_conductance(k,k==i?cc:now[k],k+1==i?cc:now[k+1],k==i?&yy:nullptr,k+1==i?&yy:nullptr);
                                        for(int k=lo;k<=hi;k++){
                                            result.f4[k-i+1]=equation(k,i,&xx,&cc,&ss,&yy,
                                                &physics->zones[i].trial_equations[k-i+1]);
                                            if(v_flag)result.r5[k-i+1]=radius_row(k,[&](int j)->const Cell&{return j==i?cc:now[j];});
                                        }
                                        for(int k=lo;k<=hi;k++){for(double v:result.f4[k-i+1])if(!std::isfinite(v))return false;
                                            if(v_flag&&!std::isfinite(result.r5[k-i+1]))return false;}
                                        return true;
                                    }catch(const std::exception&){return false;}
                                };
                                bool p=false,mn=false;for(int attempt=0;attempt<9;attempt++){
                                    p=sample(h,plus);mn=sample(-h,minus);if(p||mn)break;h*=.5;
                                }
                                if(!p&&!mn)throw std::runtime_error("coupled Jacobian outside EOS/network domain, zone "+std::to_string(i)+", column "+std::to_string(j));
                                auto derivative=[&](double pval,double mval,double center){return p&&mn?(pval-mval)/(2*h):p?(pval-center)/h:(center-mval)/h;};
                                for(int k=lo;k<=hi;k++){for(int z=0;z<4;z++)put(k*width+z,i*width+j,derivative(plus.f4[k-i+1][z],minus.f4[k-i+1][z],f[k][z]));
                                    if(v_flag)put(k*width+velocity_row,i*width+j,derivative(plus.r5[k-i+1],minus.r5[k-i+1],f[k][velocity_row]));}
                                for(int k=std::max(0,i-1);k<=std::min(n-2,i);++k)
                                    put_conductance(k,i*width+j,derivative(plus.cond[k-i+1],minus.cond[k-i+1],face_coeff[k]*face_mass[k]/dt));
                                for(int k=0;k<NISO;k++){
                                    const double dr=derivative(plus.rate[k],minus.rate[k],net[i][k]);
                                    put(i*width+4+k,i*width+j,((j==4+k?1.:0.)-dt*A[k]*dr)/abundance_scales[i][k]);
                                }
                            }
                            // Independent velocity column; native Riemann and radius
                            // stencils share the scalar residual, including neighbor couplings.
                            const int vcol=i*width+velocity_row;
                            if(v_flag){
                                std::array<std::array<XD,4>,3> eq{};std::array<XD,3> radius_eq{};
                                std::array<Mix,xcols> rates{};bool hit=false,reused_v=false,ad_velocity=false;int hot=0;
                                std::array<XD,2> conductance_ad{};
                                if(use_analytic&&!live_ledoux(i-1)&&!live_ledoux(i))
                                    try{ad_velocity=x_columns(i,eq,radius_eq,rates,hit,hot,reused_v,true,&conductance_ad,&conduct);}catch(const std::exception&){}
                                if(ad_velocity){
                                    for(int k=std::max(0,i-1);k<=std::min(n-2,i);++k)
                                        put_conductance(k,vcol,conductance_ad[k-i+1].d[0]);
                                    for(int k=lo;k<=hi;++k){for(int j=0;j<4;++j)put(k*width+j,vcol,eq[k-i+1][j].d[0]);
                                        put(k*width+velocity_row,vcol,radius_eq[k-i+1].d[0]);}
                                }else{
                                    const double h=std::max(1e-7,1e-5*std::max(std::abs(velocity[i]),std::sqrt(now[i].p/now[i].rho)))*fd_factor;
                                    Cell vp=now[i],vm=now[i];vp.radial_v+=h;vm.radial_v-=h;
                                    for(int k=std::max(0,i-1);k<=std::min(n-2,i);++k)
                                        put_conductance(k,vcol,(current_conductance(k,k==i?vp:now[k],k+1==i?vp:now[k+1])-
                                            current_conductance(k,k==i?vm:now[k],k+1==i?vm:now[k+1]))/(2*h));
                                    for(int k=lo;k<=hi;++k){
                                        const auto fp=equation(k,i,&x[i],&vp,&source[i],&y[i]),fm=equation(k,i,&x[i],&vm,&source[i],&y[i]);
                                        for(int j=0;j<4;++j)put(k*width+j,vcol,(fp[j]-fm[j])/(2*h));
                                        const double rp=radius_row(k,[&](int j)->const Cell&{return j==i?vp:now[j];});
                                        const double rm=radius_row(k,[&](int j)->const Cell&{return j==i?vm:now[j];});
                                        put(k*width+velocity_row,vcol,(rp-rm)/(2*h));
                                    }
                                }
                            }else put(vcol,vcol,1.);
                            // Analytic composition transport derivatives.
                            for(int k=0;k<NISO;k++){
                                const int col=i*width+4+NISO+k;
                                put(i*width+4+k,col,face_mass[i]/dm[i]/abundance_scales[i][k]);
                                if(i+1<n)put((i+1)*width+4+k,col,-face_mass[i]/dm[i+1]/abundance_scales[i+1][k]);
                                const int row=i*width+4+NISO+k;
                                const double coeff=face_coeff[i],denom=std::max(1.,face_coeff_start[i]);
                                put(row,col,1./denom/scales[i][k]);
                                put(row,i*width+4+k,-coeff/denom/scales[i][k]);
                                if(i+1<n)put(row,(i+1)*width+4+k,coeff/denom/scales[i][k]);
                            }
                        },true);
                        if(profile){work.jac_seconds+=elapsed(start);++work.factors;
                            for(unsigned char mode:xcoverage){if(mode&8)++work.z_derivative_hits;mode&=7;if(mode==2)++work.x_table_zones;else if(mode==3)++work.z_helm_zones;else if(mode==4)++work.z_blend_zones;else if(mode==1)++work.x_mixed_zones;else ++work.x_fd_zones;}
                        }
                        start=stamp();
                        factor.factor(entries,coupled_width,n,y_dispatch);
                        if(profile)work.lu_seconds+=elapsed(start);
                    }
                    ++jacobian_age;
                    std::vector<double> rhs(n*coupled_width);

                    for(int i=0;i<n;i++)
                        for(int j=0;j<coupled_width;j++)
                            rhs[i*coupled_width+j]=-f[i][j];

                    const auto start=stamp();
                    auto result=factor.solve(rhs,y_dispatch);
                    const auto audit_start=stamp();
                    auto audit_correction=[&]{
                        beta1::audit_grouped(entries,rhs,result,coupled_width,
                            std::min(n,executor->thread_count()*2),y_dispatch,checked,
                            audit_residual,audit_denom,audit_tiles);
                    };
                    audit_correction();
                    constexpr double limit=5e-12;
                    // Independent Explodev flux/energy adapter audit, no legacy solver fallback.
                    for(int k=0;k<2&&checked.error>limit;++k){
                        auto d=factor.solve(checked.residual,y_dispatch);
                        for(size_t j=0;j<result.size();++j)result[j]+=d[j];
                        audit_correction();
                    }
                    if(checked.error>limit)throw std::runtime_error("BCYCLIC linear backward error "+residual_string(checked.error));
                    if(profile){work.audit_seconds+=elapsed(audit_start);work.solve_seconds+=elapsed(start);++work.solves;}
                    return result;
                };
                // A single implicit local burn and stable diffusion pass is only
                // a starting guess, not an accepted split evolution update.
                // On cold starts the flux guess is zero; warm starts reuse the solved
                // flux. In stiff regions the flux is solved
                // directly rather than reconstructed by subtracting near-equal X.
                auto& trial_valid=work.trial_valid;trial_valid.resize(n);
                const auto x_seed=x;
                if(!warm_start)try{
                    prepare();
                    executor->for_each(n,[&](int i){
                        const auto& z=now[i];
                        const double ye=z.ne*mu/z.rho;
                        const auto& fresh=base_y[i];
                        const auto inputs=zp::key(std::array{z.rho,z.t,ye,dt},fresh);
                        y[i]=physics->zones[i].predictor_burn.get(inputs,
                            [&]{return burn(z.rho,z.t,ye,fresh,dt);}).y;
                    },true);
                    const auto burned=y;
                    diffuse(y,dm,conduct,dt);
                    // Seed conservative face flux from the mass change, not D*deltaX
                    // (the latter loses all digits in the stiff diffusion limit).
                    // Accumulate each connected region from its zero-flux boundary.
                    for(int k=0;k<NISO;k++){
                        long double transported=0.;
                        for(int i=0;i<n;i++){
                            long double diffused=static_cast<long double>(burned[i][k])-y[i][k];
                            transported+=static_cast<long double>(dm[i])*A[k]*diffused;
                            if(i+1<n&&face_coeff[i]>0.)q[i][k]=double(transported/face_mass[i]);
                            else {q[i][k]=0.;transported=0.;}
                        }
                    }
                }catch(const std::exception&){y=base_y;x=x_seed;q.assign(n,Mix{});}
                // The implicit burn/diffusion guess can change the composition
                // jump before Newton starts. Initialize Ledoux transport on that
                // same guess. The outer solve still checks the converged gradient.

                for(int i=0;i<n;++i){for(int k=0;k<NISO;++k)raw_dx[i][k]=A[k]*(y[i][k]-base_y[i][k]);
                    for(int j=0;j<4;++j)structure_dx[i][j]=x[i][j]-structure_start[i][j];}
                newton_failure.clear();newton_iterations=0;coupling_iterations=1;
                bool converged=false;gold_relaxed=false;
                const bool gold=cfg.solver.use_gold_tolerances,ignore_L=cfg.solver.convergence_ignore_equL_residuals;
                const bool gold2=gold2_active();
                auto measure=[&](const CoupledGrid& grid){return numerics::sizequ<CoupledGrid,rc0::Stats>(grid,NISO,v_flag,ignore_L);};
                auto accepts=[&](const rc0::Stats& stats,int iteration,bool =false){
                    const auto lim=numerics::residual_limits(mc,gold2?2:gold?1:0,iteration+1);
                    return stats.n&&std::isfinite(stats.all)&&(numerics::residual_tests_disabled(lim)||(stats.mean()<=lim.mean&&stats.selected<=lim.maximum&&stats.adapter_flux<=lim.maximum));
                };
                auto merit=[&](const rc0::Stats& stats){
                    return rc0::merit(stats,gold||gold2);
                };
                auto record=[&](const rc0::Stats& stats){gold_selected_max=stats.selected;gold_selected_mean=stats.mean();gold_relaxed=gold&&stats.selected>rc0::soft;
                    equL_residual=abundance_residual=flux_residual=0.;for(const auto& r:f){equL_residual=std::max(equL_residual,std::abs(r[1]));for(int k=0;k<NISO;k++){abundance_residual=std::max(abundance_residual,std::abs(r[4+k]));flux_residual=std::max(flux_residual,std::abs(r[4+NISO+k]));}}};
                double norm_f=full_residual(f);
                const char* last_gate="not evaluated";
                double gate_mean=0.,gate_max=0.,gate_coeff=1.,gate_flux=0.,gate_residual_mean=0.,gate_residual_max=0.;
                auto fail_newton=[&](const char* message){
                    double peak=0.;
                    int face=-1;
                    for(int i=0;i<n-1;++i)if(std::abs(f[i][3])>peak){
                        peak=std::abs(f[i][3]);
                        face=i;
                    }
                    const double q=face>=0&&peak>=.5*newton_residual ? m[face]/mass : -1.;
                    if(q>0.&&std::getenv("EXPLODEV_TRACE_RETRIES")){
                        const auto& a=now[face];const auto& b=now[face+1];
                        std::cerr<<"@failed_face q="<<q<<" ledoux="<<ledoux_face[face]
                            <<" gradient_row="<<f[face][3]<<" raw_gradient_row="<<original_temperature_residual(face)
                            <<" pressure_row="<<f[face][2]<<" energy_row="<<f[face][1]
                            <<" radial_ratio="<<b.r/a.r<<" helium_rate="<<he[face]<<'\n';
                    }
                    if(std::getenv("EXPLODEV_TRACE_RETRIES"))
                        std::cerr<<"@failed_gate reason="<<last_gate<<" corr_mean="<<gate_mean
                            <<" corr_max="<<gate_max<<" coeff="<<gate_coeff<<" flux="<<gate_flux
                            <<" residual_mean="<<gate_residual_mean<<" residual_max="<<gate_residual_max
                            <<" first_law="<<energy_balance_rel<<" local_l1="<<local_energy_l1
                            <<" dedt="<<dedt_error_rel<<'\n';
                    throw StepFailure(RetryCause::newton,
                        std::string(message)+", residual="+residual_string(newton_residual),0.,q);
                };
                const bool trace_newton=experimental_enabled("EXPLODEV_NEWTON_TRACE");
                const bool thermal_trace=experimental_enabled("EXPLODEV_G_THERMAL_TRACE");
                const int iteration_budget=numerics::iteration_budget(mc,age==0.,trial_retries);
                int progress_iteration=0;
                double progress_anchor=std::numeric_limits<double>::infinity();
                bool plateau_probed=false;
                double correction_mean=0.,correction_max=0.,correction_coeff=1.;
                numerics::SolverMinima minima;
                // solver.f90: min coefficient persists across iterations; it is
                // not reset to unity for every correction.
                double min_bound=mc.corr_coeff_limit;
                int tiny_corr_count=0;
                auto correction_ok=[&](const rc0::Stats& st,int iter){
                    double Tmax=0.;for(const auto& z:now)Tmax=std::max(Tmax,z.t);
                    const auto c=numerics::correction_limits(mc,Tmax);
                    const auto rt=numerics::residual_limits(mc,gold2?2:gold?1:0,iter+1);
                    gate_mean=correction_mean;gate_max=correction_max;gate_coeff=correction_coeff;
                    gate_flux=st.adapter_flux;gate_residual_mean=st.mean();gate_residual_max=st.selected;
                    if(!numerics::convergence(rt,c,st.mean(),st.selected,correction_mean,correction_max,correction_coeff)
                        ||!std::isfinite(st.adapter_flux)||st.adapter_flux>rt.maximum){
                        last_gate="residual/correction/flux";
                        if(trace_newton&&st.all<1e-5)std::cerr<<"@gate corrections mean="<<correction_mean<<" max="<<correction_max<<" coeff="<<correction_coeff<<" selected="<<st.selected<<" mean_r="<<st.mean()<<" flux="<<st.adapter_flux<<'\n';
                        return false;
                    }
                    // Keep the independent physical checks in the Newton
                    // convergence gate; do not accept a trial only to reject
                    // the same unconverged energy/thermal equation later.
                    for(const auto& row:f)if(!std::isfinite(row[3])||std::abs(row[3])>rc0::hard){last_gate="temperature";return false;}
                    audit_energy_balance();
                    const bool energy_ok=first_law_pass();
                    last_gate=energy_ok?"passed":"first law";
                    if(!energy_ok&&trace_newton)std::cerr<<"@gate first_law global="<<energy_balance_rel<<" local="<<local_energy_l1<<'\n';
                    return energy_ok;
                };
                adaptive::ResidualHistory residual_history;
                for(int iter=0;iter<=iteration_budget;iter++){
                    if(cfg.cancelled && cfg.cancelled())throw std::runtime_error("user stopped");
                    const double before=norm_f;
                    ++total_newton_iterations;
                    newton_iterations=iter+1;newton_residual=before;coupling_residual=before;
                    if(trace_newton){
                        int zone=0,eq=0;
                        for(int i=0;i<n;i++)for(int j=0;j<coupled_width;j++)
                            if(std::abs(f[i][j])>std::abs(f[zone][eq])){zone=i;eq=j;}
                        std::cerr<<"coupled "<<std::setprecision(12)<<age<<' '<<dt/year<<' '<<iter+1<<' '
                            <<zone<<' '<<eq<<' '<<before<<'\n';
                        if(eq==3&&zone+1<n&&thermal_trace){
                            const auto& a=now[zone];const auto& b=now[zone+1];
                            const double gravity=G*m[zone]/(a.r*a.r);
                            const double grad=face_gradient(zone,a,b,gravity,nullptr);
                            const double dlnt=std::log(a.t/b.t),dlnp=std::log(a.p/b.p);
                            std::cerr<<"@beta1g thermal mass="<<m[zone]/Ms<<" dm="<<dm[zone]/Ms
                                <<" T="<<a.t<<" T_next="<<b.t<<" rho="<<a.rho
                                <<" L="<<a.l/Ls<<" kap="<<a.kap<<" kap_next="<<b.kap<<" B="<<ledoux_face[zone]<<" grad="<<grad
                                <<" dlnt="<<dlnt<<" dlnp="<<dlnp<<" signed="<<f[zone][3]<<" raw="<<dlnt-grad*dlnp
                                <<" eps_H="<<pp[zone]+cn[zone]<<" eps_grav="<<grav_heat(zone)<<'\n';
                        }
                    }
                    const auto stats=measure(f);

                    const double merit_before=merit(stats);
                    residual_history.observe(stats.mean(),stats.all,merit_before);
                    if(trace_newton)std::cerr<<"@newton_history best_mean="<<residual_history.best_mean
                        <<" best_max="<<residual_history.best_max<<" correction_mean="<<residual_history.best_correction_mean
                        <<" correction_max="<<residual_history.best_correction_max<<" contractions="<<residual_history.contractions<<'\n';


                    if(merit_before<=.96*progress_anchor){
                        progress_anchor=merit_before;
                        progress_iteration=iter;
                        plateau_probed=false;
                    }
                    const bool plateau=iter-progress_iteration>=8
                        &&merit_before>1e-4;
                    // Retry only the derivative construction on a stalled thermal row; the
                    // original scalar equation and all convergence gates remain authoritative.
                    if(iter>=5 && (iter%3==2 || recovery_thermal_face<0) && cfg.mass<=.35){
                        int worst=-1;double peak=rc0::hard;
                        for(int k=0;k<n-1;++k)if(std::abs(f[k][3])>peak){peak=std::abs(f[k][3]);worst=k;}
                        if(worst>=0&&m[worst]/mass>.95&&peak>=.5*stats.all){
                            if(recovery_thermal_face!=worst&&std::getenv("EXPLODEV_TRACE_RETRIES"))
                                std::cerr<<"@thermal_fd_recovery q="<<m[worst]/mass<<" residual="<<peak<<'\n';
                            recovery_thermal_face=worst;reuse_jacobian=false;
                        }
                    }
                    const bool force_trust=plateau&&trust_enabled&&!plateau_probed;
                    // line search owns damping; no old plateau fallback.
                    if(force_trust){
                        plateau_probed=true;
                        reuse_jacobian=false;
                    }
                    if(iter>=iteration_budget)break;
                    auto& bx=work.line_x;auto& by=work.line_y;auto& bq=work.line_q;
                    bx=x;by=y;bq=q;bqlow=qlow;raw_dx_base=raw_dx;structure_dx_base=structure_dx;const auto velocity_base=velocity;
                    bool accepted=false;
                    int invalid_trials=0,merit_trials=0,exception_trials=0;
                    auto evaluate_trial=[&](const std::vector<double>& dx,double a)->numerics::Trial{
                        if(cfg.cancelled&&cfg.cancelled())throw std::runtime_error("user stopped");
                        executor->for_each(n,[&](int i){
                            bool valid=true;
                            if(v_flag){velocity[i]=velocity_base[i]+a*dx[i*coupled_width+velocity_row];valid=std::isfinite(velocity[i]);}
                            for(int j=0;j<4;j++){structure_dx[i][j]=structure_dx_base[i][j]+a*dx[i*coupled_width+j];x[i][j]=structure_start[i][j]+structure_dx[i][j];}
                            valid=valid&&std::isfinite(x[i][0])&&std::isfinite(x[i][1])&&!numerics::structural_domain(mc,x[i][2],x[i][3],structure_start[i][2],structure_start[i][3]);
                            Mix physical_xa{};
                            for(int k=0;k<NISO;k++){
                                raw_dx[i][k]=raw_dx_base[i][k]+a*dx[i*coupled_width+4+k];
                                physical_xa[k]=A[k]*base_y[i][k]+raw_dx[i][k];
                            }
                            const double logTc=bx.front()[2]/std::log(10.);
                            valid=valid&&numerics::check1_chem(physical_xa,numerics::current_min_xa_hard_limit(mc,logTc),numerics::current_sum_xa_hard_limit(mc,logTc),mc.xa_clip_limit);
                            for(int k=0;k<NISO;k++){
                                y[i][k]=physical_xa[k]/A[k];
                                const double delta=a*dx[i*coupled_width+4+NISO+k];
                                const double sum=bq[i][k]+delta, part=sum-bq[i][k];
                                const double low=(bq[i][k]-(sum-part))+(delta-part)+bqlow[i][k];
                                q[i][k]=sum+low;qlow[i][k]=low-(q[i][k]-sum);
                            }
                            trial_valid[i]=static_cast<unsigned char>(valid);
                        });
                        bool valid=true;
                        for(int i=0;i<n && valid;++i)valid=trial_valid[i];
                        if(valid){try{if(!v_flag)numerics::edit_lnR(x,dm,Rs);}catch(const std::exception&){valid=false;}
                            for(int i=0;i<n;++i){structure_dx[i][0]=x[i][0]-structure_start[i][0];if(i&&!(x[i][0]>x[i-1][0]))valid=false;}}
                        if(!valid||!(x.back()[1]>0.))return {false,INFINITY,"invalid trial state"};
                        try{full_residual(trial);return {true,numerics::objective(trial),{}};}
                        catch(const std::exception& e){if(cfg.cancelled&&cfg.cancelled())throw;return {false,INFINITY,e.what()};}
                    };
                    // A smaller finite-difference stencil can resolve a late
                    // Newton stall near interpolation/convection transitions.
                    // Both attempts use the same residual and acceptance limits.
                    const bool analytic_first=jac_mode=="analytic";
                    const int attempts=1; // nonlinear failure returns to the outer retry controller
                    for(int stencil=0;stencil<attempts && !accepted;++stencil){
                    if(stencil){x=bx;y=by;q=bq;qlow=bqlow;raw_dx=raw_dx_base;structure_dx=structure_dx_base;velocity=velocity_base;norm_f=full_residual(f);reuse_jacobian=false;}
                    const double fd=recovery_thermal_face>=0?.1:1.;
                    std::vector<double> dx;
                    try{dx=correction_full(f,fd,jac_mode=="analytic"&&stencil==0);}
                    catch(const std::runtime_error&){
                        if(cfg.cancelled&&cfg.cancelled())throw;
                        if(stencil+1<attempts)continue;
                        throw;
                    }
                    const auto metrics=numerics::sizeB(mc,structure_start,bx,base_y,old,velocity,velocity_start,A,dx,NISO,coupled_width,v_flag,velocity_is_u,Ls,Rs);
                    const double mean=std::abs(metrics.mean),maximum=std::abs(metrics.maximum);
                    if(!std::isfinite(mean)||!std::isfinite(maximum))fail_newton("bad result from sizeB");
                    if(!mc.ignore_too_large_correction&&age!=0.&&mean>mc.corr_param_factor*mc.scale_correction_norm)
                        fail_newton("avg corr too large");
                    double alpha=numerics::correction_bound(mc,iter+1,mean,maximum,min_bound);
                    alpha=numerics::surface_luminosity_bound(mc,structure_start.back()[1]+structure_dx_base.back()[1],dx[(n-1)*coupled_width+1],alpha);
                    if(mc.do_solver_damping_for_neg_xa){
                        double min_alpha=1.;
                        const double hard=numerics::current_min_xa_hard_limit(mc,bx.front()[2]/std::log(10.));
                        for(int i=0;i<n;++i)for(int j=0;j<NISO;++j)
                            min_alpha=std::min(min_alpha,numerics::negative_abundance_alpha(A[j]*base_y[i][j]+raw_dx_base[i][j],alpha*dx[i*coupled_width+4+j],hard));
                        alpha*=std::max(min_alpha,mc.corr_coeff_limit);
                    }
                    const double fold=numerics::objective(f);
                    double slope=min_bound<1.?numerics::slope(entries,f,dx,coupled_width):0.;
                    if(!std::isfinite(slope)||slope>0.){slope=0.;min_bound=1.;}
                    const auto result=numerics::adjust_correction(min_bound,alpha,fold,slope,age==0.,[&](double a){return evaluate_trial(dx,a);});
                    if(result.success){
                        // The native tolerances compare *unscaled* correction
                        // norms to the coefficient-scaled tolerances.
                        correction_mean=mean;correction_max=maximum;correction_coeff=result.coefficient;
                        f.swap(trial);const auto after=measure(f);norm_f=after.all;
                        newton_residual=norm_f;coupling_residual=norm_f;
                        reuse_jacobian=false;accepted=true;
                        if(result.coefficient>mc.tiny_corr_factor*min_bound||min_bound>=1.)tiny_corr_count=0;
                        else ++tiny_corr_count;
                        minima.observe(mean,maximum,after.mean(),after.selected);
                        const bool passed=correction_ok(after,iter);
                        if(passed&&iter+1>=mc.solver_itermin){
                            record(after);converged=true;
                        }else if(passed){
                            // force_another_iteration: reset extrema after an
                            // otherwise successful correction below itermin.
                            minima=numerics::SolverMinima{};tiny_corr_count=0;
                        }else if(age!=0.&&iter>0){
                            if(const char* failure=minima.failure(mc,mean,maximum,after.mean(),after.selected))fail_newton(failure);
                            if(tiny_corr_count>=mc.tiny_corr_coeff_limit&&min_bound<1.)fail_newton("tiny corrections");
                        }else if(age!=0.&&result.coefficient<std::min(min_bound,alpha)){
                            fail_newton("coeff too small");
                        }
                    }
                    }
                    // Same physical dt, fresh residual and last FD Jacobian. No
                    // modification of the original nonlinear acceptance tests.

                    if(converged)break;
                    if(!accepted){
                        if(thermal_trace)std::cerr<<"@beta1g line-search stalled invalid="<<invalid_trials
                            <<" merit="<<merit_trials<<" exception="<<exception_trials<<'\n';
                        x=bx;y=by;q=bq;qlow=bqlow;raw_dx=raw_dx_base;structure_dx=structure_dx_base;velocity=velocity_base;
                        fail_newton(trust_only||force_trust?"full coupled Newton trust region stalled":"full coupled Newton line search stalled");}
                }
                if(!converged)fail_newton("full coupled Newton iteration limit");
                solved_flux=q;
                peak_newton_iterations=newton_iterations;
                // Verify independent composition conservation (burning sources
                // included, no flux through the origin or outer boundary).
                nuclear_drop=raw_nuclear_drop=0.;abundance_balance=0.;
                nuclear_limit_zone=nuclear_limit_isotope=-1;
                for(int k=0;k<NISO;k++){
                    long double err=0.;
                    for(int i=0;i<n;++i){
                        err+=static_cast<long double>(dm[i])*A[k]*(static_cast<long double>(y[i][k])-base_y[i][k]-dt*static_cast<long double>(net[i][k]));
                        const double before=A[k]*base_y[i][k],after=A[k]*y[i][k];
                        if(ZNUC[k]<=2||A[k]>cfg.solver.nuclear_depletion_max_mass_number||
                           after<cfg.solver.nuclear_depletion_min_abundance||net[i][k]>=0.||after>=before)continue;
                        const long double outgoing=static_cast<long double>(face_mass[i])*q[i][k]+
                            static_cast<long double>(face_mass[i])*qlow[i][k];
                        const long double incoming=i?static_cast<long double>(face_mass[i-1])*q[i-1][k]+
                            static_cast<long double>(face_mass[i-1])*qlow[i-1][k]:0.;
                        const long double burning=-dt*A[k]*static_cast<long double>(net[i][k]);
                        const long double replenished=std::max({0.L,incoming,-outgoing})/dm[i];
                        const double drop=double(std::clamp(burning-replenished,0.L,static_cast<long double>(before-after)));
                        raw_nuclear_drop=std::max(raw_nuclear_drop,double(burning));
                        if(drop>nuclear_drop){
                            nuclear_drop=drop;nuclear_limit_zone=i;nuclear_limit_isotope=k;
                        }
                    }
                    abundance_balance=std::max(abundance_balance,static_cast<double>(std::abs(err)/mass));
                }
                for(int i=0;i<n;i++){
                    double sum=0.;for(int k=0;k<NISO;k++)sum+=A[k]*y[i][k];
                    if(std::abs(sum-1.)>2e-7)throw std::runtime_error("coupled Newton baryon closure exceeds limit");
                }
                if(abundance_balance>1e-7)throw std::runtime_error("coupled global isotope conservation exceeds limit");
            }
            // Experimental full-cell CPM: actual conservative trial homogenization,
            // fixed rho,T (our structure unknowns), recomputed EOS and opacity.
            // No Predictive Mixing / no artificial extension of diffusion.
            void convective_premix(){
                premix_cells=premix_trials=0;premix_limited=false;
                if(!cfg.mix.do_conv_premix)return;
                if(legacy_solver)throw std::runtime_error("CPM requires coupled solver");
                struct Candidate{int lo,hi,source,target;double time;};
                double spent=0.;constexpr int max_advances=32;
                for(int pass=0;pass<max_advances;++pass){
                    std::vector<Candidate> candidates;
                    for(int a=0;a<n;){
                        if(mix_types[a]!=1){++a;continue;}
                        int b=a;while(b+1<n&&mix_types[b+1]==1)++b;
                        for(int dir:{-1,1}){
                            int source=dir==1?b:a,target=source+dir;
                            if(target<0||target>=n||mix_types[target]==1||!(D[source]>0))continue;
                            const auto& z=now[source];double g=G*m[source]/(z.r*z.r);
                            double len=std::min(mlt_alpha*z.p/(z.rho*g),.5*(z.r+(source?now[source-1].r:0.)));
                            double dr=now[target].r-(target?now[target-1].r:0.);
                            double tau=dr*len/(3*D[source]);
                            if(std::isfinite(tau)&&tau>=0&&tau<=dt-spent)candidates.push_back({std::min(a,target),std::max(b,target),source,target,tau});
                        }a=b+1;
                    }
                    std::sort(candidates.begin(),candidates.end(),[](const auto& a,const auto& b){return a.time<b.time;});
                    bool accepted=false;
                    for(const auto& cnd:candidates){
                        if(cfg.cancelled&&cfg.cancelled())throw std::runtime_error("user stopped");
                        ++premix_trials;Mix trial=premix_average(y,dm,cnd.lo,cnd.hi);
                        // A uniform mixture has B=0 on internal faces. Check the
                        // candidate's thermal instability after recalculating its
                        // microphysics, and preserve the whole old convective zone.
                        bool valid=true;
                        try{
                            for(int k=cnd.lo;k<=cnd.hi&&valid;k++){
                                const auto& z=now[k];
                                auto& micro=cached_micro(k,z.rho,z.t,trial,true);
                                const auto& gas=micro.eos_result.value;
                                const double kap=micro.opacity_for_thermo(physics->opacity_revision,z.rho,z.t,gas,trial);
                                auto& zone=physics->zones[k];
                                const double gr=zp::reuse_or_get(zone.center.radiative,zone.trial_center.radiative,
                                    std::array{kap,z.l,gas.p,m[k],z.t},
                                    [&]{return 3*kap*z.l*gas.p/(16*pi*rad*c*G*m[k]*std::pow(z.t,4));});
                                valid=std::isfinite(gr)&&gr>gas.ad;
                            }
                            if(valid){
                                int i=std::min(cnd.source,cnd.target);const auto& a=now[i];const auto& b=now[i+1];
                                auto& am=cached_micro(i,a.rho,a.t,trial,true);
                                auto& bm=cached_micro(i+1,b.rho,b.t,trial,true);
                                const auto& ga=am.eos_result.value;
                                const auto& gb=bm.eos_result.value;
                                double w=dm[i]/(dm[i]+dm[i+1]);
                                auto interp=[&](double v,double u){return std::exp((1-w)*std::log(v)+w*std::log(u));};
                                double tf=interp(a.t,b.t),p=interp(ga.p,gb.p);
                                double kap=interp(am.opacity_for_thermo(physics->opacity_revision,a.rho,a.t,ga,trial),
                                    bm.opacity_for_thermo(physics->opacity_revision,b.rho,b.t,gb,trial));
                                double gr=3*kap*a.l*p/(16*pi*rad*c*G*m[i]*std::pow(tf,4));
                                valid=std::isfinite(gr)&&gr>(1-w)*ga.ad+w*gb.ad;
                            }
                        }catch(const std::domain_error&){valid=false;}
                        if(!valid)continue;
                        // The thermal baseline 'old' and old_mix deliberately
                        // remain the pre-CPM state, so dedt includes the energy
                        // change of premixing rather than resetting it to zero.
                        auto before=y;for(int k=cnd.lo;k<=cnd.hi;k++)y[k]=trial;
                        try{prepare();update_ledoux();prepare();mixing();
                            if(mix_types[cnd.target]!=1||mix_types[cnd.source]!=1)throw std::domain_error("trial did not create connected convection");
                        }catch(const std::domain_error&){y=std::move(before);prepare();update_ledoux();prepare();mixing();continue;}
                        spent+=cnd.time;++premix_cells;accepted=true;break;
                    }
                    if(!accepted)return;
                }
                premix_limited=true;
            }
            // Predictive mixing-style boundary search, not an exact predictive mixing port.
            // Virtual conservative composition; actual abundance and energy are
            // evolved only by the existing implicit coupled solve.
            void predictive_neutrality(std::vector<double>& face){
                neutrality_cells=neutrality_trials=0;neutrality_limited=neutrality_flash_skip=false;
                const auto& ctl=cfg.mix;
                if(!ctl.convective_neutrality)return;
                if(legacy_mixing_flash_control().strong||strong_h_shell_flash()){
                    neutrality_flash_skip=true;return;
                }
                if(!(dt>0.)||n<2)return;
                std::vector<unsigned char> selected(n,0);
                for(int i=0;i<n;++i)selected[i]=mix_types[i]==1&&physics->mixing.raw_kind[i]==1;
                double spent=0.;
                for(int pass=0;pass<ctl.neutrality_max_cells;++pass){
                    bool accepted=false;
                    for(int a=0;a<n&&!accepted;){
                        if(!selected[a]){++a;continue;}
                        int b=a;while(b+1<n&&selected[b+1])++b;
                        if(!neutrality::region_allowed(ctl.neutrality_region,a,b,n)){a=b+1;continue;}
                        for(int dir:{-1,1}){
                            const int target=dir>0?b+1:a-1,source=dir>0?b:a;
                            if(target<0||target>=n||selected[target]||mix_types[target]==1)continue;
                            const int beyond=target+dir;
                            if(beyond>=0&&beyond<n&&selected[beyond])continue;
                            if(cfg.cancelled&&cfg.cancelled())throw std::runtime_error("user stopped");
                            ++neutrality_trials;
                            const int lo=std::min(a,target),hi=std::max(b,target);
                            try{
                                const Mix trial=premix_average(y,dm,lo,hi);
                                std::vector<Cell> virtual_z;virtual_z.reserve(hi-lo+1);
                                bool valid=true;
                                for(int k=lo;k<=hi;++k){
                                    Cell z=now[k];
                                    auto& micro=cached_micro(k,z.rho,z.t,trial,true);
                                    const auto& gas=micro.eos_result.value;
                                    z.p=gas.p;z.u=gas.u;z.ad=gas.ad;z.cp=gas.cp;
                                    z.dPdrho=gas.dPdrho;z.dPdT=gas.dPdT;
                                    z.kap=micro.opacity_for_thermo(physics->opacity_revision,z.rho,z.t,gas,trial);
                                    z.radgrad=3*z.kap*z.l*z.p/(16*pi*rad*c*G*m[k]*std::pow(z.t,4));
                                    if(!mlt_temperature_allowed(k,z.t)||!neutrality::unstable(z.radgrad,z.ad,ctl.neutrality_tolerance)){valid=false;break;}
                                    virtual_z.push_back(z);
                                }
                                if(!valid)continue;
                                std::vector<double> predicted(hi-lo,0.);
                                double crossing_time=0.;
                                for(int k=lo;k<hi;++k){
                                    const auto& z=virtual_z[k-lo];const auto& q=virtual_z[k+1-lo];
                                    const auto f=face_state(k,z.t,q.t,z.rho,q.rho,z.p,q.p,z.kap,q.kap,z.cp,q.cp,z.ad,q.ad,z.dPdrho,q.dPdrho,z.dPdT,q.dPdT,z.u,q.u,z.r,z.l,q.r,z.radial_v,q.radial_v);
                                    // Homogeneous virtual mixture => B=0 internally.
                                    if(!neutrality::unstable(f.gradr,f.grada,ctl.neutrality_tolerance)||tdc_allowed(k)){valid=false;break;}
                                    const auto tr=transport_face(k,f,f.grada);
                                    if(tr.mixing_type!=1||!(tr.D>0.)||!std::isfinite(tr.D)){valid=false;break;}
                                    const double rho=cfg.solver.coupled_newton.mlt_implementation==0?.5*(z.rho+q.rho):f.rho;
                                    predicted[k-lo]=numerics::diffusion_conductance(tr.D,z.r,rho,4*pi,.5*(dm[k]+dm[k+1]));
                                    if(!std::isfinite(predicted[k-lo])||!(predicted[k-lo]>0.)){valid=false;break;}
                                    if(k==std::min(source,target)){
                                        const double dr=now[target].r-(target?now[target-1].r:0.);
                                        crossing_time=dr*dr/tr.D;
                                    }
                                }
                                if(!valid||!std::isfinite(crossing_time)||crossing_time>dt-spent)continue;
                                for(int k=lo;k<hi;++k)face[k]=std::max(face[k],predicted[k-lo]);
                                selected[target]=1;spent+=crossing_time;++neutrality_cells;accepted=true;break;
                            }catch(const std::domain_error&){continue;}
                        }
                        a=b+1;
                    }
                    if(!accepted)return;
                }
                neutrality_limited=true;
            }
            double hydro_dyn_time()const {const double r=now.back().r;return std::sqrt(r*r*r/(G*mass));}
            bool requires_dynamic_momentum()const {return hydro_metrics.activate();}
            bool requested_hydro()const {
                return grav_mode()=="dedt"&&rc0::hydro_enabled(cfg.solver.hydro_mode,v_flag,
                    hydro_metrics,hydro_quiet_steps,hydro_quiet_time,hydro_dyn_time());
            }
            void evaluate_hydro(){
                rc0::HydroMetrics d; double last_a=0.,last_m=0.; long double ke=0.,binding=0.;
                hydro_acceleration_span=v_flag?dt:.5*(dt+velocity_interval);
                std::vector<unsigned char> below_surface(n);
                adaptive::CompensatedSum exterior;
                for(int i=n-1;i>=0;--i){
                    below_surface[i]=exterior.value()>=.001*mass;
                    exterior.add(dm[i]);
                }
                for(int i=0;i<n;++i){
                    const auto& z=now[i];const double r=z.r,g=G*m[i]/(r*r),v=velocity[i];
                    const double cs=rc0::sound_speed(z.rho,z.p,z.t,z.dPdrho,z.dPdT,z.ad);
                    // Static velocity estimates are interval averages; their timestamps
                    // are separated by half the sum of the two step lengths.
                    const double inertia=velocity_valid?std::abs(v-velocity_start[i])/(hydro_acceleration_span*g):0.;
                    const double mach=cs>0?std::abs(v)/cs:std::numeric_limits<double>::infinity();
                    const double net=pp[i]+cn[i]+he[i]+heavy[i]-eps_neu[i];
                    const double heat=net>0&&z.cp>0?z.cp*z.t/(net*std::sqrt(r/g)):std::numeric_limits<double>::infinity();
                    rc0::observe(d,inertia,mach,heat,last_a,last_m,i+1<n&&below_surface[i]);
                    const long double w=.5L*(dm[i]+(i+1<n?dm[i+1]:0.));
                    ke+=w*.5L*v*v;binding+=w*G*m[i]/r;
                }
                d.kinetic_ratio=binding>0?double(ke/binding):std::numeric_limits<double>::infinity();
                hydro_metrics=d;
                if(v_flag&&kinetic_before&&d.quiet()){++hydro_quiet_steps;hydro_quiet_time+=dt;}
                else {hydro_quiet_steps=0;hydro_quiet_time=0.;}
                velocity_valid=true;velocity_interval=dt;
            }
            // Receding hot interior convection can leave a chemical flux for a
            // fraction of a turnover. Keep the Ledoux/MLT heat transport and
            // overshoot boundaries instantaneous.
            std::vector<double> time_averaged_mixing() {
                auto effective=D;
                if(cfg.solver.coupled_newton.mlt_implementation!=0||!cfg.solver.convective_memory||legacy_solver||cfg.timestep_policy!=3||y.front()[0]>.02||
                   4*y.front()[2]<.9||y.back()[0]<.1||!(central_fermi_ratio()<2.)||legacy_mixing_flash_control().strong){
                    convection_memory.clear();
                    return effective;
                }
                if(convection_memory.empty())convection_memory.assign(n,0.);
                const auto& convection=physics->mixing.conv;
                executor->for_each(n,[&](int i){
                    double& memory=convection_memory[i];
                    const auto& z=now[i];
                    if(z.t<1e7||std::abs(ledoux[i])>.1*z.ad){memory=0.;return;}
                    if(mix_types[i]==1){memory=convection[i];return;}
                    if(!(memory>0.))return;
                    const double margin=(z.ad+ledoux[i]-z.radgrad)/z.ad;
                    const double weight=preset::smooth(1.-std::clamp(margin/.01,0.,1.));
                    if(weight<=0.){memory=0.;return;}
                    const double hp=physics->mixing.hp[i];
                    const double len=std::min(mlt_alpha*hp,physics->mixing.mid[i]);
                    const double g=G*m[i]/(z.r*z.r);
                    const double delta=z.dPdT*z.t/(z.dPdrho*z.rho);
                    const double frequency=std::sqrt(g/hp*std::max(0.,delta*z.ad*margin));
                    const double inverse_time=std::max(3.*memory/(len*len),frequency);
                    const double elapsed=dt*inverse_time;
                    const double mean=elapsed>0.?-std::expm1(-elapsed)/elapsed:1.;
                    effective[i]=std::max(effective[i],weight*memory*mean);
                    memory*=std::exp(-elapsed);
                });
                return effective;
            }

            void impose_ramp_rotation(int ramp) {
                const double om=cfg.rotation*rotation_mixing::ramp_fraction(ramp)*std::sqrt(G*mass/std::pow(now.back().r,3));
                std::fill(omega.begin(),omega.end(),om);
            }
            bool hydrogen_zams()const {
                if(y.empty()||now.empty()||now.back().l<=0.)return false;
                long double net_h=0.;
                for(int i=0;i<n;++i)net_h+=static_cast<long double>(dm[i])*(pp[i]+cn[i]-eps_neu[i]);
                return rotation_mixing::reached_zams(y.front()[0],pp.front()+cn.front(),he.front()+heavy.front(),double(net_h),now.back().l);
            }
            void evolve(double seconds,bool allow_predictor,bool target_hydro,double boost_clock=1.) {
                Grid predicted;
                predictor_used=false; peak_newton_iterations=0;
                if(allow_predictor && age>0 && dt>0 && remapped_heat.empty()){
                    predicted=x;
                    const double ratio=std::min(1.,seconds/dt);
                    for(int i=0;i<n;i++){
                        predicted[i][0]+=std::clamp(ratio*std::log(now[i].r/old[i].r),-.03,.03);
                        predicted[i][2]+=std::clamp(ratio*std::log(now[i].t/old[i].t),-.03,.03);
                        predicted[i][3]+=std::clamp(ratio*std::log(now[i].rho/old[i].rho),-.03,.03);
                    }
                    for(int i=1;i<n;i++)if(!(predicted[i][0]>predicted[i-1][0])){predicted.clear();break;}
                }
                energy_residual_factor.clear();
                kinetic_before=v_flag;
                const double previous_dt=dt;
                dt = seconds;
                tdc_step=false;tdc_const_mass_index=n-1;tdc_vc_start.clear();
                wind_removed_mass=wind_removed_u=wind_removed_binding=wind_remap_binding_delta=wind_remap_u_error=wind_remap_x_error=wind_remap_thermal_shift=0.;
                remapped_heat.clear();
                dedt_increments.clear();

                if(!energy_temperature_low.empty()&&!prefer_energy_increment)energy_temperature_low.clear();
                prepare();
                update_ledoux();
                prepare();

                old = now;
                old_mix = y;
                const int previous_ramp=rotation_ramp_steps;
                const int next_ramp=rotation_mixing::next_ramp(previous_ramp,previous_ramp<0&&hydrogen_zams());
                const bool spin_up=next_ramp>previous_ramp&&next_ramp>0;
                // External initialization torque only during the ten-step ramp.
                // After completion all angular momentum evolves freely.
                if(spin_up)impose_ramp_rotation(next_ramp);
                mixing();
                if (gradT_boost_enabled()) {
                    const auto& bc=cfg.solver;
                    double beta = 1, lambda = 0;
                    int min_beta = n - 1;
                    for (int i = n - 1; i >= 0; i--) {
                        double b = 1 - rad * std::pow(old[i].t, 4) / (3 * old[i].p);
                        if (b < beta) { beta = b; min_beta = i; }
                    }
                    beta *= 1 + y.front()[0];
                    for (int i = n - 2; i >= min_beta; i--) {
                        auto z = old[i];
                        if (z.radgrad > 0)
                            lambda = std::max(lambda, z.kap * z.l * z.grad / (4 * pi * c * G * m[i] * z.radgrad));
                    }
                    lambda = std::min(1., lambda);
                    double goal = 0.;
                    if(bc.gradt_excess_lambda1<0.)goal=1.;
                    else {
                        const double limit=bc.gradt_excess_beta2+(bc.gradt_excess_beta1-bc.gradt_excess_beta2)*std::max(0.,lambda-bc.gradt_excess_lambda2)/(bc.gradt_excess_lambda1-bc.gradt_excess_lambda2);
                        if(lambda>=bc.gradt_excess_lambda2)goal=std::clamp((limit+bc.gradt_excess_dbeta-beta)/bc.gradt_excess_dbeta,0.,1.);
                        else if(lambda>bc.gradt_excess_lambda2-bc.gradt_excess_dlambda && beta<bc.gradt_excess_beta2+bc.gradt_excess_dbeta)goal=beta<=bc.gradt_excess_beta2?1.:(lambda-bc.gradt_excess_lambda2+bc.gradt_excess_dlambda)/bc.gradt_excess_dlambda;
                    }
                    // The original MLT++ physical formula and coefficient remain unchanged.
                    const double decay=boost_clock==1.?bc.gradt_excess_age_fraction:std::pow(bc.gradt_excess_age_fraction,boost_clock);
                    double next_boost=age==0?goal:decay*mlt_boost+(1-decay)*goal;
                    if(bc.gradt_excess_max_change>=0.)next_boost=std::clamp(next_boost,mlt_boost-bc.gradt_excess_max_change,mlt_boost+bc.gradt_excess_max_change);
                    mlt_boost=next_boost;
                    if (mlt_boost < 1e-4)mlt_boost = 0;
                    if (mlt_boost > .9999)mlt_boost = 1;
                } else mlt_boost=0.;
                std::vector<double> momentum_seed;

                Grid wind_predictor;
                mdot = wind(); double loss = mdot * Ms * seconds / year;
                if (loss > 0 && mass - loss < mass) {
                    auto saved = *this;
                    const double new_mass=mass-loss;
                    std::vector<double> dq(n),lnT(n);
                    std::vector<int> dominant(n);
                    for(int k=0;k<n;++k){
                        const int i=n-1-k;dq[k]=dm[i]/mass;lnT[k]=x[i][2];
                        int jmax=0;for(int j=1;j<NISO;++j)if(A[j]*y[i][j]>A[jmax]*y[i][jmax])jmax=j;
                        dominant[k]=jmax;
                    }
                    const auto mass_plan=numerics::revise_q_and_dq(cfg.mass_adjust,dq,lnT,dominant,mass,new_mass);
                    const auto faces=numerics::mass_faces(mass_plan,new_mass);
                    mass=new_mass;
                    map_faces(faces,saved);
                    tdc_const_mass_index=n-1-int(mass_plan.kB);
                    if(!momentum_seed.empty())
                        momentum_seed=rc0::remap_diagnostic_velocity(saved.m,momentum_seed,m);

                    old = now;
                    old_mix = y;

                    remapped_heat.clear();
                    mixing();
                    // The material now exposed at the surface was previously hotter and
                    // more opaque. Retain its remapped thermodynamics for dU+P dV, but
                    // seed Newton from the previous photosphere on the new mesh.
                    wind_predictor = std::move(saved.x);
                }
                

                const bool next_u=target_hydro&&cfg.solver.new_u_flag;
                if(next_u&&!velocity_is_u){
                    const auto faces=velocity;
                    for(int i=0;i<n;++i){
                        const double inner=i?faces[i-1]:0.,outer=faces[i];
                        velocity[i]=std::copysign(std::sqrt(.5*(inner*inner+outer*outer)),outer);
                    }
                }
                if(velocity_is_u&&!next_u&&target_hydro)throw std::runtime_error("cannot change u/v layout mid-run; reload original model");
                velocity_is_u=next_u||(velocity_is_u&&kinetic_before);
                v_flag=target_hydro;
                if(v_flag!=kinetic_before)++hydro_switches;
                velocity_start=momentum_seed.empty()?velocity:std::move(momentum_seed);
                velocity=velocity_start;
                velocity_time_centered=numerics::velocity_time_centering(cfg.solver.coupled_newton,trial_generation,v_flag);
                convective_premix();
                tdc_vc_start=tdc_vc;
                tdc_step=tdc_vc_start.size()==size_t(n);
                tdc_scale_floor=1.;for(const auto& z:old)tdc_scale_floor=std::max(tdc_scale_floor,1e-3*z.l);
                prepare_energy_increments();
                if(cfg.mix.do_conv_premix&&std::getenv("EXPLODEV_TRACE_RETRIES"))std::cerr<<"@premix cells="<<premix_cells<<" trials="<<premix_trials<<" limited="<<premix_limited<<'\n';
                if(premix_cells){predicted.clear();wind_predictor.clear();}
                mixing_iteration_error = mix_flux_error = -1.;
                total_newton_iterations=jacobian_builds=residual_evaluations=0;

                auto build_conductance =
                    [&](const std::vector<Cell>& states,const std::vector<double>& diffusion) {

                    std::vector<double> result(n-1,0.);

                    executor->for_each(n-1,[&](int i) {
                        result[i]=assemble_face_mixing(i,states,diffusion).conductance;
                    });

                    return result;
                };

                std::vector<unsigned char> beginning_convection(n);
                for(int i=0;i<n;++i)beginning_convection[i]=mix_types[i]==1;
                mix_reconstructed=0;
                if(cfg.solver.local_nuclear_rate.active()||cfg.solver.local_nuclear_category.active())
                    step_start_power=power_channels;
                // Conservative chemical reconstruction, frozen with the start topology.
                const auto reconstruction=cfg.solver.coupled_newton.mlt_implementation==0
                    ?reconstruct_convection(previous_dt):std::vector<double>{};
                auto face=build_conductance(now,time_averaged_mixing());
                predictive_neutrality(face);
                if(cfg.mix.convective_neutrality&&std::getenv("EXPLODEV_TRACE_RETRIES"))
                    std::cerr<<"@neutrality cells="<<neutrality_cells<<" trials="<<neutrality_trials<<" limited="<<neutrality_limited<<" flash_skip="<<neutrality_flash_skip<<'\n';
                for(size_t i=0;i<reconstruction.size();++i)if(reconstruction[i]>face[i]){
                    face[i]=reconstruction[i];++mix_reconstructed;
                }
                if(!legacy_solver){
                    if(!wind_predictor.empty())x=wind_predictor;
                    if(!predicted.empty()&&loss<1e-6*mass){
                        const Grid fallback=x;
                        try{x=predicted;prepare();predictor_used=true;}
                        catch(const std::domain_error&){x=fallback;prepare();}
                    }

                    // Chemical diffusion is implicit with step-start
                    // conductance. Re-evaluate Ledoux heat transport at the
                    // evolved composition with the same abundance RHS.
                    const auto start_y=y;
                    double previous_defect=std::numeric_limits<double>::infinity();
                    double damping=1.;
                    int max_newton=0;
                    bool settled=false;
                    for(int k=0;k<24;++k){
                        solve_coupled(face,&start_y,k>0);
                        max_newton=std::max(max_newton,newton_iterations);
                        const auto used_ledoux=ledoux,used_face=ledoux_face;
                        update_ledoux();
                        const auto thermal_residual=[&]{
                            double maximum=0.;
                            for(int i=0;i<n;++i){
                                const double residual=std::abs(equation(i)[3]);
                                if(!std::isfinite(residual))return std::numeric_limits<double>::infinity();
                                maximum=std::max(maximum,residual);
                            }
                            return maximum;
                        };
                        double thermal_defect=thermal_residual();
                        coupling_iterations=k+1;peak_newton_iterations=max_newton;
                        if(thermal_defect<=rc0::hard){
                            const auto used_radiative=radiative_faces;
                            prepare_gradient_only();
                            mixing();
                            if(used_radiative!=radiative_faces)thermal_defect=thermal_residual();
                            if(thermal_defect<=rc0::hard){
                                mixing_iteration_error=thermal_defect;
                                settled=true;
                                break;
                            }
                        }
                        mixing_iteration_error=thermal_defect;
                        if(k>=1){
                            if(ledoux_retry_faces.size()!=size_t(n))ledoux_retry_faces.assign(n,0);
                            int added=0;
                            for(int i=0;i<n-1;++i)
                                if(!ledoux_retry_faces[i]&&std::abs(equation(i)[3])>rc0::hard&&
                                   std::abs(ledoux_face[i]-used_face[i])>1e-12){
                                    ledoux_retry_faces[i]=1;++added;
                                }
                            if(added&&experimental_enabled("EXPLODEV_TRACE_RETRIES"))
                                std::cerr<<"@live_ledoux added="<<added<<" defect="<<thermal_defect<<'\n';
                        }
                        if(thermal_defect>.8*previous_defect)damping=std::max(.35,.5*damping);
                        else if(thermal_defect<.5*previous_defect)damping=std::min(1.,1.25*damping);
                        for(int i=0;i<n;++i){
                            ledoux[i]=used_ledoux[i]+damping*(ledoux[i]-used_ledoux[i]);
                            ledoux_face[i]=used_face[i]+damping*(ledoux_face[i]-used_face[i]);
                        }
                        previous_defect=thermal_defect;
                    }
                    if(!settled)throw StepFailure(RetryCause::mixing,
                        "Ledoux thermal refresh did not converge: "+residual_string(mixing_iteration_error));
                    mix_flux_error=flux_residual;
}else{
                // Strang split: retain the first half-step composition diffusion as the
                // immutable starting composition for every structure-burning iteration.
                diffuse(y, dm, face, seconds * .5);
                const std::vector<Mix> composition_before_burn = y;
                std::vector<Cell> burn_state = now;
                if (!wind_predictor.empty()) x = std::move(wind_predictor);
                if(!predicted.empty() && loss<1e-6*mass){
                    const Grid fallback=x;
                    try{x=predicted;prepare();burn_state=now;predictor_used=true;}
                    catch(const std::domain_error&){x=fallback;prepare();burn_state=old;}
                }

                //  outer coupling. Each iteration burns from the same
                // half-diffused composition, but evaluates rates at the current
                // thermodynamic predictor. The second diffusion half-step is rebuilt
                // from that same base composition, never accumulated across iterations.
                struct ZoneBurn { Burn b{}; double neu = 0.; std::exception_ptr error; };
                constexpr int max_coupling_iterations = 16;
                constexpr double coupling_tolerance = 5e-6;
                double previous_coupling_residual = std::numeric_limits<double>::infinity();
                double coupling_relaxation = 1.0;
                std::vector<std::array<double,2>> previous_defect;
                bool coupling_converged = false;
                coupling_iterations = 0;
                coupling_residual = std::numeric_limits<double>::infinity();

                for (int coupling = 0; coupling < max_coupling_iterations; ++coupling) {
                    if (cfg.cancelled && cfg.cancelled()) throw std::runtime_error("user stopped");
                    y = composition_before_burn;
                    nuclear_drop = 0.;
                    std::vector<ZoneBurn> results(n);

                    executor->for_each(n, [&](int i) {
                        try {
                            const Cell& state = burn_state[i];
                            const Mix& initial_mix = composition_before_burn[i];
                            const Gas gas = eos(state.rho, state.t, initial_mix);
                            const double ye = gas.ne * mu / state.rho;
                            results[i].b = burn(state.rho, state.t, ye, initial_mix, seconds);
                            // Evaluate neutrino cooling at the same implicit thermodynamic
                            // endpoint and the post-burn electron fraction/composition.
                            const Gas post_gas = eos(state.rho, state.t, results[i].b.y);
                            const double ye_post = post_gas.ne * mu / state.rho;
                            results[i].neu = neutrino_loss(state.rho, state.t, ye_post, results[i].b.y);
                        }
                        catch (const std::exception& e) {
                            std::ostringstream message;
                            message << "network zone " << i << " T=" << burn_state[i].t
                                    << " rho=" << burn_state[i].rho << ": " << e.what();
                            results[i].error = std::make_exception_ptr(std::runtime_error(message.str()));
                        }
                        catch (...) {
                            results[i].error = std::current_exception();
                        }
                    });

                    for (int i = 0; i < n; ++i) {
                        if (cfg.cancelled && cfg.cancelled()) throw std::runtime_error("user stopped");
                        if (results[i].error) std::rethrow_exception(results[i].error);
                        const Burn& b = results[i].b;
                        for (int k = 0; k < NISO; ++k) {
                            const double initial_x = A[k] * composition_before_burn[i][k];
                            if (initial_x >= preset::dX_nuc_drop_min_X_limit) {
                                const double drop = (composition_before_burn[i][k] - b.y[k]) /
                                    std::max(composition_before_burn[i][k], 1e-99);
                                nuclear_drop = std::max(nuclear_drop, drop);
                            }
                        }
                        eps_neu[i] = results[i].neu;
                        power_channels[i] = b.channels;
                        y[i] = b.y;
                        pp[i] = b.pp;
                        cn[i] = b.cn;
                        he[i] = b.he;
                        heavy[i] = b.heavy;
                    }

                    // Complete the second half of the mixing/burning split from the
                    // identical post-first-diffusion state on every outer iteration.
                    diffuse(y, dm, face, seconds * .5);
                    prepare();
                    update_ledoux();

                    if (!solve()) {
                        const Grid f = residual();
                        const double peak = norm(f);
                        const char* names[] = { "volume", "energy", "pressure", "temperature" };
                        for (int i = 0; i < n; ++i) for (int j = 0; j < 4; ++j) {
                            if (std::abs(f[i][j]) == peak) {
                                throw std::runtime_error("structure Newton stalled: " +
                                    std::string(names[j]) + " residual=" + residual_string(peak) +
                                    " zone=" + std::to_string(i) + "/" + std::to_string(n) +
                                    " T=" + residual_string(now[i].t));
                            }
                        }
                        throw std::runtime_error("nonfinite structure residual");
                    }

                    peak_newton_iterations=std::max(peak_newton_iterations,newton_iterations);
                    // Only zones contributing appreciably to nuclear heating or
                    // neutrino cooling constrain the outer fixed-point residual.
                    double peak_source = 0.;
                    std::vector<double> zone_source(n, 0.);
                    for (int i = 0; i < n; ++i) {
                        zone_source[i] = std::max(
                            std::abs(pp[i] + cn[i] + he[i] + heavy[i]), std::abs(eps_neu[i]));
                        peak_source = std::max(peak_source, zone_source[i]);
                    }

                    double mismatch = 0.;
                    std::vector<std::array<double,2>> defect(n,{0.,0.});
                    if (peak_source > 0. && std::isfinite(peak_source)) {
                        for (int i = 0; i < n; ++i) {
                            if (zone_source[i] < peak_source * 1e-12) continue;
                            defect[i]={std::log(now[i].t / burn_state[i].t),std::log(now[i].rho / burn_state[i].rho)};
                            mismatch=std::max({mismatch,std::abs(defect[i][0]),std::abs(defect[i][1])});
                        }
                    }
                    if (!std::isfinite(mismatch))
                        throw std::runtime_error("nonfinite structure-burning coupling residual");

                    coupling_iterations = coupling + 1;
                    coupling_residual = mismatch;
                    if (mismatch <= coupling_tolerance) {
                        coupling_converged = true;
                        break;
                    }
                    if (coupling + 1 == max_coupling_iterations) break;

                    // Start with ordinary Picard updates. If the fixed-point residual
                    // stalls or grows, damp the thermodynamic predictor to suppress
                    // alternating T-rho / nuclear-power feedback.
                    if(!previous_defect.empty()){
                        double dot=0.,den=0.;
                        for(int i=0;i<n;i++)for(int j=0;j<2;j++){
                            const double d=defect[i][j]-previous_defect[i][j];
                            dot+=previous_defect[i][j]*d;den+=d*d;
                        }
                        const double candidate=den>1e-30 ? -coupling_relaxation*dot/den : 1.;
                        if(mismatch>1.5*previous_coupling_residual || !std::isfinite(candidate) || candidate<=0)
                            coupling_relaxation=std::max(.1,.5*coupling_relaxation);
                        else coupling_relaxation=std::clamp(candidate,.1,1.5);
                    }
                    previous_defect=std::move(defect);

                    for (int i = 0; i < n; ++i) {
                        burn_state[i].t = std::exp(
                            std::log(burn_state[i].t) + coupling_relaxation *
                            std::log(now[i].t / burn_state[i].t));
                        burn_state[i].rho = std::exp(
                            std::log(burn_state[i].rho) + coupling_relaxation *
                            std::log(now[i].rho / burn_state[i].rho));
                    }
                    previous_coupling_residual = mismatch;
                }

                if (!coupling_converged) {
                    throw std::runtime_error("structure-burning coupling failed to converge after " +
                        std::to_string(coupling_iterations) + " iterations: max dlnT/dlnrho=" +
                        residual_string(coupling_residual));
                }
                }
                audit_dedt();
                if(!legacy_solver && grav_mode()=="dedt"
                    && (!std::isfinite(dedt_error_rel)||std::abs(dedt_error_rel)>1e-4))
                    throw std::runtime_error("dedt total energy closure exceeds limit: "+residual_string(dedt_error_rel));
                audit_energy_balance();
                if(!first_law_pass())
                    throw std::runtime_error("first-law luminosity closure exceeds limit: "+residual_string(energy_balance_rel));
                // Diffuse angular velocity with moment-of-inertia weights: solid-body rotation
                // carries zero diffusive torque. Conserve J through structural contraction/expansion.
                std::vector<Mix> angular(n); std::vector<double> af(n - 1), inertia(n), radius2(n);
                executor->for_each(n, [&](int i) {
                    radius2[i] = old[i].r * old[i].r;
                    inertia[i] = dm[i] * radius2[i];
                    angular[i][0] = omega[i];
                    });
                executor->for_each(n - 1, [&](int i) {
                    const double ar = 4 * pi * old[i].r * old[i].r * .5 * (old[i].rho + old[i + 1].rho);
                    af[i] = ar * ar * std::min(nu[i], nu[i + 1]) * old[i].r * old[i].r / (.5 * (dm[i] + dm[i + 1]));
                    });
                diffuse(angular, inertia, af, seconds);
                executor->for_each(n, [&](int i) {omega[i] = angular[i][0] * radius2[i] / (now[i].r * now[i].r); });
                if(spin_up){
                    rotation_ramp_steps=next_ramp;
                    impose_ramp_rotation(next_ramp);
                }
                if(!v_flag)for(int i=0;i<n;++i)velocity[i]=rc0::velocity(now[i].r,old[i].r,dt);
                finish_tdc_history();
                evaluate_hydro();
                former_convection=std::move(beginning_convection);
                age += seconds / year;
            }
        };
    }
    Result inspect_model(const std::string& path){auto c=checkpoint::read(path);Result r;checkpoint_result(c,r);return r;}
    Result run(double mass, double myr) { Config cfg; cfg.mass = mass; return run(cfg, myr); }
    Result run(Config config, double myr, Progress progress, std::ostream* kipp_file,std::ostream* history_file) {
        std::optional<checkpoint::Codec> restored;
        uint64_t pack_id=0;
        if(!config.load_model.empty()||!config.save_model.empty())pack_id=checkpoint::fingerprint(config.checkpoint_pack);
        if(!config.load_model.empty()){
            restored.emplace(checkpoint::read(config.load_model));Result preview;checkpoint_result(*restored,preview);
            uint64_t saved_pack=0;int family=0;std::string energy;(*restored)(saved_pack,family,energy);
            checkpoint::require(saved_pack==pack_id,"EXMODEL requires the original .s4 pack (fingerprint mismatch)");
            checkpoint::require(family==0||family==1);checkpoint::require(energy==grav_mode(),"EXMODEL energy equation mismatch");
            set_opacity_family(family);config.checkpoint_opacity=family;
            checkpoint_config(*restored,config);
            // Explicit diagnostic override only; preserve the saved hydro mode
            // unless the operator requests a new policy. Kinetic energy is
            // still handled by the original v_flag transition in evolve().
            if(const char* mode=std::getenv("EXPLODEV_D_REPLAY_HYDRO")){
                if(std::string(mode)!="0"&&std::string(mode)!="1"&&std::string(mode)!="2")throw std::invalid_argument("EXPLODEV_D_REPLAY_HYDRO must be 0, 1 or 2");
                std::cerr<<"@beta1d replay hydro policy "<<config.solver.hydro_mode<<" -> "<<mode<<'\n';
                config.solver.hydro_mode=mode[0]-'0';
            }
        }
        apply_console(config,config.console,restored.has_value());
        if(config.custom_star){
            validate_custom_star(*config.custom_star);
            config.mass=config.custom_star->mass;
            config.rotation=config.custom_star->rotation;
            config.z=config.custom_star->metallicity();
        }
        if(config.max_dt==0.){
            const double x=std::clamp((config.mass-.15)/.20,0.,1.);
            config.max_dt=3e9*std::pow(100.,1.-x*x*(3.-2.*x));
        }
        if(!(config.mix.alpha_semiconvection>=0&&config.mix.alpha_semiconvection<=10&&config.mix.thermohaline_coeff>=0&&config.mix.thermohaline_coeff<=1000))throw std::invalid_argument("Invalid mixing controls");
        if(config.mix.convective_neutrality){
            if(config.mix.do_conv_premix)throw std::invalid_argument("convective_neutrality and do_conv_premix are mutually exclusive");
            if(config.solver.coupled_newton.mlt_implementation!=0&&config.solver.coupled_newton.steps_before_use_TDC>=0)
                throw std::invalid_argument("convective_neutrality requires static MLT; disable TDC");
            if(config.mix.neutrality_region<0||config.mix.neutrality_region>3||config.mix.neutrality_max_cells<1||config.mix.neutrality_max_cells>128||!(config.mix.neutrality_tolerance>=0.&&config.mix.neutrality_tolerance<=.1))
                throw std::invalid_argument("invalid convective neutrality controls");
        }
        if(config.timestep_policy<0||config.timestep_policy>3)throw std::invalid_argument("timestep_policy must be 0, 1, 2 or 3");
        if(config.solver.hydro_mode<0||config.solver.hydro_mode>2)throw std::invalid_argument("hydro_mode must be 0, 1 or 2");
        if(config.solver.hydro_mode!=0&&grav_mode()!="dedt")throw std::invalid_argument("semi-hydro requires dedt; choose hydro_mode=0 for other energy modes");
        if (!config.mesh.valid()||!(config.varcontrol_target>=config.solver.min_allowed_varcontrol_target&&config.varcontrol_target<=.1)) throw std::invalid_argument("Invalid mesh or varcontrol controls");
        if (!(config.mass >= .07 && config.mass <= 500 && config.z >= 0 && config.z <= (config.custom_star ? (config.custom_star->approximate ? 1.+1e-12 : .06+1e-12) : .06) && config.rotation >= 0 && config.rotation < .95 && config.alpha >= .1 && config.alpha <= 5 && myr >= 0 && myr <= 5e7 && std::isfinite(config.min_dt) && config.min_dt>=1e-99 && config.min_dt<=config.max_dt && config.max_dt >= 1e-4 && config.max_dt <= 5e13 && config.step_safety>0 && config.step_safety <= 3 && config.max_growth >= 1 && config.max_growth <= 10 && config.mesh_delta_coeff >= .1 && config.mesh_delta_coeff <= 10))
            throw std::invalid_argument("Range: M=0.07..500 (experimental), Z=0..0.06, v/vcrit=0..<0.95, alpha=0.1..5, age=0..5e7 Myr");
        const auto eos_fallback_start=eos_derivative_fallbacks();
        config.threads = worker_count(config.threads);
        const bool pms_bench = experimental_enabled("EXPLODEV_BENCH_ZAMS");
        const auto initial_mix = config.custom_star ? config.custom_star->molar() : initial(config.z, config.initial_helium);
        PMSSeed seed;std::vector<double> faces;int shells=0,zones=0;
        if(restored){
            (*restored)(shells,zones);
            checkpoint::require(shells>=1&&shells<=12000&&zones>=1);
            checkpoint::require(zones<=MeshControls::default_max_allowed_nz,"EXMODEL mesh exceeds 8192 zones");
        }
        else{seed=build_pre_ms(config.mass * Ms, config.alpha, initial_mix, config.central_temperature, config.cancelled, config.gravity_dependent_mlt);faces=initial_mesh(seed,config.mesh_delta_coeff);shells=zones=static_cast<int>(faces.size());}
        Model model(zones, config.mass, config);
        return model.executor->session([&]() -> Result {
        if(restored) {
            model.checkpoint_state(*restored);
            model.update_mlt_alpha(model.now.back().r);
        } else {
            model.update_mlt_alpha(seed.points.back().r);
            model.initialize(seed, faces);
        }
        using ProfileClock=std::chrono::steady_clock;
        const bool profile_phases=config.solver.retry_profile||experimental_enabled("EXPLODEV_W_PROFILE");
        double full_step_seconds=0.,half_step_seconds=0.,backup_copy_seconds=0.;
        unsigned long long full_trials=0,audit_pairs=0,auxiliary_trials=0;
        std::array<double,5> rejection_seconds{};
        std::array<unsigned long long,5> rejection_count{};
        double remesh_seconds=0.,retry_seconds=0.,output_seconds=0.,preview_seconds=0.,report_mixing_seconds=0.;
        std::uint64_t previews=0;
        auto profile_stamp=[&] { return profile_phases?ProfileClock::now():ProfileClock::time_point{}; };
        auto record_time=[&](double& seconds,ProfileClock::time_point start) {
            if(profile_phases)seconds+=std::chrono::duration<double>(ProfileClock::now()-start).count();
        };
        const auto evolution_start=profile_stamp();
        if(pms_bench) std::cerr << "@bench_evolution_start threads=" << model.executor->thread_count() << " backend=" << model.executor->backend_name() << " schedule=" << model.executor->schedule_name() << "\n" << std::flush;
        std::ostringstream history, kipp_memory;
        std::ostream& kipp = kipp_file ? *kipp_file : kipp_memory;
        history << std::setprecision(15); kipp << std::setprecision(12);
        history << "step,age_yr,dt_yr,R_Rsun,L_Lsun,Teff_K,rhoc,Tc_K,Xc,Lpp_Lsun,LCN_Lsun,Lgrav_Lsun,max_residual,retries,mass_total,he_core_mass,co_core_mass,one_core_mass,lum_div_ledd,mdot,log_L,log_LH,log_LHe,log_LZ,log_Lnuc,log_gsurf,log_center_T,log_center_rho,center_H1,center_He4,center_C12,center_O16,LHe_Lsun,LZ_Lsun,mesh_zones,H_m10_Msun,H_m90_Msun,H_peak_Msun,log_Lneu,Lneu_Lsun,step_varcontrol,step_nuclear_drop,step_half_error,step_cuts,next_dt_yr,surface_tau_half,surface_X,surface_Y,surface_Z,coupling_iterations,coupling_residual,energy_balance_erg_s,energy_balance_rel,step_physical_soft,step_physical_hard,dt_limit,peak_newton_iterations,predictor_used,dedt_energy_error_rel,dedt_delta_energy_erg,dedt_surface_work_erg_s,abundance_balance,full_coupled_newton,nuclear_limit_zone,nuclear_limit_isotope,max_diffusion_stiffness,abundance_residual,flux_residual,raw_nuclear_drop,mixing_iteration_error,remap_u_error,remap_x_error,remap_max_dlnT,local_energy_l1,grav_mechanical_l1,wind_removed_mass_g,wind_removed_u_erg,wind_removed_binding_est_erg,wind_remap_binding_delta_erg,remesh_binding_delta_erg,mixing_flux_error,wind_remap_u_error,wind_remap_x_error,wind_remap_max_dlnT,total_newton_iterations,jacobian_builds,residual_evaluations,gold_selected_max,gold_selected_mean,gold_relaxed,equL_residual,v_flag,kinetic_remap_rel,hydro_mode,hydro_inertia,hydro_mach,hydro_pair_inertia,hydro_pair_mach,hydro_heat_ratio,hydro_kinetic_ratio,hydro_quiet_steps,hydro_switches,hydro_metrics_valid,alpha_mlt,He_burning_convective_core_Msun,He_core_Lsun,H_flash_overshoot_barriers,H_rich_envelope_convective_fraction,ms_policy_weight,mlt_boost,surface_v_div_vcrit,rotation_ramp_steps\n";
        if(history_file)*history_file<<history.str()<<std::flush;
#if (defined(__GNUC__) && !defined(__clang__) && __GNUC__>=11) || defined(_MSC_VER)
        const bool fast_kipp=kipp.getloc()==std::locale::classic();
#endif
        kipp << "step,age_yr,m_lo_Msun,m_hi_Msun,convective,D_cm2_s,eps_nuc,mix_kind,eps_net,eps_neu\n";
        std::ofstream ledoux_audit;
        if(const char* path=std::getenv("EXPLODEV_LEDOUX_AUDIT")){
            if(*path){
                ledoux_audit.open(path);
                if(!ledoux_audit)throw std::runtime_error("Cannot open Ledoux audit CSV");
                ledoux_audit.imbue(std::locale::classic());
                ledoux_audit<<std::setprecision(12)<<"step,age_yr,Teff_K,zone,m_lo_Msun,m_hi_Msun,XH,grad_rad,grad_ad,B,schwarzschild_unstable,ledoux_unstable,mix_kind,D_cell_cm2_s,face_valid,grad_rad_face,grad_ad_face,B_face,face_ledoux_unstable,face_mlt_kind,D_cell_min_cm2_s,D_mlt_cm2_s,D_assembled_cm2_s,conductance_g_s,assembly_branch,tdc_active,raw_mix_kind,raw_D_cm2_s,semiconvection_candidate,alpha_semiconvection\n";
            }
        }
        double age = 0, step = std::min(1e3, 1e-3 * G * model.mass * model.mass / (model.now.back().r * model.now.back().l) / year), last = 0, target = myr * 1e6;
        double age_offset=0.;
        int quiet_flash_steps=0;
        int count = 0, retries = 0, next_remesh = 3;
        StepFilter filter;
        Model::ChangeLimits accepted_limits;
        std::string dt_limit="initial";
        int last_half_check=-100;
        double accepted_var = 0, accepted_drop = 0, accepted_half = -1; int accepted_cuts = 0; std::string stop = "target age", first_rejection, last_rejection;
        auto controller=[&](checkpoint::Codec& c){c(age,step,last,count,retries,next_remesh,filter.previous_dt,filter.previous_change,accepted_limits.soft,accepted_limits.hard,accepted_limits.reason,dt_limit,last_half_check,accepted_var,accepted_drop,accepted_half,accepted_cuts,first_rejection,last_rejection);};
        if(restored){
            controller(*restored);
            if(restored->pos<restored->data.size())checkpoint_debug_controls(*restored,config);
            if(restored->pos<restored->data.size()){
                std::string tag;(*restored)(tag,age_offset);
                checkpoint::require(tag=="PREBETA2D2_CLOCK"&&valid_age_offset(age,age_offset),"Invalid EXMODEL clock extension");
                if(restored->pos<restored->data.size())(*restored)(quiet_flash_steps);
                checkpoint::require(quiet_flash_steps>=0&&quiet_flash_steps<=100000,"Invalid flash policy state");
            }
            bool seen_mixing=false,seen_velocity=false,seen_tdc=false,seen_ramp=false;
            while(restored->pos<restored->data.size()){
                std::string tag;(*restored)(tag);
                if(tag=="PREBETA2E_MIXING"&&!seen_mixing){
                    seen_mixing=true;(*restored)(model.convection_memory);
                    checkpoint::require(model.convection_memory.size()==size_t(model.n)&&
                        std::all_of(model.convection_memory.begin(),model.convection_memory.end(),[](double d){return std::isfinite(d)&&d>=0.;}),"Invalid EXMODEL mixing extension");
                }else if(tag=="\x4d\x45\x53\x41" "25_VELOCITY_LAYOUT"&&!seen_velocity){
                    seen_velocity=true;(*restored)(model.velocity_is_u);
                }else if(tag=="\x4d\x45\x53\x41" "25_TDC_FACE_HISTORY"&&!seen_tdc){
                    seen_tdc=true;(*restored)(model.tdc_vc);
                    checkpoint::require(model.tdc_vc.size()==size_t(model.n)&&std::all_of(model.tdc_vc.begin(),model.tdc_vc.end(),[](double v){return std::isfinite(v)&&v>=0.;}),"invalid TDC face history");
                }else if(tag=="BETA3A_ZAMS_ROTATION"&&!seen_ramp){
                    seen_ramp=true;(*restored)(model.rotation_ramp_steps);
                    checkpoint::require(model.rotation_ramp_steps>=-1&&model.rotation_ramp_steps<=rotation_mixing::zams_ramp_length,"Invalid ZAMS rotation ramp");
                }else checkpoint::require(false,"Unknown or repeated EXMODEL extension");
            }
            checkpoint::require(restored->pos==restored->data.size());
            checkpoint::require(std::isfinite(age)&&age>=0&&
                std::abs(age-model.age)<=1e-9*std::max(1.,age)&&
                std::isfinite(step)&&step>0&&count>=0&&count<=100000&&retries>=0,
                "Invalid EXMODEL controller state");
            checkpoint::require(remaining_age(target,age,age_offset)>=0.,"Target age precedes saved age (absolute age in Myr)");
            // The physical model and proposed dt survive import. Error-filter
            // samples from the saved controller are in its own normalization.
            filter.reset();
            next_remesh=count;
            last_half_check=-100;
            restored.reset();
        }
        auto lg = [](double v) {return v > 0 ? std::log10(v) : -99.; };
        double lpp = 0, lcn = 0, lhe = 0, lz = 0, lgrav = 0, teff = 0, lneu = 0;
        struct Slice { int step; std::string text; };
        std::vector<Slice> preview_slices;
        std::ostringstream plot_history;
        if(progress)plot_history<<std::setprecision(15)<<"step,age_yr,Teff_K,log_L\n";
        int preview_stride = 1;
        std::string checkpoint_error;
        auto snapshot = [&](const std::string& label, bool preview = false, bool live = false) {
            std::ostringstream profile, summary; profile << std::setprecision(15); summary << std::setprecision(8);
            auto surf = model.now.back(); auto cy = model.y[0];
            if(live){
                profile << "m_Msun,rho_g_cm3,T_K,eps_net,X_H1,X_He3,X_He4,X_C12,X_N14,X_O16,X_Ne20,X_Mg24,X_Si28,X_inert,eps_pp_power,eps_cno,eps_tri_a,eps_c_a,eps_o_a,eps_ne_a,eps_n_a,eps_mg_a,eps_cc,eps_oc,eps_oo\n";
                for(int i=0;i<model.n;++i){
                    const auto& z=model.now[i];
                    const double eps=model.pp[i]+model.cn[i]+model.he[i]+model.heavy[i]-model.eps_neu[i];
#if (defined(__GNUC__) && !defined(__clang__) && __GNUC__>=11) || defined(_MSC_VER)
                    std::array<char,1024> line;
                    char* end=line.data();
                    auto append=[&](double v,char separator=','){
                        auto formatted=std::to_chars(end,line.data()+line.size()-1,v,std::chars_format::general,15);
                        if(formatted.ec!=std::errc{})throw std::runtime_error("Live profile row exceeds buffer");
                        end=formatted.ptr;
                        *end++=separator;
                    };
                    append(model.m[i]/Ms);append(z.rho);append(z.t);append(eps);
                    for(int j=0;j<NISO;++j)append(A[j]*model.y[i][j]);
                    for(int j=0;j<NPOWER;++j)append(model.power_channels[i][j],j+1==NPOWER?'\n':',');
                    profile.write(line.data(),end-line.data());
#else
                    profile << model.m[i]/Ms << ',' << z.rho << ',' << z.t << ',' << eps;
                    for(int j=0;j<NISO;++j)profile<<','<<A[j]*model.y[i][j];
                    for(double power:model.power_channels[i])profile<<','<<power;
                    profile<<'\n';
#endif
                }
            }else{
                profile << "q_outer,dm_g,r_outer_cm,L_outer_erg_s,T_K,rho_g_cm3,P_dyn_cm2,u_erg_g,ne_cm3,kappa,grad_rad,grad_ad,D_cm2_s,eps_pp,eps_CN,X_H1,X_He3,X_He4,X_C12,X_N14,X_O16,X_Ne20,X_Mg24,X_Si28,X_inert,eps_He,eps_Z,omega_rad_s,nu_rot_cm2_s,m_Msun,eps_pp_power,eps_cno,eps_tri_a,eps_c_a,eps_o_a,eps_ne_a,eps_n_a,eps_mg_a,eps_cc,eps_oc,eps_oo,eps_neu,eps_net,ledoux_B,mix_kind,grad_actual,eps_grav,ledoux_B_outer_face,eps_grav_local,eps_grav_dedt_minus_local,eos_maxwell_defect,eps_neu_pair,eps_neu_plasma,eps_neu_photo,eps_neu_brem,eps_neu_recombination,v_radial_cm_s,grad_coupled_face,grad_legacy_face,D_coupled_face,D_legacy_face,grad_log_face,grad_applied_face,grad_ad_coupled_face,grad_ad_legacy_face,vc_coupled_face,vc_legacy_face,raw_mix_kind,raw_D_cm2_s,semiconvection_candidate,D_DSI_raw,D_SH_raw,D_SSI_raw,D_ES_raw,D_GSF_raw,D_ST_raw,D_rotation_applied\n";
                for (int i = 0; i < model.n; i++) { auto z = model.now[i]; profile << model.m[i] / model.mass << ',' << model.dm[i] << ',' << z.r << ',' << z.l << ',' << z.t << ',' << z.rho << ',' << z.p << ',' << z.u << ',' << z.ne << ',' << z.kap << ',' << z.radgrad << ',' << z.ad << ',' << model.D[i] << ',' << model.pp[i] << ',' << model.cn[i]; for (int j = 0; j < NISO; j++)profile << ',' << A[j] * model.y[i][j]; profile << ',' << model.he[i] << ',' << model.heavy[i] << ',' << model.omega[i] << ',' << model.nu[i] << ',' << model.m[i] / Ms; for (double power : model.power_channels[i])profile << ',' << power; profile << ',' << model.eps_neu[i] << ',' << model.pp[i] + model.cn[i] + model.he[i] + model.heavy[i] - model.eps_neu[i] << ',' << model.ledoux[i] << ',' << model.mix_types[i] << ',' << z.grad << ',' << model.grav_heat(i) << ',' << model.ledoux_face[i] << ',' << model.local_grav(i) << ',' << (model.grav_heat(i)-model.local_grav(i)) << ',' << z.maxwell_defect;
                    const auto& nc=model.cached_cooling(i,z.rho,z.t,model.y[i]);
                    profile << ',' << nc.pair << ',' << nc.plasma << ',' << nc.photo << ',' << nc.brem << ',' << nc.recombination << ',' << model.velocity[i];
                    if(i+1<model.n){
                        const auto& b=model.now[i+1];
                        const auto lf=numerics::legacy_face(model.dm[i],model.dm[i+1],z.t,b.t,z.rho,b.rho,z.p,b.p,z.kap,b.kap,z.cp,b.cp,z.ad,b.ad,z.dPdrho,b.dPdrho,z.dPdT,b.dPdT,z.r,z.l,model.m[i]);
                        const auto& ctl=model.cfg.solver.coupled_newton;
                        const auto mf=numerics::mlt_face(model.dm[i],model.dm[i+1],z.t,b.t,z.rho,b.rho,z.p,b.p,z.kap,b.kap,z.cp,b.cp,z.ad,b.ad,z.dPdrho,b.dPdrho,z.dPdT,b.dPdT,z.u,b.u,z.r,z.l,G,model.m[i],rad,c,pi,ctl.alt_scale_height_flag,ctl.use_rsp_form_of_scale_height,0.,0.,0.,0.,false,1.,1.);
                        try{
                            const auto legacy=numerics::legacy_cox_face(lf,model.mlt_alpha,lf.grada+model.ledoux_face[i]);
                            const auto modern=numerics::calc_MLT(mf,model.mlt_alpha,mf.grada+model.ledoux_face[i],rad,c);
                            const double dp=std::log(z.p/b.p);
                            const double applied=model.face_gradient(i,z,b,G*model.m[i]/(z.r*z.r),nullptr);
                            profile<<','<<modern.gradT<<','<<legacy.gradT<<','<<modern.D<<','<<legacy.D<<','<<(dp!=0.?std::log(z.t/b.t)/dp:0.)<<','<<applied<<','<<mf.grada<<','<<lf.grada<<','<<modern.conv_vel<<','<<legacy.conv_vel;
                        }catch(const std::exception&){profile<<",NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN";}
                    }else profile<<",NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN";
                    const auto& raw=model.physics->mixing;
                    const bool have_raw=raw.raw_kind.size()==size_t(model.n)&&raw.raw_diffusion.size()==size_t(model.n);
                    if(have_raw)profile<<','<<raw.raw_kind[i]<<','<<raw.raw_diffusion[i];else profile<<",NaN,NaN";
                    profile<<','<<int(model.ledoux[i]>0.&&z.radgrad>z.ad&&z.radgrad<=z.ad+model.ledoux[i]);
                    if(raw.rotation_components.size()==size_t(model.n)&&raw.rot_D.size()==size_t(model.n)){
                        for(double val:raw.rotation_components[i])profile<<','<<val;
                        profile<<','<<raw.rot_D[i];
                    }else profile<<",NaN,NaN,NaN,NaN,NaN,NaN,NaN";
                    profile<<'\n'; }
            }
            summary << "version = Explodev v1.0 RC1A\ninitial_model = pre_main_sequence\nshooting_Tc = " << model.shooting_tc << " K\ninitial_Tc = " << model.initial_tc << " K\ninitial_radius = " << model.initial_radius / Rs << " Rsun\ninitial_L = " << model.initial_lum / Ls << " Lsun\nstop = " << label << "\nage = " << age << " yr\nsteps = " << count << "\nretries = " << retries << "\nmesh_zones = " << model.n << "\ndt = " << last << " yr\nmass_total = " << model.mass / Ms << " Msun\nhe_core_mass = " << model.core(0) << "\nco_core_mass = " << model.core(1) << "\none_core_mass = " << model.core(2) << "\nlum_div_ledd = " << model.gamma() << "\nmdot = " << -model.mdot << " Msun/yr\nteff = " << model.teff() << " K\nradius = " << surf.r / Rs << " Rsun\nlog_L = " << lg(surf.l / Ls) << "\nlog_LH = " << lg(lpp + lcn) << "\nlog_LHe = " << lg(lhe) << "\nlog_LZ = " << lg(lz) << "\nlog_Lnuc = " << lg(lpp + lcn + lhe + lz) << "\nlog_gsurf = " << lg(G * model.mass / (surf.r * surf.r)) << "\nalpha_mlt = " << model.mlt_alpha << "\nmlt_gravity = " << model.cfg.gravity_dependent_mlt << "\nlog_center_T = " << lg(model.now[0].t) << "\nlog_center_rho = " << lg(model.now[0].rho) << "\ncenter_H1 = " << cy[0] << "\ncenter_He4 = " << 4 * cy[2] << "\ncenter_C12 = " << 12 * cy[3] << "\ncenter_O16 = " << 16 * cy[5];
            summary << "\nlog_Lneu = " << lg(lneu) << "\nlog_g = " << lg(G * model.mass / (surf.r * surf.r)) << "\ncenter_h1 = " << cy[0] << "\ncenter_he4 = " << 4 * cy[2];
            summary << "\nmlt_implementation = " << config.solver.coupled_newton.mlt_implementation << "\nmixing_family = " << (config.solver.coupled_newton.mlt_implementation==0?"Beta2C":"coupled") << "\neffective_static_mlt_face_chemical_override = " << (config.solver.coupled_newton.mlt_implementation!=0&&config.solver.coupled_newton.static_mlt_face_chemical_override) << "\nmix_singletons = " << model.mix_singletons << "\nmix_gaps = " << model.mix_gaps << "\nmix_reconstructed = " << model.mix_reconstructed << "\nstatic_mlt_face_chemical_override = " << config.solver.coupled_newton.static_mlt_face_chemical_override << "\nH_rich_envelope_convective_fraction = " << model.hydrogen_envelope_convection_fraction() << "\nmlt_boost = " << model.mlt_boost << "\nhg_convective_growth_soft = " << config.solver.hg_convective_growth_soft << "\nhg_convective_teff_soft = " << config.solver.hg_convective_teff_soft << "\nhg_convective_teff_hard = " << config.solver.hg_convective_teff_hard;
            summary << "\nms_gradient_protection = " << config.solver.ms_gradient_protection << "\nms_policy_weight = " << model.ms_policy_weight()
                << "\nms_mesh_dx_target = " << config.solver.ms_mesh_dx_target << "\nms_mesh_merge_dx = " << config.solver.ms_mesh_merge_dx
                << "\nms_boost_reference_varcontrol = " << config.solver.ms_boost_reference_varcontrol;
            summary << "\nmesh_delta_coeff = " << config.mesh_delta_coeff << "\ninitial_mesh_zones = " << shells << "\nlast_newton_iterations = " << model.newton_iterations << "\nlast_newton_residual = " << model.newton_residual;
            summary << "\nremesh_accepted = " << model.remesh_accepted << "\nremesh_rejected = " << model.remesh_rejected << "\nlog_Lgrav = " << lg(lgrav);
            const auto& tune=config.mesh;
            {
                summary<<"\nmesh_x_sensitivity = "<<tune.x_sensitivity<<"\nmesh_eps_sensitivity = "<<tune.eps_sensitivity<<"\nmesh_d_sensitivity = "<<tune.d_sensitivity<<"\nconv_boundary_sensitivity = "<<tune.boundary_sensitivity<<"\nh_shell_power_fraction = "<<tune.h_power_fraction<<"\nh_shell_cells = "<<tune.h_front_cells<<"\nh_depletion_abs = "<<tune.h_depletion_abs<<"\nh_depletion_rel = "<<tune.h_depletion_rel<<"\nh_lte = "<<tune.h_lte<<"\nmesh_p_weight = "<<tune.P_function_weight<<"\nmesh_t_weight = "<<tune.T_function1_weight<<"\nmesh_he4_weight = "<<tune.He4_function_weight<<"\nmesh_max_zones = "<<tune.max_allowed_nz;
            }
            summary << "\nmax_dt_yr = " << config.max_dt << "\nstep_safety = " << config.step_safety
                << "\nmax_growth = " << config.max_growth << "\ntimestep_policy = " << config.timestep_policy << "\nvarcontrol_target = " << config.varcontrol_target << "\nstep_varcontrol = " << accepted_var << "\nstep_nuclear_drop = " << accepted_drop << "\nstep_half_error = " << accepted_half << "\nstep_cuts = " << accepted_cuts << "\nnext_dt_yr = " << step;
            summary << "\ninitial_Y = " << 4 * initial_mix[2] + 3 * initial_mix[1] << "\nsurface_tau_half = " << .5 * surf.kap * model.dm.back() / (4 * pi * surf.r * surf.r);
            summary << "\ncustom_initial_composition = " << bool(config.custom_star)
                << "\ninitial_mass = " << config.mass << " Msun\ninitial_rotation = " << config.rotation
                << "\ninitial_Z = " << config.z;
            if(config.custom_star){
                summary << "\ncustom_composition_approx = " << config.custom_star->approximate;
                for(int j=0;j<NISO;++j)summary << "\ninitial_X_" << isotope_names[j] << " = " << config.custom_star->fractions[j];
            }
            summary << "\ncoupling_iterations = " << model.coupling_iterations << "\ncoupling_residual = " << model.coupling_residual << "\nenergy_balance_erg_s = " << model.energy_balance_abs << "\nenergy_balance_rel = " << model.energy_balance_rel << "\ndedt_energy_error_rel = " << model.dedt_error_rel << "\ndedt_delta_energy_erg = " << model.dedt_delta_energy << "\ndedt_surface_work_erg_s = " << model.dedt_surface_work << "\nabundance_balance = " << model.abundance_balance << "\nfull_coupled_newton = " << !model.legacy_solver << "\nnuclear_limit_zone = " << model.nuclear_limit_zone << "\nnuclear_limit_isotope = " << model.nuclear_limit_isotope << "\nmax_diffusion_stiffness = " << model.max_diffusion_stiffness << "\nabundance_residual = " << model.abundance_residual << "\nflux_residual = " << model.flux_residual << "\nraw_nuclear_drop = " << model.raw_nuclear_drop;
            summary << "\nmin_dt_yr = " << config.min_dt << "\nstep_physical_soft = " << accepted_limits.soft << "\nstep_physical_hard = " << accepted_limits.hard
                << "\ndt_limit = " << dt_limit << "\npeak_newton_iterations = " << model.peak_newton_iterations
                << "\npredictor_used = " << model.predictor_used;
            summary << "\nsurface_v_div_vcrit = " << std::abs(model.omega.back())*std::sqrt(std::pow(surf.r,3)/(G*model.mass)) << "\nrotation_ramp_steps = " << model.rotation_ramp_steps << "\nf = " << config.mix.f << "\nf0 = " << config.mix.f0 << "\nrotational_mixing_scheme = " << config.mix.rotational_mixing_scheme << "\nam_D_mix_factor = " << config.mix.am_D_mix_factor << "\nam_nu_visc_factor = " << config.mix.am_nu_visc_factor << "\nrotation_mu_barrier_factor = " << config.mix.rotation_mu_barrier_factor << "\nrotation_es_thermal_limit_factor = " << config.mix.rotation_es_thermal_limit_factor << "\nD_DSI_factor = " << config.mix.D_DSI_factor << "\nD_SH_factor = " << config.mix.D_SH_factor << "\nD_SSI_factor = " << config.mix.D_SSI_factor << "\nD_ES_factor = " << config.mix.D_ES_factor << "\nD_GSF_factor = " << config.mix.D_GSF_factor << "\nD_ST_factor = " << config.mix.D_ST_factor << "\nsmooth_D_ST = " << config.mix.smooth_D_ST << "\nsmooth_nu_ST = " << config.mix.smooth_nu_ST << "\nsmooth_D_omega = " << config.mix.smooth_D_omega << "\nsmooth_am_nu_rot = " << config.mix.smooth_am_nu_rot << "\novershoot_f_effective = " << config.mix.overshoot_f(model.mass/Ms) << "\novershoot_f0_effective = " << config.mix.overshoot_f0(model.mass/Ms);
            summary << "\nsurface_X = " << model.y.back()[0] << "\nsurface_Y = " << 4 * model.y.back()[2] + 3 * model.y.back()[1] << "\nsurface_Z = " << 1 - model.y.back()[0] - 4 * model.y.back()[2] - 3 * model.y.back()[1];
            
            summary
                << "\nexperimental_branch = Beta1I"
                << "\nuse_gold_tolerances = " << config.solver.use_gold_tolerances
                << "\nconvergence_ignore_equL_residuals = " << config.solver.convergence_ignore_equL_residuals
                << "\ngold_hard_residual = " << rc0::hard << "\ngold_soft_residual = " << rc0::soft
                << "\ngold_selected_max = " << model.gold_selected_max << "\ngold_selected_mean = " << model.gold_selected_mean
                << "\ngold_relaxed = " << model.gold_relaxed << "\nequL_residual = " << model.equL_residual
                << "\nadaptive_im_cheb = " << config.solver.adaptive_im_cheb << "\nadaptive_he_flash_newton = " << config.solver.adaptive_he_flash_newton << "\nadaptive_rgb = " << config.solver.adaptive_rgb << "\nconvective_memory = " << config.solver.convective_memory << "\nhydro_mode = " << config.solver.hydro_mode << "\nrgb_gravity_quadrature = " << config.solver.rgb_gravity_quadrature << "\nadaptive_retry_continuation = " << config.solver.adaptive_retry_continuation
                << "\ngold2_active = " << model.gold2_active()
                << "\nv_flag = " << model.v_flag
                << "\nhydro_inertia = " << model.hydro_metrics.inertia << "\nhydro_mach = " << model.hydro_metrics.mach
                << "\nhydro_pair_inertia = " << model.hydro_metrics.pair_inertia << "\nhydro_pair_mach = " << model.hydro_metrics.pair_mach
                << "\nhydro_heat_ratio = " << model.hydro_metrics.heat_ratio << "\nhydro_kinetic_ratio = " << model.hydro_metrics.kinetic_ratio
                << "\nhydro_quiet_steps = " << model.hydro_quiet_steps << "\nhydro_switches = " << model.hydro_switches
                << "\nhydro_metrics_valid = " << model.hydro_metrics.valid
                << "\nkinetic_remap_rel = " << model.kinetic_remap_rel
                << "\nparallel_backend = " << model.executor->backend_name()
                << "\nparallel_threads = " << model.executor->thread_count()
                << "\nparallel_schedule = " << model.executor->schedule_name()
                << "\ntotal_newton_iterations = " << model.total_newton_iterations
                << "\njacobian_builds = " << model.jacobian_builds
                << "\nresidual_evaluations = " << model.residual_evaluations
                << "\neos_derivative_fallbacks = " << eos_derivative_fallbacks()-eos_fallback_start
                << "\nconductive_opacity = " << (has_conductive_opacity()?"table_with_domain_fallback":"legacy_approximation")
                << "\nalpha_semiconvection = " << config.mix.alpha_semiconvection
                << "\nthermohaline = " << config.mix.thermohaline
                << "\nthermohaline_coeff = " << config.mix.thermohaline_coeff
                << "\nconvective_neutrality = " << config.mix.convective_neutrality
                << "\nneutrality_region = " << config.mix.neutrality_region
                << "\nneutrality_max_cells = " << config.mix.neutrality_max_cells
                << "\nneutrality_tolerance = " << config.mix.neutrality_tolerance
                << "\nneutrality_cells = " << model.neutrality_cells
                << "\nneutrality_trials = " << model.neutrality_trials
                << "\nneutrality_limited = " << model.neutrality_limited
                << "\nneutrality_flash_skip = " << model.neutrality_flash_skip
                << "\ndo_conv_premix = " << config.mix.do_conv_premix
                << "\npremix_cells = " << model.premix_cells
                << "\npremix_trials = " << model.premix_trials
                << "\npremix_limited = " << model.premix_limited
                << "\nenergy_equation = " << grav_mode()
                << "\niterate_mixing = "
                << iterate_mixing()
                << "\nmixing_iteration_error = "
                << model.mixing_iteration_error
                << "\nremap_u_error = " << model.remap_u_error
                << "\nremap_x_error = " << model.remap_x_error
                << "\nremap_max_dlnT = " << model.remap_thermal_shift
                << "\nlocal_energy_l1 = " << model.local_energy_l1
                << "\ngrav_mechanical_l1 = " << model.grav_mechanical_l1
                << "\nwind_removed_mass_g = " << model.wind_removed_mass
                << "\nwind_removed_u_erg = " << model.wind_removed_u
                << "\nwind_removed_binding_est_erg = " << model.wind_removed_binding
                << "\nwind_remap_binding_delta_erg = " << model.wind_remap_binding_delta
                << "\nremesh_binding_delta_erg = " << model.remap_binding_delta
                << "\nmixing_flux_error = " << model.mix_flux_error
                << "\nwind_remap_u_error = " << model.wind_remap_u_error
                << "\nwind_remap_x_error = " << model.wind_remap_x_error
                << "\nwind_remap_max_dlnT = " << model.wind_remap_thermal_shift;

            if(!config.save_model.empty()||!config.load_model.empty())summary<<"\nmodel_format = EXMODEL1\nopacity_family = "<<(config.checkpoint_opacity==1?"A09":"MB22")<<"\ncheckpoint_pack_fingerprint = "<<std::hex<<pack_id<<std::dec<<"\ncheckpoint_age_yr = "<<std::setprecision(17)<<age<<"\ncheckpoint_age_offset_yr = "<<age_offset<<"\ncheckpoint_target_age_myr = "<<myr<<std::setprecision(8);
            if(!checkpoint_error.empty())summary<<"\ncheckpoint_error = "<<checkpoint_error;
            if (retries)summary <<
         "\nfirst_rejection = " << first_rejection << "\nlast_rejection = " << last_rejection;
            if (preview) {
                std::string visible = "step,age_yr,m_lo_Msun,m_hi_Msun,convective,D_cm2_s,eps_nuc,mix_kind,eps_net,eps_neu\n";
                for (const auto& slice : preview_slices)visible += slice.text;
                return Result{ summary.str(),live?plot_history.str():history.str(),profile.str(),std::move(visible),label };
            }
            return Result{ summary.str(),history.str(),profile.str(),kipp_memory.str(),label };
            };
        auto save_checkpoint=[&](const std::string& label,const std::string& path){
            if(path.empty())return;
            auto view=snapshot(label,true);
            auto first=view.history.find('\n');auto end=view.history.find_last_not_of('\n');
            if(first!=std::string::npos&&end!=std::string::npos&&end>first){auto start=view.history.rfind('\n',end);view.history=view.history.substr(0,first+1)+view.history.substr(start+1);}
            std::ostringstream current_kipp;current_kipp<<std::setprecision(15)<<"step,age_yr,m_lo_Msun,m_hi_Msun,convective,D_cm2_s,eps_nuc,mix_kind,eps_net,eps_neu\n";
            for(int i=0;i<model.n;++i){double eps=model.pp[i]+model.cn[i]+model.he[i]+model.heavy[i];current_kipp<<count<<','<<age<<','<<(i?model.m[i-1]/Ms:0.)<<','<<model.m[i]/Ms<<','<<(model.mix_types[i]==1)<<','<<model.D[i]<<','<<eps<<','<<model.mix_types[i]<<','<<eps-model.eps_neu[i]<<','<<model.eps_neu[i]<<'\n';}
            view.kipp=current_kipp.str();
            checkpoint::Codec c;checkpoint_result(c,view);auto energy=grav_mode();c(pack_id,config.checkpoint_opacity,energy);checkpoint_config(c,config);int n=model.n;c(shells,n);model.checkpoint_state(c);controller(c);
            const auto& tuning=config.mesh;
            const bool save_mixing=!model.tdc_vc.empty()||model.velocity_is_u||std::any_of(model.convection_memory.begin(),model.convection_memory.end(),[](double d){return d>0.;});
            const bool save_rotation_ramp=model.rotation_ramp_steps<rotation_mixing::zams_ramp_length;
            if(save_rotation_ramp||save_mixing||age_offset!=0.||tuning.x_sensitivity!=1.||tuning.eps_sensitivity!=1.||tuning.d_sensitivity!=-1.||tuning.boundary_sensitivity!=MeshControls::default_boundary_sensitivity||tuning.h_power_fraction!=.08||tuning.h_front_cells!=12.||tuning.h_depletion_abs!=.04||tuning.h_depletion_rel!=.35||tuning.h_lte!=.02||config.varcontrol_target!=preset::varcontrol_target)checkpoint_debug_controls(c,config);
            if(save_rotation_ramp||save_mixing||age_offset!=0.){std::string tag="PREBETA2D2_CLOCK";int retired_state=0;c(tag,age_offset,retired_state);}
            if(save_mixing){std::string tag="PREBETA2E_MIXING";auto mix=model.convection_memory;mix.resize(model.n,0.);c(tag,mix);}
            if(model.velocity_is_u||!model.tdc_vc.empty()){std::string tag="\x4d\x45\x53\x41" "25_VELOCITY_LAYOUT";c(tag,model.velocity_is_u);}
            if(!model.tdc_vc.empty()){std::string tag="\x4d\x45\x53\x41" "25_TDC_FACE_HISTORY";c(tag,model.tdc_vc);}
            if(save_rotation_ramp){std::string tag="BETA3A_ZAMS_ROTATION";c(tag,model.rotation_ramp_steps);}
            try{checkpoint::write(path,c);checkpoint_error.clear();}
            catch(const std::exception& e){checkpoint_error=e.what();std::cerr<<"@checkpoint_error "<<checkpoint_error<<'\n'<<std::flush;}
        };
        const bool trace_retries=config.solver.retry_profile||experimental_enabled("EXPLODEV_TRACE_RETRIES");
        const bool trace_steps=experimental_enabled("EXPLODEV_TRACE_STEPS");
        auto next_checkpoint=std::chrono::steady_clock::now();
        int balanced_steps=0;
        const char* ms_diagnostic_prefix=std::getenv("EXPLODEV_MS_DIAGNOSTIC_PREFIX");
        double previous_published_xc=std::numeric_limits<double>::quiet_NaN();
        auto emit_current=[&]{
            auto f = model.residual(); auto surf = model.now.back(); teff = model.teff();
            lpp = lcn = lhe = lz = lgrav = lneu = 0;
            const auto mixing_start=profile_stamp();
            model.mixing();
            record_time(report_mixing_seconds,mixing_start);
            const auto output_start=profile_stamp();
            if(ledoux_audit.is_open()){
                for(int i=0;i<model.n;++i){
                    const auto& z=model.now[i]; const bool valid=i+1<model.n;
                    const auto a=valid?model.assemble_face_mixing(i,model.now,model.D):Model::FaceMixAudit{};
                    ledoux_audit<<count<<','<<age<<','<<teff<<','<<i<<','<<(i?model.m[i-1]/Ms:0.)<<','<<model.m[i]/Ms<<','<<A[0]*model.y[i][0]<<','
                        <<z.radgrad<<','<<z.ad<<','<<model.ledoux[i]<<','<<int(z.radgrad>z.ad)<<','<<int(z.radgrad>z.ad+model.ledoux[i])<<','<<model.mix_types[i]<<','<<model.D[i]<<','
                        <<int(valid)<<','<<a.gradr<<','<<a.grada<<','<<a.B<<','<<int(valid&&a.gradr>a.grada+a.B)<<','<<a.mlt_kind<<','<<a.min_D<<','<<a.mlt_D<<','<<a.D<<','<<a.conductance<<','<<a.branch<<','<<int(valid&&model.tdc_allowed(i))
                        <<','<<model.physics->mixing.raw_kind[i]<<','<<model.physics->mixing.raw_diffusion[i]
                        <<','<<int(model.ledoux[i]>0.&&z.radgrad>z.ad&&z.radgrad<=z.ad+model.ledoux[i])<<','<<model.cfg.mix.alpha_semiconvection<<'\n';
                }
                ledoux_audit.flush();
                if(!ledoux_audit)throw std::runtime_error("Ledoux audit CSV write failed");
            }
            std::ostringstream slice;
            bool record_preview = (progress || !config.collect_full_kipp) && count % preview_stride == 0;
            int start = 0;
            auto net = [&](int i) {return model.pp[i] + model.cn[i] + model.he[i] + model.heavy[i] - model.eps_neu[i]; };
            auto heat_kind = [&](int i) {double e = net(i); return e > 10 ? 1 : e < -10 ? -1 : 0; };
            for (int i = 0; i < model.n; i++) {
                lpp += model.dm[i] * model.pp[i] / Ls; lcn += model.dm[i] * model.cn[i] / Ls; lhe += model.dm[i] * model.he[i] / Ls; lz += model.dm[i] * model.heavy[i] / Ls;
                lgrav += model.dm[i] * (count ? model.grav_heat(i) : model.initial_heat) / Ls;
                lneu += model.dm[i] * model.eps_neu[i] / Ls;
                auto emit = [&](std::ostream& os, int first) {os << count << ',' << age << ',' << (first ? model.m[first - 1] / Ms : 0) << ',' << model.m[i] / Ms << ',' << (model.mix_types[i] == 1) << ',' << model.D[i] << ',' << model.pp[i] + model.cn[i] + model.he[i] + model.heavy[i] << ',' << model.mix_types[i] << ',' << net(i) << ',' << model.eps_neu[i] << '\n'; };
                if (record_preview && (i + 1 == model.n || model.mix_types[i] != model.mix_types[i + 1] || heat_kind(i) != heat_kind(i + 1))) { emit(slice, start); start = i + 1; }
                if(kipp_file || config.collect_full_kipp){
#if (defined(__GNUC__) && !defined(__clang__) && __GNUC__>=11) || defined(_MSC_VER)
                    if(fast_kipp){
                        std::array<char,512> line;
                        char* end=line.data();
                        auto field=[&](auto v,char separator=','){
                            auto converted=[&]{
                                if constexpr(std::is_floating_point_v<decltype(v)>)
                                    return std::to_chars(end,line.data()+line.size()-1,v,std::chars_format::general,12);
                                else return std::to_chars(end,line.data()+line.size()-1,v);
                            }();
                            if(converted.ec!=std::errc{})throw std::runtime_error("Kipp CSV row exceeds buffer");
                            end=converted.ptr;
                            *end++=separator;
                        };
                        field(count);field(age);field(i?model.m[i-1]/Ms:0.);field(model.m[i]/Ms);
                        field(int(model.mix_types[i]==1));field(model.D[i]);
                        field(model.pp[i]+model.cn[i]+model.he[i]+model.heavy[i]);
                        field(model.mix_types[i]);field(net(i));field(model.eps_neu[i],'\n');
                        kipp.write(line.data(),end-line.data());
                    }else
#endif
                        emit(kipp,i);
                }
            }
            auto cy = model.y[0]; double L = surf.l / Ls;
            // Mass coordinates enclosing 10% and 90% of the positive hydrogen-burning power.
            double hpower = 0, peak = 0, mpeak = 0, m10 = 0, m90 = 0;
            for (int i = 0; i < model.n; i++) {
                double eps = std::max(0., model.pp[i] + model.cn[i]);
                hpower += model.dm[i] * eps;
                if (eps > peak) { peak = eps; mpeak = (model.m[i] - .5 * model.dm[i]) / Ms; }
            }
            double helium_core_power=0.;
            const int helium_core_zones=model.helium_core_boundary();
            for (int i=0;i<helium_core_zones;++i)
                helium_core_power+=model.dm[i]*model.he[i]/Ls;
            const double helium_core_mass=helium_core_zones?model.m[helium_core_zones-1]/Ms:0.;
            // Diagnostic only: off-centre He-burning convective regions and H influx.
            if(trace_steps){
                for(int a=0;a<model.n;){
                    if(model.mix_types[a]!=1){++a;continue;}
                    int b=a;while(b+1<model.n&&model.mix_types[b+1]==1)++b;
                    long double H=0.,He=0.,hm=0.; double max_c=0.;
                    for(int j=a;j<=b;++j){
                        H+=static_cast<long double>(model.dm[j])*(model.pp[j]+model.cn[j])/Ls;
                        He+=static_cast<long double>(model.dm[j])*model.he[j]/Ls;
                        hm+=static_cast<long double>(model.dm[j])*model.y[j][0]/Ms;
                        max_c=std::max(max_c,12.*model.y[j][3]);
                    }
                    if(a>0&&He>1.){
                        double inward_H=0.;
                        if(b+1<model.n&&model.solved_flux.size()==size_t(model.n)&&model.dt>0.)
                            inward_H=-model.solved_flux[b][0]*std::min(model.dm[b],model.dm[b+1])/model.dt*year/Ms;
                        std::cerr<<"@he_conv_shell step="<<count<<" m_in="<<model.m[a-1]/Ms
                            <<" m_out="<<model.m[b]/Ms<<" LHe="<<double(He)<<" LH="<<double(H)
                            <<" H_mass="<<double(hm)<<" max_XC12="<<max_c
                            <<" inward_H_Msun_yr="<<inward_H<<'\n';
                    }
                    a=b+1;
                }
            }

            double cumulative = 0;
            for (int i = 0; i < model.n && hpower>0; i++) {
                double power = model.dm[i] * std::max(0., model.pp[i] + model.cn[i]);
                auto quantile = [&](double fraction, double& coordinate) {
                    double target = fraction * hpower;
                    if (power > 0 && cumulative < target && cumulative + power >= target)
                        coordinate = (model.m[i] - model.dm[i] * (1 - (target - cumulative) / power)) / Ms;
                    };
                quantile(.1, m10); quantile(.9, m90); cumulative += power;
            }
            std::ostringstream history_row;
            history_row << std::setprecision(15) << count << ',' << age << ',' << last << ',' << surf.r / Rs << ',' << L << ',' << teff << ',' << model.now[0].rho << ',' << model.now[0].t << ',' << cy[0] << ',' << lpp << ',' << lcn << ',' << lgrav << ',' << Model::norm(f) << ',' << retries << ',' << model.mass / Ms << ',' << model.core(0) << ',' << model.core(1) << ',' << model.core(2) << ',' << model.gamma() << ',' << -model.mdot << ',' << lg(L) << ',' << lg(lpp + lcn) << ',' << lg(lhe) << ',' << lg(lz) << ',' << lg(lpp + lcn + lhe + lz) << ',' << lg(G * model.mass / (surf.r * surf.r)) << ',' << lg(model.now[0].t) << ',' << lg(model.now[0].rho) << ',' << cy[0] << ',' << 4 * cy[2] << ',' << 12 * cy[3] << ',' << 16 * cy[5] << ',' << lhe << ',' << lz << ',' << model.n << ',' << m10 << ',' << m90 << ',' << mpeak << ',' << lg(lneu) << ',' << lneu << ',' << accepted_var << ',' << accepted_drop << ',' << accepted_half << ',' << accepted_cuts << ',' << step << ',' << .5 * surf.kap * model.dm.back() / (4 * pi * surf.r * surf.r) << ',' << model.y.back()[0] << ',' << 4 * model.y.back()[2] + 3 * model.y.back()[1] << ',' << 1 - model.y.back()[0] - 4 * model.y.back()[2] - 3 * model.y.back()[1]
                << ',' << model.coupling_iterations << ',' << model.coupling_residual << ',' << model.energy_balance_abs << ',' << model.energy_balance_rel << ',' << accepted_limits.soft << ',' << accepted_limits.hard << ',' << dt_limit << ',' << model.peak_newton_iterations << ',' << model.predictor_used << ',' << model.dedt_error_rel << ',' << model.dedt_delta_energy << ',' << model.dedt_surface_work << ',' << model.abundance_balance << ',' << !model.legacy_solver << ',' << model.nuclear_limit_zone << ',' << model.nuclear_limit_isotope << ',' << model.max_diffusion_stiffness << ',' << model.abundance_residual << ',' << model.flux_residual << ',' << model.raw_nuclear_drop << ',' << model.mixing_iteration_error << ',' << model.remap_u_error << ',' << model.remap_x_error << ',' << model.remap_thermal_shift << ',' << model.local_energy_l1 << ',' << model.grav_mechanical_l1 << ',' << model.wind_removed_mass << ',' << model.wind_removed_u << ',' << model.wind_removed_binding << ',' << model.wind_remap_binding_delta << ',' << model.remap_binding_delta << ',' << model.mix_flux_error << ',' << model.wind_remap_u_error << ',' << model.wind_remap_x_error << ',' << model.wind_remap_thermal_shift << ',' << model.total_newton_iterations << ',' << model.jacobian_builds << ',' << model.residual_evaluations << ',' << model.gold_selected_max << ',' << model.gold_selected_mean << ',' << model.gold_relaxed << ',' << model.equL_residual << ',' << model.v_flag << ',' << model.kinetic_remap_rel << ',' << config.solver.hydro_mode << ',' << model.hydro_metrics.inertia << ',' << model.hydro_metrics.mach << ',' << model.hydro_metrics.pair_inertia << ',' << model.hydro_metrics.pair_mach << ',' << model.hydro_metrics.heat_ratio << ',' << model.hydro_metrics.kinetic_ratio << ',' << model.hydro_quiet_steps << ',' << model.hydro_switches << ',' << model.hydro_metrics.valid << ',' << model.mlt_alpha << ',' << helium_core_mass << ',' << helium_core_power << ',' << model.mix_fuel_barriers << ',' << model.hydrogen_envelope_convection_fraction() << ',' << model.ms_policy_weight() << ',' << model.mlt_boost << ',' << std::abs(model.omega.back())*std::sqrt(std::pow(model.now.back().r,3)/(G*model.mass)) << ',' << model.rotation_ramp_steps << '\n';
            const auto line=history_row.str();
            if(ms_diagnostic_prefix&&*ms_diagnostic_prefix){
                const double xc=model.y.front()[0];
                const auto emit_phase=[&](double threshold,const char* phase){
                    if(!(previous_published_xc>threshold&&xc<=threshold))return;
                    const std::string prefix=std::string(ms_diagnostic_prefix)+"_"+phase;
                    const auto result=snapshot("diagnostic profile only",true,false);
                    std::ofstream profile_file(prefix+"_profile.csv"),summary_file(prefix+"_summary.txt");
                    profile_file<<result.profile;summary_file<<result.summary;
                    if(!profile_file||!summary_file)std::cerr<<"@diagnostic_profile write failed "<<prefix<<'\n';
                    else std::cerr<<"@diagnostic_profile "<<phase<<" step="<<count<<" Xc="<<xc<<'\n';
                };
                emit_phase(.003013397464174,"tams");
                emit_phase(1e-4,"h_exhaustion");
                previous_published_xc=xc;
            }
            history<<line;
            if(history_file){*history_file<<line<<std::flush;kipp.flush();}
            if (record_preview) {
                preview_slices.push_back({ count,slice.str() });
                if (preview_slices.size() > 256) {
                    preview_stride *= 2;
                    preview_slices.erase(std::remove_if(preview_slices.begin(), preview_slices.end(),
                        [&](const Slice& item) {return item.step % preview_stride != 0; }), preview_slices.end());
                }
            }
            record_time(output_seconds,output_start);
            if(!config.save_model.empty()&&std::chrono::steady_clock::now()>=next_checkpoint){save_checkpoint("checkpoint",config.save_model);next_checkpoint=std::chrono::steady_clock::now()+std::chrono::seconds(1);}
            if(progress)plot_history<<count<<','<<age<<','<<teff<<','<<lg(L)<<'\n';
            // Publish each accepted generation; only the frontend samples video frames.
            if (progress) {
                const auto preview_start=profile_stamp();
                progress(snapshot("running",true,true));
                record_time(preview_seconds,preview_start);
                ++previews;
            }
        };
        // Keep one unreported accepted generation. Backup can retract it before
        // it reaches CSV, GUI or disk, even when the output streams cannot seek.
        struct Generation {
            Model model;
            double age, offset, last, var, drop;
            int count, cuts;
            Model::ChangeLimits limits;
            std::string reason;
        };
        std::optional<Generation> previous;
        int published=-1, hold=0, backups=0, consecutive_backups=0, redos=0;
        const int first_generation=count;
        auto publish=[&]{
            if(published!=count){emit_current();published=count;}
        };
        for(;;){
            if(config.cancelled&&config.cancelled()){stop="user stopped";break;}
            if(remaining_age(target,age,age_offset)<=0.)break;
            if(model.now.front().t>=2e9){stop="advanced burning limit (nine-isotope network)";break;}
            if(count>=100000){stop="internal maximum step count";break;}
            if(pms_bench&&count>0){
                long double net_h=0.;
                for(int i=0;i<model.n;++i)
                    net_h+=static_cast<long double>(model.dm[i])*(model.pp[i]+model.cn[i]-model.eps_neu[i]);
                if(model.now.back().l>0.&&net_h>=.99*model.now.back().l){
                    stop="benchmark ZAMS: net H luminosity >= 0.99 surface luminosity";
                    break;
                }
            }

            const double next_request=step;
            double attempt=std::min({step,config.max_dt,remaining_age(target,age,age_offset)});
            if(!(std::isfinite(attempt)&&attempt>0.)){stop="invalid timestep proposal";break;}
            model.update_mlt_alpha(model.now.back().r);
            const auto copy_started=profile_stamp();
            Model start=model;
            const int gold2_delay=config.solver.steps_before_use_gold2_tolerances;
            start.scheduled_gold2=gold2_delay>=0&&count-first_generation>=gold2_delay;
            record_time(backup_copy_seconds,copy_started);
            const auto mesh_started=profile_stamp();
            start.remesh();
            record_time(remesh_seconds,mesh_started);
            bool remeshed=start.m!=model.m;
            bool hydro=start.requested_hydro(), retry_predictor=true;
            int cuts=0;
            bool advance=false, backup=false, thermal_mesh_tried=false;
            for(;;){
                const auto attempt_started=profile_stamp();
                Model trial=start;
                trial.trial_retries=cuts;trial.trial_generation=count;
                bool committing=false;
                try {
                    const auto solve_started=profile_stamp();
                    ++full_trials;
                    const double boost_clock=ms_phase::history_clock(start.ms_policy_weight(),config.solver.ms_boost_reference_varcontrol,
                        accepted_var,config.varcontrol_target,last,attempt);
                    trial.evolve(attempt*year,retry_predictor,hydro,boost_clock);
                    record_time(full_step_seconds,solve_started);
                    if(config.solver.hydro_mode==1&&!hydro&&trial.requires_dynamic_momentum()){
                        ++redos;
                        hydro=true;
                        retry_predictor=false;
                        if(trace_retries)std::cerr<<"@redo hydro dt_yr="<<attempt<<'\n';
                        continue;
                    }
                    const double var=trial.proposal_varcontrol(start,0.);
                    if(!std::isfinite(var)||var>config.solver.varcontrol_hard_ratio)
                        throw StepFailure(RetryCause::physical,"Timestep check: varcontrol");
                    const auto limits=trial.physical_limits(start);
                    if(limits.hard>1.)
                        throw StepFailure(RetryCause::physical,"Timestep check: "+limits.reason);

                    StepFilter next_filter=filter;
                    const double ratio=std::max(var,limits.proposal);
                    const bool restart=!config.solver.use_dt_low_pass_controller;
                    const auto hot=std::max_element(trial.now.begin(),trial.now.end(),[](const Cell& x,const Cell& y){return x.t<y.t;});
                    const double max_factor=std::log10(hot->t)>config.solver.min_logT_for_max_timestep_factor_at_high_T?
                        config.solver.max_timestep_factor_at_high_T:config.max_growth;
                    double factor=next_filter.propose(attempt,ratio,1.,max_factor,restart,
                                                      config.solver.min_timestep_factor);
                    const int next_hold=cuts>0?std::max(hold,config.solver.retry_hold_steps):hold;
                    if(next_hold>0)factor=std::min(factor,1.);
                    // HG-specific immediate response must not be delayed or inverted by the H211b filter.
                    if(limits.hg_response<1.)factor=std::min(factor,limits.hg_response);
                    // Publish the old accepted model only after its successor passed.
                    committing=true;
                    publish();
                    previous.emplace(Generation{std::move(model),age,age_offset,last,accepted_var,
                        accepted_drop,count,accepted_cuts,accepted_limits,dt_limit});
                    trial.step_start_power.clear();
                    model=std::move(trial);
                    if(model.thermal_mesh_hold>0)--model.thermal_mesh_hold;
                    last=attempt;
                    advance_toward_age(age,age_offset,last,target);
                    model.age=age;
                    ++count;
                    accepted_var=var;accepted_drop=model.nuclear_drop;
                    accepted_half=-1.;accepted_cuts=cuts;accepted_limits=limits;
                    dt_limit=next_hold>0?"retry_hold":limits.proposal>var?limits.proposal_reason:"varcontrol";
                    step=std::clamp(attempt*factor,config.min_dt,config.max_dt);
                    filter=next_filter;hold=std::max(0,next_hold-1);
                    if(cuts==0)consecutive_backups=0;
                    if(trace_steps)std::cerr<<"@step "<<count<<" dt_yr="<<last<<" next_dt_yr="<<step
                        <<" age_yr="<<age<<" limit="<<dt_limit<<" zones="<<model.n
                        <<" varcontrol_ratio="<<var<<" retry="<<cuts<<" gold2="<<model.gold2_active()<<'\n';
                    advance=true;
                    break;
                }catch(const std::bad_alloc&){throw;}
                catch(const std::exception& e){
                    if(committing)throw;
                    if(config.cancelled&&config.cancelled()){stop="user stopped";break;}
                    std::ostringstream why;
                    why<<"age="<<age<<" yr, dt="<<attempt<<" yr: "<<e.what();
                    last_rejection=why.str();
                    if(first_rejection.empty())first_rejection=last_rejection;
                    const auto* failure=dynamic_cast<const StepFailure*>(&e);
                    const size_t category=failure?static_cast<size_t>(failure->cause):4;
                    record_time(retry_seconds,attempt_started);
                    record_time(rejection_seconds[category],attempt_started);
                    ++rejection_count[category];
                    if(trace_retries)std::cerr<<"@retry "<<last_rejection<<'\n';
                    if(!thermal_mesh_tried&&failure&&failure->cause==RetryCause::newton&&
                       failure->thermal_face>.95&&config.mass<=.35){
                        thermal_mesh_tried=true;
                        Model repaired=model;
                        if(repaired.repair_outer_thermal_face(failure->thermal_face)){
                            ++redos;++retries;
                            start=std::move(repaired);
                            start.scheduled_gold2=gold2_delay>=0&&count-first_generation>=gold2_delay;
                            hydro=start.requested_hydro();retry_predictor=false;remeshed=true;
                            if(trace_retries)std::cerr<<"@redo thermal conservative mesh q="<<failure->thermal_face<<" dt_yr="<<attempt<<" zones="<<start.n<<'\n';
                            continue;
                        }
                    }
                    const auto action=recover_generation(remeshed,previous.has_value(),cuts,
                        consecutive_backups,attempt,last,config.min_dt);
                    if(action==GenerationAction::redo){
                        // Redo the same interval on the previous valid grid.
                        ++redos;
                        start=model;
                        start.scheduled_gold2=gold2_delay>=0&&count-first_generation>=gold2_delay;
                        hydro=start.requested_hydro();
                        retry_predictor=false;
                        remeshed=false;
                        if(trace_retries)std::cerr<<"@redo previous mesh dt_yr="<<attempt<<'\n';
                        continue;
                    }
                    if(action==GenerationAction::backup){
                        backup=true;
                        break;
                    }
                    if(action==GenerationAction::stop){
                        stop="solver stopped: retry limit or timestep floor: "+std::string(e.what());
                        break;
                    }
                    ++retries;
                    ++cuts;
                    attempt*=config.solver.timestep_factor_for_retries;
                    retry_predictor=false;
                    hydro=start.requested_hydro();
                }
            }
            if(advance)continue;
            if(backup){
                ++backups;
                ++consecutive_backups;
                const double reduced=std::max(config.min_dt,last*config.solver.timestep_factor_for_retries);
                model=std::move(previous->model);
                age=previous->age;age_offset=previous->offset;last=previous->last;
                accepted_var=previous->var;accepted_drop=previous->drop;accepted_cuts=previous->cuts;
                accepted_limits=std::move(previous->limits);count=previous->count;
                previous.reset();
                filter.reset();hold=2;step=reduced;dt_limit="backup";
                if(trace_retries)std::cerr<<"@backup generation="<<count<<" dt_yr="<<step<<'\n';
                continue;
            }
            step=next_request;
            break;
        }
        publish();
        if(trace_retries||profile_phases)
            std::cerr<<"@generations redo="<<redos<<" backup="<<backups<<" retry="<<retries<<'\n';
        if(pms_bench) std::cerr << "@bench_evolution_end\n" << std::flush;
        if(profile_phases) {
            double evolution_seconds=0.;
            record_time(evolution_seconds,evolution_start);
            std::cerr<<"@phases evolution_seconds="<<evolution_seconds<<" accepted_steps="<<count
                <<" remesh_seconds="<<remesh_seconds<<" retry_attempt_seconds="<<retry_seconds
                <<" full_step_seconds="<<full_step_seconds<<" full_trials="<<full_trials
                <<" half_step_seconds="<<half_step_seconds<<" audit_pairs="<<audit_pairs
                <<" backup_copy_seconds="<<backup_copy_seconds<<" auxiliary_trials="<<auxiliary_trials
                <<" history_kipp_seconds="<<output_seconds<<" report_mixing_seconds="<<report_mixing_seconds
                <<" preview_build_seconds="<<preview_seconds<<" preview_frames="<<previews<<'\n';
            constexpr const char* kinds[]={"newton","mixing","physical","temporal","other"};
            std::cerr<<"@retry_profile";
            for(size_t i=0;i<rejection_count.size();++i)
                std::cerr<<" "<<kinds[i]<<"="<<rejection_count[i]<<"/"<<rejection_seconds[i];
            std::cerr<<'\n';
            model.executor->profile(std::cerr);
            const auto& w=model.physics->coupled;
            std::cerr<<"@w_profile factors="<<w.factors<<" solves="<<w.solves<<" residual_calls="<<w.residual_calls
                <<" audit_seconds="<<w.audit_seconds<<" jac_seconds="<<w.jac_seconds<<" equil_seconds="<<w.equil_seconds<<" lu_seconds="<<w.lu_seconds
                <<" solve_seconds="<<w.solve_seconds<<" residual_seconds="<<w.residual_seconds
                <<" x_table_zones="<<w.x_table_zones<<" x_mixed_zones="<<w.x_mixed_zones<<" x_fd_zones="<<w.x_fd_zones
                <<" y_attempts="<<w.y_attempts<<" y_factors="<<w.y_factors<<" y_factor_fallback="<<w.y_factor_fallback
                <<" y_solve_fallback="<<w.y_solve_fallback<<" y_solves="<<w.y_solves<<" y_skipped="<<w.y_skipped
                <<" z_cooldown_skips="<<w.z_cooldown_skips<<" z_cooldowns="<<w.z_cooldowns<<" z_helm_zones="<<w.z_helm_zones<<" z_blend_zones="<<w.z_blend_zones<<" z_derivative_hits="<<w.z_derivative_hits
                <<" y_factor_seconds="<<w.y_factor_seconds<<" y_solve_seconds="<<w.y_solve_seconds<<'\n';
        }
        save_checkpoint(stop,config.save_model);
        if (progress)progress(snapshot(stop, true));
        return snapshot(stop, !config.collect_full_kipp);
        });
    }
}
