#include "tables.hpp"
#include "physics.hpp"
#include "star.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <cstdlib>
#include <cmath>
#include <csignal>
#include <thread>
#include <atomic>
#include <string>
#include <algorithm>
#include <vector>
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <optional>
#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include "windows_arch.hpp"
#include <windows.h>
#else
#include <poll.h>
#include <unistd.h>
#endif

namespace fs=std::filesystem;
namespace {
volatile std::sig_atomic_t signal_stop=0;
std::atomic_bool input_stop{false};
bool stopped(){return signal_stop!=0 || input_stop.load(std::memory_order_relaxed); }
extern "C" void handle_stop(int){signal_stop=1;}
// Do not detach a thread blocked in std::cin: iostream shutdown can wait
// forever on its lock while the parent GUI is still holding the input pipe.
// Poll the command channel and join before returning from run_main.
class InputWatcher {
    std::atomic<bool> done{false};
    std::thread worker;
public:
    InputWatcher():worker([this]{
        std::string line;char buf[256];
#ifdef _WIN32
        HANDLE input=GetStdHandle(STD_INPUT_HANDLE);
        // The GUI uses an anonymous pipe. Console Ctrl-C uses the signal handler.
        if(input==INVALID_HANDLE_VALUE||input==nullptr||GetFileType(input)!=FILE_TYPE_PIPE)return;
#endif
        while(!done.load(std::memory_order_relaxed)){
            size_t count=0;
#ifdef _WIN32
            DWORD avail=0,received=0;
            if(!PeekNamedPipe(input,nullptr,0,nullptr,&avail,nullptr))return;
            if(!avail){std::this_thread::sleep_for(std::chrono::milliseconds(50));continue;}
            if(!ReadFile(input,buf,std::min<DWORD>(avail,sizeof(buf)),&received,nullptr)||!received)return;
            count=received;
#else
            pollfd pfd{STDIN_FILENO,POLLIN,0};
            int ready=poll(&pfd,1,50);
            if(ready<0){if(done.load(std::memory_order_relaxed))return;continue;}
            if(!ready)continue;
            if(!(pfd.revents&POLLIN))return;
            ssize_t got=read(STDIN_FILENO,buf,sizeof(buf));if(got<=0)return;
            count=static_cast<size_t>(got);
#endif
            for(size_t i=0;i<count;++i){
                if(buf[i]=='\n'){
                    if(line=="STOP"||line=="STOP\r")input_stop.store(true,std::memory_order_relaxed);
                    line.clear();
                }else if(line.size()<256)line+=buf[i];
            }
        }
    }){}
    ~InputWatcher(){done.store(true,std::memory_order_relaxed);if(worker.joinable())worker.join();}
};


double number(const std::string& s) {
    size_t end=0;
    double value=std::stod(s,&end);
    if(end!=s.size() || !std::isfinite(value))
        throw std::invalid_argument("Invalid number: "+s);
    return value;
}
void save(const fs::path& path,const std::string& data) {
    std::ofstream f;
    f.exceptions(std::ios::badbit|std::ios::failbit);
    f.open(path,std::ios::binary);
    f<<data;
    f.close();
}
const char* env_alias(const char* current,const char* legacy){
    const char* value=std::getenv(current);
    return value&&*value?value:std::getenv(legacy);
}
star::TableOptions table_options(){
    star::TableOptions options;
    if(const auto* value=std::getenv("EXPLODEV_PERFORMANCE_MODE")){
        const double mode=number(value);
        if(mode<0||mode>3||mode!=std::floor(mode))
            throw std::invalid_argument("Performance Mode must be an integer 0..3");
        options.mode=star::performance_mode(static_cast<int>(mode));
    }
    if(const auto* value=std::getenv("EXPLODEV_PRECOMPUTE"))
        options.precompute=std::string(value)!="0";
    options.cancelled=stopped;
    const bool gui=env_alias("EXPLODEV_GUI_STREAM","POCKETSTAR_GUI_STREAM")||
                   std::getenv("EXPLODEV_INIT_STREAM");
    options.progress=[gui](const star::TableProgress& p){
        if(gui)std::cout<<"@init|"<<star::table_progress_line(p)<<'\n'<<std::flush;
        else if(p.percent==100)std::cerr<<"init "<<star::table_progress_line(p)<<'\n';
    };
    return options;
}
}

int run_main(int argc,char** argv) {
#ifdef _WIN32
    if(!explodev::check_windows_host())return 1;
#endif
    fs::path out;
    bool own_output=false;
    try {
        if(argc==2 && std::string(argv[1])=="--console-help"){
            std::cout<<star::console_help();return 0;
        }
        if(argc==4 && std::string(argv[1])=="--console-edit"){
            std::cout<<star::serialize_console(star::parse_console(argv[3],star::parse_console(argv[2])));return 0;
        }
        if(argc==3 && std::string(argv[1])=="--console-normalize"){
            std::cout<<star::serialize_console(star::parse_console(argv[2]));return 0;
        }
        if(argc==3 && std::string(argv[1])=="--console-check"){
            std::cout<<star::describe_console(star::parse_console(argv[2]));return 0;
        }
        if(argc==3 && std::string(argv[1])=="--inspect-model"){
            auto r=star::inspect_model(argv[2]);std::cout<<"@model\n";
            for(const auto* field:{&r.summary,&r.history,&r.profile,&r.kipp,&r.stop})std::cout<<*field<<"\n@end\n";return 0;
        }
        std::string load_model,save_model,flash_models;
        std::optional<star::CustomStar> custom;
        star::ConsoleSettings tuning;
        std::vector<std::pair<bool,std::string>> console_inputs;
        while(argc>=3){std::string flag=argv[argc-2];
            if(flag=="--star")custom=star::parse_custom_star(argv[argc-1]);
            else if(flag=="--console"||flag=="--console-file")console_inputs.emplace_back(flag=="--console-file",argv[argc-1]);
            else if(flag=="--load-model")load_model=argv[argc-1];
            else if(flag=="--save-model")save_model=argv[argc-1];
            else if(flag=="--save-flash-models")flash_models=argv[argc-1];
            else break;argc-=2;
        }
        // Process in command-line order; reset can remove an earlier profile override.
        for(auto i=console_inputs.rbegin();i!=console_inputs.rend();++i){
            std::string script=i->second;
            if(i->first){
                std::ifstream file(fs::u8path(script),std::ios::binary);
                if(!file)throw std::runtime_error("Cannot open console settings file: "+script);
                char data[8193];file.read(data,sizeof(data));
                if(file.bad()||file.gcount()>8192)throw std::runtime_error("Invalid or oversized console settings file");
                script.assign(data,static_cast<size_t>(file.gcount()));
                if(script.compare(0,3,"\xef\xbb\xbf")==0)script.erase(0,3);
            }
            tuning=star::parse_console(script,std::move(tuning));
        }
        if(argc!=5 && argc!=8 && argc!=9 && argc!=13 && argc!=14)
            throw std::invalid_argument(
                "Usage: explodev MASS MYR OUTPUT_DIR PHYSICS_PACK "
                "[Z V_DIV_VCRIT MLT_ALPHA [PMS_TC_K [MESH_DELTA MAX_DT SAFETY MAX_GROWTH [MB22|A09]]]] [--star \"star mass=... rotation=... he4=1\"] [--console-file FILE] [--console \"set conv_boundary_sensitivity=2\"] [--load-model FILE] [--save-model FILE] [--save-flash-models DIR]"
            );

        if(!flash_models.empty()){
            const auto directory=fs::u8path(flash_models);
            if(!fs::create_directory(directory))
                throw std::runtime_error("Flash checkpoint directory already exists");
            if(save_model.empty())save_model=(directory/"last.exmodel").u8string();
        }
        std::signal(SIGINT,handle_stop);
        std::signal(SIGTERM,handle_stop);
        InputWatcher input_watcher;

        const bool pms_bench=std::getenv("EXPLODEV_BENCH_ZAMS") && std::string(std::getenv("EXPLODEV_BENCH_ZAMS"))=="1";
        if(pms_bench) std::cerr << "@bench_table_start\n" << std::flush;
        star::load_tables(argv[4],{},table_options());
        if(pms_bench) std::cerr << "@bench_table_end\n" << std::flush;
        if(argc==14){
            const std::string family=argv[13];
            if(family=="MB22")star::set_opacity_family(0);
            else if(family=="A09")star::set_opacity_family(1);
            else throw std::invalid_argument("Opacity family must be MB22 or A09");
        }
        star::Config config;
        config.console=tuning;config.custom_star=custom;config.load_model=load_model;config.save_model=save_model;config.flash_models_directory=flash_models;config.checkpoint_pack=argv[4];config.checkpoint_opacity=argc==14&&std::string(argv[13])=="A09"?1:0;
        config.mass=number(argv[1]);
        if(argc>=8){
            config.z=number(argv[5]);
            config.rotation=number(argv[6]);
            config.alpha=number(argv[7]);
        }
        if(argc>=9)config.central_temperature=number(argv[8]);
        if(argc>=13){
            config.mesh_delta_coeff=number(argv[9]);
            config.max_dt=number(argv[10]);
            config.step_safety=number(argv[11]);
            config.max_growth=number(argv[12]);
        }
        // Optional initial-helium calibration override.
        if(const char* helium=(custom||tuning.star)?nullptr:env_alias("EXPLODEV_INITIAL_Y","POCKETSTAR_INITIAL_Y")){
            config.initial_helium=number(helium);
            if(!(config.initial_helium>=0 && config.initial_helium<=1-config.z))
                throw std::invalid_argument("EXPLODEV_INITIAL_Y must be in [0,1-Z]");
        }
        if(const char* v=std::getenv("EXPLODEV_TIMESTEP_POLICY")){
            const std::string policy(v);
            if(policy!="0"&&policy!="1"&&policy!="2"&&policy!="3")throw std::invalid_argument("EXPLODEV_TIMESTEP_POLICY must be 0, 1, 2 or 3");
            config.timestep_policy=policy[0]-'0';
        }
        auto flag=[](const char* key){const char* v=std::getenv(key);if(!v)return false;
            if(std::string(v)=="1")return true;if(std::string(v)=="0")return false;throw std::invalid_argument(std::string(key)+" must be 0 or 1");};
        if(std::getenv("EXPLODEV_USE_GOLD2_TOLERANCES"))config.solver.use_gold2_tolerances=flag("EXPLODEV_USE_GOLD2_TOLERANCES");
        if(std::getenv("EXPLODEV_USE_GOLD_TOLERANCES"))config.solver.use_gold_tolerances=flag("EXPLODEV_USE_GOLD_TOLERANCES");
        if(std::getenv("EXPLODEV_CONVERGENCE_IGNORE_EQUL_RESIDUALS"))config.solver.convergence_ignore_equL_residuals=flag("EXPLODEV_CONVERGENCE_IGNORE_EQUL_RESIDUALS");
        if(const char* v=std::getenv("EXPLODEV_HYDRO_MODE")){
            const std::string mode(v);
            if(mode!="0"&&mode!="1"&&mode!="2")throw std::invalid_argument("EXPLODEV_HYDRO_MODE must be 0, 1 or 2");
            config.solver.hydro_mode=mode[0]-'0';
        }else if(std::getenv("EXPLODEV_CHANGE_V_FLAG")||std::getenv("EXPLODEV_FORCE_V_FLAG")){
            const bool change=!std::getenv("EXPLODEV_CHANGE_V_FLAG")||flag("EXPLODEV_CHANGE_V_FLAG");
            const bool force=flag("EXPLODEV_FORCE_V_FLAG");
            if(!change&&force)throw std::invalid_argument("conflicting legacy hydro flags");
            config.solver.hydro_mode=!change?0:force?2:1;
        }else if(const char* grav=std::getenv("EXPLODEV_GRAV_MODE")){
            if(std::string(grav)!="dedt")config.solver.hydro_mode=0;
        }
        config.mix.thermohaline=flag("EXPLODEV_THERMOHALINE");
        config.mix.do_conv_premix=flag("EXPLODEV_CONV_PREMIX");
        if(const char* v=std::getenv("EXPLODEV_ALPHA_SEMICONVECTION"))config.mix.alpha_semiconvection=number(v);
        if(const char* v=std::getenv("EXPLODEV_THERMOHALINE_COEFF"))config.mix.thermohaline_coeff=number(v);
        config.cancelled=[](){return stopped();};

        const bool write_output=!std::getenv("EXPLODEV_WRITE_OUTPUT") || flag("EXPLODEV_WRITE_OUTPUT");
        config.collect_full_kipp=write_output;
        out=fs::u8path(argv[3]);
        if(write_output){
            if(!fs::create_directory(out))throw std::runtime_error("Output directory already exists");
            own_output=true;
        }
        star::Progress progress;
        if(env_alias("EXPLODEV_GUI_STREAM","POCKETSTAR_GUI_STREAM")){
            // Synchronous pipe writes provide bounded backpressure without dropping frames.
            progress=[](star::Result frame){
                std::cout<<"@model\n";
                for(const auto* field:{&frame.summary,&frame.history,&frame.profile,&frame.kipp,&frame.stop})std::cout<<*field<<"\n@end\n";
                std::cout.flush();
            };
        }

        std::ofstream kipp,history;
        if(write_output){
            kipp.exceptions(std::ios::badbit|std::ios::failbit);
            history.exceptions(std::ios::badbit|std::ios::failbit);
            kipp.open(out/"kipp.csv");history.open(out/"history.csv");
        }
        auto r=star::run(config,number(argv[2]),progress,write_output?&kipp:nullptr,write_output?&history:nullptr);
        if(write_output){
            history.close();kipp.close();
            save(out/"profile.csv",r.profile);
            save(out/"textsummary.txt",r.summary);
            save(out/"stop_reason.txt",r.stop+"\n");
            const auto diagnostics=star::eos_diagnostics();
            if(!diagnostics.empty())save(out/"eos_diagnostics.txt",star::table_memory_diagnostics()+diagnostics);
        }
        std::cout<<"Explodev v1.0 RC1A table mode\n"<<r.summary<<"\nstop = "<<r.stop<<'\n';
        return 0;
    } catch(const std::exception& e) {
        if(stopped()){
            try{
                if(own_output)
                    save(out/"stop_reason.txt","user stopped during initialization\n");
            }catch(...){}
            std::cerr<<"user stopped\n";
            return 0;
        }
        if(own_output){
            try{save(out/"stop_reason.txt",std::string(e.what())+"\n");}catch(const std::exception&){}
        }
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}

#ifdef _WIN32
int wmain(int argc,wchar_t** wide){
    std::vector<std::string> values;
    values.reserve(argc);
    for(int i=0;i<argc;++i){
        int size=WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,wide[i],-1,nullptr,0,nullptr,nullptr);
        if(size<=0){std::cerr<<"Invalid Windows command-line argument\n";return 1;}
        std::string v(static_cast<size_t>(size),'\0');
        if(!WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,wide[i],-1,v.data(),size,nullptr,nullptr))return 1;
        v.pop_back();values.push_back(std::move(v));
    }
    std::vector<char*> argv;for(auto& v:values)argv.push_back(v.data());argv.push_back(nullptr);
    return run_main(argc,argv.data());
}
#else
int main(int argc,char** argv){return run_main(argc,argv);}
#endif
