#include "tables.hpp"
#include "star.hpp"
#include "physics.hpp"
#include <jni.h>
#include <stdexcept>
#include <atomic>

namespace {
// One Activity can be recreated while a native run is still stopping.
std::atomic<jlong> active_run{0};
std::atomic<jlong> next_run{1};
struct ReleaseTables {
    ~ReleaseTables(){
        star::unload_tables();
        active_run.store(0,std::memory_order_release);
    }
};

jobjectArray encode(JNIEnv* env,const star::Result& r){
    auto type=env->FindClass("java/lang/String");
    if(!type)return nullptr;
    auto out=env->NewObjectArray(5,type,nullptr);
    env->DeleteLocalRef(type);
    if(!out)return nullptr;
    const std::string* fields[]={&r.summary,&r.history,&r.profile,&r.kipp,&r.stop};
    for(int i=0;i<5;i++){
        auto v=env->NewStringUTF(fields[i]->c_str());
        if(!v)return nullptr;
        env->SetObjectArrayElement(out,i,v);
        env->DeleteLocalRef(v);
        if(env->ExceptionCheck())return nullptr;
    }
    return out;
}
}

extern "C" JNIEXPORT jlong JNICALL
Java_org_example_stellar4_MainActivity_beginSimulation(JNIEnv*,jobject){
    const jlong token=next_run.fetch_add(1,std::memory_order_relaxed);
    jlong idle=0;
    return active_run.compare_exchange_strong(idle,token,std::memory_order_acq_rel)?token:0;
}

extern "C" JNIEXPORT void JNICALL
Java_org_example_stellar4_MainActivity_requestStop(JNIEnv*,jobject,jlong token){
    if(token>0)active_run.compare_exchange_strong(token,-token,std::memory_order_relaxed);
}

extern "C" JNIEXPORT jobjectArray JNICALL
Java_org_example_stellar4_MainActivity_simulate(JNIEnv* env,jobject self,jdouble m,jdouble age,
        jstring pack,jdouble z,jdouble rotation,jdouble alpha,jdouble delta,jdouble maxDt,
        jdouble safety,jdouble growth,jdouble centralTemperature,jstring opacityFamily,
        jboolean thermohaline,jboolean premix,jdouble alphaSemi,jdouble thermoCoeff,
        jint mode,jint hydro_mode,jlong physical_ram,jlong available_ram,jlong token,jstring customCommand,jstring loadModel,jstring saveModel,jboolean collectFullKipp,jint plotExportStride){
    const auto run=active_run.load(std::memory_order_acquire);
    if(token<=0||(run!=token&&run!=-token))return nullptr;
    try{
        ReleaseTables release_tables;
        star::ConsoleSettings tuning;
        if(customCommand){
            const char* chars=env->GetStringUTFChars(customCommand,nullptr);
            if(!chars)return nullptr;
            std::string command(chars);env->ReleaseStringUTFChars(customCommand,chars);
            if(!command.empty())tuning=star::parse_console(command);
        }
        const char* utf=env->GetStringUTFChars(pack,nullptr);
        if(!utf)return nullptr;
        std::string path(utf);
        env->ReleaseStringUTFChars(pack,utf);
        auto type=env->GetObjectClass(self);
        const auto init=env->GetMethodID(type,"onInitialization","(Ljava/lang/String;)V");
        if(!init)return nullptr;
        const auto method=env->GetMethodID(type,"onModel","([Ljava/lang/String;)V");
        if(!method)return nullptr;

        star::TableOptions options;
        options.mode=star::performance_mode(mode);
        options.constrained_device=true;
        if(physical_ram>0)options.physical_ram=static_cast<std::uint64_t>(physical_ram);
        if(available_ram>0)options.available_ram=static_cast<std::uint64_t>(available_ram);
        options.cancelled=[token](){return active_run.load(std::memory_order_relaxed)==-token;};
        options.progress=[&](const star::TableProgress& progress){
            const auto line=star::table_progress_line(progress);
            const auto text=env->NewStringUTF(line.c_str());
            if(text){env->CallVoidMethod(self,init,text);env->DeleteLocalRef(text);}
            if(env->ExceptionCheck())throw std::runtime_error("initialization update failed");
        };
        star::load_tables(path,{},options);
        if(opacityFamily){
            const char* selected=env->GetStringUTFChars(opacityFamily,nullptr);
            if(!selected)throw std::runtime_error("Opacity selection unavailable");
            std::string family(selected);
            env->ReleaseStringUTFChars(opacityFamily,selected);
            if(family=="A09")star::set_opacity_family(1);
            else if(family=="MB22")star::set_opacity_family(0);
            else throw std::invalid_argument("Opacity family must be MB22 or A09");
        }
        auto preview=[&](const star::Result& r){
            auto out=encode(env,r);
            if(out){env->CallVoidMethod(self,method,out);env->DeleteLocalRef(out);}
            if(env->ExceptionCheck())throw std::runtime_error("plot update failed");
        };

        auto get_string=[&](jstring value){if(!value)return std::string{};const char* chars=env->GetStringUTFChars(value,nullptr);if(!chars)throw std::runtime_error("Cannot access model path");std::string result(chars);env->ReleaseStringUTFChars(value,chars);return result;};
        star::Config config;
        config.load_model=get_string(loadModel);config.save_model=get_string(saveModel);config.checkpoint_pack=path;config.checkpoint_opacity=get_string(opacityFamily)=="A09"?1:0;
        config.console=tuning;
        config.collect_full_kipp=collectFullKipp;
        // Retain the JNI argument for ABI compatibility; it no longer filters plot delivery.
        (void)plotExportStride;
        config.mass=m;config.z=z;config.rotation=rotation;config.alpha=alpha;
        config.mesh_delta_coeff=delta;config.max_dt=maxDt;
        config.step_safety=safety;config.max_growth=growth;
        config.central_temperature=centralTemperature;
        config.solver.hydro_mode=hydro_mode;
        config.mix.thermohaline=thermohaline;config.mix.do_conv_premix=premix;
        config.mix.alpha_semiconvection=alphaSemi;config.mix.thermohaline_coeff=thermoCoeff;
        config.cancelled=[token](){return active_run.load(std::memory_order_relaxed)==-token;};
        auto result=star::run(config,age,preview);
        const auto diagnostics=star::eos_diagnostics();
        if(!diagnostics.empty())result.summary+="\n"+star::table_memory_diagnostics()+diagnostics;
        return encode(env,result);
    }catch(const std::exception& e){
        if(!env->ExceptionCheck())
            env->ThrowNew(env->FindClass("java/lang/IllegalArgumentException"),e.what());
        return nullptr;
    }
}

extern "C" JNIEXPORT jstring JNICALL
Java_org_example_stellar4_MainActivity_consoleCommand(JNIEnv* env,jobject,jstring input){
    try{
        if(!input)throw std::invalid_argument("Missing command");
        const char* utf=env->GetStringUTFChars(input,nullptr);
        if(!utf)return nullptr;
        std::string command(utf);env->ReleaseStringUTFChars(input,utf);
        const auto result=(command=="help")?star::console_help():star::describe_console(star::parse_console(command));
        return env->NewStringUTF(result.c_str());
    }catch(const std::exception& e){
        if(!env->ExceptionCheck())env->ThrowNew(env->FindClass("java/lang/IllegalArgumentException"),e.what());
        return nullptr;
    }
}

extern "C" JNIEXPORT jstring JNICALL
Java_org_example_stellar4_MainActivity_editConsole(JNIEnv* env,jobject,jstring previous,jstring input){
    try{
        auto read=[&](jstring value){
            if(!value)throw std::invalid_argument("Missing console input");
            const char* p=env->GetStringUTFChars(value,nullptr);
            if(!p)throw std::runtime_error("Cannot read console input");
            std::string result(p);env->ReleaseStringUTFChars(value,p);return result;
        };
        auto result=star::serialize_console(star::parse_console(read(input),star::parse_console(read(previous))));
        return env->NewStringUTF(result.c_str());
    }catch(const std::exception& e){
        if(!env->ExceptionCheck())env->ThrowNew(env->FindClass("java/lang/IllegalArgumentException"),e.what());
        return nullptr;
    }
}

extern "C" JNIEXPORT jobjectArray JNICALL
Java_org_example_stellar4_MainActivity_inspectModel(JNIEnv* env,jobject,jstring path){
    try{if(!path)throw std::invalid_argument("Missing model path");const char* p=env->GetStringUTFChars(path,nullptr);if(!p)return nullptr;std::string file(p);env->ReleaseStringUTFChars(path,p);return encode(env,star::inspect_model(file));}
    catch(const std::exception& e){if(!env->ExceptionCheck())env->ThrowNew(env->FindClass("java/lang/IllegalArgumentException"),e.what());return nullptr;}
}
