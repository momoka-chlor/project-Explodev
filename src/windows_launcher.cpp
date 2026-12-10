#include "windows_arch.hpp"
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <bcrypt.h>
#include "desktop_instance.hpp"
#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <string>
#include <string_view>

#if defined(_M_ARM64) || defined(__aarch64__)
constexpr auto architecture=L"AArch64";
#elif defined(_M_X64) || defined(__x86_64__)
constexpr auto architecture=L"x64";
#else
#error Unsupported Windows target
#endif

namespace {
std::string sha256(const std::filesystem::path& path){
    std::ifstream input(path,std::ios::binary);
    if(!input)return {};
    struct Hash {
        BCRYPT_ALG_HANDLE algorithm=nullptr;
        BCRYPT_HASH_HANDLE state=nullptr;
        ~Hash(){
            if(state) BCryptDestroyHash(state);
            if(algorithm) BCryptCloseAlgorithmProvider(algorithm,0);
        }
    } hash;
    if(BCryptOpenAlgorithmProvider(&hash.algorithm,BCRYPT_SHA256_ALGORITHM,nullptr,0)!=0||
       BCryptCreateHash(hash.algorithm,&hash.state,nullptr,0,nullptr,0,0)!=0)return {};
    std::array<unsigned char,65536> bytes{};
    for(;;){
        input.read(reinterpret_cast<char*>(bytes.data()),bytes.size());
        const auto size=input.gcount();
        if(size&&BCryptHashData(hash.state,bytes.data(),static_cast<ULONG>(size),0)!=0)return {};
        if(input.eof()&&!input.bad())break;
        if(!input)return {};
    }
    std::array<unsigned char,32> digest{};
    if(BCryptFinishHash(hash.state,digest.data(),static_cast<ULONG>(digest.size()),0)!=0)return {};
    constexpr std::string_view hex="0123456789abcdef";
    std::string result;
    for(const auto byte:digest){
        result+=hex[byte>>4];
        result+=hex[byte&15];
    }
    return result;
}

// Check the bootstrap files before loading executables or classes from them.
std::wstring verify_bootstrap(const std::filesystem::path& root,
                             const std::filesystem::path& manifest){
    const auto runtime=std::filesystem::path(L"runtime")/architecture;
    const std::array<std::filesystem::path,4> bootstrap{
        "Explodev-GUI.jar",runtime/L"bin"/L"javaw.exe",
        runtime/L"bin"/L"server"/L"jvm.dll",runtime/L"lib"/L"modules"
    };
    std::array<std::string,bootstrap.size()> expected{};
    std::ifstream input(manifest);
    if(!input)return manifest.filename().wstring();
    std::string line;
    while(std::getline(input,line)){
        if(line.size()<67||line.compare(64,2,"  ")!=0)continue;
        const std::string_view relative(line.data()+66,line.size()-66);
        for(std::size_t i=0;i<bootstrap.size();++i){
            if(relative!=bootstrap[i].generic_string())continue;
            if(!expected[i].empty())return bootstrap[i].wstring();
            expected[i]=line.substr(0,64);
            std::transform(expected[i].begin(),expected[i].end(),expected[i].begin(),
                [](char c){return c>='A'&&c<='F'?char(c-'A'+'a'):c;});
        }
    }
    for(std::size_t i=0;i<bootstrap.size();++i)
        if(expected[i].empty()||sha256(root/bootstrap[i])!=expected[i])return bootstrap[i].wstring();
    return {};
}
}

int WINAPI wWinMain(HINSTANCE,HINSTANCE,PWSTR,int){
    if(!explodev::check_windows_host())return 1;
    // Probe before launching Java. The frontend holds the authoritative lock
    // itself, so concurrent launchers cannot race into two running windows.
    const DWORD profile_size=GetEnvironmentVariableW(L"USERPROFILE",nullptr,0);
    if(profile_size>0){
        std::wstring profile(profile_size,L'\0');
        const DWORD n=GetEnvironmentVariableW(L"USERPROFILE",profile.data(),profile_size);
        if(n&&n<profile_size){
            profile.resize(n);
            try{
                explodev::DesktopInstance guard;
                if(!guard.acquire(profile)){
                    MessageBoxW(nullptr,L"Explodev 桌面端已在运行。",L"Explodev",MB_OK|MB_ICONINFORMATION);
                    return 0;
                }
            }catch(const std::exception&){
                // Java's verified user-home path supplies the authoritative check.
            }
        }
    }
    constexpr DWORD path_capacity=32768;
    std::wstring module(path_capacity,L'\0');
    const DWORD length=GetModuleFileNameW(nullptr,module.data(),path_capacity);
    if(!length||length>=path_capacity)return 1;
    module.resize(length);
    const auto root=std::filesystem::path(module).parent_path();
    const auto manifest=root/(std::wstring(L"integrity-")+architecture+L".sha256");
    const auto failed=verify_bootstrap(root,manifest);
    if(!failed.empty()){
        const auto message=std::wstring(L"发行文件缺失或校验失败：")+failed+L"\n请重新构建或解压完整发行包。";
        MessageBoxW(nullptr,message.c_str(),L"Explodev — 完整性校验",MB_OK|MB_ICONERROR);
        return 1;
    }
    const auto java=root/L"runtime"/architecture/L"bin"/L"javaw.exe";
    const auto jar=root/L"Explodev-GUI.jar";
    std::wstring command=L"\""+java.wstring()+L"\" -Dfile.encoding=UTF-8 -Dexplodev.arch="+
        architecture+L" -Dexplodev.unifiedLayout=true -jar \""+jar.wstring()+L"\"";
    STARTUPINFOW startup{};
    startup.cb=sizeof(startup);
    PROCESS_INFORMATION child{};
    if(!CreateProcessW(java.c_str(),command.data(),nullptr,nullptr,FALSE,0,nullptr,
                       root.c_str(),&startup,&child)){
        const auto message=L"无法启动 Java 前端。请检查发行目录中的 runtime 与 Explodev-GUI.jar。\n"
                           L"Windows 错误："+std::to_wstring(GetLastError());
        const auto title=std::wstring(L"Explodev ")+architecture;
        MessageBoxW(nullptr,message.c_str(),title.c_str(),MB_OK|MB_ICONERROR);
        return 1;
    }
    CloseHandle(child.hThread);
    CloseHandle(child.hProcess);
    return 0;
}
