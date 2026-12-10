#include "windows_arch.hpp"
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>

namespace explodev {
bool check_windows_host(){
#if defined(_M_X64) || defined(__x86_64__)
    using Detect=BOOL (WINAPI*)(HANDLE,USHORT*,USHORT*);
    const auto kernel=GetModuleHandleW(L"kernel32.dll");
    const auto detect=reinterpret_cast<Detect>(GetProcAddress(kernel,"IsWow64Process2"));
    USHORT process=IMAGE_FILE_MACHINE_UNKNOWN,native=IMAGE_FILE_MACHINE_UNKNOWN;
    if(!detect||!detect(GetCurrentProcess(),&process,&native))
        native=IMAGE_FILE_MACHINE_UNKNOWN;

    if(native==IMAGE_FILE_MACHINE_UNKNOWN){
        // The kernel architecture also distinguishes native execution from
        // user-mode emulation on Windows 11.
        using Attributes=HRESULT (WINAPI*)(USHORT,DWORD*);
        const auto attributes=reinterpret_cast<Attributes>(GetProcAddress(kernel,"GetMachineTypeAttributes"));
        constexpr DWORD kernel_enabled=0x2;
        DWORD flags=0;
        if(attributes&&attributes(IMAGE_FILE_MACHINE_ARM64,&flags)==S_OK&&(flags&kernel_enabled))
            native=IMAGE_FILE_MACHINE_ARM64;
        else if(attributes&&attributes(IMAGE_FILE_MACHINE_AMD64,&flags)==S_OK&&(flags&kernel_enabled))
            native=IMAGE_FILE_MACHINE_AMD64;
    }
    if(native==IMAGE_FILE_MACHINE_AMD64)return true;
    if(native==IMAGE_FILE_MACHINE_ARM64){
        MessageBoxW(nullptr,
            L"不支持在 Windows on ARM 上仿真运行 x64 版本。\n\n"
            L"为保证恒星演化计算效率，请使用原生 AArch64 版本：\n\n"
            L"Explodev_AArch64.exe",
            L"Explodev x64 — Unsupported Architecture",MB_OK|MB_ICONERROR|MB_SETFOREGROUND);
        return false;
    }
    // GetNativeSystemInfo can report AMD64 from an emulated x64 process.
    // The legacy fallback is for systems predating the queried API and
    // x64-on-ARM emulation. Check the OS build through a function exported
    // by ntdll to avoid manifest-dependent version results.
    if(!detect){
        using ReadVersion=LONG (WINAPI*)(OSVERSIONINFOW*);
        const auto version=reinterpret_cast<ReadVersion>(
            GetProcAddress(GetModuleHandleW(L"ntdll.dll"),"RtlGetVersion"));
        OSVERSIONINFOW os{};
        os.dwOSVersionInfoSize=sizeof(os);
        SYSTEM_INFO info{};
        BOOL wow=TRUE;
        GetNativeSystemInfo(&info);
        if(version&&version(&os)==0&&os.dwMajorVersion>=6&&
           (os.dwMajorVersion<10||(os.dwMajorVersion==10&&os.dwBuildNumber<20000))&&
           info.wProcessorArchitecture==PROCESSOR_ARCHITECTURE_AMD64&&
           IsWow64Process(GetCurrentProcess(),&wow)&&!wow)return true;
    }
    MessageBoxW(nullptr,
        L"无法确认 Windows 宿主架构。请在原生 x64 Windows 上运行此版本，"
        L"或在 Windows on ARM 上使用 Explodev_AArch64.exe。",
        L"Explodev x64 — Unsupported Architecture",MB_OK|MB_ICONERROR|MB_SETFOREGROUND);
    return false;
#else
    return true;
#endif
}
}
