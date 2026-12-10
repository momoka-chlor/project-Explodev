#pragma once
#include <filesystem>
#include <system_error>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <cerrno>
#include <fcntl.h>
#include <unistd.h>
#endif

namespace explodev {

// Keep the file itself in place. The OS drops the byte-range lock on process
// exit, including a crash, and Java FileChannel uses the same lock protocol.
class DesktopInstance {
public:
    DesktopInstance()=default;
    DesktopInstance(const DesktopInstance&)=delete;
    DesktopInstance& operator=(const DesktopInstance&)=delete;
    ~DesktopInstance(){
#if defined(_WIN32)
        if(file_!=INVALID_HANDLE_VALUE)CloseHandle(file_);
#else
        if(file_!=-1)close(file_);
#endif
    }

    bool acquire(const std::filesystem::path& home){
        const auto dir=home/".explodev";
        std::filesystem::create_directories(dir);
        const auto path=dir/"desktop.lock";
#if defined(_WIN32)
        file_=CreateFileW(path.c_str(),GENERIC_WRITE,
                         FILE_SHARE_READ|FILE_SHARE_WRITE|FILE_SHARE_DELETE,
                         nullptr,OPEN_ALWAYS,FILE_ATTRIBUTE_NORMAL,nullptr);
        if(file_==INVALID_HANDLE_VALUE)
            throw std::system_error(GetLastError(),std::system_category());
        OVERLAPPED offset{};
        if(LockFileEx(file_,LOCKFILE_EXCLUSIVE_LOCK|LOCKFILE_FAIL_IMMEDIATELY,0,1,0,&offset))
            return true;
        const auto error=GetLastError();
        if(error==ERROR_LOCK_VIOLATION)return false;
        throw std::system_error(error,std::system_category());
#else
        file_=open(path.c_str(),O_CREAT|O_WRONLY|O_CLOEXEC,0600);
        if(file_==-1)throw std::system_error(errno,std::generic_category());
        struct flock lock{};
        lock.l_type=F_WRLCK;
        lock.l_whence=SEEK_SET;
        lock.l_len=1;
        if(fcntl(file_,F_SETLK,&lock)==0)return true;
        const auto error=errno;
        if(error==EACCES||error==EAGAIN)return false;
        throw std::system_error(error,std::generic_category());
#endif
    }
private:
#if defined(_WIN32)
    HANDLE file_=INVALID_HANDLE_VALUE;
#else
    int file_=-1;
#endif
};

}
