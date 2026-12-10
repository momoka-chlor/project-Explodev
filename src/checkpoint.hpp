#pragma once
#include <array>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <type_traits>
#include <cmath>
namespace star::checkpoint {
constexpr std::size_t limit=128u*1024u*1024u;
inline void require(bool b,const char* message="Invalid or truncated EXMODEL file"){if(!b)throw std::runtime_error(message);}
inline uint64_t hash(const char* p,size_t n,uint64_t h=14695981039346656037ull){for(size_t i=0;i<n;++i){h^=static_cast<unsigned char>(p[i]);h*=1099511628211ull;}return h;}
inline uint64_t fingerprint(const std::string& path){require(!path.empty(),"Checkpoint requires a physical table pack path");std::ifstream f(std::filesystem::u8path(path),std::ios::binary);require(bool(f),"Cannot read physical table pack");std::array<char,65536> buf{};uint64_t h=14695981039346656037ull;while(f){f.read(buf.data(),buf.size());h=hash(buf.data(),static_cast<size_t>(f.gcount()),h);}require(f.eof(),"Physical table fingerprint failed");return h;}
struct Codec {
    std::string data;size_t pos=0;bool reading=false;
    Codec()=default;explicit Codec(std::string s):data(std::move(s)),reading(true){}
    void bytes(char* p,size_t n){if(reading){require(n<=data.size()-pos);std::memcpy(p,data.data()+pos,n);pos+=n;}else{require(n<=limit-data.size(),"Checkpoint too large");data.append(p,n);}}
    void value(uint64_t& v){char b[8]{};if(!reading)for(int i=0;i<8;++i)b[i]=static_cast<char>(v>>(8*i));bytes(b,8);if(reading){v=0;for(int i=0;i<8;++i)v|=uint64_t(static_cast<unsigned char>(b[i]))<<(8*i);}}
    void value(double& v){static_assert(sizeof(double)==8&&std::numeric_limits<double>::is_iec559);uint64_t u=0;if(!reading)std::memcpy(&u,&v,8);value(u);if(reading)std::memcpy(&v,&u,8);}
    void value(int& v){uint64_t u=reading?0:static_cast<uint64_t>(static_cast<int64_t>(v));value(u);if(reading){require(u<=uint64_t(INT32_MAX)||u>=UINT64_MAX-uint64_t(INT32_MAX));v=u<=uint64_t(INT32_MAX)?static_cast<int>(u):-1-static_cast<int>(UINT64_MAX-u);}}
    void value(bool& v){uint64_t u=v?1:0;value(u);require(u<=1);v=u!=0;}
    void value(std::string& s){uint64_t n=s.size();value(n);require(n<=limit);if(reading){require(n<=data.size()-pos);s.resize(static_cast<size_t>(n));}bytes(s.data(),static_cast<size_t>(n));}
    template<class T,size_t N> void value(std::array<T,N>& a){for(auto& x:a)value(x);}
    template<class T> void value(std::vector<T>& a){uint64_t n=a.size();value(n);require(n<=12000);if(reading)a.resize(static_cast<size_t>(n));for(auto& x:a)value(x);}
    template<class... T> void operator()(T&... x){(value(x),...);}
};
inline Codec read(const std::string& path){std::ifstream f(std::filesystem::u8path(path),std::ios::binary|std::ios::ate);require(bool(f),"Cannot open EXMODEL");auto size=f.tellg();require(size>=24&&size<=std::streamoff(limit+24));f.seekg(0);std::string header(24,'\0');f.read(header.data(),24);require(header.substr(0,8)=="EXMODEL1","Unsupported EXMODEL version");Codec h(header.substr(8));uint64_t n=0,expected=0;h(n,expected);require(n==uint64_t(size)-24);std::string payload(static_cast<size_t>(n),'\0');f.read(payload.data(),static_cast<std::streamsize>(n));require(bool(f)&&hash(payload.data(),payload.size())==expected,"EXMODEL checksum mismatch");return Codec(std::move(payload));}
void replace_file(const std::filesystem::path& source,const std::filesystem::path& destination);
inline void write(const std::string& path,const Codec& c){auto dest=std::filesystem::u8path(path),tmp=dest;tmp+=".tmp";Codec h;uint64_t n=c.data.size(),sum=hash(c.data.data(),c.data.size());h(n,sum);try{std::ofstream f(tmp,std::ios::binary|std::ios::trunc);f.exceptions(std::ios::badbit|std::ios::failbit);f.write("EXMODEL1",8);f.write(h.data.data(),16);f.write(c.data.data(),c.data.size());f.close();
replace_file(tmp,dest);
}catch(...){std::error_code ec;std::filesystem::remove(tmp,ec);throw;}}
}
