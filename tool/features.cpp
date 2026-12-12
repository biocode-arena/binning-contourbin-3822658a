#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>
#include "markers.hpp"

static int code[256], canon[256];
static void initialize() {
    std::fill(code,code+256,-1);
    code['A']=code['a']=0; code['C']=code['c']=1;
    code['G']=code['g']=2; code['T']=code['t']=3;
    int n=0;
    for(int x=0;x<256;x++) {
        int y=0,z=x;
        for(int k=0;k<4;k++){y=(y<<2)|(3-(z&3));z>>=2;}
        if(x<=y) {canon[x]=canon[y]=n++;}
    }
}
static std::array<float,408> count(const std::string &s) {
    std::array<float,408> f{};
    std::array<uint32_t,408> counts{};
    int word=0; size_t valid=0; uint64_t totals[3]={0,0,0};
    const size_t middle=s.size()/2;
    for(size_t i=0;i<s.size();i++) {
        int c=code[(unsigned char)s[i]];
        if(c<0){valid=0;word=0;continue;}
        word=((word<<2)|c)&255;valid++;
        if(valid>=4){
            int k=canon[word];counts[k]++;totals[0]++;
            if(i<middle){counts[136+k]++;totals[1]++;}
            else if(i>=middle+3){counts[272+k]++;totals[2]++;}
        }
    }
    for(int block=0;block<3;block++)for(int j=0;j<136;j++){
        f[block*136+j]=totals[block]?float(double(counts[block*136+j])/totals[block]):0;
    }
    return f;
}
struct Record {std::string name,seq;};
static std::string revcomp(std::string s){
    std::reverse(s.begin(),s.end());
    for(char &c:s){int x=code[(unsigned char)c];c=x<0?'N':"TGCA"[x];}
    return s;
}
static void overlaps(const std::vector<std::string> &ends,const std::string &path){
    constexpr uint64_t mask=(1ULL<<62)-1;
    std::unordered_map<uint64_t,std::vector<int>> terminal;
    terminal.reserve(ends.size()*2);
    for(size_t i=0;i<ends.size();i++){
        if(ends[i].size()<31)continue;
        uint64_t k=0;bool good=true;
        for(int j=0;j<31;j++){int c=code[(unsigned char)ends[i][j]];if(c<0){good=false;break;}k=(k<<2)|c;}
        if(good){auto &a=terminal[k];if(a.size()<33)a.push_back(i);}
    }
    std::vector<std::vector<std::pair<int,int>>> found(ends.size());
    #pragma omp parallel for schedule(dynamic,32)
    for(size_t j=0;j<ends.size();j++){
        const auto &s=ends[j];uint64_t word=0;int valid=0;
        for(size_t p=0;p<s.size();p++){
            int c=code[(unsigned char)s[p]];
            if(c<0){word=0;valid=0;continue;}
            word=((word>>2)|(uint64_t(3-c)<<60))&mask;valid++;
            if(valid<31||p<50)continue;
            auto it=terminal.find(word);if(it==terminal.end()||it->second.size()>32)continue;
            for(int i:it->second){
                if(size_t(i/2)>=j/2||ends[i].size()<=p)continue;
                const auto &t=ends[i];bool match=true;
                for(size_t k=31;k<=p;k++){
                    int a=code[(unsigned char)t[k]],b=code[(unsigned char)s[p-k]];
                    if(a<0||b<0||a+b!=3){match=false;break;}
                }
                if(match)found[j].push_back({i/2,int(p+1)});
            }
        }
        auto &a=found[j];std::sort(a.begin(),a.end());
        size_t written=0;
        for(size_t p=0;p<a.size();p++){
            if(!written||a[p].first!=a[written-1].first)a[written++]=a[p];
            else a[written-1].second=std::max(a[written-1].second,a[p].second);
        }
        a.resize(written);
        if(a.capacity()>2*written)std::vector<std::pair<int,int>>(a).swap(a);
    }
    std::ofstream out(path);
    for(size_t j=0;j<ends.size();j++)for(auto &a:found[j])out<<a.first<<'\t'<<j/2<<'\t'<<a.second<<'\n';
}
int main(int argc,char **argv) {
    if(argc!=5&&argc!=6&&argc!=8){std::cerr<<"features fasta names matrix threads [edges [profiles markers]]\n";return 2;}
    initialize();omp_set_num_threads(std::max(1,atoi(argv[4])));
    std::ifstream in(argv[1]);std::ofstream names(argv[2]);
    std::ofstream out(argv[3],std::ios::binary);
    std::ofstream marker_out;
    if(argc==8){markers::initialize(argv[6]);marker_out.open(argv[7]);}
    if(!in||!names||!out){std::cerr<<"Cannot open feature files\n";return 1;}
    std::vector<Record> batch;
    std::vector<std::string> ends;
    size_t bytes=0,total=0;
    auto flush=[&](){
        size_t n=batch.size();std::vector<float> data(n*408);
        std::vector<std::vector<markers::Hit>> hits(n);
        #pragma omp parallel for schedule(dynamic,4)
        for(size_t i=0;i<n;i++){
            auto &s=batch[i].seq;
            auto a=count(s);
            std::copy(a.begin(),a.end(),data.begin()+i*408);
            if(argc==8)hits[i]=markers::scan(s,code);
        }
        for(auto &r:batch){
            names<<r.name<<'\t'<<r.seq.size()<<'\n';
            if(argc>=6){
                size_t m=std::min(size_t(400),r.seq.size());
                std::string a=r.seq.substr(0,m),b=revcomp(r.seq.substr(r.seq.size()-m));
                for(char &c:a){int x=code[(unsigned char)c];c=x<0?'N':"ACGT"[x];}
                ends.push_back(std::move(a));ends.push_back(std::move(b));
            }
        }
        if(argc==8)for(size_t i=0;i<n;i++)for(auto &h:hits[i])marker_out<<total+i<<'\t'<<h.family<<'\t'<<h.position<<'\t'<<h.score<<'\n';
        out.write(reinterpret_cast<char*>(data.data()),data.size()*sizeof(float));
        total+=n;batch.clear();bytes=0;
    };
    std::string line;Record r;
    while(std::getline(in,line)){
        if(line.empty())continue;
        if(line[0]=='>'){
            if(!r.name.empty()){
                bytes+=r.seq.size();batch.push_back(std::move(r));r=Record{};
                if(bytes>32000000)flush();
            }
            r.name=line.substr(1,line.find_first_of(" \t\r",1)-1);
        }else{
            if(!line.empty()&&line.back()=='\r')line.pop_back();
            r.seq+=line;
        }
    }
    if(!r.name.empty())batch.push_back(std::move(r));
    if(!batch.empty())flush();
    if(argc>=6)overlaps(ends,argv[5]);
    std::cerr<<"ContourBin: extracted "<<total<<" contigs\n";
    return 0;
}
