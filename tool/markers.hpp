// Compact protein profile scanner. Original seeded local dynamic programming.
#pragma once
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace markers {
struct Profile {
    std::string id,name; int length; float threshold;
    std::vector<std::array<float,27>> rows;
};
struct Hit {int family,position;float score;};
static std::vector<Profile> profiles;
static std::vector<uint32_t> offsets,posts;
static int translation[64];
static constexpr int wordspace=3200000;
static constexpr float null_log[20]={-3.8754f,-6.3801f,-4.0038f,-3.9403f,-4.9968f,-3.4699f,-5.3740f,-4.7516f,-3.8628f,-3.8860f,-6.1265f,-4.1889f,-3.9492f,-4.5900f,-4.1810f,-3.4319f,-4.0038f,-4.3067f,-6.6130f,-5.2154f};

static void initialize(const std::string &path){
    std::ifstream in(path);int n=0;in>>n;
    if(!in||n<1||n>63)throw std::runtime_error("Invalid profile data");
    profiles.resize(n);
    std::vector<std::pair<uint32_t,uint32_t>> seeds;
    for(int f=0;f<n;f++){
        Profile &p=profiles[f];float ga;
        in>>p.id>>p.name>>p.length>>ga;
        p.threshold=std::max(40.f,ga+12.f);
        p.rows.resize(p.length+1);
        for(auto &r:p.rows)for(float &v:r){int x;in>>x;v=x/32.f;}
        for(int k=1;k+4<=p.length;k++){
            std::array<std::array<int,2>,5> best;
            for(int z=0;z<5;z++){
                std::array<int,20> aa;for(int a=0;a<20;a++)aa[a]=a;
                std::sort(aa.begin(),aa.end(),[&](int a,int b){return p.rows[k+z][a]+null_log[a]>p.rows[k+z][b]+null_log[b];});
                best[z][0]=aa[0];best[z][1]=aa[1];
            }
            std::vector<std::pair<float,uint32_t>> cand;
            for(int bits=0;bits<32;bits++){
                uint32_t word=0;float score=0,lp=0;
                for(int z=0;z<5;z++){
                    int a=best[z][(bits>>z)&1];word=word*20+a;
                    score+=p.rows[k+z][a];lp+=p.rows[k+z][a]+null_log[a];
                }
                if(score>=8.5f)cand.push_back({lp,word});
            }
            std::sort(cand.begin(),cand.end(),std::greater<std::pair<float,uint32_t>>());
            if(cand.size()>12)cand.resize(12);
            for(auto &c:cand)seeds.push_back({c.second,uint32_t((f<<16)|(k+4))});
        }
    }
    if(!in)throw std::runtime_error("Truncated profile data");
    std::sort(seeds.begin(),seeds.end());
    seeds.erase(std::unique(seeds.begin(),seeds.end()),seeds.end());
    offsets.assign(wordspace+1,0);posts.reserve(seeds.size());
    for(auto &s:seeds){offsets[s.first+1]++;posts.push_back(s.second);}
    for(int i=1;i<=wordspace;i++)offsets[i]+=offsets[i-1];
    // A,C,G,T codon order. UGA is translated as W for broad-code searches.
    const std::string code="KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF";
    const std::string alphabet="ACDEFGHIKLMNPQRSTVWY";
    for(int i=0;i<64;i++){size_t a=alphabet.find(code[i]);translation[i]=a==std::string::npos?-1:int(a);}
}

static float align(const Profile &p,const std::vector<int> &aa,int start,int end,int &endpoint){
    int m=p.length;
    std::vector<float> M(m+1,0),I(m+1,-1e6f),D(m+1,-1e6f),prev(m+1);
    std::vector<int> ms(m+1),is(m+1),ds(m+1),ps(m+1);
    float best=0;int bspan=0;
    for(int j=start;j<end;j++){
        prev=M;ps=ms;float oldI=I[0],oldD=D[0];
        M[0]=0;D[0]=-1e6f;
        int prev_is=0,prev_ds=0;
        for(int i=1;i<=m;i++){
            float iold=I[i],dold=D[i];int siold=is[i],sdold=ds[i];
            const auto &t=p.rows[i-1];
            float score=0;int s=i;
            float a=prev[i-1]+t[20];if(a>score){score=a;s=ps[i-1];}
            a=oldI+t[23];if(a>score){score=a;s=prev_is;}
            a=oldD+t[25];if(a>score){score=a;s=prev_ds;}
            M[i]=score+p.rows[i][aa[j]];ms[i]=s;
            a=prev[i]+p.rows[i][21];float b=I[i]+p.rows[i][24];
            if(a>=b){I[i]=a;is[i]=ps[i];}else{I[i]=b;}
            a=M[i-1]+t[22];b=D[i-1]+t[26];
            if(a>=b){D[i]=a;ds[i]=ms[i-1];}else{D[i]=b;ds[i]=ds[i-1];}
            if(M[i]>best){best=M[i];bspan=i-s+1;endpoint=j;}
            oldI=iold;oldD=dold;prev_is=siold;prev_ds=sdold;
        }
    }
    if(bspan<std::max(25,int(m*.45)))return 0;
    return best;
}

static void scan_orf(const std::vector<int> &aa,int dna_start,int strand,std::vector<Hit> &out){
    if(aa.size()<35)return;
    std::array<float,64> best{};std::array<int,64> qpos{},mpos{};
    uint32_t word=0;
    for(size_t j=0;j<aa.size();j++){
        word=(word%160000)*20+aa[j];if(j<4)continue;
        for(uint32_t z=offsets[word];z<offsets[word+1];z++){
            int f=posts[z]>>16,k=posts[z]&65535;
            const auto &p=profiles[f];float score=0,left=0,right=0;
            for(int x=0;x<45&&int(j)-x>=0&&k-x>=1;x++){
                score+=p.rows[k-x][aa[j-x]];left=std::max(left,score);
            }
            score=0;
            for(int x=1;x<45&&j+x<aa.size()&&k+x<=p.length;x++){
                score+=p.rows[k+x][aa[j+x]];right=std::max(right,score);
            }
            if(left+right>best[f]){best[f]=left+right;qpos[f]=j;mpos[f]=k;}
        }
    }
    for(size_t f=0;f<profiles.size();f++){
        if(best[f]<20)continue;
        const auto &p=profiles[f];int a=std::max(0,qpos[f]-mpos[f]-80),b=std::min(int(aa.size()),qpos[f]+p.length-mpos[f]+100),end=0;
        float score=align(p,aa,a,b,end);
        if(score>=p.threshold){
            int location=dna_start+3*end*strand;
            out.push_back({int(f),location,score});
        }
    }
}

static std::vector<Hit> scan(const std::string &s,const int *nuc){
    std::vector<Hit> out;std::vector<int> aa;aa.reserve(2048);
    for(int strand=0;strand<2;strand++)for(int frame=0;frame<3;frame++){
        aa.clear();int start=frame;
        for(int j=frame;j+2<int(s.size());j+=3){
            int codon=0;bool good=true;
            for(int k=0;k<3;k++){
                int c=nuc[(unsigned char)s[strand?s.size()-1-j-k:j+k]];
                if(c<0){good=false;break;}if(strand)c=3-c;codon=(codon<<2)|c;
            }
            int a=good?translation[codon]:-1;
            if(a<0){scan_orf(aa,strand?int(s.size())-1-start:start,strand?-1:1,out);aa.clear();start=j+3;}
            else aa.push_back(a);
        }
        scan_orf(aa,strand?int(s.size())-1-start:start,strand?-1:1,out);
    }
    // Two profile hits at the same family/location are a single marker.
    std::sort(out.begin(),out.end(),[](const Hit &a,const Hit &b){return a.family==b.family?a.position<b.position:a.family<b.family;});
    std::vector<Hit> unique;
    for(auto h:out){
        if(!unique.empty()&&unique.back().family==h.family&&std::abs(unique.back().position-h.position)<600){
            if(h.score>unique.back().score)unique.back()=h;
        }else unique.push_back(h);
    }
    return unique;
}
}
