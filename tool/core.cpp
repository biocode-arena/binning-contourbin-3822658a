#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#include <omp.h>

static inline float distance(int i,int j,int d,int s,const float *x,const float *c,const float *v,
                             const double *length,const float *cx,const float *cc,const float *cv,
                             const double *clength,float df,float precision,float *compos=nullptr,float *cover=nullptr){
    float dc=0;
    const float *a=x+size_t(i)*d,*b=cx+size_t(j)*d;
    #pragma omp simd reduction(+:dc)
    for(int z=0;z<d;z++){float delta=a[z]-b[z];dc+=delta*delta;}
    dc /= df*(4.f/float(std::max(200.,length[i]))+1.f/50000.f+2.f/float(std::max(1000.,clength[j])));
    float q=0,weighted=0,wsum=precision;
    for(int z=0;z<s;z++){
        float delta=c[size_t(i)*s+z]-cc[size_t(j)*s+z];
        float w=1.f/(v[size_t(i)*s+z]+cv[size_t(j)*s+z]+.0009f);
        q+=w*delta*delta;weighted+=w*delta;wsum+=w;
    }
    q=std::max(0.f,q-weighted*weighted/wsum);
    if(compos)*compos=dc;
    if(cover)*cover=q;
    return dc+2.f*q/df;
}

extern "C" void assign_points(int n,int k,int d,int s,const float *x,const float *c,const float *v,
                              const double *length,const float *cx,const float *cc,const float *cv,
                              const double *clength,float df,float precision,int ncand,const int32_t *candidates,
                              int top,int32_t *ids,float *cost,float *composition,float *coverage,int threads){
    omp_set_num_threads(std::max(1,threads));
    #pragma omp parallel for schedule(dynamic,128)
    for(int i=0;i<n;i++){
        int32_t *oi=ids+size_t(i)*top;float *od=cost+size_t(i)*top;
        float *oc=composition+size_t(i)*top,*ov=coverage+size_t(i)*top;
        for(int z=0;z<top;z++){oi[z]=-1;od[z]=1e30f;oc[z]=ov[z]=1e30f;}
        int count=ncand?ncand:k;
        for(int p=0;p<count;p++){
            int j=ncand?candidates[size_t(i)*ncand+p]:p;
            if(j<0||j>=k)continue;
            float dc,q;
            float value=distance(i,j,d,s,x,c,v,length,cx,cc,cv,clength,df,precision,&dc,&q);
            if(value>=od[top-1])continue;
            bool duplicate=false;for(int z=0;z<top;z++)if(oi[z]==j){duplicate=true;break;}
            if(duplicate)continue;
            int z=top-1;
            while(z>0&&value<od[z-1]){od[z]=od[z-1];oi[z]=oi[z-1];oc[z]=oc[z-1];ov[z]=ov[z-1];z--;}
            od[z]=value;oi[z]=j;oc[z]=dc;ov[z]=q;
        }
    }
}

extern "C" int make_seeds(int n,int k,int d,int s,const float *x,const float *c,const float *v,
                          const double *length,float *cx,float *cc,float *cv,double *clength,
                          float df,float precision,float threshold,int max_new,int32_t *chosen){
    int added=0;
    for(int i=0;i<n&&added<max_new;i++){
        float best=1e30f;
        for(int j=0;j<k;j++){
            float value=distance(i,j,d,s,x,c,v,length,cx,cc,cv,clength,df,precision);
            best=std::min(best,value);if(best<threshold)break;
        }
        if(best>threshold){
            chosen[added++]=i;
            std::copy(x+size_t(i)*d,x+size_t(i+1)*d,cx+size_t(k)*d);
            std::copy(c+size_t(i)*s,c+size_t(i+1)*s,cc+size_t(k)*s);
            std::copy(v+size_t(i)*s,v+size_t(i+1)*s,cv+size_t(k)*s);
            clength[k]=length[i];k++;
        }
    }
    return added;
}
