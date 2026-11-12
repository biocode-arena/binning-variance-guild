// Original clustering kernels. No third-party clustering implementation.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>
#include <omp.h>

static inline double covdist(const float* x,const float* noise,const float* center,int s,double vp,double va,double& determinant,bool calc_det=true) {
    double aa=0,bb=0,cc=1.0/std::max(va,1e-9);determinant=0;
    for(int j=0;j<s;j++) {double v=noise[j]+vp;double d=x[j]-center[j];double iv=1.0/v;aa+=d*d*iv;bb+=d*iv;cc+=iv;if(calc_det) determinant+=std::log(v);}
    if(calc_det) determinant+=std::log(va*cc);
    return std::max(0.0,aa-bb*bb/cc);
}
static inline double sqdist(const float* a,const float* b,int d) {
    double v=0;
    #pragma omp simd reduction(+:v)
    for(int j=0;j<d;j++) {double z=a[j]-b[j];v+=z*z;}
    return v;
}
extern "C" {
// Ordered online microclusters. Only the reliable contigs supplied in order are used.
int seed_clusters_v2(int n,int s,int d,int ns,const int32_t* order,const float* length,const float* x,const float* noise,const float* y,
                  float* cx,float* cy,float* mass,int32_t* labels,int cap,double threshold,int threads,int existing) {
    omp_set_num_threads(threads);
    int k=existing;
    std::vector<double> cmass(cap,0), cn(cap,0);
    for(int a=0;a<k;a++) {cmass[a]=std::max(1.0f,mass[a]);cn[a]=1;}
    for(int u=0;u<ns;u++) {
        int i=order[u]; const float* xi=x+i*s;const float* yi=y+i*d;const float* ni=noise+i*s;
        int best=-1; double bs=threshold, ignored;
        for(int a=0;a<k;a++) {
            double cd=covdist(xi,ni,cx+a*s,s,.025*.025,.12*.12,ignored,false);
            if(cd>bs) continue;
            double tv=.045*.045+34.0/std::max(500.0f,length[i])+34.0/std::max(2000.0,cmass[a]);
            double v=cd+4.0*sqdist(yi,cy+a*d,d)/tv;
            if(v<bs){bs=v;best=a;}
        }
        double w=std::min(200000.0f,length[i]);
        if(best<0) {
            if(k>=cap){labels[i]=-1;continue;}
            best=k++;std::copy(xi,xi+s,cx+best*s);std::copy(yi,yi+d,cy+best*d);cmass[best]=w;cn[best]=1;
        } else {
            double eta=w/(cmass[best]+w);
            for(int j=0;j<s;j++) cx[best*s+j]+=eta*(xi[j]-cx[best*s+j]);
            for(int j=0;j<d;j++) cy[best*d+j]+=eta*(yi[j]-cy[best*d+j]);
            cmass[best]+=w;cn[best]++;
        }
        mass[best]+=length[i];labels[i]=best;
    }
    return k;
}
int seed_clusters(int n,int s,int d,int ns,const int32_t* order,const float* length,const float* x,const float* noise,const float* y,
                  float* cx,float* cy,float* mass,int32_t* labels,int cap,double threshold,int threads) {
    return seed_clusters_v2(n,s,d,ns,order,length,x,noise,y,cx,cy,mass,labels,cap,threshold,threads,0);
}
// Gaussian differential coverage with an integrated contig-wide depth shift.
// Composition uses a length-dependent radial likelihood in Hellinger coordinates.
void assign_clusters(int n,int s,int d,int k,const float* length,const float* x,const float* noise,const float* y,
                     const float* cx,const float* cy,const float* vp,const float* va,const float* vt,const float* prior,
                     int32_t* labels,float* bestscore,float* secondscore,float* rawscore,int threads,double compdim,double noise_scale,int satellite) {
    omp_set_num_threads(threads);
    double minvp=1e100,minva=1e100,minvt=1e100,minprior=1e100;
    for(int a=0;a<k;a++) {minvp=std::min(minvp,double(vp[a]));minva=std::min(minva,double(va[a]));minvt=std::min(minvt,double(vt[a]));minprior=std::min(minprior,double(prior[a]));}
    #pragma omp parallel for schedule(dynamic,64)
    for(int i=0;i<n;i++) {
        const float* xi=x+i*s;const float* yi=y+i*d;const float* ni=noise+i*s;
        double best=1e100,second=1e100,raw=0;int lab=-1;
        double floor_det,ignored;
        ignored=covdist(xi,ni,xi,s,minvp,minva,floor_det);
        const double floor_score=floor_det+compdim*std::log(minvt+noise_scale/std::max(500.0f,length[i]))+minprior;
        // The minimum composition contribution is known before looking at k-mers.
        for(int a=0;a<k;a++) {
            double det;
            double cd=covdist(xi,ni,cx+a*s,s,vp[a],va[a],det,false);
            if(!satellite && cd+floor_score>=second) continue;
            double cc=1.0/va[a];det=0;
            for(int j=0;j<s;j++) {double v=ni[j]+vp[a];det+=std::log(v);cc+=1.0/v;}
            det+=std::log(va[a]*cc);
            double q=vt[a]+noise_scale/std::max(500.0f,length[i]);
            double covscore=cd+det;
            if(satellite && cd>9.0) {
                double free_det;
                double free_cd=covdist(xi,ni,cx+a*s,s,vp[a],.7*.7,free_det);
                if(free_cd+free_det+9.0<covscore) {covscore=free_cd+free_det+9.0;cd=free_cd;}
            }
            double base=covscore+compdim*std::log(q)+prior[a];
            if(base>=second) continue;
            double td=compdim*sqdist(yi,cy+a*d,d)/q;
            double v=base+td;
            if(v<best){second=best;best=v;lab=a;raw=cd+td;}
            else if(v<second) second=v;
        }
        labels[i]=lab;bestscore[i]=best;secondscore[i]=second;rawscore[i]=raw;
    }
}
// Weighted robust updates use O(n) scratch, independent of composition dimension.
void update_clusters(int n,int s,int d,int k,const float* length,const float* x,const float* noise,const float* y,
                     const int32_t* labels,const float* raw,float* cx,float* cy,float* mass,float* vp,float* va,float* vt,
                     int threads,double compdim,double compnoise,int robust) {
    omp_set_num_threads(threads);
    std::vector<int> offset(k+1,0),order(n),at;
    for(int i=0;i<n;i++)if(labels[i]>=0&&labels[i]<k)offset[labels[i]+1]++;
    for(int a=0;a<k;a++)offset[a+1]+=offset[a];at=offset;
    for(int i=0;i<n;i++)if(labels[i]>=0&&labels[i]<k)order[at[labels[i]]++]=i;
    #pragma omp parallel for schedule(dynamic,1)
    for(int a=0;a<k;a++) {
        double total=0,wsum=0;
        std::vector<int> ix;
        std::vector<double> weight,mx(s,0),my(d,0);
        for(int h=offset[a];h<offset[a+1];h++) {
            int i=order[h];total+=length[i];
            if(length[i]<2000)continue;
            double w=std::min(length[i],100000.0f);
            if(robust) w*=std::min(1.0,(s+compdim+12)/std::max(1.0f,raw[i]));
            ix.push_back(i);weight.push_back(w);wsum+=w;
            for(int j=0;j<s;j++)mx[j]+=w*x[i*s+j];
            #pragma omp simd
            for(int j=0;j<d;j++)my[j]+=w*y[i*d+j];
        }
        mass[a]=total;
        if(ix.empty()||wsum<=0)continue;
        for(int j=0;j<s;j++)cx[a*s+j]=mx[j]/wsum;
        for(int j=0;j<d;j++)cy[a*d+j]=my[j]/wsum;
        size_t m=ix.size();
        std::vector<double> profile(m),absolute(m),composition(m),measurement(m);
        for(size_t h=0;h<m;h++) {
            int i=ix[h];double shift=0,nt=0,p=0;
            for(int j=0;j<s;j++){shift+=x[i*s+j]-cx[a*s+j];nt+=noise[i*s+j];}
            shift/=s;nt/=s;
            for(int j=0;j<s;j++){double z=x[i*s+j]-cx[a*s+j]-shift;p+=z*z;}
            profile[h]=p/s;absolute[h]=shift*shift;measurement[h]=nt;
            composition[h]=sqdist(y+i*d,cy+a*d,d);
        }
        std::vector<std::pair<double,double>> ranked(m);
        auto quantile90=[&](const std::vector<double>& vals) {
            for(size_t h=0;h<m;h++)ranked[h]={vals[h],weight[h]};
            std::sort(ranked.begin(),ranked.end(),[](const auto& a,const auto& b){return a.first<b.first;});
            double sum=0;
            for(auto& z:ranked){sum+=z.second;if(sum>=.9*wsum)return z.first;}
            return ranked.back().first;
        };
        double p90=quantile90(profile),a90=quantile90(absolute),t90=quantile90(composition);
        double ps=0,as=0,ts=0;
        for(size_t h=0;h<m;h++) {
            ps+=weight[h]*(std::min(profile[h],p90)-measurement[h]*(s-1)/s);
            as+=weight[h]*(std::min(absolute[h],a90)-measurement[h]/s);
            ts+=weight[h]*(std::min(composition[h],t90)-compnoise/length[ix[h]]);
        }
        ps=ps/wsum*1.12*s/std::max(1,s-1);as=as/wsum*1.12;ts=ts/wsum*1.10;
        double eff=std::min(1.0,std::max(0.0,double(m)-2)/15);
        vp[a]=std::clamp(eff*ps+(1-eff)*.02*.02,.012*.012,.12*.12);
        va[a]=std::clamp(eff*as+(1-eff)*.04*.04,.025*.025,.30*.30);
        vt[a]=std::clamp(eff*ts+(1-eff)*.035*.035,.022*.022,.20*.20);
    }
}

}
