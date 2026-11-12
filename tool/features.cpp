#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cmath>
#include <queue>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>

struct Record { std::string name, seq; };
static std::array<int,256> canon;
static int dims=0;
static std::vector<std::vector<double>> within;
static std::vector<uint64_t> within_n;
static bool calibrate=false,save_pairs=false;
struct WindowPair {
    uint64_t key;uint32_t id;float length;std::array<float,272> y;
    bool operator<(const WindowPair& other)const{return key<other.key;}
};
static std::vector<std::priority_queue<WindowPair>> pairs;
static uint64_t record_count=0;
static constexpr size_t PAIR_LIMIT=32768;
static uint64_t mix(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
static void init() {
    for(int k=0;k<256;k++) { int r=0,v=k; for(int j=0;j<4;j++) {r=(r<<2)|(3-(v&3)); v>>=2;} canon[k]=std::min(k,r); }
    int map[256]; std::fill(map,map+256,-1);
    for(int k=0;k<256;k++) if(map[canon[k]]<0) map[canon[k]]=dims++;
    for(int k=0;k<256;k++) canon[k]=map[canon[k]];
}
static void process(std::vector<Record>& batch,std::ofstream& meta,std::ofstream& data) {
    std::vector<float> values(batch.size()*dims);
    const uint64_t base=record_count;record_count+=batch.size();
    #pragma omp parallel for schedule(dynamic,4)
    for(size_t i=0;i<batch.size();i++) {
        auto& s=batch[i].seq; float* p=values.data()+i*dims;
        unsigned code=0; int valid=0; uint64_t n=0,first_n=0,last_n=0;size_t position=0;const size_t window=std::min(size_t(4000),s.size()/2);
        std::array<float,136> first{},last{};
        for(unsigned char c:s) {
            ++position;
            int b=-1;
            switch(c) {case 'a':case 'A':b=0;break;case 'c':case 'C':b=1;break;case 'g':case 'G':b=2;break;case 't':case 'T':b=3;break;}
            if(b<0) {valid=0;code=0;continue;}
            code=((code<<2)|b)&255; ++valid;
            if(valid>=4) {++p[canon[code]];++n;if(calibrate && position<=window){++first[canon[code]];++first_n;}if(calibrate && position>=s.size()-window+4){++last[canon[code]];++last_n;}}
        }
        if(calibrate && first_n>1000 && last_n>1000) {
            double difference[136];std::array<float,272> positive;
            const double z1=first_n+.5*dims,z2=last_n+.5*dims;
            for(int j=0;j<dims;j++) {
                double a=std::sqrt((first[j]+.5)/z1),b=std::sqrt((last[j]+.5)/z2);
                difference[j]=a-b;positive[j]=a;positive[dims+j]=b;
            }
            int tid=omp_get_thread_num();auto& matrix=within[tid];++within_n[tid];
            if(save_pairs) {
                uint64_t key=mix(base+i);auto& sample=pairs[tid];
                if(sample.size()<PAIR_LIMIT||key<sample.top().key) {
                    WindowPair pair{key,uint32_t(base+i),float(std::min(first_n,last_n)),positive};
                    sample.push(std::move(pair));if(sample.size()>PAIR_LIMIT)sample.pop();
                }
            }
            const double weight=double(first_n)*last_n/(first_n+last_n);
            for(int j=0;j<dims;j++) {
                const double v=difference[j]*weight;
                #pragma omp simd
                for(int k=0;k<dims;k++) matrix[j*dims+k]+=v*difference[k];
            }
        }
        const double z=double(n)+0.5*dims;
        for(int j=0;j<dims;j++) p[j]=(p[j]+0.5)/z;
    }
    for(auto& r:batch) meta<<r.name<<'\t'<<r.seq.size()<<'\n';
    data.write(reinterpret_cast<char*>(values.data()),values.size()*sizeof(float));
    batch.clear();
}
int main(int argc,char** argv) {
    if(argc<5 || argc>7) {std::cerr<<"usage: features fasta meta data threads [moments [pairs]]\n";return 2;}
    int threads=std::max(1,std::atoi(argv[4]));omp_set_num_threads(threads);init();
    calibrate=argc>=6;save_pairs=argc==7;pairs.resize(threads);within.assign(threads,std::vector<double>(dims*dims,0));within_n.assign(threads,0);
    std::ifstream in(argv[1]); std::ofstream meta(argv[2]),data(argv[3],std::ios::binary);
    if(!in||!meta||!data) {std::cerr<<"Cannot open feature input/output\n";return 1;}
    std::vector<Record> batch; std::string line; Record cur; size_t bytes=0;
    auto flushrec=[&]() {if(cur.name.empty()) return; bytes+=cur.seq.size();batch.push_back(std::move(cur));cur=Record{};if(bytes>=32*1024*1024){process(batch,meta,data);bytes=0;}};
    while(std::getline(in,line)) {
        if(line.empty()) continue;
        if(line[0]=='>') {flushrec();size_t end=line.find_first_of(" \t\r",1);cur.name=line.substr(1,end==std::string::npos?end:end-1);}
        else for(unsigned char c:line) if(!std::isspace(c)) cur.seq.push_back(c);
    }
    flushrec();process(batch,meta,data);
    if(!meta||!data) {std::cerr<<"Failed to write features\n";return 1;}
    if(calibrate) {
        std::ofstream out(argv[5],std::ios::binary);uint64_t count=0;
        std::vector<double> matrix(dims*dims,0);
        for(int t=0;t<threads;t++){count+=within_n[t];for(int j=0;j<dims*dims;j++)matrix[j]+=within[t][j];}
        for(double& v:matrix)v/=std::max(uint64_t(1),count);
        out.write(reinterpret_cast<char*>(&count),sizeof(count));
        out.write(reinterpret_cast<char*>(matrix.data()),matrix.size()*sizeof(double));
        if(!out){std::cerr<<"Failed to write composition calibration\n";return 1;}
    }
    if(save_pairs) {
        std::priority_queue<WindowPair> sample;
        for(auto& part:pairs)while(!part.empty()) {
            if(sample.size()<PAIR_LIMIT||part.top().key<sample.top().key) {
                sample.push(part.top());if(sample.size()>PAIR_LIMIT)sample.pop();
            }
            part.pop();
        }
        std::ofstream out(argv[6],std::ios::binary);uint64_t count=sample.size();
        out.write(reinterpret_cast<char*>(&count),sizeof(count));
        while(!sample.empty()) {
            const auto& pair=sample.top();
            out.write(reinterpret_cast<const char*>(&pair.id),sizeof(pair.id));
            out.write(reinterpret_cast<const char*>(&pair.length),sizeof(pair.length));
            out.write(reinterpret_cast<const char*>(pair.y.data()),pair.y.size()*sizeof(float));sample.pop();
        }
        if(!out){std::cerr<<"Failed to write window pairs\n";return 1;}
    }
    return 0;
}
