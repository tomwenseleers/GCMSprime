#pragma once
#include "icicle_scores.h"
#include <fstream>
namespace ic {
// Compact, lossy retrieval index. This file is auxiliary to the lossless
// SQLite database. Only original intensities are used for final inference.
// First 5 bins are the five strongest by intensity. For 27 additional bins
// retain high energy in four normalized search metrics.
constexpr int QK=32;
struct Compact {
 uint32_t id;
 int32_t ri,half;
 uint32_t spectrum,label;
 uint16_t nnz,edge[5];
 float scale[4];
 uint16_t code[QK];
};
static_assert(sizeof(Compact)==112,"Incompatible index layout");
struct Meta {
 uint32_t magic=0x49435332u, version=1, record=sizeof(Compact),block=BS;
 int32_t part,rows;
 uint64_t sqlite_bytes;
 uint32_t spare[8]{};
};
static_assert(sizeof(Meta)==64,"Index header");
inline int64_t filesize0(const string &fn){
 std::ifstream src(path8(fn),std::ios::binary|std::ios::ate);
 if(!src)throw std::runtime_error("Missing or unreadable local cache");
 return int64_t(src.tellg());
}
inline int bin(int code){return code&1023;}
inline int compactValue(int mz,float relative) {
 // 10 bits for the exact integer mass, six for the fourth root of intensity.
 int b=std::max(1,std::min(63,int(63.f*std::sqrt(std::sqrt(relative))+.5f)));
 return mz + (b<<10);
}
inline Compact packRow(const Header &h,const unsigned char *p,const Weight &w) {
 Compact out{};
 out.id=h.id;out.ri=h.ri;out.half=h.half;out.spectrum=h.spectrum;out.label=h.label;out.nnz=h.nnz;
 out.edge[0]=h.high[0][0];out.edge[1]=h.high[0][1];out.edge[2]=h.high[0][2];
 out.edge[3]=h.high[2][0];out.edge[4]=h.high[4][0];
 if(!h.nnz)return out;
 if(h.ion[0]<LO||h.ion[0]>HI)throw std::runtime_error("Invalid base peak");
 float x[NBIN],mw[NBIN],sw[NBIN];
 decode(x,p,h.nnz);
 float inv=1.f/x[h.ion[0]-LO];
 float am=0,as=0,ah=0,ac=0;
 int indices[NBIN],n=0;
 for(int j=0;j<NBIN;++j){
   if(x[j]<=0)continue;
   indices[n++]=j;
   x[j]*=inv;
   float z=w.p06(x[j]);
   float a=z*w.mw[j],b=z*w.sw[j];
   am+=(mw[j]=a*a);as+=(sw[j]=b*b);ah+=x[j];ac+=x[j]*x[j];
 }
 out.scale[0]=1.f/std::sqrt(am);out.scale[1]=1.f/std::sqrt(as);
 out.scale[2]=1.f/std::sqrt(ah);out.scale[3]=1.f/std::sqrt(ac);
 int full=std::min(n,5);
 for(int j=0;j<full;++j){
   int k=h.ion[j]-LO;
   if(k<0||k>=NBIN||x[k]<=0)throw std::runtime_error("Invalid top five.");
   out.code[j]=compactValue(k+LO,x[k]);x[k]=0;
 }
 struct Energy{float score;int j;};
 Energy rest[NBIN];int len=0;
 float im=1.5f/am,is=1.f/as,ih=1.f/ah,ic=.5f/ac;
 for(int z=0;z<n;++z){
   int j=indices[z];if(!x[j])continue;
   rest[len++]={im*mw[j]+is*sw[j]+x[j]*(ih+x[j]*ic),j};
 }
 auto cmp=[](const Energy &a,const Energy &b){return a.score==b.score?a.j<b.j:a.score>b.score;};
 int retain=std::min(len,QK-5);
 if(len>retain)std::nth_element(rest,rest+retain,rest+len,cmp);
 for(int j=0;j<retain;++j){
   int k=rest[j].j;
   out.code[5+j]=compactValue(k+LO,x[k]);
 }
 return out;
}
inline Meta readMeta(const string &filename,const string &sql,int k){
 std::ifstream f(path8(filename),std::ios::binary);Meta z;
 if(!f.read((char*)&z,sizeof(z))||z.magic!=0x49435332u||z.version!=1||z.record!=sizeof(Compact)||
    z.block!=BS||z.part!=k||z.rows<1||z.rows>10000000||filesize0(sql)!=int64_t(z.sqlite_bytes)||
    filesize0(filename)!=int64_t(sizeof(z))+int64_t(z.rows)*int64_t(sizeof(Compact)))throw std::runtime_error("Inconsistent search index and SQLite shard");
 return z;
}
struct QuickWeights {
 float power[64],root[64],direct[64];
 Weight wt;
 QuickWeights(){
   for(int k=0;k<64;++k){
     float f=k/63.f;
     root[k]=f*f;
     direct[k]=root[k]*root[k];
     power[k]=std::pow(direct[k],.6f);
   }
 }
};
struct alignas(16) Values{float a,b,c,d;};
inline Header unpack(const Compact &h){
  Header z{};
  z.id=h.id;z.ri=h.ri;z.half=h.half;z.spectrum=h.spectrum;z.label=h.label;z.nnz=h.nnz;
  for(int j=0;j<5;++j)z.ion[j]=bin(h.code[j]);
  for(int j=0;j<3;++j)z.high[0][j]=h.edge[j];
  z.high[2][0]=h.edge[3];z.high[4][0]=h.edge[4];
  return z;
}
struct QueryTables {
 vector<Values> y;
 const Values *get(int i)const{return y.data()+i*NBIN;}
 QueryTables(const Population &pop,const Rcpp::NumericMatrix &x,const QuickWeights &pre){
   y.resize(pop.size*NBIN);
   for(int i=0;i<pop.size;++i){
     Vec q[4];
     for(int m=0;m<4;++m)q[m].from(x.begin()+size_t(pop.q[i].original)*NBIN,pre.wt,m);
     for(int j=0;j<NBIN;++j)y[i*NBIN+j]={q[0].x[j],q[1].x[j],q[2].x[j],q[3].x[j]};
   }
 }
};
struct QRef {
 int index[QK];
 Values v[QK];
 int n;
 inline void prep(const Compact &h,const QuickWeights &t){
   if(h.nnz>NBIN)throw std::runtime_error("Invalid peak count");
   for(auto z:h.scale)if(!(z>0)||!std::isfinite(z))throw std::runtime_error("Corrupted peak scale");
   n=std::min<int>(h.nnz,QK);
   for(int u=0;u<n;++u){
     int k=h.code[u]>>10,j=bin(h.code[u])-LO;
     if(j<0||j>=NBIN||k==0)throw std::runtime_error("Corrupted peak entry");
     index[u]=j;
     v[u]={t.power[k]*t.wt.mw[j]*h.scale[0],t.power[k]*t.wt.sw[j]*h.scale[1],
              t.root[k]*h.scale[2],t.direct[k]*h.scale[3]};
   }
 }
 inline Values dot(const Values *q)const{
   Values a{};
   for(int k=0;k<n;++k){
     const Values &y=q[index[k]], &z=v[k];
     a.a+=y.a*z.a;a.b+=y.b*z.b;a.c+=y.c*z.c;a.d+=y.d*z.d;
   }
   return a;
 }
};
} // namespace ic
