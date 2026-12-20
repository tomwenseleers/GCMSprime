#pragma once
#include "icicle_index.h"
#include "icicle_retention.h"
namespace ic {
// Conditional logit trained on simulated queries from public predictions.
// This score orders candidates for retrieval.
struct Priority {
 bool use=false;
 float a[15]{},edge0[NBIN+1]{},edge2[NBIN+1]{},edge4[NBIN+1]{};
 vector<unsigned char> top;
 Priority(const Population &pop,const vector<double> &w) {
   if(w.empty())return;
   if(w.size()!=15)throw std::runtime_error("Need all lookup weights.");
   use=true;
   for(int i=0;i<15;++i){
     if(!std::isfinite(w[i]))throw std::runtime_error("Nonfinite coefficient.");
     a[i]=w[i];
   }
   for(int d=0;d<=NBIN;++d){
     double u=std::log1p(d*d/16.);
     edge0[d]=w[4]*u+(d==0?w[7]:d<=2?w[8]:d<=4?w[9]:0.);
     edge2[d]=w[5]*u;edge4[d]=w[6]*u;
   }
   top.assign(pop.size*(HI+1),0);
   for(int i=0;i<pop.size;++i)for(int j:pop.q[i].top)if(j>0)top[i*(HI+1)+j]=1;
 }
 inline float corr(const QRef &r)const{
   float ca=0,cb=0,cc=0;
   for(int j=0;j<r.n;++j){
     auto z=r.v[j];ca+=z.a*z.a;cb+=z.b*z.b;cc+=z.c*z.c;
   }
   return a[12]*ca+a[13]*cc+a[14]*cb;
 }
 inline float operator()(const Values &v,const Query &q,int i,const Header &h,float correction)const{
    const auto *flag=top.data()+i*(HI+1);
    int share=flag[h.ion[0]]+flag[h.ion[1]]+flag[h.ion[2]]+flag[h.ion[3]]+flag[h.ion[4]];
    int x=std::abs(int(q.high[0][0])-int(h.high[0][0]));
    int y=std::abs(int(q.high[2][0])-int(h.high[2][0]));
    int z=std::abs(int(q.high[4][0])-int(h.high[4][0]));
    if(x>NBIN||y>NBIN||z>NBIN)throw std::runtime_error("Out-of-range index entry");
    return v.a*a[0]+v.b*a[1]+v.c*a[2]+v.d*a[3]+edge0[x]+edge2[y]+edge4[z]+
           share*a[10]+(q.top[0]==h.ion[0])*a[11]+correction;
 }
};
} // namespace ic
