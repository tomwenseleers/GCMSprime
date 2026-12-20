#pragma once
#include "icicle_cache.h"
namespace ic {
using Mask=unsigned long long;
struct Screen {
 // Modes: 0 RI alone, 1 strongest overlap, 2 intersection, 3 union, 4 high only.
 int mode;
 Rule high;
 vector<Mask> rescue;
 int nwords;
 Screen(const Population &pop,int screen,const Rcpp::IntegerVector &arg) : mode(screen),nwords(pop.words) {
   if(mode<0||mode>4||arg.size()!=5)Rcpp::stop("Invalid selection mode.");
   high=Rule(arg[0],arg[1],arg[2],arg[3],arg[4]);
   if(mode<2)return;
   if(high.delta<0||high.delta>518)Rcpp::stop("Supply a nominal mass tolerance in 0..518.");
   // For any reference peak b, preindex all queries containing a high ion
   // in b +/- delta. This gives an exact union with the intensity postings.
   rescue.assign((HI+1)*pop.words,0);
   for(int i=0;i<pop.size;++i)for(int j=0;j<high.nq;++j){
     int x=pop.q[i].high[high.qi][j];
     if(!x)break;
     for(int b=std::max(LO,x-high.delta);b<=std::min(HI,x+high.delta);++b)
       rescue[b*pop.words+(i>>6)]|=1ULL<<(i&63);
   }
 }
 inline Mask highMask(const Header &h,int w)const {
   Mask a=0;
   for(int j=0;j<high.nl;++j){
     int b=h.high[high.li][j];
     if(b>HI)throw std::runtime_error("Invalid indexed mass");
     a|=rescue[b*nwords+w];
   }
   return a;
 }
 inline Mask select(const Population &pop,const Header &h,int w,int l,int r,Counters &c)const{
   Mask strong=pop.select(h,w,l,r,mode!=0&&mode!=4);
   c.ion+=__builtin_popcountll(strong);
   if(mode<2)return strong;
   Mask edge=highMask(h,w);
   if(mode!=3)return (strong&edge);
   return (strong|(edge&pop.select(h,w,l,r,false)));
 }
};
// Accurately and quickly evaluate x^0.6 from the exponent and piecewise
// interpolation over the mantissa. Only used for candidate retrieval.
// Interpolation error on [1,2] <= 0.24/(8*2048^2) before float rounding.
struct Weight {
 float mant[2049],expo[256],mw[NBIN],sw[NBIN];
 Weight(){
   for(int k=0;k<=2048;++k)mant[k]=std::pow(1.+k/2048.,.6);
   for(int k=0;k<=255;++k)expo[k]=std::exp2(.6*(k-127));
   for(int j=0;j<NBIN;++j){
      double m=(LO+j)/550.;
      mw[j]=std::pow(m,.85);sw[j]=m*m*m;
   }
 }
 inline float p06(float x)const{
   uint32_t v;
   std::memcpy(&v,&x,4);
   if(v<0x00800000u)return x>0?std::pow(x,.6f):0.f;
   unsigned int i=(v>>12)&2047U;
   return expo[v>>23]*(mant[i]+(mant[i+1]-mant[i])*((v&4095)*0x1p-12f));
 }
};
struct Vec {
 float x[STEP]{};
 template<class T> void from(const T *v,const Weight &w,int method){
   float ss=0;
   for(int j=0;j<NBIN;++j){
     float f=v[j];
     float z=method==0?w.p06(f)*w.mw[j]:method==1?w.p06(f)*w.sw[j]:method==2?std::sqrt(f):f;
     x[j]=z;ss+=z*z;
   }
   if(!std::isfinite(ss)||ss<=0)throw std::runtime_error("Invalid scale.");
   float inv=1.f/std::sqrt(ss);
   for(int j=0;j<STEP;++j)x[j]*=inv;
 }
};
struct Ref {
 uint32_t id,block,spectrum,label;
 int32_t ri,half;
 uint16_t nnz;
 Ref()=default;
 Ref(uint32_t bid,const Header &h):id(h.id),block(bid),spectrum(h.spectrum),label(h.label),ri(h.ri),half(h.half),nnz(h.nnz){}
};
struct Hit{
 float score;
 Ref ref;
 bool operator<(const Hit &z) const{return score==z.score?ref.id<z.ref.id:score>z.score;}
};
struct Heap {
 int k;
 vector<Hit> h;
 explicit Heap(int n=0):k(n){h.reserve(n);}
 inline bool accept(float v,uint32_t rid)const{
   return int(h.size())<k || (k>0 && (v>h[0].score||(v==h[0].score&&rid<h[0].ref.id)));
 }
 inline void add(const Hit &z){
   if(!accept(z.score,z.ref.id))return;
   if(int(h.size())==k){std::pop_heap(h.begin(),h.end());h.back()=z;}
   else h.push_back(z);
   std::push_heap(h.begin(),h.end());
 }
 inline void insert(float v,int block,const Header &hdr){
   if(accept(v,hdr.id))add({v,Ref(block,hdr)});
 }
};
inline void decode(float *x,const unsigned char *p,int nnz){
  int i=0;
  std::memset(x,0,NBIN*sizeof(float));
  for(int word=0;word<9;++word){
    uint64_t bits;
    std::memcpy(&bits,p+8*word,8);
    while(bits){
      int j=word*64+__builtin_ctzll(bits);
      if(j>=NBIN||i>=nnz)throw std::runtime_error("Spectrum bitmap has extraneous entries");
      std::memcpy(x+j,p+72+4*i,4);++i;
      if(!(x[j]>0)||!std::isfinite(x[j]))throw std::runtime_error("Invalid cached intensity");
      bits&=bits-1;
    }
  }
  if(i!=nnz)throw std::runtime_error("Missing intensity");
}
struct TaskBuffers {
 Counters count;
 vector<Heap> heaps;
 TaskBuffers(int n,const vector<int> &keep){
  heaps.reserve(n*keep.size());
  for(int i=0;i<n;++i)for(auto k:keep)heaps.emplace_back(k);
 }
};
inline Rcpp::IntegerMatrix locators(const vector<Ref> &refs){
  Rcpp::IntegerMatrix out(refs.size(),7);
  for(size_t i=0;i<refs.size();++i){
    const auto &r=refs[i];
    out(i,0)=r.id;out(i,1)=r.block;out(i,2)=r.spectrum;out(i,3)=r.label;
    out(i,4)=r.ri;out(i,5)=r.half;out(i,6)=r.nnz;
  }
  colnames(out)=Rcpp::CharacterVector::create("rid","block","spectrum","label","ri","half","nnz");
  return out;
}
inline Rcpp::List combine(const Population &pop,const vector<TaskBuffers> &buffers,const vector<int> &keep,int nth,Tick::time_point start){
  const int channels=keep.size();
  Counters sum;
  for(auto &b:buffers)sum.add(b.count);
  vector<int> query,kind,rank;
  vector<double> scores;
  vector<Ref> refs;
  for(int i=0;i<pop.size;++i)for(int j=0;j<channels;++j)if(keep[j]){
    vector<Hit> sorted;
    sorted.reserve(keep[j]*buffers.size());
    for(auto &b:buffers){
      const auto &h=b.heaps.at(i*channels+j).h;
      sorted.insert(sorted.end(),h.begin(),h.end());
    }
    int take=std::min<int>(keep[j],sorted.size());
    std::partial_sort(sorted.begin(),sorted.begin()+take,sorted.end());
    sorted.resize(take);
    int r=0;
    for(auto &h:sorted){
      refs.push_back(h.ref);scores.push_back(h.score);
      query.push_back(pop.q.at(i).original+1);kind.push_back(j);rank.push_back(++r);
    }
  }
  Rcpp::List hits=Rcpp::DataFrame::create(Rcpp::_["query"]=query,Rcpp::_["method"]=kind,Rcpp::_["rank"]=rank,
             Rcpp::_["score"]=scores);
  auto ids=locators(refs);
  return Rcpp::List::create(Rcpp::_["hits"]=hits,Rcpp::_["locator"]=ids,Rcpp::_["counts"]=sum.list(),
               Rcpp::_["threads"]=nth,Rcpp::_["seconds"]=secs(start));
}
struct Stream {
 sqlite3 *base;
 sqlite3_blob *p=nullptr;
 int block=-1,bytes=0;
 const char *table,*col;
 Stream(File &db,const char *name,const char *column):base(db.p),table(name),col(column){}
 Stream(const Stream&)=delete;
 ~Stream(){if(p)sqlite3_blob_close(p);}
 void select(int b){
  if(b==block)return;
  int rc=p?sqlite3_blob_reopen(p,b):sqlite3_blob_open(base,"main",table,col,b,0,&p);
  if(rc!=SQLITE_OK)throw std::runtime_error(sqlite3_errmsg(base));
  bytes=sqlite3_blob_bytes(p);block=b;
 }
 void read(void *ptr,int size,int offset){
   if(size<0||offset<0||size>bytes-offset||sqlite3_blob_read(p,ptr,size,offset)!=SQLITE_OK)
      throw std::runtime_error("Bad cache read");
 }
 string text(int offset){
    if(offset<0||offset>=bytes)throw std::runtime_error("Bad cache label");
    char label[256];
    int n=std::min(256,bytes-offset);
    if(n<15)throw std::runtime_error("Truncated label");
    read(label,n,offset);
    int end=std::find(label+14,label+n,'\0')-label;
    string s(label,end);
    int at=offset+n;
    while(end==n){
      n=std::min(256,bytes-at);
      if(n<=0)throw std::runtime_error("Incomplete label.");
      read(label,n,at);end=std::find(label,label+n,'\0')-label;
      s.append(label,end);at+=n;
    }
    return s;
 }
};
} // namespace ic
