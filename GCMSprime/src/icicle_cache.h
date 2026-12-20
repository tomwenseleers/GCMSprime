#pragma once
#include <Rcpp.h>
#include <sqlite3.h>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <vector>
#include <algorithm>
#include <numeric>
#include <atomic>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace ic {
using std::vector;
using std::string;
inline std::filesystem::path path8(const string &fn) { return std::filesystem::u8path(fn); }
constexpr int NBIN=518, STEP=520, LO=33, HI=550, BS=1024, NTH=6;
constexpr double limits[]={0.,.0001,.001,.005,.01,.05};
using Tick=std::chrono::steady_clock;
inline double secs(Tick::time_point t) {return std::chrono::duration<double>(Tick::now()-t).count();}

struct Header {
  uint32_t id;
  int32_t ri;
  int32_t half;
  uint32_t spectrum, label;
  uint16_t nnz, ion[5], high[NTH][3];
};

static_assert(sizeof(Header)==68,"Cache layout");
static_assert(sizeof(float)==4,"Expected single precision");
struct File {
  sqlite3 *p=nullptr;
  explicit File(const string &fn, bool build=false) {
    int flags=build?(SQLITE_OPEN_READWRITE|SQLITE_OPEN_CREATE):SQLITE_OPEN_READONLY;
    if(sqlite3_open_v2(fn.c_str(),&p,flags|SQLITE_OPEN_NOMUTEX,nullptr)!=SQLITE_OK) {
      string s=p?sqlite3_errmsg(p):"SQLite is unavailable";sqlite3_close(p);p=nullptr;throw std::runtime_error(s);
    }
    sqlite3_busy_timeout(p,30000);
    if(!build)sqlite3_exec(p,"pragma query_only=ON; pragma cache_size=-3072; pragma mmap_size=0;",nullptr,nullptr,nullptr);
  }
  void exec(const char *sql){
    if(sqlite3_exec(p,sql,nullptr,nullptr,nullptr)!=SQLITE_OK)
      throw std::runtime_error(sqlite3_errmsg(p));
  }
  File(const File&)=delete;
  ~File(){if(p)sqlite3_close(p);}
};
struct Statement {
  sqlite3_stmt *s=nullptr;
  Statement(File &f,const char *sql){
    if(sqlite3_prepare_v2(f.p,sql,-1,&s,nullptr)!=SQLITE_OK)throw std::runtime_error(sqlite3_errmsg(f.p));
  }
  Statement(const Statement&)=delete;
  ~Statement(){if(s)sqlite3_finalize(s);}
  void parameter(int i,int v){if(sqlite3_bind_int(s,i,v)!=SQLITE_OK)throw std::runtime_error("SQLite binding failed");}
  void bytes(int i,const void *x,int n){
    if(sqlite3_bind_blob(s,i,x,n,SQLITE_TRANSIENT)!=SQLITE_OK)throw std::runtime_error("SQLite write failed");
  }
  void text(int i,const string &v){
    if(sqlite3_bind_text(s,i,v.c_str(),int(v.size()),SQLITE_TRANSIENT)!=SQLITE_OK)throw std::runtime_error("SQLite metadata write failed");
  }
  void insert(){if(next())throw std::runtime_error("Unexpected SQLite result");reset();}
  void reset(){if(sqlite3_reset(s)!=SQLITE_OK)throw std::runtime_error("SQLite reset failed");}
  bool next(){
    int code=sqlite3_step(s);
    if(code!=SQLITE_DONE&&code!=SQLITE_ROW) throw std::runtime_error(sqlite3_errmsg(sqlite3_db_handle(s)));
    return code==SQLITE_ROW;
  }
  int number(int ix){return sqlite3_column_int(s,ix);}
  const unsigned char *blob(int ix){return static_cast<const unsigned char*>(sqlite3_column_blob(s,ix));}
  int size(int ix){return sqlite3_column_bytes(s,ix);}
};
struct Work {
  int src,first,last;
};
struct Query {
 int original;
 double ri;
 int32_t lower,upper;
 uint16_t top[3]{},high[NTH][3]{};
};
struct Population {
 vector<Query> q;
 vector<unsigned long long> bits;
 int size,words;
 Population(const Rcpp::NumericMatrix &x,const Rcpp::NumericVector &ri,double tolerance) {
   size=x.ncol();words=(size+63)/64;
   if(size<1||size>8192||x.nrow()!=NBIN||ri.size()!=size||tolerance<0||!std::isfinite(tolerance)||tolerance>1e4)
     Rcpp::stop("Expected spectra on m/z 33-550 and measured DB5 RIs.");
   bits.assign((HI+1)*words,0ULL);
   for(int i=0;i<size;++i) {
     Query row;
     double t=ri[i];row.ri=t;row.original=i;
     if(!std::isfinite(t)||t<=0||t>1.e4) Rcpp::stop("This indexed path needs a measured RI per query.");
     row.lower=std::max(1,int(std::ceil((t-tolerance)*1e5-.001)));
     row.upper=int(std::floor((t+tolerance)*1e5+.001));
     const double *v=x.begin()+size_t(i)*NBIN;
     vector<int> idx;
     for(int j=0;j<NBIN;++j){
       if(!std::isfinite(v[j]) || v[j]<0)Rcpp::stop("Invalid query intensity.");
       if(float(v[j])>0)idx.push_back(j);
     }
     if(idx.empty())Rcpp::stop("Empty intensity vector.");
     auto cmp=[v](int a,int b){return float(v[a])==float(v[b])?a<b:float(v[a])>float(v[b]);};
     std::partial_sort(idx.begin(),idx.begin()+std::min<int>(idx.size(),3),idx.end(),cmp);
     for(int m=0;m<3&&m<int(idx.size());++m)row.top[m]=idx[m]+LO;
     for(int c=0;c<NTH;++c){
       double eps=double(float(v[idx[0]]))*limits[c];int pos=0;
       for(int j=NBIN-1;j>=0&&pos<3;--j)if(float(v[j])>eps)row.high[c][pos++]=j+LO;
     }
     q.push_back(row);
   }
   std::stable_sort(q.begin(),q.end(),[](auto &a,auto &b){return a.ri<b.ri;});
   for(int i=0;i<size;++i)for(int m:q[i].top)if(m)bits[m*words+(i>>6)]|=1ULL<<(i&63);
 }
 inline unsigned long long overlap(const Header &h,int w)const{
   const auto *v=bits.data()+w;
   return v[h.ion[0]*words]|v[h.ion[1]*words]|v[h.ion[2]*words]|v[h.ion[3]*words]|v[h.ion[4]*words];
 }
 inline unsigned long long select(const Header &h,int w,int a,int b,bool ion)const{
    unsigned long long mask=ion?overlap(h,w):~0ULL;
    if(w==(a>>6))mask&=(~0ULL)<<(a&63);
    if(w==((b-1)>>6))mask&=(~0ULL)>>(63-((b-1)&63));
    return mask;
 }
};
struct Rule {
 int qi=0,li=0,nq=1,nl=1,delta=-1;
 Rule()=default;
 Rule(int a,int b,int n,int m,int d):qi(a),li(b),nq(n),nl(m),delta(d) {
   if(qi<0||qi>=NTH||li<0||li>=NTH||nq<1||nq>3||nl<1||nl>3||delta< -1)
       throw std::runtime_error("Invalid high-mass rule");
 }
};
struct Counters {
  uint64_t window=0, ion=0, passed=0, rows=0, active=0, blocks=0, read=0, bytes=0;
  void add(const Counters &o) {
   window+=o.window;ion+=o.ion;passed+=o.passed;rows+=o.rows;active+=o.active;
   blocks+=o.blocks;read+=o.read;bytes+=o.bytes;
  }
  Rcpp::NumericVector list() const {
   return Rcpp::NumericVector::create(Rcpp::_["ri_pairs"]=double(window),Rcpp::_["pre_mass_pairs"]=double(ion),
        Rcpp::_["kept_pairs"]=double(passed),Rcpp::_["rows_checked"]=double(rows),Rcpp::_["rows_scored"]=double(active),
        Rcpp::_["blocks"]=double(blocks),Rcpp::_["blocks_decoded"]=double(read),Rcpp::_["profile_bytes"]=double(bytes));
  }
};
inline int threads(int requested){
#ifdef _OPENMP
 return std::max(1,std::min(requested,omp_get_num_procs()));
#else
 return 1;
#endif
}
template<typename F>
inline int schedule_jobs(const vector<Work> &todo,int nt,F visit){
   int actual=1;
   std::atomic<bool> bad{false};
   string error;
#pragma omp parallel num_threads(nt)
   {
    int worker=0;
#ifdef _OPENMP
    worker=omp_get_thread_num();
#pragma omp single
    actual=omp_get_num_threads();
#endif
#pragma omp for schedule(dynamic,1)
    for(int k=0;k<int(todo.size());++k) {
      if(bad.load())continue;
      try{visit(worker,todo[k]);}
      catch(const std::exception &e) {
#pragma omp critical(rierror)
        { if(!bad.load())error=e.what();bad.store(true);}
      }
    }
   }
   Rcpp::checkUserInterrupt();
   if(bad.load())Rcpp::stop("%s",error.c_str());
   return actual;
}
template<class F>
void headers(File &db,const Work &w,const Population &pop,Counters &count,F visit){
 Statement info(db,"SELECT id,n,h FROM blocks WHERE id>=? AND id<? AND hi>=? AND lo<=? ORDER BY id");
 info.parameter(1,w.first);info.parameter(2,w.last);
 info.parameter(3,pop.q.front().lower);info.parameter(4,pop.q.back().upper);
 while(info.next()){
    const int block=info.number(0),n=info.number(1);
    const auto *p=reinterpret_cast<const Header*>(info.blob(2));
    if(!p||n<1||n>BS||info.size(2)!=int(sizeof(Header)*n))throw std::runtime_error("Bad header length.");
    int l=0,r=0;++count.blocks;
    for(int j=0;j<n;++j) {
       auto &h=p[j];
       if(h.ri<=0||h.nnz==0)continue;
       if(h.ri>pop.q.back().upper)break;
       if(h.ri<pop.q.front().lower)continue;
       if(h.nnz>NBIN||h.ion[0]>HI||h.ion[1]>HI||h.ion[2]>HI||h.ion[3]>HI||h.ion[4]>HI)
         throw std::runtime_error("Invalid nominal mass or count");
       while(l<pop.size && pop.q[l].upper<h.ri)++l;
       if(r<l)r=l;
       while(r<pop.size && pop.q[r].lower<=h.ri)++r;
       if(r==l)continue;
       count.rows++;count.window+=r-l;
       visit(block,h,l,r);
    }
 }
}
} // namespace ic
