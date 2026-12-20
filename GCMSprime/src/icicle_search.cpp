#include "icicle_priority.h"
using namespace ic;

// Read the covering RI index and drop whole inactive blocks. Metadata and
// intensity files are opened read-only. Work units are contiguous on disk.
inline vector<Work> ranges(const vector<string> &files,const vector<string> &indexes,
      const vector<int> &numbers,const Population &pop,vector<Meta> &parts,bool missing){
 if(files.empty()||files.size()!=indexes.size()||files.size()!=numbers.size())throw std::runtime_error("Need paired SQLite and peak index files");
 vector<Work> work;
 for(int k=0;k<int(files.size());++k){
    Meta m=readMeta(indexes[k],files[k],numbers[k]);parts.push_back(m);
    File db(files[k]);
    Statement z(db,"select id,lo,hi from blocks indexed by byri where hi>=? and lo<=?");
    z.parameter(1,missing?0:pop.q.front().lower);z.parameter(2,pop.q.back().upper);
    vector<int> blocks;
    while(z.next()){
       int block=z.number(0),lo=z.number(1),hi=z.number(2);
       if(block<0||block>(m.rows-1)/BS)throw std::runtime_error("Invalid index block.");
       auto it=std::lower_bound(pop.q.begin(),pop.q.end(),lo,[](const Query &q,int x){return q.upper<x;});
       if((missing&&lo==0)||(it!=pop.q.end() && it->lower<=hi))blocks.push_back(block);
    }
    std::sort(blocks.begin(),blocks.end());
    int n=blocks.size(),limit=n<100?3:80;
    for(int u=0;u<n;){
       int b=u+1;
       while(b<n && b-u<limit && blocks[b]==blocks[b-1]+1)++b;
       work.push_back({k,blocks[u],blocks[b-1]+1});u=b;
    }
 }
 return work;
}

// All intervals are half-open in query indices. The reference RIs are in
// ascending order in a block. Each endpoint can only move to the right.
struct Band {
  int l=0,r=0;
  vector<int> lo,hi;
  Band()=default;
  explicit Band(const Population &pop,double delta) {
    for(auto &q:pop.q){
      lo.push_back(std::max(1,int(std::ceil((q.ri-delta)*1e5-.001))));
      hi.push_back(int(std::floor((q.ri+delta)*1e5+.001)));
    }
  }
  inline void advance(int v,int left,int right){
    if(l<left)l=left;
    while(l<right && hi[l]<v)++l;
    if(r<l)r=l;
    while(r<right && lo[r]<=v)++r;
  }
  inline Mask word(const Population &pop,const Header &h,int w)const{
    if(l>=r||w<(l>>6)||w>((r-1)>>6))return 0;
    return pop.select(h,w,l,r,false);
  }
};

// [[Rcpp::export]]
Rcpp::List icicle_shortlist_cpp(Rcpp::NumericMatrix x,Rcpp::NumericVector ri,std::vector<std::string> files,
                         std::vector<std::string> indexes,std::vector<int> numbers,double tolerance,int screen,
                         Rcpp::IntegerVector high,std::vector<int> keep,int ncores,double penalty,std::vector<double> weights,
                         double inner,double bypass,int missing){
 const auto start=Tick::now();
 if(keep.size()!=4||*std::min_element(keep.begin(),keep.end())<0||*std::max_element(keep.begin(),keep.end())>2000||
    *std::max_element(keep.begin(),keep.end())==0)Rcpp::stop("Specify budgets for mass, Stein, Hellinger and cosine.");
 Population pop(x,ri,tolerance);
 Screen filter(pop,screen,high);
 Priority priority(pop,weights);
 if(!std::isfinite(inner)||!std::isfinite(bypass)||inner<0||inner>tolerance||bypass<0||bypass>inner||
    missing<0||missing>500)Rcpp::stop("Invalid RI tiers");
 const bool tier=(inner<tolerance||bypass>0);
 if((tier||missing>0)&&screen!=3)Rcpp::stop("Use the either screen with RI tiers or a missing-RI list.");
 const Band near(pop,inner),verynear(pop,bypass);
 keep.push_back(missing);
 if(screen>=2&&((high[1]!=0&&high[1]!=2&&high[1]!=4)||(high[1]!=0&&high[3]!=1)))
    Rcpp::stop("The compact index stores three highest positive m/z and one above each of 0.1% and 1%.");
 int nt=threads(ncores);
 QuickWeights pre;
 QueryTables query(pop,x,pre);
 vector<TaskBuffers> workers;
 workers.reserve(nt);
 for(int i=0;i<nt;++i)workers.emplace_back(pop.size,keep);
 vector<Meta> parts;
 auto work=ranges(files,indexes,numbers,pop,parts,missing>0);
 int actual=schedule_jobs(work,nt,[&](int worker,const Work &w){
   auto &b=workers[worker];
   auto &cnt=b.count;
   Band band=near,innerBand=verynear;
   QRef ref;
   std::ifstream in(path8(indexes[w.src]),std::ios::binary);
   if(!in.seekg(sizeof(Meta)+int64_t(w.first)*BS*sizeof(Compact)))throw std::runtime_error("Could not seek to index block");
   vector<Compact> rows(BS);
   for(int block=w.first;block<w.last;++block){
     int n=std::min(BS,parts[w.src].rows-block*BS);
     if(!in.read((char*)rows.data(),size_t(n)*sizeof(Compact)))throw std::runtime_error("Short read.");
     ++cnt.blocks;++cnt.read;cnt.bytes+=n*sizeof(Compact);
     int l=0,r=0;
     band.l=band.r=innerBand.l=innerBand.r=0;
     for(int j=0;j<n;++j){
       const auto &h=rows[j];
       if(h.ri>pop.q.back().upper)break;
       if(h.id/10000000u!=uint32_t(numbers[w.src])||h.id%10000000u>=uint32_t(parts[w.src].rows)||
          h.ri<0||h.half<0||h.nnz>NBIN)throw std::runtime_error("Invalid compact index entry");
       bool unknown=h.ri==0;
       if((!missing&&unknown)||(!unknown&&h.ri<pop.q.front().lower)||!h.nnz)continue;
       if(!unknown){
         while(l<pop.size && pop.q[l].upper<h.ri)++l;
         if(r<l)r=l;
         while(r<pop.size && pop.q[r].lower<=h.ri)++r;
         if(l==r)continue;
         if(tier)band.advance(h.ri,l,r);
         if(bypass>0)innerBand.advance(h.ri,l,r);
       }
       const int left=unknown?0:l,right=unknown?pop.size:r;
       ++cnt.rows;cnt.window+=right-left;
       auto head=unpack(h);
       for(int u=0;u<5;++u)if(head.ion[u]>HI)throw std::runtime_error("Bad peak code.");
       bool ready=false;
       float adjustment=0.f;
       Retention evidence;
       for(int w0=left>>6;w0<=((right-1)>>6);++w0){
         Mask mask;
         if(!tier||unknown)mask=filter.select(pop,head,w0,left,right,cnt);
         else {
           const Mask strong=pop.select(head,w0,left,right,true);
           cnt.ion+=__builtin_popcountll(strong);
           const Mask edge=filter.highMask(head,w0);
           mask=(strong&edge)|((strong|edge)&band.word(pop,head,w0));
           if(bypass>0)mask|=innerBand.word(pop,head,w0);
         }
         if(!mask)continue;
         if(!ready){
           ref.prep(h,pre);
           if(priority.use){
             adjustment=priority.corr(ref);
             evidence=Retention(h.ri,h.half);
           }
           ++cnt.active;ready=true;
         }
         cnt.passed+=__builtin_popcountll(mask);
         while(mask){
           int i=w0*64+__builtin_ctzll(mask);
           auto v=ref.dot(query.get(i));
           float adjust=0.f;
           if(penalty!=0){
              double d=(pop.q[i].ri-double(h.ri)*1e-5)/30.;
              adjust=penalty*std::log1p(d*d);
           }
           auto *heap=b.heaps.data()+5*i;
           if(unknown){
             heap[4].insert(priority.use?priority(v,pop.q[i],i,head,adjustment):v.a,block,head);
             mask&=mask-1;
             continue;
           }
           if(keep[0]){
             float score=priority.use ?
               .5f*priority(v,pop.q[i],i,head,adjustment)+float(evidence(pop.q[i].ri)) : v.a-adjust;
             heap[0].insert(score,block,head);
           }
           if(keep[1])heap[1].insert(v.b-adjust,block,head);
           if(keep[2])heap[2].insert(v.c-adjust,block,head);
           if(keep[3])heap[3].insert(v.d-adjust,block,head);
           mask&=mask-1;
         }
       }
     }
   }
 });
 return combine(pop,workers,keep,actual,start);
}

// [[Rcpp::export]]
Rcpp::IntegerVector icicle_check_cpp(std::vector<std::string> files,
                         std::vector<std::string> indexes,std::vector<int> numbers){
 if(files.empty()||files.size()!=indexes.size()||files.size()!=numbers.size())
   Rcpp::stop("Expected paired SQLite and peak index files.");
 Rcpp::IntegerVector rows(files.size());
 for(size_t k=0;k<files.size();++k) {
   Meta m=readMeta(indexes[k],files[k],numbers[k]);
   File db(files[k]);
   Statement stmt(db,"SELECT (SELECT v FROM info WHERE k='version'),(SELECT v FROM info WHERE k='part'),"
     "(SELECT v FROM info WHERE k='rows'),(SELECT v FROM info WHERE k='block'),"
     "(SELECT v FROM info WHERE k='lo'),(SELECT v FROM info WHERE k='hi'),"
     "(SELECT v='DB5' FROM info WHERE k='phase'),(SELECT max(id) FROM blocks),"
     "(SELECT max(id) FROM data),(SELECT max(id) FROM labels)");
   if(!stmt.next())Rcpp::stop("Missing ICICLE metadata.");
   int last=(m.rows-1)/BS;
   int expected[]={1,m.part,m.rows,BS,LO,HI,1,last,last,last};
   for(int i=0;i<10;++i)
      if(sqlite3_column_type(stmt.s,i)==SQLITE_NULL||stmt.number(i)!=expected[i])
        Rcpp::stop("Inconsistent metadata for ICICLE part %d.",m.part);
   rows[k]=m.rows;
 }
 return rows;
}

// [[Rcpp::export]]
Rcpp::List icicle_fetch_cpp(Rcpp::IntegerMatrix ids,std::vector<std::string> files,std::vector<int> numbers,int ncores=8,bool intensities=true){
 auto start=Tick::now();
 if(ids.ncol()!=7)Rcpp::stop("Expected seven locator fields.");
 int n=ids.nrow();
 vector<int> ord(n);
 std::iota(ord.begin(),ord.end(),0);
 const int *m=ids.begin();
 if(numbers.size()!=files.size()||numbers.empty())Rcpp::stop("Missing index paths.");
 int slots[10];
 std::fill(slots,slots+10,-1);
 for(size_t i=0;i<numbers.size();++i){
    if(numbers[i]<0||numbers[i]>9||slots[numbers[i]]>=0)Rcpp::stop("Invalid part number.");
    slots[numbers[i]]=int(i);
 }
 auto part=[&](int i){return m[i]<0||m[i]>=100000000?-1:slots[m[i]/10000000];};
 for(int i:ord)if(part(i)<0||m[i+n]<0||m[i+n*2]<0||m[i+n*3]<0||m[i+n*6]<1||m[i+n*6]>NBIN)
   Rcpp::stop("Invalid row address.");
 std::sort(ord.begin(),ord.end(),[&](int i,int j){
   if(part(i)!=part(j))return part(i)<part(j);
   if(m[i+n]!=m[j+n])return m[i+n]<m[j+n];
   return m[i+n*2]<m[j+n*2];
 });
 vector<Work> work;
 int a=0;
 while(a<n){
   int b=a+1;
   while(b<n&&b-a<2048&&part(ord[b])==part(ord[a]))++b;
   work.push_back({part(ord[a]),a,b});a=b;
 }
 vector<string> keys(n),smiles(n);
 Rcpp::RawVector raw(intensities?size_t(n)*NBIN*4:0);
 unsigned char *ptr=raw.begin();
 int actual=schedule_jobs(work,threads(ncores),[&](int,const Work &w){
    File db(files[w.src]);
    Stream lab(db,"labels","s"),spec(db,"data","x");
    unsigned char record[72+4*NBIN];
    float tmp[NBIN];
    for(int u=w.first;u<w.last;++u){
       int i=ord[u],block=m[i+n],nnz=m[i+6*n];
       lab.select(block);
       auto full=lab.text(m[i+n*3]);
       keys[i]=full.substr(0,14);smiles[i]=full.substr(14);
       if(intensities){
         spec.select(block);spec.read(record,72+4*nnz,m[i+n*2]);
         decode(tmp,record,nnz);
         std::memcpy(ptr+size_t(i)*NBIN*4,tmp,NBIN*4);
       }
    }
 });
 return Rcpp::List::create(Rcpp::_["key"]=keys,Rcpp::_["smiles"]=smiles,Rcpp::_["raw"]=raw,
                   Rcpp::_["threads"]=actual,Rcpp::_["seconds"]=secs(start));
}
