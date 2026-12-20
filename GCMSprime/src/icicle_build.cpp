// Stream one temporary part in R-sized chunks. The SQLite copy keeps every
// positive float32 intensity in m/z 33..550. Only the retrieval index is lossy.
#include "icicle_index.h"

namespace ic {
struct Packed {
  Header header{};
  Compact compact{};
  unsigned char data[72 + 4*NBIN];
};

inline void encode(Packed& row, const double* values, const Weight& w) {
  Header& h = row.header;
  uint64_t bits[9]{};
  float x[NBIN];
  int index[NBIN];
  for (int j=0; j<NBIN; ++j) {
    x[j] = float(values[j]);
    if (!std::isfinite(values[j]) || values[j]<0 || !std::isfinite(x[j]))
      throw std::runtime_error("Invalid ICICLE intensity.");
    if (x[j]>0) {
      bits[j/64] |= uint64_t(1) << (j%64);
      std::memcpy(row.data+72+4*h.nnz, x+j, 4);
      index[h.nnz++] = j;
    }
  }
  std::memcpy(row.data,bits,72);
  if (h.nnz) {
    auto stronger = [&x](int a, int b) { return x[a]==x[b] ? a<b : x[a]>x[b]; };
    int n = std::min<int>(h.nnz,5);
    std::partial_sort(index,index+n,index+h.nnz,stronger);
    for (int k=0; k<n; ++k) h.ion[k] = LO+index[k];
    int used[NTH]{};
    for (int j=NBIN-1; j>=0 && used[NTH-1]<3; --j) {
      if (!x[j]) continue;
      for (int k=0; k<NTH && x[j]>limits[k]*x[index[0]]; ++k)
        if (used[k]<3) h.high[k][used[k]++] = j+LO;
    }
  }
  row.compact = packRow(h,row.data,w);
}

inline void create_tables(File& db, int part, int total) {
  db.exec("PRAGMA page_size=8192;"
          "CREATE TABLE info(k TEXT PRIMARY KEY, v TEXT);"
          "CREATE TABLE blocks(id INTEGER PRIMARY KEY,n INTEGER,lo INTEGER,hi INTEGER,h BLOB);"
          "CREATE TABLE data(id INTEGER PRIMARY KEY,x BLOB);"
          "CREATE TABLE labels(id INTEGER PRIMARY KEY,s BLOB);");
  Statement s(db,"INSERT INTO info VALUES(?,?)");
  auto meta = [&](const string& k,const string& v) { s.text(1,k); s.text(2,v); s.insert(); };
  meta("version","1");
  meta("part",std::to_string(part));
  meta("rows",std::to_string(total));
  meta("block",std::to_string(BS));
  meta("lo",std::to_string(LO));
  meta("hi",std::to_string(HI));
  meta("phase","DB5");
  meta("grid","ICICLE 0-based nominal bins");
  meta("ri_model","GCMSprime-PubChem-v1");
}
} // namespace ic

// [[Rcpp::export]]
void icicle_write_cpp(std::string file,std::string index,int part,int start,int total,
                      Rcpp::NumericMatrix y,Rcpp::IntegerMatrix ri,
                      Rcpp::CharacterVector keys,Rcpp::CharacterVector smiles,int ncores) {
  using namespace ic;
  int n=y.ncol();
  if (part<0 || part>9 || start<0 || total<1 || total>10000000 || start%BS ||
      n<1 || n>65536 || start>total-n || (n%BS && start+n!=total) ||
      y.nrow()!=NBIN || ri.nrow()!=2 || ri.ncol()!=n || keys.size()!=n || smiles.size()!=n)
    Rcpp::stop("Invalid ICICLE chunk.");
  if (start==0 && (std::filesystem::exists(path8(file)) || std::filesystem::exists(path8(index))))
    Rcpp::stop("The temporary index paths must be unused.");
  if (start && (filesize0(index)!=int64_t(sizeof(Meta))+int64_t(start)*int64_t(sizeof(Compact)) ||
                filesize0(file)<=0))
    Rcpp::stop("The temporary ICICLE files are inconsistent.");

  const double* values=y.begin();
  const int* pred=ri.begin();
  vector<int> order(n);
  std::iota(order.begin(),order.end(),0);
  std::stable_sort(order.begin(),order.end(),[&](int a,int b){return pred[2*a]<pred[2*b];});
  vector<string> label(n);
  for (int i=0;i<n;++i) {
    int j=order[i];
    if (pred[2*j]<0 || pred[2*j+1]<0 || keys[j]==NA_STRING || smiles[j]==NA_STRING)
      Rcpp::stop("Invalid ICICLE record at row %d.", start+j+1);
    label[i]=Rcpp::as<string>(keys[j]);
    if (label[i].size()!=14 || label[i].find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZ")!=string::npos)
      Rcpp::stop("Invalid ICICLE connectivity key.");
    label[i]+=Rcpp::as<string>(smiles[j]);
    if (label[i].size()>65535) Rcpp::stop("Unexpected ICICLE structure length.");
  }
  const Weight weights;
  vector<Packed> z(n);
  vector<Work> work;
  for (int i=0;i<n;i+=256) work.push_back({0,i,std::min(i+256,n)});
  schedule_jobs(work,threads(ncores),[&](int,const Work& task){
    for (int i=task.first;i<task.last;++i) {
      int j=order[i];
      Header& h=z[i].header;
      h.id=10000000*part+start+j;
      h.ri=pred[2*j];
      h.half=pred[2*j+1];
      encode(z[i],values+size_t(j)*NBIN,weights);
    }
  });

  Meta meta{};
  meta.part=part;
  meta.rows=total;
  std::ofstream out(path8(index),std::ios::binary | (start ? std::ios::app : std::ios::trunc));
  if (!start) out.write(reinterpret_cast<const char*>(&meta),sizeof(meta));
  {
    File db(file,true);
    if (!start) create_tables(db,part,total);
    db.exec("PRAGMA synchronous=NORMAL; PRAGMA temp_store=MEMORY; BEGIN IMMEDIATE;");
    Statement head(db,"INSERT INTO blocks VALUES(?,?,?,?,?)");
    Statement specs(db,"INSERT INTO data VALUES(?,?)");
    Statement names(db,"INSERT INTO labels VALUES(?,?)");
    vector<Header> headers(BS);
    vector<Compact> compact(BS);
    vector<unsigned char> data;
    string labels;
    for (int i=0;i<n;i+=BS) {
      int b=(start+i)/BS, size=std::min(n-i,BS);
      data.clear();
      labels.clear();
      for (int j=0;j<size;++j) {
        Packed& p=z[i+j];
        p.header.spectrum=p.compact.spectrum=uint32_t(data.size());
        p.header.label=p.compact.label=uint32_t(labels.size());
        headers[j]=p.header;
        compact[j]=p.compact;
        data.insert(data.end(),p.data,p.data+72+4*p.header.nnz);
        labels.append(label[i+j]);
        labels.push_back('\0');
      }
      head.parameter(1,b); head.parameter(2,size);
      head.parameter(3,headers[0].ri); head.parameter(4,headers[size-1].ri);
      head.bytes(5,headers.data(),size*sizeof(Header)); head.insert();
      specs.parameter(1,b); specs.bytes(2,data.data(),int(data.size())); specs.insert();
      names.parameter(1,b); names.bytes(2,labels.data(),int(labels.size())); names.insert();
      if (!out.write(reinterpret_cast<const char*>(compact.data()),size*sizeof(Compact)))
        Rcpp::stop("Cannot write ICICLE index. Check available disk space.");
    }
    if (start+n==total) db.exec("CREATE INDEX byri ON blocks(hi,lo)");
    db.exec("COMMIT");
  }
  out.close();
  if (!out) Rcpp::stop("Cannot close ICICLE index.");
  if (start+n==total) {
    meta.sqlite_bytes=filesize0(file);
    std::fstream f(path8(index),std::ios::binary | std::ios::in | std::ios::out);
    f.write(reinterpret_cast<const char*>(&meta),sizeof(meta));
    f.close();
    if (!f) Rcpp::stop("Cannot complete ICICLE index.");
  }
}
