#include <Rcpp.h>
#include <fstream>
#include <unordered_map>
#include <algorithm>
#include <cctype>

// Scan just the requested properties. Molecule blocks never leave this reader.
namespace {
struct RIStream {
  std::ifstream in;
  std::unordered_map<std::string,size_t> columns;
  RIStream(const std::string &path, Rcpp::CharacterVector tags) :
    in(path.c_str(), std::ios::binary) {
    if (!in) Rcpp::stop("Cannot open RI SDF file.");
    for (R_xlen_t i=0; i<tags.size(); ++i)
      columns.emplace(Rcpp::as<std::string>(tags[i]),i);
  }
  static std::string trim(const std::string &line) {
    size_t i=line.find_first_not_of(" \t\r");
    return i==std::string::npos ? "" : line.substr(i,line.find_last_not_of(" \t\r")-i+1);
  }
};
}

// [[Rcpp::export]]
SEXP ri_sdf_open_cpp(std::string path, Rcpp::CharacterVector tags) {
  return Rcpp::XPtr<RIStream>(new RIStream(path,tags),true);
}

// [[Rcpp::export]]
Rcpp::CharacterMatrix ri_sdf_read_cpp(SEXP handle, int count) {
  Rcpp::XPtr<RIStream> reader(handle);
  const int width=reader->columns.size();
  Rcpp::CharacterMatrix out(count,width);
  std::fill(out.begin(),out.end(),NA_STRING);
  int n=0, col=-1;
  bool pending=false;
  std::string line;
  while (n<count && std::getline(reader->in,line)) {
    if (line.compare(0,4,"$$$$")==0) {
      if (!pending) Rcpp::stop("Empty RI SDF record.");
      pending=false;
      col=-1;
      if ((++n % 1000)==0) Rcpp::checkUserInterrupt();
      continue;
    }
    if (line.empty() || line=="\r") {col=-1; continue;}
    pending=true;
    if (line[0]=='>') {
      col=-1;
      auto start=line.find('<'), end=line.find('>',start);
      if (start==std::string::npos || end==std::string::npos) continue;
      auto tag=RIStream::trim(line.substr(start+1,end-start-1));
      for (auto &ch:tag) ch=static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
      auto it=reader->columns.find(tag);
      if (it!=reader->columns.end()) col=it->second;
    } else if (col>=0) {
      if (out(n,col)!=NA_STRING) Rcpp::stop("Repeated RI SDF property in a single record.");
      out(n,col)=RIStream::trim(line);
      col=-1;
    }
  }
  if (reader->in.bad()) Rcpp::stop("I/O error reading RI SDF.");
  if (pending) Rcpp::stop("Incomplete RI SDF record (missing $$$$).");
  if (n==count) return out;
  if (!n) return Rcpp::CharacterMatrix(0,width);
  return out(Rcpp::Range(0,n-1),Rcpp::_);
}

// [[Rcpp::export]]
void ri_sdf_close_cpp(SEXP handle) {
  auto *ptr=static_cast<RIStream*>(R_ExternalPtrAddr(handle));
  if (ptr) {delete ptr; R_ClearExternalPtr(handle);}
}
