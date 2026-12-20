// Rerank the union of shortlists on the original (float32) intensities.
// The compact vectors play no role in the final similarity or score.
#include "icicle_cache.h"
#include "icicle_retention.h"

namespace ic {
constexpr int NFEATURE=20;
struct Similarity {
  double cross=0,xx=0,yy=0;
  inline void add(double u,double v,double weight=1.) {
    cross+=u*v*weight; xx+=u*u*weight; yy+=v*v*weight;
  }
  inline double value()const {
    return cross / std::sqrt(std::max(1e-40,xx*yy));
  }
};
struct Model {
  double idf[NBIN],b17[NBIN],coef[NFEATURE];
  explicit Model(const Rcpp::NumericVector& w) {
    if (w.size()!=NBIN+NFEATURE) Rcpp::stop("Incomplete ICICLE scoring weights.");
    for (double v:w) if (!std::isfinite(v)) Rcpp::stop("Non-finite ICICLE weight.");
    for (int j=0;j<NBIN;++j) {
      idf[j]=w[j];
      b17[j]=std::pow((j+LO)/100.,1.7);
    }
    for (int j=0;j<NFEATURE;++j) coef[j]=w[NBIN+j];
  }
};

// Conditional-logit covariates in the order used to train the model.
// A relative threshold is inclusive, allowing for float32 rounding.
inline void evaluate(const float* x,const float* y,const Model& model,
                     double ri_score,double* out,bool diagnostics) {
  using std::min;
  using std::max;
  using std::log;
  using std::sqrt;
  double sx=0,sy=0;
  int bx=0,by=0;
  for (int j=0;j<NBIN;++j) {
    if (x[j]>x[bx]) bx=j;
    if (y[j]>y[by]) by=j;
    sx+=x[j]; sy+=y[j];
  }
  if (!(sx>0 && sy>0)) throw std::runtime_error("Empty spectrum in ICICLE rescoring.");
  const double px=x[bx],py=y[by];
  Similarity cosine,stein,mass,weighted,idf;
  double affinity=0,overlap=0,divergence=0,tx=0,ty=0,tail=0;
  double left=0,right=0,max_x=0,max_y=0,sum=0,mean=0,second=0,ratio=0;
  int nx=0,ny=0,both=0,hx=0,hy=0,shared=0,major=0,found=0;
  for (int j=0;j<NBIN;++j) {
    if (!x[j] && !y[j]) continue;
    const double u=x[j]/sx,v=y[j]/sy,rx=x[j]/px,ry=y[j]/py;
    const double m=(j+LO)/100.,m2=m*m,sq=sqrt(u*v);
    const double a=u>0?std::pow(u,.6):0.,b=v>0?std::pow(v,.6):0.;
    cosine.add(u,v);
    stein.add(a,b,m2*m2*m2);
    mass.add(a,b,model.b17[j]);
    weighted.add(u,v,m2);
    idf.cross+=model.idf[j]*sq;
    idf.xx+=model.idf[j]*u;
    idf.yy+=model.idf[j]*v;
    affinity+=sq;
    overlap+=min(u,v);
    const double lu=u>0?log(u):0.,lv=v>0?log(v):0.;
    divergence+=(u*lu+v*lv-(u+v)*log((u+v)/2))*.5;
    bool ax=rx>=.000999999,ay=ry>=.000999999;
    nx+=ax; ny+=ay;
    if (ax && ay) {
      ++both; left+=u; right+=v;
      double d=lu-lv;
      sum+=sq; mean+=d*sq; second+=d*d*sq;
      if (std::abs(d)<.4) ratio+=sq;
    }
    bool mx=rx>=.00999999,my=ry>=.00999999;
    hx+=mx; hy+=my; shared+=mx && my;
    if (rx>=.04999995) { ++major; found+=my; }
    if (ry<.004999995) max_x=max(max_x,rx);
    if (rx<.004999995) max_y=max(max_y,ry);
    if (j+LO>=120) { tx+=u; ty+=v; tail+=sq; }
  }
  double sd=sum>0?sqrt(max(0.,second/sum-(mean/sum)*(mean/sum))):10.;
  double feature[NFEATURE]={
    stein.value(),mass.value(),cosine.value(),affinity,idf.value(),1.-divergence/log(2.),
    weighted.value(),double(found)/major,2.*shared/(hx+hy),2.*both/(nx+ny),overlap,
    right,left,tail/sqrt(max(1.e-40,tx*ty)),max_x,max_y,sd,ratio,y[bx]/py,x[by]/px
  };
  out[1]=feature[2]; out[2]=feature[0]; out[3]=feature[1]; out[4]=feature[3];
  double spectral=0;
  for (int k=0;k<NFEATURE;++k) {
    if (k<11 && k!=7) feature[k]=-log(max(0.,1.-feature[k])+.002);
    spectral+=model.coef[k]*feature[k];
    if (diagnostics) out[7+k]=feature[k];
  }
  out[5]=.5*spectral;
  out[6]=ri_score;
  out[0]=out[5]+out[6];
}
} // namespace ic

// [[Rcpp::export]]
Rcpp::NumericMatrix icicle_rank_cpp(Rcpp::NumericMatrix x,Rcpp::NumericVector ri,Rcpp::RawVector raw,
   Rcpp::IntegerMatrix ids,Rcpp::IntegerVector q,Rcpp::IntegerVector r,Rcpp::NumericVector weights,
   int ncores=8,bool diagnostics=false) {
  using namespace ic;
  const Model model(weights);
  int n=q.size(),nr=ids.nrow(),nq=x.ncol(),nf=diagnostics?7+NFEATURE:7;
  if (ri.size()!=nq || x.nrow()!=NBIN || ids.ncol()!=7 || size_t(raw.size())!=size_t(nr)*NBIN*4 || r.size()!=n)
    Rcpp::stop("Inconsistent reranking data.");
  vector<float> all(x.begin(),x.end());
  const unsigned char* src=raw.begin();
  const int *u=q.begin(),*v=r.begin(),*p=ids.begin();
  const double* tr=ri.begin();
  Rcpp::NumericMatrix result(nf,n);
  double* dst=result.begin();
  vector<Work> work;
  for (int i=0;i<n;i+=256) work.push_back({0,i,std::min(i+256,n)});
  schedule_jobs(work,threads(ncores),[&](int,const Work& w) {
    float s[NBIN];
    for (int i=w.first;i<w.last;++i) {
      int a=u[i]-1,b=v[i]-1;
      if (a<0 || a>=nq || b<0 || b>=nr) throw std::runtime_error("Invalid query or reference.");
      std::memcpy(s,src+size_t(b)*NBIN*4,NBIN*4);
      Retention evidence(p[b+4*nr],p[b+5*nr]);
      evaluate(all.data()+size_t(a)*NBIN,s,model,evidence(tr[a]),dst+size_t(i)*nf,diagnostics);
    }
  });
  return result;
}

// Conditional likelihood for training an optional local adjustment. Keep
// all candidates for a query together and normalise with log-sum-exp.
// [[Rcpp::export]]
Rcpp::List icicle_loss_cpp(Rcpp::NumericMatrix x, Rcpp::NumericVector offset,
    Rcpp::NumericVector target,Rcpp::IntegerVector sizes,Rcpp::NumericVector beta) {
  int p=x.nrow(),n=x.ncol();
  if (offset.size()!=n || target.size()!=n || beta.size()!=p)
    Rcpp::stop("Inconsistent conditional likelihood dimensions.");
  Rcpp::NumericVector gradient(p);
  const double* z=x.begin();
  double loss=0.;
  for (int j=0;j<p;++j) {
    loss+=3.*beta[j]*beta[j];
    gradient[j]=6.*beta[j];
  }
  std::vector<double> logits;
  int at=0;
  for (int k:sizes) {
    if (k<1 || k>n-at) Rcpp::stop("Invalid conditional group size.");
    logits.resize(k);
    for (int i=0;i<k;++i) {
      const double* col=z+size_t(at+i)*p;
      logits[i]=std::inner_product(col,col+p,beta.begin(),offset[at+i]);
    }
    double peak=*std::max_element(logits.begin(),logits.end()),denom=0.;
    for (int i=0;i<k;++i) {
      loss-=target[at+i]*(logits[i]-peak);
      logits[i]=std::exp(logits[i]-peak);
      denom+=logits[i];
    }
    loss+=std::log(denom);
    for (int i=0;i<k;++i) {
      double r=logits[i]/denom-target[at+i];
      const double* col=z+size_t(at+i)*p;
      for (int j=0;j<p;++j) gradient[j]+=r*col[j];
    }
    at+=k;
  }
  if (at!=n) Rcpp::stop("Incomplete conditional groups.");
  return Rcpp::List::create(Rcpp::_["loss"]=loss,Rcpp::_["gradient"]=gradient);
}
