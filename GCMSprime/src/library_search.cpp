#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;
struct Match { int id, group, ions; double distance, ri, ordering; };
static bool better(const Match& a, const Match& b, double query_ri) {
  if(a.ordering!=b.ordering) return a.ordering<b.ordering;
  double da=std::isfinite(a.ri)&&std::isfinite(query_ri)?std::abs(a.ri-query_ri):INFINITY;
  double db=std::isfinite(b.ri)&&std::isfinite(query_ri)?std::abs(b.ri-query_ri):INFINITY;
  return da!=db?da<db:a.id<b.id;
}
// Twice the scalar Poisson Bregman gap, stable near equality. Combining
// nonnegative gaps avoids cancellation amplified by large query count totals.
static double poisson_gap(double y,double mu) {
  if(y==mu) return 0.;
  if(y<=0) return 2*mu;
  double z=(y-mu)/mu;
  if(std::abs(z)<1e-4)
    return mu*z*z*(1-z/3+z*z/6-z*z*z/10+z*z*z*z/15);
  return 2*std::max(0.,y*std::log(y/mu)-(y-mu));
}
static int search_threads(int threads) {
#ifdef _OPENMP
  return std::max(1,std::min(threads,omp_get_max_threads()));
#else
  return 1;
#endif
}
// All R objects and work buffers are prepared before entering OpenMP workers.
// [[Rcpp::export]]
DataFrame library_search_cpp(NumericMatrix query, S4 library, NumericVector mass,
    List indices, NumericVector query_ri, double tolerance, int top,
    IntegerVector methods, int threads, NumericVector ion_weights,
    LogicalVector count_known, int reference_mode, IntegerVector groups, int min_shared) {
  IntegerVector ptr=library.slot("p"),row=library.slot("i");NumericVector values=library.slot("x");
  const int d=query.nrow(),nq=query.ncol(),nl=ptr.size()-1,nm=methods.size();
  const double *raw=REAL(query),*v=REAL(values),*qr=REAL(query_ri),*w=REAL(ion_weights);
  const int *ip=INTEGER(ptr),*ir=INTEGER(row),*which=INTEGER(methods),*known=LOGICAL(count_known);
  const int *group = groups.size() ? INTEGER(groups) : nullptr;
  if ((group && groups.size() != nl) || min_shared < 0) stop("Invalid reference groups or ion count.");
  bool use[7]={false,false,false,false,false,false,false};for(int z:methods) use[z-1]=true;
  bool need_cos=use[1]||use[5],need_stein=use[0]||use[6];
  double wmax=*std::max_element(ion_weights.begin(),ion_weights.end());
  const double LOG2 = std::log(2.0);
  const double HALF_LOG2 = 0.5 * LOG2;
  const double INV_WMAX = 1.0 / wmax;
  const double INV_WMAX_LOG2 = 1.0 / (wmax * LOG2);
  // Flatten per-library RI vectors into a contiguous CSR array (avoids nl heap allocations).
  std::vector<int> ri_ptr(nl + 1, 0);
  std::vector<double> ri_val;
  ri_val.reserve((size_t)nl * 2);
  for(int j=0;j<nl;++j) {
    NumericVector r=indices[j];
    const double *rp = REAL(r);
    const int rn = r.size();
    for(int t=0;t<rn;++t) ri_val.push_back(rp[t]);
    ri_ptr[j+1] = (int)ri_val.size();
  }
  threads=search_threads(threads);
  std::vector<double> n(nq),m(nl),qnorm(nq),lnorm(nl),qwnorm(nq),lwnorm(nl),
    inv_qnorm(nq),inv_lnorm(nl),inv_qwnorm(nq),inv_lwnorm(nl),
    qa(nq),la(nl),qp((size_t)d*nq),
    qw(need_stein ? (size_t)d*nq : 0),qs(use[2] ? (size_t)d*nq : 0),
    lp(values.size()),lp_w(need_cos ? values.size() : 0),
    lw_w(need_stein ? values.size() : 0),ls(use[2] ? values.size() : 0),
    mass_weight(d);
  double largest=*std::max_element(mass.begin(),mass.end());
  for(int k=0;k<d;++k) mass_weight[k]=std::pow(mass[k]/largest,3.);
  const bool need_gap=use[2]||use[3]||use[4];
  for(int i=0;i<nq;++i) {
    double sum=0;
    const size_t base=(size_t)d*i;
    for(int k=0;k<d;++k) sum+=raw[k+base];
    n[i]=sum;
    if(sum<=0) continue;
    const double inv_n=1.0/sum;
    double a_sum=0, cn=0, wn=0;
    for(int k=0;k<d;++k) {
      const size_t at=k+base;
      const double z=raw[at]*inv_n;
      qp[at]=z;
      if(z<=0) continue;
      a_sum+=w[k]*z;
      if(use[2]) qs[at]=std::sqrt(z);
      if(need_cos) cn+=w[k]*z*z;
      if(need_stein) {
        const double qwk=std::pow(z,.6)*mass_weight[k];
        qw[at]=qwk;
        wn+=w[k]*qwk*qwk;
      }
    }
    qa[i]=a_sum;qnorm[i]=cn;qwnorm[i]=wn;
    inv_qnorm[i]=cn>0 ? 1.0/std::sqrt(cn) : 0.0;
    inv_qwnorm[i]=wn>0 ? 1.0/std::sqrt(wn) : 0.0;
  }
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static) if(threads>1 && nl>=256)
#endif
  for(int j=0;j<nl;++j) {
    double sum=0;
    const int p0=ip[j], p1=ip[j+1];
    for(int a=p0;a<p1;++a) sum+=v[a];
    m[j]=sum;
    if(sum<=0) continue;
    const double inv_m=1.0/sum;
    double a_sum=0, cn=0, wn=0;
    for(int a=p0;a<p1;++a) {
      const int k=ir[a];
      const double z=v[a]*inv_m;
      const double wk=w[k];
      lp[a]=z;
      a_sum+=wk*z;
      if(use[2]) ls[a]=std::sqrt(z);
      if(need_cos) { lp_w[a]=wk*z; cn+=wk*z*z; }
      if(need_stein) {
        const double lwk=std::pow(z,.6)*mass_weight[k];
        lw_w[a]=wk*lwk;
        wn+=wk*lwk*lwk;
      }
    }
    la[j]=a_sum;lnorm[j]=cn;lwnorm[j]=wn;
    inv_lnorm[j]=cn>0 ? 1.0/std::sqrt(cn) : 0.0;
    inv_lwnorm[j]=wn>0 ? 1.0/std::sqrt(wn) : 0.0;
  }
  const double *qp_data=qp.data(), *qw_data=qw.data(), *qs_data=qs.data();
  const double *lp_data=lp.data(), *lpw_data=lp_w.data(), *lww_data=lw_w.data(), *ls_data=ls.data();
  const double *ri_data=ri_val.data();
  const bool check_tol=std::isfinite(tolerance);

  // Build sorted (RI, j) index once for O(log nl) candidate prefiltering when RI tolerance is finite.
  std::vector<std::pair<double, int>> ri_sorted;
  if (check_tol) {
    ri_sorted.reserve(ri_val.size());
    for (int j = 0; j < nl; ++j) {
      if (m[j] <= 0 || la[j] <= 0 || (ip[j + 1] - ip[j]) < min_shared) continue;
      for (int t = ri_ptr[j]; t < ri_ptr[j + 1]; ++t) {
        if (std::isfinite(ri_data[t])) ri_sorted.emplace_back(ri_data[t], j);
      }
    }
    std::sort(ri_sorted.begin(), ri_sorted.end(),
      [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
        return a.first < b.first || (a.first == b.first && a.second < b.second);
      });
  }

  std::vector<std::vector<Match>> output((size_t)nq*nm);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<int> seen_q;
    std::vector<int> cand_pos;
    std::vector<int> cand_j;
    std::vector<double> cand_near;
    std::vector<double> cand_delta;
    if (check_tol) {
      seen_q.assign(nl, -1);
      cand_pos.assign(nl, -1);
      cand_j.reserve(256);
      cand_near.reserve(256);
      cand_delta.reserve(256);
    }
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
    for(int i=0;i<nq;++i) {
      if(n[i]<=0||qa[i]<=0) continue;
      const size_t qbase=(size_t)d*i;
      const double *qpi=qp_data+qbase;
      const double *qwi=need_stein ? qw_data+qbase : nullptr;
      const double *qsi=use[2] ? qs_data+qbase : nullptr;
      const double qri=qr[i], ni=n[i], qai=qa[i];
      const bool qri_fin=std::isfinite(qri);
      const double iqn=inv_qnorm[i], iqwn=inv_qwnorm[i];

      const bool use_ri_index = check_tol && qri_fin;
      int n_cand = nl;
      if (use_ri_index) {
        cand_j.clear();
        cand_near.clear();
        cand_delta.clear();
        const double lo_v = qri - tolerance - 1e-9;
        const double hi_v = qri + tolerance + 1e-9;
        auto it_lo = std::lower_bound(ri_sorted.begin(), ri_sorted.end(),
          std::make_pair(lo_v, -1),
          [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first < b.first; });
        for (auto it = it_lo; it != ri_sorted.end() && it->first <= hi_v; ++it) {
          const double r = it->first;
          const double diff = std::abs(r - qri);
          if (diff > tolerance) continue;
          const int j = it->second;
          if (seen_q[j] != i) {
            seen_q[j] = i;
            cand_pos[j] = (int)cand_j.size();
            cand_j.push_back(j);
            cand_near.push_back(r);
            cand_delta.push_back(diff);
          } else {
            const int idx_c = cand_pos[j];
            if (diff < cand_delta[idx_c]) {
              cand_delta[idx_c] = diff;
              cand_near[idx_c] = r;
            }
          }
        }
        n_cand = (int)cand_j.size();
      }

      for(int ci=0;ci<n_cand;++ci) {
        const int j = use_ri_index ? cand_j[ci] : ci;
        if(!use_ri_index && (m[j]<=0||la[j]<=0)) continue;
        const int p0=ip[j], p1=ip[j+1];
        if(!use_ri_index && (p1-p0<min_shared)) continue;
        double near=NA_REAL,delta=INFINITY;
        if (use_ri_index) {
          near = cand_near[ci];
          delta = cand_delta[ci];
        } else if(qri_fin) {
          const int r0=ri_ptr[j], r1=ri_ptr[j+1];
          for(int t=r0;t<r1;++t) {
            const double r=ri_data[t];
            if(std::isfinite(r)) {
              const double diff=std::abs(r-qri);
              if(diff<delta) { delta=diff; near=r; }
            }
          }
        }
        if(check_tol&&delta>tolerance) continue;
      int ions = 0;
      const bool balanced=reference_mode==1||(reference_mode==0&&!known[j]);
      double dot=0,wdot=0,hgap=0,jgap=0,dgap=0,shared_q=0,shared_l=0;
      if(!need_gap) {
        // Fast path for Stein-Scott / cosine / angular methods (no log/sqrt per ion).
        for(int a=p0;a<p1;++a) {
          const int k=ir[a];
          const double qval=qpi[k];
          if(qval<=0||w[k]<=0||v[a]<=0) continue;
          ++ions;
          if(need_cos) dot+=qval*lpw_data[a];
          if(need_stein) wdot+=qwi[k]*lww_data[a];
        }
      } else {
        const double mj=m[j];
        const bool need_jgap=use[3]||(use[4]&&balanced);
        const bool need_dgap=use[4]&&!balanced;
        const double alpha=need_dgap?(ni>=mj?1.0/(1.0+mj/ni):(ni/mj)/(1.0+ni/mj)):0.0;
        const double beta=need_dgap?(mj>=ni?1.0/(1.0+ni/mj):(mj/ni)/(1.0+mj/ni)):0.0;
        for(int a=p0;a<p1;++a) {
          const int k=ir[a];
          const double qval=qpi[k];
          if(qval<=0||w[k]<=0||v[a]<=0) continue;
          ++ions;
          const double wk=w[k], lval=lp_data[a];
          if(need_cos) dot+=qval*lpw_data[a];
          if(need_stein) wdot+=qwi[k]*lww_data[a];
          shared_q+=wk*qval;shared_l+=wk*lval;
          if(use[2]) {const double diff=qsi[k]-ls_data[a];hgap+=.5*wk*diff*diff;}
          if(need_jgap) {
            const double r=.5*qval+.5*lval;
            jgap+=.25*wk*(poisson_gap(qval,r)+poisson_gap(lval,r));
          }
          if(need_dgap) {
            const double r=alpha*qval+beta*lval;
            dgap+=wk*(ni*poisson_gap(qval,r)+mj*poisson_gap(lval,r));
          }
        }
      }
      if (ions < min_shared) continue;
      const double cosine=(iqn>0&&inv_lnorm[j]>0)?std::min(1.,std::max(0.,(dot*iqn)*inv_lnorm[j])):NA_REAL;
      const double stein=(iqwn>0&&inv_lwnorm[j]>0)?std::min(1.,std::max(0.,(wdot*iqwn)*inv_lwnorm[j])):NA_REAL;
      double distance[7]={std::isfinite(stein)?std::max(0.,1-stein*stein):INFINITY,
        std::isfinite(cosine)?std::max(0.,1-cosine*cosine):INFINITY,
        INFINITY,INFINITY,INFINITY,0,0};
      if(need_gap) {
        const double unmatched_q=std::max(0.,qai-shared_q),unmatched_l=std::max(0.,la[j]-shared_l);
        const double js=jgap+HALF_LOG2*(unmatched_q+unmatched_l);
        if(use[2]) distance[2]=std::sqrt((hgap+.5*(unmatched_q+unmatched_l))*INV_WMAX);
        if(use[3]) distance[3]=std::sqrt(js*INV_WMAX_LOG2);
        if(use[4]) distance[4]=balanced?4*ni*js:dgap+2*(ni*unmatched_q*std::log1p(m[j]/ni)+m[j]*unmatched_l*std::log1p(ni/m[j]));
      }
      for(int z=0;z<nm;++z) {
        int method=which[z]-1;
        // Select angular hits with the cosine key to preserve ordering even at
        // machine precision; calculate acos only for retained candidates.
        double key=method==5?distance[1]:method==6?distance[0]:distance[method];
        if(!std::isfinite(key)) continue;
        auto &out=output[i+(size_t)nq*z];Match hit={j+1,group ? group[j] : j,ions,distance[method],near,key};
        if((int)out.size()==top&&!better(hit,out.back(),qri)) continue;
        if (group) {
          auto prev = std::find_if(out.begin(), out.end(), [&](const Match& old) {return old.group == hit.group;});
          if (prev != out.end()) {
            if (!better(hit, *prev, qri)) continue;
            out.erase(prev);
          }
        }
        if(method==5) hit.distance=std::acos(cosine);
        if(method==6) hit.distance=std::acos(stein);
        auto pos=std::lower_bound(out.begin(),out.end(),hit,
          [qri](const Match& a,const Match& b){return better(a,b,qri);});
        out.insert(pos,hit);if((int)out.size()>top) out.pop_back();
      }
      }
    }
  }
  int length=0;for(auto &a:output) length+=a.size();
  IntegerVector qi(length),id(length),method(length),shared(length);NumericVector dist(length),rval(length),total(length),effective(length),ordering(length);
  int at=0;
  for(int z=0;z<nm;++z) for(int i=0;i<nq;++i) for(auto &a:output[i+(size_t)nq*z]) {
    int j=a.id-1;bool balanced=reference_mode==1||(reference_mode==0&&!known[j]);
    qi[at]=i+1;id[at]=a.id;shared[at]=a.ions;method[at]=which[z];dist[at]=a.distance;rval[at]=a.ri;
    total[at]=m[j];effective[at]=balanced?n[i]:m[j];ordering[at]=a.ordering;++at;
  }
  return DataFrame::create(_["query"]=qi,_["library_id"]=id,_["shared_ions"]=shared,_["method"]=method,
    _["distance"]=dist,_["library_RI"]=rval,_["library_total"]=total,
    _["reference_total"]=effective,_["ordering"]=ordering);
}

// [[Rcpp::export]]
List ion_frequency_cpp(S4 library,double relative,int threads) {
  IntegerVector ptr=library.slot("p"),row=library.slot("i"),dim=library.slot("Dim");
  NumericVector val=library.slot("x");int d=dim[0],nl=dim[1];threads=search_threads(threads);
  const int *p=INTEGER(ptr),*r=INTEGER(row);const double *x=REAL(val);
  struct alignas(64) WorkerCount { int used = 0; };
  std::vector<int> freq((size_t)d*threads);
  std::vector<WorkerCount> used(threads);
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for(int j=0;j<nl;++j) {
    int worker=0;
#ifdef _OPENMP
    worker=omp_get_thread_num();
#endif
    double peak=0;for(int a=p[j];a<p[j+1];++a) peak=std::max(peak,x[a]);
    if(peak<=0) continue;
    ++used[worker].used;
    int *f = freq.data() + (size_t)d * worker;
    const double cutoff = relative * peak;
    for(int a=p[j];a<p[j+1];++a)
      if(x[a]>0&&x[a]>=cutoff) ++f[r[a]];
  }
  NumericVector count(d);int n=0;
  for(int worker=0;worker<threads;++worker) {
    n+=used[worker].used;for(int k=0;k<d;++k) count[k]+=freq[k+(size_t)d*worker];
  }
  return List::create(_["frequency"]=count,_["spectra"]=n);
}
