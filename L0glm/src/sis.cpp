// Efficient-score screening without design-sized squares or channel Hessians.
#include "eigen_diagnostics.h"
#include "bed_input.h"
// Older Boost headers expose auto_ptr compatibility overloads under C++17.
// Keep dependency diagnostics local, preserving warnings for our own code.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
#include <bigmemory/MatrixAccessor.hpp>
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif
#include <queue>
#include <algorithm>
#include <exception>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;
using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace {
using ConstMatrix=Eigen::Map<const MatrixXd>;
using ConstVector=Eigen::Map<const VectorXd>;
ConstMatrix sis_matrix(SEXP x) {
  NumericMatrix value(x);
  return ConstMatrix(value.begin(),value.nrow(),value.ncol());
}
ConstVector sis_vector(SEXP x) {
  NumericVector value(x);
  return ConstVector(value.begin(),value.size());
}

// R objects are unpacked on the main thread; workers use read-only Eigen views.
struct SisContext {
  ConstMatrix score, weight, nuisance, correction, probability, means, basis;
  ConstVector inverse, e, prefix;
  VectorXd wn;
  const int *rows, *groups;
  int n, r, q;
  bool cox, multinomial, one_sided, identity_rows;
  SisContext(const List& x) : score(sis_matrix(x["score"])), weight(sis_matrix(x["weight"])),
    nuisance(sis_matrix(x["nuisance"])), correction(sis_matrix(x["correction"])),
    probability(sis_matrix(x["probability"])), means(sis_matrix(x["means"])), basis(sis_matrix(x["basis"])),
    inverse(sis_vector(x["inverse"])), e(sis_vector(x["e"])), prefix(sis_vector(x["prefix"])),
    rows(INTEGER(x["rows"])), groups(INTEGER(x["groups"])), n(score.rows()), r(score.cols()),
    q(nuisance.cols()), cox(as<bool>(x["cox"])),
    multinomial(as<bool>(x["multinomial"])), one_sided(as<bool>(x["one_sided"])), identity_rows(true) {
    for (int i=0;i<n;++i) if (rows[i]!=i+1) { identity_rows=false; break; }
    if (r>=1 && q>=1) wn = weight.col(0).cwiseProduct(nuisance.col(0));
  }
};

struct SisFeature {
  const SisContext& c;
  VectorXd U, diagonal, classes;
  MatrixXd I, A, class_cross;
  double risk=0, risk_correction=0;
  int last_group=0;
  SisFeature(const SisContext& context) : c(context), U(VectorXd::Zero(c.r)),
    diagonal(VectorXd::Zero(c.r)), classes(VectorXd::Zero(c.probability.cols())),
    I(MatrixXd::Zero(c.multinomial?c.r:0,c.multinomial?c.r:0)),
    A(MatrixXd::Zero(c.r,c.multinomial?c.q*c.r:c.q)),
    class_cross(MatrixXd::Zero(c.probability.cols(),c.multinomial?c.q:0)) {}
  void reset() {
    U.setZero();diagonal.setZero();classes.setZero();I.setZero();A.setZero();class_cross.setZero();
    risk=0;risk_correction=0;last_group=0;
  }
  void add(int i, double x) {
    if (!std::isfinite(x)) throw std::runtime_error("X must contain only finite values.");
    if (x==0) return;
    for (int a=0;a<c.r;++a) U[a]+=x*c.score(i,a);
    if (c.multinomial) {
      const double h=x*c.weight(i,0), h2=x*h;
      for (int k=0;k<classes.size();++k) {
        classes[k]+=h2*c.probability(i,k);
        for (int j=0;j<c.q;++j) class_cross(k,j)+=h*c.nuisance(i,j)*c.probability(i,k);
      }
      for (int a=0;a<c.r;++a) for (int b=0;b<c.r;++b) {
        const double product=c.means(i,a)*c.means(i,b);
        I(a,b)-=h2*product;
        for (int j=0;j<c.q;++j) A(a,j+b*c.q)-=h*c.nuisance(i,j)*product;
      }
    } else {
      for (int a=0;a<c.r;++a) {
        diagonal[a]+=x*x*c.weight(i,a);
        for (int j=0;j<c.q;++j) A(a,j)+=x*c.nuisance(i,j)*(c.cox?1:c.weight(i,a));
      }
      if (c.cox) {
        int group=c.groups[i]-1;
        risk_correction+=risk*risk*(c.prefix[group]-c.prefix[last_group]);
        risk+=c.e[i]*x; last_group=group;
      }
    }
  }
  std::pair<double,int> finish() {
    double statistic=0;
    if (c.multinomial) {
      ConstMatrix Q(c.basis.data(),c.basis.rows(),c.r);
      I+=Q.transpose()*classes.asDiagonal()*Q;
      const double cutoff=I.norm()*1e-12;
      for (int j=0;j<c.q;++j) {
        MatrixXd block=Q.transpose()*class_cross.col(j).asDiagonal()*Q;
        for (int a=0;a<c.r;++a) for (int b=0;b<c.r;++b) A(a,j+b*c.q)+=block(a,b);
      }
      if (c.q) {
        ConstMatrix G(c.inverse.data(),c.q*c.r,c.q*c.r);
        ConstVector correction(c.correction.data(),c.q*c.r);
        U-=A*correction; I-=A*G*A.transpose();
      }
      Eigen::SelfAdjointEigenSolver<MatrixXd> eig((I+I.transpose())/2);
      if (eig.info()!=Eigen::Success) throw std::runtime_error("Screening information eigensolve failed.");
      VectorXd projection=eig.eigenvectors().transpose()*U;
      for (int j=0;j<c.r;++j) if (eig.eigenvalues()[j]>cutoff)
        statistic+=projection[j]*projection[j]/eig.eigenvalues()[j];
    } else {
      const VectorXd raw_information=diagonal;
      if (c.cox) diagonal[0]-=risk_correction+risk*risk*(c.prefix[c.prefix.size()-1]-c.prefix[last_group]);
      for (int a=0;a<c.r;++a) {
        const double cutoff=std::abs(raw_information[a])*1e-12;
        if (c.q) {
          ConstMatrix G(c.inverse.data()+a*c.q*c.q,c.q,c.q);
          ConstVector correction(c.correction.data()+a*c.q,c.q);
          U[a]-=A.row(a).dot(correction);
          diagonal[a]-=(A.row(a)*G*A.row(a).transpose())(0,0);
        }
        const double u=c.one_sided?std::max(0.0,U[a]):U[a];
        if (diagonal[a]>cutoff) statistic+=u*u/diagonal[a];
      }
    }
    return {statistic,c.r==1?(U[0]>0)-(U[0]<0):NA_INTEGER};
  }
};

// The common single-response/null-intercept case needs only scalar reductions.
// Fast branch-free contiguous loop enables SIMD FMA auto-vectorisation.
std::pair<double,int> sis_scalar(const SisContext& c,const double* x,const int* rows=nullptr) {
  const int n=c.n;
  const double* sc=c.score.data();
  const double* wt=c.weight.data();
  double U=0,I=0,A=0;
  if (!rows && c.identity_rows) {
    if (c.q) {
      const double* wn=c.wn.data();
      for (int i=0;i<n;++i) {
        const double v=x[i];
        U+=v*sc[i]; I+=v*v*wt[i]; A+=v*wn[i];
      }
    } else {
      for (int i=0;i<n;++i) {
        const double v=x[i];
        U+=v*sc[i]; I+=v*v*wt[i];
      }
    }
    if (!std::isfinite(U)||!std::isfinite(I)||!std::isfinite(A)) {
      for (int i=0;i<n;++i) if (!std::isfinite(x[i]))
        throw std::runtime_error("X must contain only finite values.");
    }
  } else if (rows) {
    if (c.q) {
      const double* wn=c.wn.data();
      for (int i=0;i<n;++i) {
        const double v=x[rows[i]];
        U+=v*sc[i]; I+=v*v*wt[i]; A+=v*wn[i];
      }
    } else {
      for (int i=0;i<n;++i) {
        const double v=x[rows[i]];
        U+=v*sc[i]; I+=v*v*wt[i];
      }
    }
    if (!std::isfinite(U)||!std::isfinite(I)||!std::isfinite(A)) {
      for (int i=0;i<n;++i) if (!std::isfinite(x[rows[i]]))
        throw std::runtime_error("X must contain only finite values.");
    }
  } else {
    const int* r=c.rows;
    if (c.q) {
      const double* wn=c.wn.data();
      for (int i=0;i<n;++i) {
        const double v=x[r[i]-1];
        U+=v*sc[i]; I+=v*v*wt[i]; A+=v*wn[i];
      }
    } else {
      for (int i=0;i<n;++i) {
        const double v=x[r[i]-1];
        U+=v*sc[i]; I+=v*v*wt[i];
      }
    }
    if (!std::isfinite(U)||!std::isfinite(I)||!std::isfinite(A)) {
      for (int i=0;i<n;++i) if (!std::isfinite(x[r[i]-1]))
        throw std::runtime_error("X must contain only finite values.");
    }
  }
  const double cutoff=I*1e-12;
  if (c.q) { U-=A*c.correction(0,0); I-=A*A*c.inverse[0]; }
  const double u=c.one_sided?std::max(0.0,U):U;
  return {I>cutoff?u*u/I:0,(U>0)-(U<0)};
}

struct SisResults {
  using Entry=std::pair<double,int>;
  using Heap=std::priority_queue<Entry,std::vector<Entry>,std::greater<Entry>>;
  struct alignas(64) PaddedHeap { Heap heap; };
  std::vector<PaddedHeap> heaps;
  NumericVector statistics;
  IntegerVector signs;
  double* statistic_data;
  int* sign_data;
  int count;
  bool full;
  SisResults(int p,int k,bool keep,int threads) : heaps(threads),statistics(keep?p:0),signs(keep?p:0),
    statistic_data(statistics.begin()),sign_data(signs.begin()),count(std::min(p,k)),full(keep) {}
  void retain(Heap& heap,Entry entry) {
    if (heap.size()<static_cast<std::size_t>(count)) heap.push(entry);
    else if (entry>heap.top()) {heap.pop();heap.push(entry);}
  }
  void add(int thread,int j,const std::pair<double,int>& result) {
    if (!std::isfinite(result.first)||result.first<0) throw std::runtime_error("Undefined screening statistic.");
    if (full) { statistic_data[j]=result.first; sign_data[j]=result.second; }
    retain(heaps[thread].heap,{result.first,-j});
  }
  List finish(int threads) {
    Heap heap;
    for (auto& slot:heaps) while (!slot.heap.empty()) {retain(heap,slot.heap.top());slot.heap.pop();}
    IntegerVector indices(count);NumericVector top(count);
    for (int i=count-1;i>=0;--i) {indices[i]=1-heap.top().second;top[i]=heap.top().first;heap.pop();}
    return List::create(_["indices"]=indices,_["top_statistics"]=top,
      _["nthreads"]=threads,_["statistics"]=full?static_cast<SEXP>(statistics):R_NilValue,
      _["sign"]=full?static_cast<SEXP>(signs):R_NilValue);
  }
};
}

// [[Rcpp::export]]
List sis_score_cpp(SEXP design,List context,int nsis,bool full,int nthreads=1) {
  SisContext c(context);
  if (nsis<1) stop("nsis must be positive.");
  if (nthreads<1) stop("nthreads must be positive.");
  const bool sparse=Rf_isS4(design);
  const double* values;
  const int *ptr=nullptr,*row=nullptr;
  int p,n;
  if (sparse) {
    S4 X(design);IntegerVector dims=X.slot("Dim");
    n=dims[0];p=dims[1];values=REAL(X.slot("x"));
  } else {
    NumericMatrix X(design);n=X.nrow();p=X.ncol();values=X.begin();
  }
  if (n!=c.n || p<1) stop("Invalid screening design dimensions.");
  if (sparse) {S4 X(design);ptr=INTEGER(X.slot("p"));row=INTEGER(X.slot("i"));}
  int threads=1;
#ifdef _OPENMP
  threads=std::min(nthreads,std::min(p,omp_get_num_procs()));
#endif
  SisResults result(p,nsis,full,threads);
  std::vector<int> inverse_rows(c.n);
  for (int i=0;i<c.n;++i) inverse_rows[c.rows[i]-1]=i;
  std::vector<std::exception_ptr> errors(threads);
  const bool scalar=!c.cox&&!c.multinomial&&c.r==1&&c.q<=1;
  int used=1;
  // Bounded batches allow main-thread interrupt/error checks between regions.
  const int batch=1024*std::min(threads,64);
  for (int first=0;first<p;) {
    const int last=first+std::min(batch,p-first);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if(threads>1)
#endif
    {
      int thread=0,team=1;
#ifdef _OPENMP
      thread=omp_get_thread_num();team=omp_get_num_threads();
#endif
      if (thread==0) used=std::max(used,team);
      const int begin=first+static_cast<long long>(last-first)*thread/team;
      const int end=first+static_cast<long long>(last-first)*(thread+1)/team;
      try {
        SisFeature feature(c);
        std::vector<std::pair<int,double>> ordered;
        for (int j=begin;j<end;++j) {
          if (!sparse && scalar) result.add(thread,j,sis_scalar(c,values+static_cast<R_xlen_t>(j)*n));
          else {
            feature.reset();
            if (sparse && c.cox) {
              ordered.clear();ordered.reserve(ptr[j+1]-ptr[j]);
              for (int k=ptr[j];k<ptr[j+1];++k) ordered.emplace_back(inverse_rows[row[k]],values[k]);
              std::sort(ordered.begin(),ordered.end());
              for (const auto& value:ordered) feature.add(value.first,value.second);
            } else if (sparse) {
              for (int k=ptr[j];k<ptr[j+1];++k) feature.add(inverse_rows[row[k]],values[k]);
            } else for (int i=0;i<c.n;++i) feature.add(i,values[static_cast<R_xlen_t>(j)*n+c.rows[i]-1]);
            result.add(thread,j,feature.finish());
          }
        }
      } catch (...) {errors[thread]=std::current_exception();}
    }
    for (const auto& error:errors) if (error) std::rethrow_exception(error);
    checkUserInterrupt();first=last;
  }
  return result.finish(used);
}

// [[Rcpp::export]]
List sis_bigmemory_score_cpp(SEXP address,IntegerVector samples,
  IntegerVector columns,List context,int nsis,bool full,int nthreads=1) {
  XPtr<BigMatrix> matrix(address);
  if(matrix->matrix_type()!=8 || matrix->separated_columns())
    stop("Native screening requires a non-separated double big.matrix.");
  MatrixAccessor<double> access(*matrix);
  SisContext c(context);
  const int count=columns.size();
  if(samples.size()!=c.n || !count || nsis<1 || nthreads<1)
    stop("Invalid backing-file screening dimensions.");
  for(int i:samples)if(i<1||i>access.nrow())stop("Backing sample index out of range.");
  for(int j:columns)if(j<1||j>access.ncol())stop("Backing column index out of range.");
  std::vector<int> rows(c.n);
  for(int i=0;i<c.n;++i)rows[i]=samples[c.rows[i]-1]-1;
  int threads=1,used=1;
#ifdef _OPENMP
  threads=std::min(nthreads,std::min(count,omp_get_num_procs()));
#endif
  SisResults result(count,nsis,full,threads);
  std::vector<std::exception_ptr> errors(threads);
  const bool scalar=!c.cox&&!c.multinomial&&c.r==1&&c.q<=1;
  const int batch=1024*std::min(threads,64);
  for(int first=0;first<count;) {
    const int last=first+std::min(batch,count-first);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if(threads>1)
#endif
    {
      int thread=0,team=1;
#ifdef _OPENMP
      thread=omp_get_thread_num();team=omp_get_num_threads();
#endif
      if(thread==0)used=std::max(used,team);
      const int begin=first+static_cast<long long>(last-first)*thread/team;
      const int end=first+static_cast<long long>(last-first)*(thread+1)/team;
      try {
        SisFeature feature(c);
        for(int j=begin;j<end;++j) {
          const double* x=access[columns[j]-1];
          if(scalar)result.add(thread,j,sis_scalar(c,x,rows.data()));
          else {
            feature.reset();
            for(int i=0;i<c.n;++i)feature.add(i,x[rows[i]]);
            result.add(thread,j,feature.finish());
          }
        }
      } catch(...){errors[thread]=std::current_exception();}
    }
    for(const auto& error:errors)if(error)std::rethrow_exception(error);
    checkUserInterrupt();first=last;
  }
  return result.finish(used);
}

// [[Rcpp::export]]
List sis_bed_score_cpp(std::string path,int n,int p,IntegerVector samples,
  IntegerVector columns,IntegerVector imputation_rows,List context,int nsis,
  bool full,int nthreads=1,bool mean_impute=true) {
  SisContext c(context);BedInput file(path,n,p);
  const int count=columns.size();
  if(samples.size()!=c.n||!count||nsis<1||nthreads<1)stop("Invalid BED screening dimensions.");
  for(int row:samples)if(row<1||row>n)stop("BED sample index out of range.");
  for(int row:imputation_rows)if(row<1||row>n)stop("BED imputation index out of range.");
  for(int col:columns)if(col<1||col>p)stop("BED variant index out of range.");
  int threads=1,used=1;
#ifdef _OPENMP
  threads=std::min(nthreads,std::min(count,omp_get_num_procs()));
#endif
  SisResults result(count,nsis,full,threads);
  std::vector<unsigned char> buffer;
  std::vector<std::exception_ptr> errors(threads);
  const int* rows=samples.begin();const int* impute=imputation_rows.begin();
  const int ni=imputation_rows.size();
  const bool scalar=!c.cox&&!c.multinomial&&c.r==1&&c.q<=1;
  for(int first=0;first<count;) {
    int width=1;
    while(first+width<count&&width<4096&&columns[first+width]==columns[first]+width)++width;
    file.read(columns[first]-1,width,buffer);
    const unsigned char* bytes=buffer.data();const std::uint64_t stride=file.stride;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if(threads>1)
#endif
    {
      int thread=0,team=1;
#ifdef _OPENMP
      thread=omp_get_thread_num();team=omp_get_num_threads();
#endif
      if(thread==0)used=std::max(used,team);
      const int begin=static_cast<long long>(width)*thread/team;
      const int end=static_cast<long long>(width)*(thread+1)/team;
      try {
        SisFeature feature(c);
        for(int j=begin;j<end;++j) {
          const unsigned char* column=bytes+j*stride;
          bool missing=false;
          for(std::uint64_t k=0;k<stride&&!missing;++k)
            missing=((column[k]&0x55)&~((column[k]>>1)&0x55))!=0;
          double mean=0;
          if(missing&&mean_impute) {
            double sum=0;int observed=0;
            for(int i=0;i<ni;++i) {
              const int r=impute[i]-1;const int code=(column[r/4]>>(2*(r%4)))&3;
              if(code!=1) {sum+=(code==2?1:code==0?2:0);++observed;}
            }
            mean=observed?sum/observed:0;
          }
          const double lookup[4]={2,mean,1,0};
          if (scalar) {
            double U=0,I=0,A=0;
            const double* sc=c.score.data();
            const double* wt=c.weight.data();
            const double* wn=c.q?c.wn.data():nullptr;
            for (int i=0;i<c.n;++i) {
              const int r=rows[c.rows[i]-1]-1;
              const int code=(column[r/4]>>(2*(r%4)))&3;
              if (code==1&&!mean_impute)throw std::runtime_error("Missing genotypes require missing=mean.");
              const double v=lookup[code];
              U+=v*sc[i];I+=v*v*wt[i];
              if (wn)A+=v*wn[i];
            }
            const double cutoff=I*1e-12;
            if (c.q) {U-=A*c.correction(0,0);I-=A*A*c.inverse[0];}
            const double u=c.one_sided?std::max(0.0,U):U;
            result.add(thread,first+j,{I>cutoff?u*u/I:0,(U>0)-(U<0)});
          } else {
            feature.reset();
            for (int i=0;i<c.n;++i) {
              const int r=rows[c.rows[i]-1]-1;
              const int code=(column[r/4]>>(2*(r%4)))&3;
              if (code==1&&!mean_impute)throw std::runtime_error("Missing genotypes require missing=mean.");
              feature.add(i,lookup[code]);
            }
            result.add(thread,first+j,feature.finish());
          }
        }
      } catch(...) {errors[thread]=std::current_exception();}
    }
    for(const auto& error:errors)if(error)std::rethrow_exception(error);
    checkUserInterrupt();first+=width;
  }
  return result.finish(used);
}
