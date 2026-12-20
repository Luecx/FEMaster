#pragma once
namespace shell_potential {
void rotation(const double* theta,double* R,double* dR,double* d2R);
void complete_shapes(const double* r,const double* s,double* n,double* nr,double* ns);
void complete_director(const double* X,const double* nr,const double* ns,double* D);
void complete_reference(const double* X,const double* D,const double* n,const double* nr,const double* ns,
                        double* na,double* nb,double* basis,double* local,double* deskew,double* E0,double* w);
void complete_element(const double* X,const double* D,const double* q,const double* C,
                      const double* n,const double* nr,const double* ns,const double* na,const double* nb,
                      const double* basis,const double* local,const double* deskew,const double* ref,const double* weights,
                      double* E,double* B,double* W,double* f,double* K);

void eas_local(const double* X,const double* D,const double* q,const double* C,
               const double* n,const double* nr,const double* ns,const double* na,const double* nb,
               const double* basis,const double* local,const double* deskew,const double* ref,const double* weights,
               const double* alpha,const double* center,const double* center_weight,double* fa,double* Kaa);
void eas_element(const double* X,const double* D,const double* q,const double* C,
                 const double* n,const double* nr,const double* ns,const double* na,const double* nb,
                 const double* basis,const double* local,const double* deskew,const double* ref,const double* weights,
                 const double* alpha,const double* center,const double* center_weight,
                 double* E,double* B,double* W,double* fq,double* Kqq,double* fa,double* Kqa,double* Kaa);
}
