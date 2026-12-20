#pragma once
namespace shell_potential {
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
