#pragma once
namespace shell_potential {
void rotation(const double*,double*,double*,double*);
void compatible(const double*,const double*,const double*,const double*,double*,double*);
void geometric(const double*,const double*,const double*,const double*,double*);
void drilling(const double*,const double*,const double*,const double*,double*,double*);
void drilling_hessian(const double*,const double*,const double*,double*);
void section(const double*,const double*,double*,double*);
void assembly(const double*,const double*,const double*,double,double*,double*);
}
