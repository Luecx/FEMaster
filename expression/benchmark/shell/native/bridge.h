#pragma once

// Plain row-major buffers to isolate the current FEMaster checkout from
// the historical benchmark's headers in separate translation units.
struct NativePoint {
    double r,s,w;
    double n[4],nr[4],ns[4],na[4],nb[4];
    double basis[9],invJ[4];
};
void* native_prepare(const double* X,const double* D,const double* C,const NativePoint* points);
void native_destroy(void* ptr);
void native_evaluate(const void* ptr,const double* q,double* E,double* B,double* f,double* K);
