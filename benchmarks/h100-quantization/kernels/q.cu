#include "q.h"
#include <cuda_fp16.h>
#include <string>
#include <algorithm>
#include <cmath>
#include <type_traits>
#include <cstdio>

// Each four-byte word holds a single DNA one-hot vector. Pad with
// all ones to avoid emitting every motif for unused sequence rows.
__global__ void encodeQ(const char* s,int len,unsigned* b,int h,int w,int cols,unsigned one) {
    int t=blockIdx.x*blockDim.x+threadIdx.x;
    if(t>=h*cols) return;
    int pos=(t%h)*w+t/h;
    char c=pos<len ? (s[pos]&~32) : 0;
    b[t]=c=='A'?one:c=='C'?one<<8:c=='G'?one<<16:c=='T'?one<<24:one*0x01010101u;
}

__global__ void encodeHalf(const char* s,int len,unsigned* b,int h,int w,int cols) {
    int t=blockIdx.x*blockDim.x+threadIdx.x;
    if(t>=h*cols) return;
    int pos=(t%h)*w+t/h;
    char c=pos<len ? (s[pos]&~32) : 0;
    int dest=(t/h)*2*h+t%h;
    const unsigned one=0x3c00;
    bool pad=c!='A' && c!='C' && c!='G' && c!='T';
    b[dest]=pad?0x3c003c00u:c=='A'?one:c=='C'?one<<16:0;
    b[dest+h]=pad?0x3c003c00u:c=='G'?one:c=='T'?one<<16:0;
}

void Quant::prepare(CudaResources& r,const std::vector<double>& normalized,int motifs,int rows,
                    int height,int width,bool useFp8) {
    halfMode=std::string(getenv("TRIAL")).find("half")==0; fp8=useFp8; h=height; w=width; groups=(rows+31)/32;
    int stride=groups*(halfMode?16:8);
    std::vector<unsigned> packed((motifs+64)*stride,0);
    // E4M3 positive normal values through 256, with zero below min normal.
    // Flooring keeps loss sums conservative. All sums here fit exactly in FP32.
    std::vector<double> levels(121,0);
    for(int i=8;i<=120;i++) levels[i]=std::ldexp(1.+(i%8)*.125,i/8-7);
    for(int m=0;m<motifs;m++) for(int k=0;k<rows;k++) {
        double f=normalized[m*rows+k];
        if(halfMode) {
            // Fixed grid ensures all partial sums are exact for up to 33 positions.
            __half_raw v=__float2half_rd(float(std::floor(f*256.*512.)/512.));
            packed[m*stride+k/2] |= unsigned(v.x) << (16*(k%2));
            continue;
        }
        unsigned u=fp8 ? (f*256<levels[8]?0:std::upper_bound(levels.begin(),levels.end(),f*256)-levels.begin()-1)
                       : unsigned(f*255);
        packed[m*groups*8+k/4] |= u << (8*(k%4));
    }
    a=r.allocate<unsigned>(packed.size(),"patterns");
    b=r.allocate<unsigned>((w+groups*8)*h*(halfMode?2:1),"sequence");
    bases=r.allocate<char>((w+groups*8)*h,"bases");
    checkCuda(cudaMemcpy(a,packed.data(),packed.size()*4,cudaMemcpyHostToDevice),"upload patterns");
}

void Quant::upload(const char* s,int len) {
    checkCuda(cudaMemcpy(bases,s,len,cudaMemcpyHostToDevice),"upload bases");
    if(halfMode) encodeHalf<<<((w+groups*8)*h+255)/256,256>>>(bases,len,b,h,w,w+groups*8);
    else encodeQ<<<((w+groups*8)*h+255)/256,256>>>(bases,len,b,h,w,w+groups*8,fp8?56:1);
    checkCuda(cudaGetLastError(),"encodeQ");
}

template<class T,bool Half>
__device__ __forceinline__ void mma(T* d,unsigned a0,unsigned a1,unsigned a2,unsigned a3,unsigned b0,unsigned b1) {
    if constexpr(std::is_same_v<T,int>) {
        asm("mma.sync.aligned.m16n8k32.row.col.s32.u8.u8.s32 "
            "{%0,%1,%2,%3},{%4,%5,%6,%7},{%8,%9},{%0,%1,%2,%3};"
            : "+r"(d[0]),"+r"(d[1]),"+r"(d[2]),"+r"(d[3]) :
            "r"(a0),"r"(a1),"r"(a2),"r"(a3),"r"(b0),"r"(b1));
    } else if constexpr(Half) {
        asm("mma.sync.aligned.m16n8k16.row.col.f32.f16.f16.f32 "
            "{%0,%1,%2,%3},{%4,%5,%6,%7},{%8,%9},{%0,%1,%2,%3};"
            : "+f"(d[0]),"+f"(d[1]),"+f"(d[2]),"+f"(d[3]) :
            "r"(a0),"r"(a1),"r"(a2),"r"(a3),"r"(b0),"r"(b1));
    } else {
        asm("mma.sync.aligned.m16n8k32.row.col.f32.e4m3.e4m3.f32 "
            "{%0,%1,%2,%3},{%4,%5,%6,%7},{%8,%9},{%0,%1,%2,%3};"
            : "+f"(d[0]),"+f"(d[1]),"+f"(d[2]),"+f"(d[3]) :
            "r"(a0),"r"(a1),"r"(a2),"r"(a3),"r"(b0),"r"(b1));
    }
}

// One warp per 32 x 32 tile. Accumulators stay in registers through filtering.
template<class T,int K,bool Half=false,int M=2,int N=4>
__global__ void filterQ(const unsigned* __restrict__ a,const unsigned* __restrict__ b,
                        int m,int h,int start,int stride,int groups,int* idx,int* count,int cap) {
    int lane=threadIdx.x%32, g=lane/4, t=lane%4;
    int row=blockIdx.x*16*M;
    int col=(blockIdx.y*4+threadIdx.x/32)*8*N;
    T d[M][N][4]={};
    #pragma unroll
    for(int k=0;k<(K?K:groups);k++) {
        unsigned aa[M][4],bb[N][2];
        #pragma unroll
        for(int i=0;i<M;i++) {
            const unsigned *p=a+(start+row+g+16*i)*stride+k*8+t;
            aa[i][0]=p[0]; aa[i][1]=p[8*stride];
            aa[i][2]=p[4]; aa[i][3]=p[8*stride+4];
        }
        #pragma unroll
        for(int j=0;j<N;j++) {
            const unsigned *q=b+(blockIdx.z*(Half?2:1)+k*8+t)*h+col+g+j*8;
            bb[j][0]=q[0]; bb[j][1]=q[4*h];
        }
        #pragma unroll
        for(int i=0;i<M;i++)
            #pragma unroll
            for(int j=0;j<N;j++) mma<T,Half>(d[i][j],aa[i][0],aa[i][1],aa[i][2],aa[i][3],bb[j][0],bb[j][1]);
    }
    T limit=256; if constexpr (std::is_same_v<T,int>) limit=255;
    #pragma unroll
    for(int i=0;i<M;i++) {
        #pragma unroll
        for(int j=0;j<N;j++) {
            T* x=d[i][j];
            if(min(min(x[0],x[1]),min(x[2],x[3]))<limit) {
                #pragma unroll
                for(int l=0;l<4;l++) {
                    int r=row+g+16*i+(l/2)*8;
                    if(r<m && x[l]<limit) {
                        int n=atomicAdd(count,1);
                        if(n<cap) idx[n]=blockIdx.z*(cap/2)+(start+r)*h+col+j*8+2*t+(l%2);
                    }
                }
            }
        }
    }
}

#include "wg.cuh"
cudaError_t Quant::filter(int offset,int steps,int start,int m,int k,int* idx,int* count,int cap) const {
    dim3 grid((m+31)/32,h/128,steps);
    int tiles=(k+31)/32;
    if (std::string(getenv("TRIAL")).find("wg")!=std::string::npos) {
        dim3 wg((m+63)/64,h/64,steps);
        #define WG(T,K) wgfilter<T,K><<<wg,128>>>(a,b+offset*h,m,h,start,groups*8,tiles,idx,count,cap)
        if(groups!=5 || halfMode) return cudaErrorInvalidValue;
        if(fp8) {
            if(tiles==1) WG(float,1);
            else if(tiles==2) WG(float,2);
            else if(tiles==3) WG(float,3); else WG(float,5);
        } else {
            if(tiles==1) WG(unsigned,1);
            else if(tiles==2) WG(unsigned,2);
            else if(tiles==3) WG(unsigned,3); else WG(unsigned,5);
        }
        return cudaGetLastError();
    }
    #define FIRE(T,K) filterQ<T,K><<<grid,128>>>(a,b+offset*h,m,h,start,groups*8,tiles,idx,count,cap)
    #define FIREH(K) filterQ<float,K,true><<<grid,128>>>(a,b+2*offset*h,m,h,start,groups*16,(k+15)/16,idx,count,cap)
    if(halfMode) {
        if(tiles==1) FIREH(2);
        else if(tiles==2) FIREH(4);
        else FIREH(0);
    } else if(fp8) {
        if(tiles==1) FIRE(float,1);
        else if(tiles==2) FIRE(float,2);
        else FIRE(float,0);
    } else {
        if(tiles==1) FIRE(int,1);
        else if(tiles==2) FIRE(int,2);
        else FIRE(int,0);
    }
    return cudaGetLastError();
}
