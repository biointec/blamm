#include <cute/arch/mma_sm90_gmma.hpp>
template<class T, int K>
__global__ void wgfilter(const unsigned* __restrict__ a,const unsigned* __restrict__ b,
                        int m,int h,int start,int stride,int groups,int* idx,int* count,int cap) {
    constexpr bool fp=std::is_same_v<T,float>;
    using Op=std::conditional_t<fp,cute::SM90::GMMA::MMA_64x64x32_F32E4M3E4M3_RS_TN<>,
                                  cute::SM90::GMMA::MMA_64x64x32_S32U8U8_RS_TN>;
    __shared__ __align__(128) unsigned sb[K][2][64][4];
    int tid=threadIdx.x, g=(tid%32)/4, t=tid%4;
    int row=blockIdx.x*64+(tid/32)*16+g, col=blockIdx.y*64;
    unsigned aa[K][4];
    #pragma unroll
    for(int k=0;k<K;k++) {
        const unsigned* p=a+(start+row)*stride+k*8+t;
        aa[k][0]=p[0]; aa[k][1]=p[8*stride]; aa[k][2]=p[4]; aa[k][3]=p[8*stride+4];
        #pragma unroll
        for(int i=0;i<4;i++) {
            int j=tid/4+32*(i%2);
            sb[k][i/2][j][t]=b[(blockIdx.z+k*8+t+4*(i/2))*h+col+j];
        }
    }
    asm volatile("fence.proxy.async.shared::cta;":::"memory");
    __syncthreads();
    T d[32]={};
    asm volatile("wgmma.fence.sync.aligned;":::"memory");
    #pragma unroll
    for(int k=0;k<K;k++) {
        unsigned long long desc=(__cvta_generic_to_shared(&sb[k][0][0][0])>>4) | (64ull<<16) | (8ull<<32);
        Op::fma(aa[k][0],aa[k][1],aa[k][2],aa[k][3],desc,
                d[0],d[1],d[2],d[3],d[4],d[5],d[6],d[7],d[8],d[9],d[10],d[11],d[12],d[13],d[14],d[15],
                d[16],d[17],d[18],d[19],d[20],d[21],d[22],d[23],d[24],d[25],d[26],d[27],d[28],d[29],d[30],d[31]);
    }
    asm volatile("wgmma.commit_group.sync.aligned;\n wgmma.wait_group.sync.aligned 0;":::"memory");
    const T limit=fp?256:255;
    #pragma unroll
    for(int j=0;j<8;j++) {
        T* x=d+j*4;
        if(min(min(x[0],x[1]),min(x[2],x[3]))<limit) {
            #pragma unroll
            for(int l=0;l<4;l++) {
                int r=row+(l/2)*8;
                if(r<m && x[l]<limit) {
                    int n=atomicAdd(count,1);
                    if(n<cap) idx[n]=blockIdx.z*(cap/2)+(start+r)*h+col+j*8+2*t+(l%2);
                }
            }
        }
    }
}
