// Sparse direct evaluation of SAINSc 0.4.1 KDE, log1p and cosine on globally indexed grids.
#include <algorithm>
#include <cmath>
#include <vector>
#include <thread>
#include <atomic>
#include <cstdint>
#include <cassert>
using namespace std;
extern "C" void score(int n,int *bin,uint16_t*g,uint8_t*ext,uint8_t*fold,int skip,int G,
 int W,int H,int R,float*kernel,int K,float*sig,int nt,float*sim,uint8_t*flag,uint16_t*inside,int*total,float*den){
 int sz=W*H,x0=W,x1=-1,y0=H,y1=-1;
 vector<int> ptr(sz+1,0);
 for(int j=0;j<n;j++)if(g[j]>0&&g[j]<G&&ext[j]!=2&&fold[j]!=skip){
  int b=bin[j];assert(b>=0&&b<sz);ptr[b+1]++;if(!ext[j]){assert(inside[b]<65535);inside[b]++;}
  x0=min(x0,b%W);x1=max(x1,b%W);y0=min(y0,b/W);y1=max(y1,b/W);
 }
 for(int b=0;b<sz;b++){if(total)total[b]=ptr[b+1];ptr[b+1]+=ptr[b];}
 vector<uint16_t> id(ptr.back());
 for(int j=0;j<n;j++)if(g[j]>0&&g[j]<G&&ext[j]!=2&&fold[j]!=skip)id[ptr[bin[j]]++]=g[j]-1;
 for(int b=sz;b>0;b--)ptr[b]=ptr[b-1];ptr[0]=0;
 atomic<int> next(y0);auto work=[&](){
  vector<float> tmp(G,0),s(K);vector<int> used(G);
  float pre[25][65];int width=R*2+1;assert(width<=5);
  for(int k=0;k<width*width;k++)for(int z=0;z<=64;z++)pre[k][z]=log1pf(kernel[k]*z);
  for(;;){
   int a=next.fetch_add(8);if(a>y1)break;
   for(int y=a;y<=min(y1,a+7);y++)for(int x=x0;x<=x1;x++){
    int b=y*W+x,t=0;float density=0;
    for(int dy=max(-y,-R);dy<=min(H-1-y,R);dy++){
     int j=(y+dy)*W;int l=max(-x,-R),r=min(W-x-1,R);
     if(ptr[j+x+l]==ptr[j+x+r+1])continue;
     for(int dx=l;dx<=r;dx++){
      int q=j+x+dx;int f=ptr[q],e=ptr[q+1];if(e==f)continue;
      int k=(dy+R)*width+dx+R;float w=kernel[k];density+=(e-f)*w;
      for(int i=f;i<e;i++){
       int gene=id[i];if(!tmp[gene])used[t++]=gene;
       tmp[gene]+=w;
      }
     }
    }
    if(den)den[b]=density;
    if(!t){flag[b]=2;continue;}
    fill(s.begin(),s.end(),0.f);float norm=0;
    for(int i=0;i<t;i++){
     int gene=used[i];float u=log1pf(tmp[gene]);tmp[gene]=0;norm+=u*u;
     const float* __restrict weights=sig+gene*K;
     float* __restrict sums=s.data();
     for(int k=0;k<K;k++)sums[k]+=u*weights[k];
    }
    float v=*max_element(s.begin(),s.end())/sqrtf(norm);
    sim[b]=v;flag[b]=!isfinite(v)?3:(density<.2f?1:(density<.4f?4:0));
   }
  }
 };
 vector<thread> pool;for(int j=1;j<nt;j++)pool.emplace_back(work);work();for(auto&t:pool)t.join();
}
