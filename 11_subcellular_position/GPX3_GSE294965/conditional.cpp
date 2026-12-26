#include <algorithm>
#include <cmath>
#include <vector>
#include <array>
#include <cassert>
using namespace std;
struct Spot {double d; int code;};
extern "C" void compare(int nc, int nt, int calgary, const int *starts, const double *px, const double *py,const int *ids, const double *x,const double *y, const int *flags, double *out){
 // flags: 1=GPX3, 2=nuclear, 4=shared target, 8/16/32=three PT markers
 vector<unsigned char> positive(nc),mark(nc);
 for(int j=0;j<nt;j++) {positive[ids[j]]|=flags[j]&1;mark[ids[j]]|=flags[j]>>3;}
 vector<vector<Spot>> points(nc);
 for(int j=0;j<nt;j++) if(positive[ids[j]]) points[ids[j]].push_back({double(j),flags[j]});
 for(int i=0;i<nc;i++) if(positive[i]){
  int l=starts[i],u=starts[i+1];if(u-l<3)continue;
  bool edge=false;
  if(calgary)for(int a=l;a<u;a++)edge|=px[a]<=0||px[a]>=(calgary==2?5471:4255)||py[a]<=(calgary==3?0:1)||py[a]>=(calgary==2?3648:(calgary==3?4255:4256));
  if(edge)continue;
  for(auto &v:points[i]){
   int j=int(v.d);double best=1e100;bool in=false;
   for(int a=l,b=u-1;a<u;b=a++){
    double sx=px[a]-px[b],sy=py[a]-py[b],dx=x[j]-px[b],dy=y[j]-py[b];
    if((py[a]>y[j])!=(py[b]>y[j]) && dx<dy*sx/sy)in=!in;
    double z=sx*sx+sy*sy,t=z==0?0:clamp((dx*sx+dy*sy)/z,0.,1.);
    dx-=t*sx;dy-=t*sy;best=min(best,dx*dx+dy*dy);
   }
   if(!in && best>1e-14)v.code|=64;
   v.d=best;
  }
  sort(points[i].begin(),points[i].end(),[](auto a,auto b){return a.d<b.d;});
  for(int panel=0;panel<2;panel++)for(int strict=0;strict<2;strict++){
   double *r=out+((i*2+panel)*2+strict)*9;
   r[0]=__builtin_popcount((int)mark[i]);
   double left[2]={0,0}; double nleft=0;
   for(int s=0;s<(int)points[i].size();){
    int t=s;double cnt[4]={};
    while(t<(int)points[i].size()&&points[i][t].d==points[i][s].d){
     int f=points[i][t++].code;
     if((!panel||(f&4))&&(!strict||!(f&64)))cnt[f&3]++;
    }
    for(int h=0;h<4;h++)r[h+1]+=cnt[h];
    r[5]+=(left[0]+left[1]+0.5*(cnt[1]+cnt[3]))*(cnt[0]+cnt[2]);
    r[6]+=(left[0]+0.5*cnt[1])*cnt[0];r[7]+=(left[1]+0.5*cnt[3])*cnt[2];
    r[8]+=(nleft+0.5*(cnt[0]+cnt[1]))*(cnt[2]+cnt[3]); nleft+=cnt[0]+cnt[1];
    left[0]+=cnt[1];left[1]+=cnt[3];s=t;
   }
  }
 }
}
