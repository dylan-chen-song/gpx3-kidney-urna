// Count every center-molecule pair in the field once, recording the ring and frozen class.
#include <vector>
#include <cmath>
#include <algorithm>
struct Point {double x,y,expected; int type;};
extern "C" void count(long n,const double *xy,const int *kind,const double *expected,
                     long k,const double *anchors,const int *labels,double *out){
 const int S=128; const double offset=500,side=20;
 auto ix=[=](double x){return int(std::floor((x+offset)/side));};
 std::vector<std::vector<Point>> blocks(S*S);
 for(long i=0;i<n;i++){
  double x=xy[2*i],y=xy[2*i+1]; int a=ix(x),b=ix(y);
  if(a<0||a>=S||b<0||b>=S){out[0]=-1;return;}
  blocks[b*S+a].push_back({x,y,expected[i],kind[i]});
 }
 for(long i=0;i<k;i++){
  double x=anchors[2*i],y=anchors[2*i+1]; double *rows=out+labels[i]*50*8;
  for(int b=std::max(0,ix(y-50));b<=std::min(S-1,ix(y+50));b++)
   for(int a=std::max(0,ix(x-50));a<=std::min(S-1,ix(x+50));a++)
    for(const Point &p:blocks[b*S+a]){
     double dx=x-p.x,dy=y-p.y,d=dx*dx+dy*dy;
     if(d>2500)continue;
     int j=std::max(0,int(std::ceil(std::sqrt(d)))-1);
     double *r=rows+j*8;
     r[p.type]+=1;
     if(p.type>=2){if(p.expected>=0)r[6]+=p.expected;else if(p.type==3)r[7]+=1;}
    }
 }
}
