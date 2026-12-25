#include <vector>
#include <cmath>
#include <algorithm>
struct anchor {double x, y; int state;};
extern "C" int weights(long n,const double *xy,long k,const double *centers,const int *labels,int *multiplicity){
 const int S=128;const double side=25,offset=500;
 auto ix=[=](double x){return int(std::floor((x+offset)/side));};
 std::vector<std::vector<anchor>> cells(S*S);
 for(long i=0;i<k;i++){
  double x=centers[2*i],y=centers[2*i+1];int a=ix(x),b=ix(y);
  if(a<0||a>=S||b<0||b>=S||labels[i]<0||labels[i]>1)return 1;
  cells[b*S+a].push_back({x,y,labels[i]});
 }
 for(long i=0;i<n;i++){
  double x=xy[2*i],y=xy[2*i+1];int w[2]={0,0};
  for(int b=std::max(0,ix(y-50));b<=std::min(S-1,ix(y+50));b++)
   for(int a=std::max(0,ix(x-50));a<=std::min(S-1,ix(x+50));a++)
    for(const auto &c:cells[b*S+a]){
     double dx=x-c.x,dy=y-c.y;
     if(dx*dx+dy*dy<=2500) ++w[c.state];
    }
  multiplicity[i]=w[0];multiplicity[n+i]=w[1];
 }
 return 0;
}
