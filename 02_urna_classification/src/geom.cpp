#include <algorithm>
#include <cmath>
#include <vector>
using namespace std;
// Inclusive boundary ray test at global grid centers. A polygon contributes once to the mask union.
extern "C" void raster(double*xy,int*off,int n,int k,int w,int h,unsigned char*mask){
 for(int t=0;t<n;t++){
  int l=off[t],r=off[t+1];double xmin=1e30,xmax=-1e30,ymin=1e30,ymax=-1e30;
  for(int j=l;j<r;j++){double x=xy[j*2],y=xy[j*2+1];xmin=min(xmin,x);xmax=max(xmax,x);ymin=min(ymin,y);ymax=max(ymax,y);}
  for(int y=max(0,(int)ceil(ymin/k-.5));y<=min(h-1,(int)floor(ymax/k-.5));y++)
  for(int x=max(0,(int)ceil(xmin/k-.5));x<=min(w-1,(int)floor(xmax/k-.5));x++){
   double X=(x+.5)*k,Y=(y+.5)*k;bool in=false;
   for(int j=l,i=r-1;j<r;i=j++){
    double x0=xy[2*i],x1=xy[2*j],y0=xy[2*i+1],y1=xy[2*j+1];
    if((X-x0)*(y1-y0)==(Y-y0)*(x1-x0)&&X>=min(x0,x1)&&X<=max(x0,x1)&&Y>=min(y0,y1)&&Y<=max(y0,y1)){in=true;break;}
    if((y0>Y)!=(y1>Y) && X<x0+(Y-y0)*(x1-x0)/(y1-y0))in=!in;
   }
   if(in)mask[y*w+x]=1;
  }
 }
}
