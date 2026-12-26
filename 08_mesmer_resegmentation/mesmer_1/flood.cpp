#include <queue>
#include <vector>
#include <algorithm>
struct Node {float value;int time,idx;bool operator<(Node const& b)const{return value==b.value?time>b.time:value<b.value;}};
extern "C" void watershed(int n,int m,const float* v, int* labels,float t){
 std::priority_queue<Node> heap;
 int clock=0;
 for(int j=0;j<n*m;j++){
  if(v[j]<=t) labels[j]=0;
  else if(labels[j]) heap.push({v[j],clock++,j});
 }
 int delta[]={-m,-1,1,m};
 while(!heap.empty()){
  Node p=heap.top();heap.pop();int j=p.idx;
  for(int d:delta){
   int k=j+d;
   if(k<0||k>=n*m||(d==1&&j%m==m-1)||(d==-1&&j%m==0)||labels[k]||v[k]<=t)continue;
   labels[k]=labels[j];heap.push({std::min(p.value,v[k]),clock++,k});
  }
 }
}
