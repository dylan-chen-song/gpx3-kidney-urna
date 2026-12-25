#include "hnswlib/hnswlib.h"
#include <thread>
#include <vector>
#include <cmath>
#include <cassert>
extern "C" void knn(const float*x,int n,int d,int k,int*idx,float*dist,int seed,int nt){
 hnswlib::L2Space space(d);
 hnswlib::HierarchicalNSW<float> tree(&space,n,12,72,seed);
 for(int i=0;i<n;i++)tree.addPoint(x+i*d,i);
 tree.setEf(60);std::vector<std::thread> w;
 for(int h=0;h<nt;h++)w.emplace_back([&,h]{
  for(int i=h;i<n;i+=nt){
   auto q=tree.searchKnn(x+i*d,k+1);std::vector<std::pair<float,int>> t;while(!q.empty()){auto p=q.top();q.pop();if((int)p.second!=i)t.emplace_back(p.first,p.second);}std::reverse(t.begin(),t.end());assert(t.size()>=k);for(int l=0;l<k;++l){idx[k*i+l]=t[l].second;dist[k*i+l]=sqrtf(t[l].first);}
  }
 });for(auto &t:w)t.join();
}
