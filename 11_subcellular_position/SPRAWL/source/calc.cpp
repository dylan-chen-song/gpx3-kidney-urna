#include <iostream>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <fstream>
#include <string>
#include <map>
#include <numeric>
#include <atomic>
#include <thread>
#include <chrono>
using namespace std;
struct Row {double x,y; int id,g;};
struct Spot {double x,y,a,b,c;int r,s;};
struct Rec {int id,g,m,n;float p,c,v,r,d,rm,dm;};
struct Cell {vector<Row> poly,tx;};
struct Random {
 uint64_t x;
 int pick(int n){x^=x>>12;x^=x<<25;x^=x>>27;return (((x*2685821657736338717ULL)>>32)*(uint64_t)n)>>32;}
};
struct Pair {double a,d;};
inline Pair pairs(const vector<Spot>& p,const int* list,int m,Random &rng){
 double sum=0,dist=0;
 int loops=m==2?1:4;
 for(int l=0;l<loops;l++){
  int i=0,j=1;if(m>2){i=rng.pick(m);j=rng.pick(m-1);j+=(j>=i);}
  auto &a=p[list[i]],&b=p[list[j]];
  double diff=abs(a.a-b.a),dx=a.x-b.x,dy=a.y-b.y;
  sum+=min(diff,2*M_PI-diff);dist+=sqrt(dx*dx+dy*dy);
 }
 return {sum,dist};
}
const int B=1000;
int mode;
void run(string file,int f){
 string path="cache/"+file;
 string pkg=file.substr(0,2);
 vector<string> genes;ifstream gs("cache/"+pkg+"/genes.txt");string name;
 while(getline(gs,name))genes.push_back(name);
 int gp=find(genes.begin(),genes.end(),"GPX3")-genes.begin();
 map<int,Cell> cells; Row a;
 long long ctrl=0,unmatched=0,edge=0,low=0,total=0,inside=0,gpin=0,gpt=0,ngood=0,ngpair=0,ns=0;
 auto fill=[&](bool poly){
  ifstream in(path+(poly?".poly":".tx"),ios::binary);
  while(in.read((char*)&a,sizeof(a))){
   if(poly)cells[a.id].poly.push_back(a);
   else if(genes[a.g].find("Negative")==0||genes[a.g].find("SystemControl")==0)ctrl++;
   else cells[a.id].tx.push_back(a);
  }
 };fill(true);fill(false);
 ofstream out("stats/"+file+".bin",ios::binary);
 ofstream check("stats/"+file+".qc");
 Random rng{uint64_t(82736+f)*915483494319ULL};
 for(auto &[id,cell]:cells){
  auto &poly=cell.poly;auto &tx=cell.tx;
  if(pkg=="W1" && mode>=1){
   map<tuple<int,double,double>,int> count;
   vector<Row> reduced;
   for(auto &z:tx)if(++count[{z.g,z.x,z.y}]%2)reduced.push_back(z);
   for(auto &z:count)if(z.second%2)abort();
   tx.swap(reduced);
  }
  if(mode==2){
   // Single linkage within cell and gene, 2 pixel radius. Use the component centroid.
   map<int,vector<Row>> by;
   for(auto &z:tx)by[z.g].push_back(z);
   tx.clear();
   for(auto &[g,v]:by){
    int m=v.size();if(m==1){tx.push_back(v[0]);continue;}
    vector<int> ix(m);iota(ix.begin(),ix.end(),0);
    auto findroot=[&](int j){while(ix[j]!=j)j=ix[j];return j;};
    for(int j=1;j<m;j++)for(int k=0;k<j;k++){
     double dx=v[j].x-v[k].x,dy=v[j].y-v[k].y;
     if(dx*dx+dy*dy<=4)ix[findroot(j)]=findroot(k);
    }
    vector<int> sizes(m);vector<Row> o(m);
    for(int j=0;j<m;j++){int b=findroot(j);sizes[b]++;o[b].x+=v[j].x;o[b].y+=v[j].y;}
    for(int j=0;j<m;j++)if(sizes[j])tx.push_back({o[j].x/sizes[j],o[j].y/sizes[j],id,g});
   }
  }
  int n=tx.size();
  total+=n;if(poly.size()<3){unmatched+=n;continue;}
  bool ed=false;double cx=0,cy=0;
  int xmax=pkg=="E4"?5471:4255,ymax=pkg=="E4"?3648:(pkg=="W1"?4255:4256);
  for(auto &v:poly){cx+=v.x;cy+=v.y;ed|=(v.x<=0||v.y<=int(pkg!="W1")||v.x>=xmax||v.y>=ymax);}
  cx/=poly.size();cy/=poly.size();
  if(ed){edge+=n;continue;}
  if(mode==3){
   vector<Row> allowed;
   for(auto &t:tx){
    bool in=false;auto q=poly.back();
    for(auto &v:poly){
     if((v.y>t.y)!=(q.y>t.y) && t.x-q.x<(t.y-q.y)*(v.x-q.x)/(v.y-q.y))in=!in;
     q=v;
    }
    if(in)allowed.push_back(t);
   }
   low+=n-allowed.size();tx.swap(allowed);n=tx.size();
   for(int i=0;i<n;i++)swap(tx[i],tx[i+rng.pick(n-i)]);
  }
  if(n<2){low+=n;continue;}
  map<int,vector<int>> groups;
  for(int i=0;i<n;i++)groups[tx[i].g].push_back(i);
  if(groups.size()<2){low+=n;continue;}
  ngood++;
  vector<Spot> p; p.reserve(n);
  for(auto &t:tx){
   double best=1e30;bool in=false;
   auto q=poly.back();
   for(auto &v:poly){
    double dx=v.x-q.x,dy=v.y-q.y,x=t.x-q.x,y=t.y-q.y;
    if((v.y>t.y)!=(q.y>t.y) && x<y*dx/dy)in=!in;
    double den=dx*dx+dy*dy;
    double s=den==0?0:clamp((x*dx+y*dy)/den,0.,1.);
    x-=s*dx;y-=s*dy;best=min(best,x*x+y*y);q=v;
   }
   in|=best<1e-14;inside+=in;if(t.g==gp){gpt++;gpin+=in;}
   double x=t.x-cx,y=t.y-cy;
   p.push_back({t.x,t.y,atan2(y,x),best,x*x+y*y,0,0});
  }
  vector<int> order(n);iota(order.begin(),order.end(),0);
  sort(order.begin(),order.end(),[&](int a,int b){return p[a].b==p[b].b?a<b:p[a].b<p[b].b;});
  for(int i=0;i<n;i++)p[order[i]].r=i+1;
  sort(order.begin(),order.end(),[&](int a,int b){return p[a].c==p[b].c?a<b:p[a].c<p[b].c;});
  for(int i=0;i<n;i++)p[order[i]].s=i+1;
  vector<int> pool;int mult=0;
  for(auto &[g,v]:groups)if(v.size()>=2){pool.insert(pool.end(),v.begin(),v.end());mult++;}
  ngpair+=mult>=2;
  map<int,vector<Pair>> cache;
  vector<int> rr,ss;
  for(auto &[g,v]:groups){
   int m=v.size(),k=m/2;
   rr.clear();ss.clear();for(int i:v){rr.push_back(p[i].r);ss.push_back(p[i].s);}
   auto score=[&](vector<int>& z){sort(z.begin(),z.end());return float((n+1.-z[k]-z[(m-1)/2])/(n-1.));};
   double var=(n+1.)*(n-m)/((n-1.)*(n-1.)*(m+2.))*(m%2?1.:m/(m+1.));
   Rec res{id,g,m,n,score(rr),score(ss),float(var),NAN,NAN,NAN,NAN};
   if(m>=2 && mult>=2){
    auto obs=pairs(p,v.data(),m,rng);
    auto &nulls=cache[m];int N=pool.size();
    if(nulls.empty()){
     nulls.resize(B);
     for(int h=0;h<B;h++){
      // First m positions of a partial Fisher-Yates shuffle. For m>8 only the selected pair indices are needed.
      if(m>8){
       int source[8],sub[8],ix[8],used=0;
       for(int j=0;j<8;j+=2){ix[j]=rng.pick(m);int b=rng.pick(m-1);ix[j+1]=b+(b>=ix[j]);}
       double suma=0,sumd=0;
       for(int j=0;j<8;j++){
        int b=0;while(b<used&&source[b]!=ix[j])b++;
        if(b==used){source[used]=ix[j];swap(pool[used],pool[used+rng.pick(N-used)]);used++;}
        sub[j]=pool[b];
        if(j%2){auto pr=pairs(p,sub+j-1,2,rng);suma+=pr.a;sumd+=pr.d;}
       }
       nulls[h]={suma,sumd};
      }else{
       for(int j=0;j<m;j++)swap(pool[j],pool[j+rng.pick(N-j)]);
       nulls[h]=pairs(p,pool.data(),m,rng);
      }
     }
    }
    int la=0,ld=0,ea=0,edist=0;
    for(auto u:nulls){la+=u.a<obs.a;ld+=u.d<obs.d;ea+=u.a==obs.a;edist+=u.d==obs.d;}
    res.r=1-2.*la/B;res.d=1-2.*ld/B;res.rm=1-(2.*la+ea)/B;res.dm=1-(2.*ld+edist)/B;
   }
   out.write((char*)&res,sizeof(res));ns++;
  }
 }
 check<<file<<","<<total<<","<<ctrl<<","<<edge<<","<<low<<","<<unmatched<<","<<total-edge-low-unmatched<<","<<inside<<","<<gpt<<","<<gpin<<","<<ngood<<","<<ngpair<<","<<ns<<endl;
}
int main(int argc,char**argv){
 mode=atoi(argv[2]);vector<string> files;string s;while(cin>>s)files.push_back(s);
 atomic<int> next{0},done{0};vector<thread> th;
 auto start=chrono::steady_clock::now();
 for(int i=0;i<atoi(argv[1]);i++)th.emplace_back([&](){int f;while((f=next++)<(int)files.size()){run(files[f],f);int count=++done;if(count<=10||count%10==0||count==files.size())fprintf(stderr,"%d %s %.1fs\n",count,files[f].c_str(),chrono::duration<double>(chrono::steady_clock::now()-start).count());}});
 for(auto &t:th)t.join();
}
