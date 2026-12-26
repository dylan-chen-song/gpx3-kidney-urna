#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
using namespace std;
int main(){
 char line[2048];fgets(line,sizeof(line),stdin);
 unordered_map<string,int> seen;
 long long count[2]={},odd[2]={},gp[2]={},neg[2]={},uni[2]={},maxmul[2]={};
 int id=-1,field=0;
 auto flush=[&](){
  int i=id>0;
  for(auto &x:seen){
   int n=x.second;count[i]+=n;uni[i]++;odd[i]+=n%2;maxmul[i]=max(maxmul[i],(long long)n);
   if(x.first.find(",GPX3,")!=string::npos)gp[i]+=n;
   if(x.first.find(",Negative")!=string::npos||x.first.find(",SystemControl")!=string::npos)neg[i]+=n;
  }seen.clear();};
 while(fgets(line,sizeof(line),stdin)){
  int f=atoi(line),j=atoi(strchr(line,',')+1);
  if(f!=field||j!=id){flush();field=f;id=j;}
  seen[line]++;
 }
 flush();printf("assigned,rows,distinct_rows,odd_multiplicity_rows,max_multiplicity,GPX3,controls\n");
 for(int i=0;i<2;i++)printf("%d,%lld,%lld,%lld,%lld,%lld,%lld\n",i,count[i],uni[i],odd[i],maxmul[i],gp[i],neg[i]);
}
