#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cassert>
#include <cstring>
#include <fstream>
#include <string>
#include <map>
#include <unordered_map>
#include <vector>
#include <algorithm>
#include <zlib.h>
using namespace std;
struct Point {float x,y; uint32_t row; uint16_t gene,cell;};
int main(int argc,char**argv){
 string dir=argv[2];bool w=dir.find("W1")!=string::npos; string name;
 ifstream dict(dir+"/names");unordered_map<string,int> ix;while(getline(dict,name))ix[name]=ix.size();
 gzFile g=gzopen(argv[1],"rb");assert(g);gzbuffer(g,1048576);
 map<int,FILE*> files; char buf[2048];assert(gzgets(g,buf,2048));uint32_t i=0;
 vector<long> counts(ix.size());
 auto emit=[&](FILE*out,char*b,uint32_t row){
 char* fields[12];int n=0;fields[n++]=b;
 for(char*k=b;*k;++k)if(*k==','){*k=0;fields[n++]=k+1;}
 assert(n==(w?10:9));char* target=fields[w?8:7];if(target[0]=='"'){target++;target[strlen(target)-1]=0;}
 int gene=ix.at(target);counts[gene]++; int id=atoi(fields[1]);assert(id>=0&&id<65536);
 Point pt={strtof(fields[w?3:4],nullptr),strtof(fields[w?4:5],nullptr),row,(uint16_t)gene,(uint16_t)id};
 assert(fwrite(&pt,sizeof(pt),1,out)==1);
 };
 while(gzgets(g,buf,2048)){
 ++i;int f=atoi(buf);assert(f>0 && f<2000);FILE*& out=files[f];if(!out){out=fopen((dir+"/"+to_string(f)+(w?".temp":".bin")).c_str(),"wb");assert(out);}
 if(w)fprintf(out,"%u %s",i,buf);else emit(out,buf,i);
 }
 assert(gzclose(g)==Z_OK);
 for(auto &q:files){fclose(q.second);}
 if(w) for(auto &q:files){
 string stem=dir+"/"+to_string(q.first);ifstream in(stem+".temp");vector<pair<string,uint32_t>> v;string line;
 while(getline(in,line)){auto pos=line.find(' ');v.emplace_back(line.substr(pos+1),atoi(line.c_str()));}
 sort(v.begin(),v.end());assert(v.size()%2==0);FILE* out=fopen((stem+".bin").c_str(),"wb");assert(out);
 for(size_t k=0;k<v.size();k+=2){assert(v[k].first==v[k+1].first);emit(out,v[k].first.data(),v[k].second);}
 fclose(out);remove((stem+".temp").c_str());}
 ofstream res(dir+"/totals");for(auto v:counts)res<<v<<"\n";
 printf("%s %u rows %zu fields\n",argv[2],i,files.size());
}
