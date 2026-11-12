#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>
using namespace std;
static bool small_input=false;
static bool rare_starts=false;
static long long input_bases=0;

struct Contig { string name; vector<uint8_t> seq[2]; double gc; };
struct Gene {
 int ctg, strand, begin, end, lo, hi, frame; bool partial5=false, partial3=false;
 double score=0, coding=0, startscore=0; int starttype=0;
 int len() const {return end-begin;}
};
int encode(char c) {switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return 4;}}
vector<Contig> read_fasta(const string &path) {
 ifstream in(path); if(!in) throw runtime_error("Cannot open input FASTA");
 vector<Contig> cs; string s;
 while(getline(in,s)) {
  if(s.empty()) continue;
  if(s[0]=='>') {istringstream ss(s.substr(1)); string name; ss>>name; if(name.empty()) throw runtime_error("Empty FASTA header"); cs.push_back({});cs.back().name=name;}
  else if(!cs.empty()) for(char c:s) if(!isspace((unsigned char)c)) cs.back().seq[0].push_back(encode(c));
 }
 for(auto &c:cs) {
  auto &s=c.seq[0];c.seq[1].resize(s.size());int gc=0,valid=0;
  for(size_t i=0;i<s.size();i++) {c.seq[1][s.size()-1-i]=s[i]<4?3-s[i]:4;gc+=(s[i]==1||s[i]==2);valid+=s[i]<4;}
  c.gc=valid?double(gc)/valid:0.5;
 }
 return cs;
}
inline int codon(const vector<uint8_t> &s,int p) {if(p<0||p+2>=(int)s.size()||s[p]>3||s[p+1]>3||s[p+2]>3)return -1;return s[p]*16+s[p+1]*4+s[p+2];}
const char *stop_label(int code) {return code==4?"TAA,TAG":(code==16?"TAA,TGA":"TAA,TAG,TGA");}
inline bool stop(int c,int code) {return c==48 || (c==50&&code!=16) || (c==56&&code!=4);}
inline int start(int c) {if(c==14)return 1;if(c==46)return 2;if(c==62)return 3;
 if(!rare_starts)return 0;
 if(c==30)return 4;
 if(c==15)return 5;
 if(c==12)return 6;
 if(c==13)return 7;
 return 0;}
int first_start(const vector<uint8_t>&s,int b,int e,int minlen) {
 int rare=-1;for(int p=b;p+minlen<=e;p+=3){int ty=start(codon(s,p));if(ty>0&&ty<4)return p;if(ty>3&&rare<0)rare=p;}return rare;
}
void coords(Gene &g,int n) {g.lo=g.strand?n-g.end:g.begin;g.hi=g.strand?n-g.begin:g.end;}
vector<Gene> enumerate(const vector<Contig> &cs,int code,int minlen=90) {
 vector<Gene> gs;
 for(int ct=0;ct<(int)cs.size();ct++) for(int st=0;st<2;st++) {
  auto &s=cs[ct].seq[st];int n=s.size();
  for(int f=0;f<3;f++) {
   int b=f;bool edge=true;
   for(int p=f;p+2<n;p+=3) {
    int c=codon(s,p);if(c<0||!stop(c,code))continue;
    int e=p+3;
    int first=-1;
    if(edge)first=b;
    else first=first_start(s,b,e,minlen);
    if(first>=0 && e-first>=max(3,minlen-(edge?3:0))) {Gene g{ct,st,first,e,0,0,f,edge,false};g.starttype=edge?0:start(codon(s,first));coords(g,n);gs.push_back(g);}
    b=e;edge=false;
   }
   int e=n-(n-f)%3,first=-1;
   if(edge)first=b;else first=first_start(s,b,e,minlen);
   if(first>=0&&e-first>=max(3,minlen-(edge?3:0))){Gene g{ct,st,first,e,0,0,f,edge,true};g.starttype=edge?0:start(codon(s,first));coords(g,n);gs.push_back(g);}
  }
 }
 return gs;
}
double rbs_signal(const vector<uint8_t> &s,int p) {
 double rbs=0;
 // Complementarity to a purine-rich ribosome binding sequence, with a short spacer.
 const int motif[6]={0,2,2,0,2,2};
 for(int gap=4;gap<=13;gap++)for(int l=4;l<=6;l++)for(int offset=0;offset+l<=6;offset++) {
  int q=p-gap-l;if(q<0)continue;int match=0;
  for(int k=0;k<l;k++)match+=s[q+k]==motif[offset+k];
  double val=match*1.0-(l-match)*2.0-2.5-abs(gap-7)*0.1;
  rbs=max(rbs,val);
 }
 return rbs;
}
struct Initiation {
 array<double,8> typeweight{};
 array<double,4> motifweight{};
 array<array<double,4>,25> pwm{};
 bool learned=false;
 Initiation(){typeweight={0,1.5,0.2,-0.5,-5,-6,-6,-6};motifweight={0,1,2,3};}
 static int category(double r){return r<=0.2?0:(r<=1.5?1:(r<=2.5?2:3));}
 void learn(const vector<Contig>&cs,const vector<Gene>&gs,const vector<int>&ids) {
  if(getenv("START_MODEL") && atoi(getenv("START_MODEL"))==0)return;
  array<double,8> pos{},neg{};array<double,4> mp{},mn{};
  array<array<double,4>,25> pp{},pn{};double n=0;
  auto count=[&](const vector<uint8_t>&s,int b,bool positive,double w){
   int ty=start(codon(s,b));if(!ty)return;
   auto &types=positive?pos:neg;auto &motifs=positive?mp:mn;auto &mat=positive?pp:pn;
   types[ty]+=w;motifs[category(rbs_signal(s,b))]+=w;
   for(int j=0;j<25;j++)if(b+j-25>=0 && s[b+j-25]<4)mat[j][s[b+j-25]]+=w;
  };
  for(int i:ids){auto &g=gs[i];if(g.partial5 || g.len()<300 || (g.score!=0 && g.score<8) || (g.score==0 && g.starttype>3))continue;
   auto &s=cs[g.ctg].seq[g.strand];count(s,g.begin,true,1);n++;
   for(int b=g.begin+60;b+90<g.end;b+=3)if(start(codon(s,b)))count(s,b,false,1);
  }
  if(n<5)return;
  double np=accumulate(pos.begin(),pos.end(),0.0),nn=accumulate(neg.begin(),neg.end(),0.0);
  double pri[8]={0,0.85,0.10,0.045,0.002,0.001,0.001,0.001};
  double q1=(neg[1]+5)/(nn+20),p1=(pos[1]+20*pri[1])/(np+20);
  for(int t=1;t<8;t++)typeweight[t]=1.5+log(((pos[t]+20*pri[t])/(np+20))/((neg[t]+5)/(nn+20)))-log(p1/q1);
  double motif_n=accumulate(mn.begin(),mn.end(),0.0);
  double q0=(mn[0]+0.5)/(motif_n+2),base=(mp[0]+10*q0)/q0;
  for(int t=0;t<4;t++){double q=(mn[t]+0.5)/(motif_n+2);motifweight[t]=max(-1.0,min(7.0,log((mp[t]+10*q)/q/base)));}
  for(int j=0;j<25;j++) {
   double npj=accumulate(pp[j].begin(),pp[j].end(),0.0),nnj=accumulate(pn[j].begin(),pn[j].end(),0.0);
   for(int b=0;b<4;b++){double q=(pn[j][b]+5)/(nnj+20);pwm[j][b]=log((pp[j][b]+50*q)/(npj+50)/q);}
  }
  learned=true;
 }
 double compact_profile() const {
  if(input_bases<10000)return 1;
  return clamp((max(motifweight[2],motifweight[3])-2.5)/2.0,0.0,1.0);
 }
 double score(const vector<uint8_t>&s,int b,int ty) const {
  double r=rbs_signal(s,b);double v=typeweight[ty]+(learned?motifweight[category(r)]:r);
  if(learned)for(int j=0;j<25;j++)if(b+j-25>=0 && s[b+j-25]<4)v+=pwm[j][s[b+j-25]]*(j<21?0.25:0.5);
  return v;
 }
};

// A periodic, interpolated Markov model. All parameters are learned from the input.
struct Model {
 Initiation initiation;
 static constexpr int K=5;
 array<vector<double>,K+1> cnt[3],bg;
 array<vector<double>,K+1> prob[3],nullp,odds[3];
 double total=0;
 int order=getenv("CODING_ORDER")?clamp(atoi(getenv("CODING_ORDER")),0,5):5;
 int nullorder=getenv("NULL_ORDER")?clamp(atoi(getenv("NULL_ORDER")),0,5):(small_input?2:5);
 double bgscale=getenv("BG_SCALE")?atof(getenv("BG_SCALE")):24;
 double tauscale=getenv("TAU_SCALE")?atof(getenv("TAU_SCALE")):(small_input?16:1);
 Model() {
  for(int k=0;k<=K;k++) {int n=1<<(2*(k+1)); bg[k].assign(n,0);nullp[k].resize(n);
   for(int p=0;p<3;p++){cnt[p][k].assign(n,0);prob[p][k].resize(n);odds[p][k].resize(n);}}
 }
 void add_bg(const vector<uint8_t> &s) {
  int code=0,valid=0;
  for(int x:s){if(x>3){code=valid=0;continue;}code=((code<<2)|x)&4095;valid++;
   for(int k=0;k<=K&&k<valid;k++)bg[k][code&((1<<(2*(k+1)))-1)]++;}
 }
 void add(const vector<uint8_t> &s,int b,int e,double weight=1) {
  int code=0,valid=0;
  for(int i=b;i<e;i++){int x=s[i];if(x>3){code=valid=0;continue;}code=((code<<2)|x)&4095;valid++;
   int p=(i-b)%3;for(int k=0;k<=K&&k<valid;k++)cnt[p][k][code&((1<<(2*(k+1)))-1)]+=weight;total+=weight;}
 }
 void finish() {
  for(int k=0;k<=K;k++)for(int ctx=0;ctx<(1<<(2*k));ctx++) {
   double sum=0;for(int x=0;x<4;x++)sum+=bg[k][4*ctx+x];
   for(int x=0;x<4;x++){int z=4*ctx+x;double prior=k?nullp[k-1][z&((1<<(2*k))-1)]:0.25;double bt=20*bgscale;nullp[k][z]=(bg[k][z]+bt*prior)/(sum+bt);}
   for(int p=0;p<3;p++) {
    double n=0;for(int x=0;x<4;x++)n+=cnt[p][k][4*ctx+x];
    double tau=(k<3?12: (k==3?20:(k==4?40:80)))*tauscale;
    for(int x=0;x<4;x++){int z=4*ctx+x;double prior=k?prob[p][k-1][z&((1<<(2*k))-1)]:0.25;prob[p][k][z]=(cnt[p][k][z]+tau*prior)/(n+tau);}
   }
  }
  for(int p=0;p<3;p++)for(int k=0;k<=K;k++)for(int c=0;c<(1<<(2*(k+1)));c++) {
   int nk=min(k,nullorder);odds[p][k][c]=log(prob[p][k][c]/nullp[nk][c&((1<<(2*(nk+1)))-1)]);
  }
 }
 vector<double> prefix(const vector<uint8_t>&s,int f) const {
  vector<double> v(s.size()+1);int z=0,valid=0;
  for(int i=0;i<(int)s.size();i++) {
   double sc=0;int x=s[i];
   if(x>3){z=valid=0;}else{z=((z<<2)|x)&4095;valid++;int k=min(order,valid-1),p=(i-f+3)%3;int c=z&((1<<(2*(k+1)))-1);sc=odds[p][k][c];}
   v[i+1]=v[i]+sc;
  }
  return v;
 }
};
vector<int> select(const vector<Gene>&gs, const vector<Contig>&cs,bool seed=false) {
 vector<int> picked;
 vector<vector<int>> grouped(cs.size());
 for(int i=0;i<(int)gs.size();i++)if(seed?gs[i].len()>=600:gs[i].score>0)grouped[gs[i].ctg].push_back(i);
 for(int ct=0;ct<(int)cs.size();ct++) {
  auto &ids=grouped[ct];
  sort(ids.begin(),ids.end(),[&](int a,int b){return gs[a].hi==gs[b].hi?gs[a].lo<gs[b].lo:gs[a].hi<gs[b].hi;});
  vector<double> best(ids.size()+1,0),path(ids.size(),0);vector<int> prev(ids.size(),-1),bestid(ids.size()+1,-1);
  for(int i=0;i<(int)ids.size();i++) {
   auto &g=gs[ids[i]];
   int limit=g.lo+(seed?30:0);
   int j=upper_bound(ids.begin(),ids.begin()+i,limit,[&](int x,int a){return x<gs[a].hi;})-ids.begin();
   double w=seed?pow(double(g.len()),1.3):g.score;
   path[i]=best[j]+w;prev[i]=bestid[j];
   if(!seed) {
    int maxover=getenv("MAX_OVERLAP")?atoi(getenv("MAX_OVERLAP")):150;
    double overpen=getenv("OVER_PENALTY")?atof(getenv("OVER_PENALTY")):0.12;
    double context=getenv("CONTEXT_BONUS")?atof(getenv("CONTEXT_BONUS")):1.0;
    int k=lower_bound(ids.begin(),ids.begin()+i,g.lo-150,[&](int a,int x){return gs[a].hi<x;})-ids.begin();
    for(;k<i;k++) {
     auto &h=gs[ids[k]];int over=h.hi-g.lo;
     if(g.lo<=h.lo||g.hi<=h.hi||over>maxover||over>0.45*min(g.len(),h.len()))continue;
     double penalty=overpen*max(0,over-4);
     double bonus=g.strand==h.strand && over>=-100?context:0;
     double z=path[k]+w-penalty+bonus;
     if(z>path[i]){path[i]=z;prev[i]=k;}
    }
   }
   if(path[i]>best[i]) {best[i+1]=path[i];bestid[i+1]=i;}else{best[i+1]=best[i];bestid[i+1]=bestid[i];}
  }
  int i=bestid.back();while(i>=0){picked.push_back(ids[i]);i=prev[i];}
 }
 return picked;
}

Model train(const vector<Contig>&cs,const vector<Gene>&gs,const vector<int>&ids) {
 Model m;bool seedbg=getenv("SEED_BG");
 if(!seedbg)for(auto &c:cs)for(int st=0;st<2;st++)m.add_bg(c.seq[st]);
 else for(int i:ids){auto &g=gs[i];for(int st=0;st<2;st++){auto &s=cs[g.ctg].seq[st];int b=st==g.strand?g.begin:(int)s.size()-g.end;int e=st==g.strand?g.end:(int)s.size()-g.begin;vector<uint8_t> sub(s.begin()+b+3,s.begin()+e-3);m.add_bg(sub);}}
 for(int i:ids){auto &g=gs[i];m.add(cs[g.ctg].seq[g.strand],g.begin+3,g.end-3);}
 m.initiation.learn(cs,gs,ids);m.finish();return m;
}

void score_genes(vector<Gene>&gs,const vector<Contig>&cs,const Model &m) {
 double profile=m.initiation.compact_profile();
 vector<vector<int>> by(cs.size()*6);
 vector<vector<Gene>> result(by.size());
 for(int i=0;i<(int)gs.size();i++)by[gs[i].ctg*6+gs[i].strand*3+gs[i].frame].push_back(i);
 #pragma omp parallel for schedule(dynamic) if(!omp_in_parallel())
 for(int k=0;k<(int)by.size();k++) {
  int ct=k/6,st=(k/3)%2,f=k%3;auto &s=cs[ct].seq[st];auto pref=m.prefix(s,f);
  for(int gi:by[k]) {
   auto &g=gs[gi];vector<Gene> candidates;
   bool canonical=false;for(int b=g.begin;b+90<=g.end;b+=3){int ty=start(codon(s,b));if(ty>0&&ty<4){canonical=true;break;}}
   for(int b=g.begin;b+87<=g.end;b+=3) {
    bool partial=g.partial5&&b==g.begin;int ty=start(codon(s,b));if(!partial&&(!ty||(ty>3&&canonical)||g.end-b<90))continue;
    double coding=pref[g.end-(g.partial3?0:3)]-pref[b+(partial?0:3)];
    double sig=partial?0:m.initiation.score(s,b,ty);
    double penalty=getenv("GENE_PENALTY")?atof(getenv("GENE_PENALTY")):4.0;
    double lengthweight=getenv("LEN_WEIGHT")?atof(getenv("LEN_WEIGHT")):(small_input?0.005+0.035*profile:0.005);
    double shortpen=getenv("SHORT_PENALTY")?atof(getenv("SHORT_PENALTY")):(small_input?0.2*(1-profile):0.2);
    double edgebonus=getenv("EDGE_BONUS")?atof(getenv("EDGE_BONUS")):3;
    double sc=coding+sig-penalty+lengthweight*(g.end-b)+edgebonus*(partial+g.partial3);
    if(!partial&&!g.partial3)sc-=shortpen*max(0,150-(g.end-b));
    Gene h=g;h.begin=b;h.partial5=partial;coords(h,s.size());h.score=sc;h.coding=coding;h.startscore=sig;h.starttype=ty;
    candidates.push_back(h);
   }
   sort(candidates.begin(),candidates.end(),[](const Gene&a,const Gene&b){return a.score>b.score;});
   int count=0;for(auto &h:candidates){if(h.score<candidates.front().score-(small_input?150:25)||count>=(small_input?300:20))break;result[k].push_back(h);count++;}
  }
 }
 gs.clear();for(auto &v:result)gs.insert(gs.end(),v.begin(),v.end());
}

int detect_code(const vector<Contig>&cs) {
 double cov[3]={};double internal[3]={},nsel[3]={};int codes[3]={11,4,16};
 vector<Gene> candidates[3];vector<int> chosen[3];
 for(int t=0;t<3;t++){
  candidates[t]=enumerate(cs,codes[t],120);chosen[t]=select(candidates[t],cs,true);
  for(int i:chosen[t]){auto &x=candidates[t][i];cov[t]+=x.len();nsel[t]++;if(t){auto &s=cs[x.ctg].seq[x.strand];int target=t==1?56:50;for(int k=x.begin+90;k<x.end-90;k+=3)if(codon(s,k)==target)internal[t]++;}}
 }
 int t=0;for(int k=1;k<3;k++)if(cov[k]>cov[0]*1.15 && internal[k]>nsel[k]*0.8) {
  bool supported=true;
  if(cov[k]<cov[0]*1.5 && nsel[0]>=10) {
   auto m=train(cs,candidates[0],chosen[0]);double coherent=0,denom=0,positive=0;
   for(int ct=0;ct<(int)cs.size();ct++)for(int st=0;st<2;st++)for(int f=0;f<3;f++) {
    auto &s=cs[ct].seq[st];auto pref=m.prefix(s,f);
    for(int i:chosen[k]){auto &g=candidates[k][i];if(g.ctg!=ct||g.strand!=st||g.frame!=f)continue;
     denom+=g.len()-180;
     for(int p=g.begin+99;p+99<g.end;p+=3)if(codon(s,p)==(k==1?56:50)){
      double left=pref[p-3]-pref[p-93],right=pref[p+96]-pref[p+6];
      if(left>0&&right>0)coherent++;
     }
     if(pref[g.end-3]-pref[g.begin+3]>0)positive+=g.len();
    }
   }
   double density=coherent/max(1.0,denom);
   cerr<<"Reassignment "<<codes[k]<<" coherent density "<<density<<"; coding fraction "<<positive/max(1.0,cov[k])<<"\n";
   supported=density>0.0008;
   if(getenv("REASSIGN_CHECK") && atoi(getenv("REASSIGN_CHECK"))==0)supported=true;
  }
  if(supported&&(t==0||cov[k]>cov[t]))t=k;
 }
 cerr<<"Stops "<<stop_label(codes[t])<<"; seed coverage "<<cov[0]<<","<<cov[1]<<","<<cov[2]<<"; internal "<<internal[1]/max(1.0,nsel[1])<<","<<internal[2]/max(1.0,nsel[2])<<"\n";
 return codes[t];
}

vector<vector<int>> cluster_contigs(const vector<Contig> &cs) {
 long long total=0;int longest=0;for(auto &c:cs){total+=c.seq[0].size();longest=max(longest,(int)c.seq[0].size());}
 int clusters=1;
 if(total>400000 && longest<50000 && cs.size()>20)clusters=min((total/cs.size()<2000)?12:4,int(total/200000));
 if(const char *p=getenv("CLUSTERS"))clusters=max(1,atoi(p));
 clusters=min(clusters,(int)cs.size());
 if(clusters<2){vector<int> v(cs.size());iota(v.begin(),v.end(),0);return {v};}
 array<int,256> map4{};map4.fill(-1);int dim=1;
 for(int i=0;i<256;i++){int x=i,r=0;for(int j=0;j<4;j++){r=r*4+3-(x%4);x/=4;}if(map4[min(i,r)]<0)map4[min(i,r)]=dim++;map4[i]=map4[min(i,r)];}
 vector<vector<double>> features(cs.size(),vector<double>(dim));
 #pragma omp parallel for schedule(static)
 for(int i=0;i<(int)cs.size();i++){
  auto &c=cs[i];auto &v=features[i];double freq[4]={(1-c.gc)/2,c.gc/2,c.gc/2,(1-c.gc)/2};
  double prior=200;
  for(int k=0;k<256;k++){int x=k;double p=prior;for(int j=0;j<4;j++){p*=freq[x%4];x/=4;}v[map4[k]]+=p;}
  int x=0,n=0,valid=0;for(int b:c.seq[0]){if(b>3){valid=x=0;continue;}x=((x<<2)|b)&255;valid++;if(valid>=4){v[map4[x]]++;n++;}}
  for(int j=1;j<dim;j++)v[j]=sqrt(v[j]/(n+prior));
  v[0]=c.gc*2;
 }
 auto distance=[&](const vector<double>&a,const vector<double>&b){double d=0;for(int j=0;j<dim;j++){double z=a[j]-b[j];d+=z*z;}return d;};
 vector<vector<double>> centers;
 int largest=0;for(int i=1;i<(int)cs.size();i++)if(cs[i].seq[0].size()>cs[largest].seq[0].size())largest=i;
 centers.push_back(features[largest]);vector<double> ds(cs.size(),1e20);
 for(int c=1;c<clusters;c++) {
  double best=-1;int bi=0;
  for(int i=0;i<(int)cs.size();i++){ds[i]=min(ds[i],distance(features[i],centers.back()));double z=ds[i]*sqrt(min(5000.0,double(cs[i].seq[0].size())));if(z>best){best=z;bi=i;}}
  centers.push_back(features[bi]);
 }
 vector<int> assignments(cs.size(),-1);
 for(int iter=0;iter<30;iter++) {
  int changed=0;
  #pragma omp parallel for reduction(+:changed) schedule(static)
  for(int i=0;i<(int)cs.size();i++){
   int best=0;double bd=distance(features[i],centers[0]);
   for(int c=1;c<clusters;c++){double d=distance(features[i],centers[c]);if(d<bd){best=c;bd=d;}}
   if(assignments[i]!=best){assignments[i]=best;changed++;}
  }
  if(!changed)break;
  vector<vector<double>> sums(clusters,vector<double>(dim));vector<double> weights(clusters);
  for(int i=0;i<(int)cs.size();i++){int c=assignments[i];double w=cs[i].seq[0].size();weights[c]+=w;for(int j=0;j<dim;j++)sums[c][j]+=features[i][j]*w;}
  for(int c=0;c<clusters;c++)if(weights[c])for(int j=0;j<dim;j++)centers[c][j]=sums[c][j]/weights[c];
 }
 vector<double> weights(clusters);for(int i=0;i<(int)cs.size();i++)weights[assignments[i]]+=cs[i].seq[0].size();
 double minweight=max(20000.0,total*0.025);
 for(int i=0;i<(int)cs.size();i++)if(weights[assignments[i]]<minweight) {
  int best=-1;double bd=1e100;for(int c=0;c<clusters;c++)if(weights[c]>=minweight){double d=distance(features[i],centers[c]);if(d<bd){bd=d;best=c;}}
  if(best>=0)assignments[i]=best;
 }
 vector<vector<int>> groups(clusters);for(int i=0;i<(int)cs.size();i++)groups[assignments[i]].push_back(i);
 groups.erase(remove_if(groups.begin(),groups.end(),[](auto &v){return v.empty();}),groups.end());
 cerr<<"Composition groups: "<<groups.size()<<"\n";return groups;
}
void filter_orientation(const vector<Gene>&gs,vector<int>&selected) {
 if(!small_input)return;
 vector<int> keep;
 for(int i:selected){auto &g=gs[i];double same=500,opposite=500;
  if(g.coding<5 && g.len()<300 && g.score<6){
   for(int j:selected){auto &h=gs[j];if(h.ctg!=g.ctg || h.len()<300 || h.coding<10)continue;
    int ov=min(g.hi+10000,h.hi)-max(g.lo-10000,h.lo);if(ov<=0)continue;
    if(h.strand==g.strand)same+=ov;else opposite+=ov;
   }
  }
  if(g.score>=1.2*log(opposite/same))keep.push_back(i);
 }
 selected=move(keep);
}
void add_overlapping(const vector<Contig>&cs,vector<Gene>&gs,vector<int>&selected,int code,const Initiation&initiation) {
 if(!small_input || (getenv("NESTED") && atoi(getenv("NESTED"))==0))return;
 double obs[3]={0,1,1},num[3]={0,30,30};long long total=0;
 for(auto &c:cs)total+=c.seq[0].size();
 for(int i:selected){auto &g=gs[i];auto &s=cs[g.ctg].seq[g.strand];for(int f=1;f<3;f++)for(int b=g.begin+f;b+3<g.end;b+=3){int x=codon(s,b);if(x>=0){obs[f]+=stop(x,code);num[f]++;}}}
 double rate[3]={0,-log(1-obs[1]/num[1])/3,-log(1-obs[2]/num[2])/3};
 vector<tuple<double,int>> additions;
 double profile=initiation.compact_profile();
 double penalty=6.0+max(-2.0,log(total/40000.0))+4*(1-profile);
 if(const char *p=getenv("NEST_PENALTY"))penalty=atof(p);
 for(int i=0;i<(int)gs.size();i++){
  auto &g=gs[i];if(g.partial3 || g.partial5 || g.len()<120 || g.starttype>3 || (g.len()<150 && g.startscore<5 && (g.score<0 || g.coding < -5)) || (profile<0.5 && g.startscore<3.5))continue;
  double covered=0,expected=0;bool duplicate=false,left_neighbor=false,right_neighbor=false;
  for(int j:selected){auto &h=gs[j];if(h.ctg!=g.ctg||h.strand!=g.strand)continue;
   if(h.end==g.end){duplicate=true;break;}
   if(h.lo<g.lo && h.hi<g.hi && g.lo-h.hi<=100)left_neighbor=true;
   if(h.lo>g.lo && h.hi>g.hi && h.lo-g.hi<=100)right_neighbor=true;
   int ov=min(h.hi,g.hi)-max(h.lo,g.lo);if(ov<=0)continue;
   int phase=(g.begin-h.begin+3*(1+abs(g.begin-h.begin)/3))%3;
   if(phase==0)continue;
   covered+=ov;expected+=ov*rate[phase];
  }
  if(duplicate||covered<0.4*g.len())continue;
  double ns=g.startscore+g.len()*expected/covered+0.05*g.coding+0.1*min(0.0,g.coding+0.10*g.len())-penalty+(left_neighbor&&right_neighbor&&covered<0.8*g.len()?2*min(1.0,10000.0/total):0);
  if(profile>=0.5 && g.len()<=210 && g.startscore>=3 && g.coding>=-5)ns=max(ns,g.score);
  if(ns>0)additions.emplace_back(ns,i);
 }
 sort(additions.rbegin(),additions.rend());
 int added=0;
 for(auto [sc,i]:additions) {
  auto &g=gs[i];bool duplicate=false;
  for(int j:selected)if(gs[j].ctg==g.ctg&&gs[j].strand==g.strand&&gs[j].end==g.end){duplicate=true;break;}
  if(duplicate)continue;
  g.score=sc;selected.push_back(i);added++;
 }
 cerr<<"Overlapping additions: "<<added<<"\n";
}
vector<Gene> process(const vector<Contig>&cs, int group,Model *final_model=nullptr,int *final_code=nullptr) {
 int code=detect_code(cs);if(const char *p=getenv("GENE_CODE"))code=atoi(p);
 if(final_code)*final_code=code;
 auto gs=enumerate(cs,code);auto selected=select(gs,cs,true);Initiation lastinit;
 for(int it=0;it<3;it++) {auto model=train(cs,gs,selected);lastinit=model.initiation;if(it==2&&final_model)*final_model=model;
  if(it==2 && getenv("INIT_DUMP")){cerr<<"Initiation types";for(double x:model.initiation.typeweight)cerr<<" "<<x;cerr<<" motifs";for(double x:model.initiation.motifweight)cerr<<" "<<x;cerr<<"\n";}auto next=enumerate(cs,code);score_genes(next,cs,model);gs=move(next);selected=select(gs,cs);filter_orientation(gs,selected);cerr<<"Iteration "<<it+1<<": "<<selected.size()<<" genes\n";}
 add_overlapping(cs,gs,selected,code,lastinit);
 if(const char *dump=getenv("GENE_DUMP")) {
  ofstream d(dump,group==0?ios::out:ios::app);if(group==0)d<<"contig\tleft\tright\tstrand\tscore\tcoding\tstart\tselected\tpartial\n";
  vector<int> yes(gs.size());for(int i:selected)yes[i]=1;
  for(int i=0;i<(int)gs.size();i++){auto &g=gs[i];d<<cs[g.ctg].name<<'\t'<<g.lo+1<<'\t'<<g.hi<<'\t'<<(g.strand?'-':'+')<<'\t'<<g.score<<'\t'<<g.coding<<'\t'<<g.startscore<<'\t'<<yes[i]<<'\t'<<g.partial5<<g.partial3<<'\n';}
 }
 vector<Gene> output;for(int i:selected)output.push_back(gs[i]);return output;
}
vector<Gene> refine_mixture(const vector<Contig>&cs,const vector<vector<int>>&groups,const vector<Model>&models,const vector<int>&codes) {
 int K=models.size();vector<Model> coarse=models;vector<array<double,64>> logbg(K);
 vector<int> oldgroup(cs.size());for(int k=0;k<K;k++){coarse[k].order=2;coarse[k].nullorder=2;for(int c=0;c<64;c++)logbg[k][c]=log(models[k].nullp[2][c]);for(int i:groups[k])oldgroup[i]=k;}
 vector<vector<Gene>> answers(cs.size());int changed=0;
 #pragma omp parallel for reduction(+:changed) schedule(dynamic,8)
 for(int i=0;i<(int)cs.size();i++) {
  vector<Contig> one{cs[i]};array<int,64> histogram{};int z=0,valid=0;
  for(int b:cs[i].seq[0]){if(b>3){valid=z=0;continue;}z=((z<<2)|b)&63;valid++;if(valid>=3)histogram[z]++;}
  vector<pair<double,int>> rank;vector<double> bg(K);
  for(int k=0;k<K;k++){for(int c=0;c<64;c++)bg[k]+=histogram[c]*logbg[k][c];rank.emplace_back(bg[k],k);}
  sort(rank.rbegin(),rank.rend());vector<int> test{oldgroup[i]};
  for(auto [score,k]:rank){if(k!=oldgroup[i])test.push_back(k);if(test.size()>=4)break;}
  double best=-1e100;int chosen=oldgroup[i];
  for(int k:test){
   auto gs=enumerate(one,codes[k]);score_genes(gs,one,coarse[k]);auto ids=select(gs,one);double ll=bg[k];for(int j:ids)ll+=gs[j].score;
   if(k==oldgroup[i])ll+=2;
   if(ll>best){best=ll;chosen=k;}
  }
  if(chosen!=oldgroup[i])changed++;
  auto gs=enumerate(one,codes[chosen]);score_genes(gs,one,models[chosen]);auto ids=select(gs,one);
  for(int j:ids){Gene g=gs[j];g.ctg=i;answers[i].push_back(g);}
 }
 cerr<<"Coding-based reassignment: "<<changed<<" / "<<cs.size()<<" contigs\n";
 vector<Gene> result;for(auto &v:answers)result.insert(result.end(),v.begin(),v.end());return result;
}
int main(int argc,char**argv) {
 try {
  if(argc<3){cerr<<"usage: run.sh genome.fna out.gff3 threads\n";return 2;}
  int threads=argc>3?max(1,atoi(argv[3])):1;omp_set_num_threads(threads);
  rare_starts=getenv("RARE_STARTS")&&atoi(getenv("RARE_STARTS"))!=0;
  auto cs=read_fasta(argv[1]);if(cs.empty())throw runtime_error("No sequences");
  long long total=0;for(auto &c:cs)total+=c.seq[0].size();small_input=total<250000;input_bases=total;
  auto groups=cluster_contigs(cs);vector<Gene> output;vector<Model> models(groups.size());vector<int> codes(groups.size());
  for(int k=0;k<(int)groups.size();k++){
   vector<Contig> subset;for(int i:groups[k])subset.push_back(cs[i]);
   auto genes=process(subset,k,&models[k],&codes[k]);for(auto &g:genes){g.ctg=groups[k][g.ctg];output.push_back(g);}
  }
  if(groups.size()>1 && (!getenv("MIX_REFINE") || atoi(getenv("MIX_REFINE"))))output=refine_mixture(cs,groups,models,codes);
  if(output.empty()) {
   auto fallback=enumerate(cs,11,3);
   if(!fallback.empty())output.push_back(*max_element(fallback.begin(),fallback.end(),[](const Gene&a,const Gene&b){return a.len()<b.len();}));
  }
  sort(output.begin(),output.end(),[](const Gene&a,const Gene&b){return a.ctg==b.ctg?a.lo<b.lo:a.ctg<b.ctg;});
  ofstream out(argv[2]);if(!out)throw runtime_error("Cannot open output GFF3");out<<"##gff-version 3\n";int id=0;
  for(auto &g:output){out<<cs[g.ctg].name<<"\tSeqCoder\tCDS\t"<<g.lo+1<<"\t"<<g.hi<<"\t"<<g.score<<"\t"<<(g.strand?'-':'+')<<"\t0\tID=cds"<<++id<<";partial="<<g.partial5<<g.partial3<<"\n";}
  return 0;
 } catch(const exception &e){cerr<<"gene caller: "<<e.what()<<"\n";return 1;}
}
