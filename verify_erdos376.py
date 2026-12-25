#!/usr/bin/env python3
"""Erdos #376: exact census of n <= 10^150 with gcd(C(2n,n),105)=1.

By Kummer, p does not divide C(2n,n) iff every base-p digit of n is
<= (p-1)/2.  So the solutions are S_3 & S_5 & S_7 (digit sets).
Search: a node stores one digit-prefix cylinder interval per base;
refine one cylinder by its allowed next digits, prune empty
intersections.  Every solution follows exactly one child at each
split, so the search is exhaustive and duplicate-free.
Runs the search twice with two refinement rules, checks every value
from the digit definition, a Legendre-valuation sample, a brute-force
scan to 200000, and reproduces the published count/hash to 10^100.
Needs: python3 standard library + a C++ compiler (g++).  OpenMP used
if available.  Ends PASS/FAIL.
"""
import bisect, hashlib, os, subprocess, sys, tempfile, time

CPP = r'''
#include <bits/stdc++.h>
using namespace std;
struct Big{ uint64_t w[8]; };
static inline int cmpBig(const Big&a,const Big&b){ for(int i=7;i>=0;i--){ if(a.w[i]!=b.w[i]) return a.w[i]<b.w[i]?-1:1;} return 0;}
static inline Big addBig(const Big&a,const Big&b){ Big r; __uint128_t c=0; for(int i=0;i<8;i++){ __uint128_t s=(__uint128_t)a.w[i]+b.w[i]+c; r.w[i]=(uint64_t)s; c=s>>64;} return r;}
static inline Big subOne(Big a){ for(int i=0;i<8;i++){ if(a.w[i]){a.w[i]--;break;} a.w[i]=~0ULL;} return a;}
static Big mulSmall(const Big&a,uint64_t m){ Big r; __uint128_t c=0; for(int i=0;i<8;i++){ __uint128_t s=(__uint128_t)a.w[i]*m+c; r.w[i]=(uint64_t)s; c=s>>64;} return r;}
static Big powSmall(int b,int e){ Big r{}; r.w[0]=1; for(int i=0;i<e;i++) r=mulSmall(r,b); return r;}
static string toString(Big a){
  if(cmpBig(a,Big{})==0) return "0";
  string out;
  while(cmpBig(a,Big{})!=0){
    __uint128_t rem=0;
    for(int i=7;i>=0;i--){ __uint128_t cur=(rem<<64)|a.w[i]; a.w[i]=(uint64_t)(cur/1000000000ULL); rem=cur%1000000000ULL; }
    char buf[16]; snprintf(buf,sizeof buf,"%09llu",(unsigned long long)rem);
    out=string(buf)+out;
  }
  size_t p=out.find_first_not_of('0'); return p==string::npos?"0":out.substr(p);
}
struct State{ Big lo[3]; uint16_t r[3]; uint16_t pad[1]; };
static Big Xglob; static Big pw[3][400]; static int bases_[3]={3,5,7}; static int maxd_[3]={1,2,3};
static void dfs(State init, vector<Big>& sols, long long& nodes, int rule){
  vector<State> stack; stack.reserve(4096); stack.push_back(init);
  while(!stack.empty()){
    State s=stack.back(); stack.pop_back(); nodes++;
    Big hi[3];
    for(int i=0;i<3;i++) hi[i]=subOne(addBig(s.lo[i],pw[i][s.r[i]]));
    Big lo=s.lo[0]; if(cmpBig(s.lo[1],lo)>0)lo=s.lo[1]; if(cmpBig(s.lo[2],lo)>0)lo=s.lo[2];
    Big h=hi[0]; if(cmpBig(hi[1],h)<0)h=hi[1]; if(cmpBig(hi[2],h)<0)h=hi[2]; if(cmpBig(Xglob,h)<0)h=Xglob;
    if(cmpBig(lo,h)>0) continue;
    if(s.r[0]==0&&s.r[1]==0&&s.r[2]==0){ if(cmpBig(lo,h)==0) sols.push_back(lo); continue; }
    int best=-1; Big bestlen{};
    for(int i=0;i<3;i++) if(s.r[i]>0){
      Big len = rule==1? pw[i][s.r[i]-1] : pw[i][s.r[i]];
      if(best<0||cmpBig(len,bestlen)>0){best=i;bestlen=len;}
    }
    int i=best; int r=s.r[i]-1; Big step=pw[i][r];
    Big clo=s.lo[i];
    for(int d=0;d<=maxd_[i];d++){
      if(d) clo=addBig(clo,step);
      Big chi=subOne(addBig(clo,step));
      Big olo=clo, ohi=chi;
      for(int j=0;j<3;j++) if(j!=i){ if(cmpBig(s.lo[j],olo)>0)olo=s.lo[j]; if(cmpBig(hi[j],ohi)<0)ohi=hi[j]; }
      if(cmpBig(Xglob,ohi)<0)ohi=Xglob;
      if(cmpBig(olo,ohi)<=0){ State ns=s; ns.lo[i]=clo; ns.r[i]=r; stack.push_back(ns); }
    }
  }
}
int main(int argc,char**argv){
  int E=atoi(argv[1]); int rule=argc>2?atoi(argv[2]):0;
  Xglob=powSmall(10,E);
  for(int i=0;i<3;i++){ pw[i][0]=Big{}; pw[i][0].w[0]=1; for(int e=1;e<400;e++) pw[i][e]=mulSmall(pw[i][e-1],bases_[i]); }
  State init{};
  for(int i=0;i<3;i++){ int r=0; while(cmpBig(pw[i][r],Xglob)<=0) r++; init.lo[i]=Big{}; init.r[i]=r; }
  // expand frontier for parallelism
  vector<State> frontier{init};
  for(int iter=0; iter<200 && (int)frontier.size()<20000; iter++){
    vector<State> next; next.reserve(frontier.size()*3);
    for(auto &s: frontier){
      Big hi[3]; for(int i=0;i<3;i++) hi[i]=subOne(addBig(s.lo[i],pw[i][s.r[i]]));
      int best=-1; Big bestlen{};
      for(int i=0;i<3;i++) if(s.r[i]>0){ Big len=rule==1?pw[i][s.r[i]-1]:pw[i][s.r[i]]; if(best<0||cmpBig(len,bestlen)>0){best=i;bestlen=len;} }
      if(best<0){ next.push_back(s); continue; }
      int i=best; int r=s.r[i]-1; Big step=pw[i][r]; Big clo=s.lo[i];
      for(int d=0;d<=maxd_[i];d++){
        if(d) clo=addBig(clo,step);
        Big chi=subOne(addBig(clo,step));
        Big olo=clo, ohi=chi;
        for(int j=0;j<3;j++) if(j!=i){ if(cmpBig(s.lo[j],olo)>0)olo=s.lo[j]; if(cmpBig(hi[j],ohi)<0)ohi=hi[j]; }
        if(cmpBig(Xglob,ohi)<0)ohi=Xglob;
        if(cmpBig(olo,ohi)<=0){ State ns=s; ns.lo[i]=clo; ns.r[i]=r; next.push_back(ns); }
      }
    }
    frontier.swap(next);
    if(frontier.empty()) break;
  }
  vector<vector<Big>> all(frontier.size());
  vector<long long> nodecounts(frontier.size(),0);
  auto t0=chrono::steady_clock::now();
  #pragma omp parallel for schedule(dynamic,16)
  for(size_t k=0;k<frontier.size();k++) dfs(frontier[k], all[k], nodecounts[k], rule);
  vector<Big> sols; long long nodes=0;
  for(size_t k=0;k<frontier.size();k++){ sols.insert(sols.end(),all[k].begin(),all[k].end()); nodes+=nodecounts[k]; }
  sort(sols.begin(),sols.end(),[](const Big&a,const Big&b){return cmpBig(a,b)<0;});
  auto t1=chrono::steady_clock::now();
  cerr<<"E="<<E<<" rule="<<rule<<" count_incl0="<<sols.size()<<" nodes="<<nodes<<" frontier="<<frontier.size()<<" secs="<<chrono::duration<double>(t1-t0).count()<<"\n";
  string out; out.reserve(sols.size()*160);
  for(auto &v:sols){ out+=toString(v); out+='\n'; }
  fwrite(out.data(),1,out.size(),stdout);
  return 0;
}

'''

EXPECTED_COUNT_POS = 428799
EXPECTED_HASH = "07c928fce4362fb905bb330d87fb50e479c4a1c10392c0bb913f268eaf90c078"
EXPECTED_HASH_100 = "802a10536581a896b9bb80c0cdc6987341d6382dc27b79738055a870cbc27676"
EXPECTED_DECADES = {0:1,10:14,20:61,30:134,40:175,50:357,60:698,70:1373,
                    80:4833,90:10214,100:14273,110:24130,120:95860,
                    130:107857,140:216019,150:428799}

def run_search(exe, rule):
    env = dict(os.environ); env.setdefault("OMP_NUM_THREADS", "4")
    p = subprocess.run([exe, "150", str(rule)], capture_output=True, env=env)
    assert p.returncode == 0, p.stderr.decode()
    print(" rule", rule, p.stderr.decode().strip())
    return p.stdout

def digit_ok_all(vals):
    # chunked digit check: valid chunks precomputed per base
    for b, m, k in ((3,1,18),(5,2,11),(7,3,9)):
        valid = {0}
        place = 1
        for _ in range(k):
            valid = {v + d*place for v in valid for d in range(m+1)}
            place *= b
        mod = b**k
        for n in vals:
            x = n
            while x:
                x, r = divmod(x, mod)
                if r not in valid:
                    return False
    return True

def vp_binom(n, p):
    s, q = 0, p
    while q <= 2*n:
        s += (2*n)//q - 2*(n//q)
        if q > 2*n//p: break
        q *= p
    return s

def main():
    t0 = time.time()
    with tempfile.TemporaryDirectory() as td:
        src = os.path.join(td, "search.cpp"); exe = os.path.join(td, "search")
        open(src, "w").write(CPP)
        for cmd in (["g++","-O3","-fopenmp","-o",exe,src],
                    ["g++","-O3","-o",exe,src]):
            if subprocess.run(cmd, capture_output=True).returncode == 0:
                break
        else:
            print("FAIL: no C++ compiler"); return 1
        out0 = run_search(exe, 0)
        out1 = run_search(exe, 1)
    assert out0 == out1, "two refinement rules disagree"
    assert hashlib.sha256(out0).hexdigest() == EXPECTED_HASH
    vals = [int(x) for x in out0.split()]
    assert vals == sorted(vals) and len(set(vals)) == len(vals)
    assert vals[0] == 0 and len(vals) - 1 == EXPECTED_COUNT_POS
    for e, c in EXPECTED_DECADES.items():
        assert bisect.bisect_right(vals, 10**e) - 1 == c, (e, c)
    prefix = [v for v in vals if v <= 10**100]
    h = hashlib.sha256(("\n".join(map(str, prefix)) + "\n").encode()).hexdigest()
    assert len(prefix) == 14274 and h == EXPECTED_HASH_100, "10^100 control"
    assert digit_ok_all(vals), "digit check"
    sample = vals[::997] + vals[-5:]
    assert all(vp_binom(v, p) == 0 for v in sample for p in (3,5,7))
    brute = [n for n in range(200001)
             if all(vp_binom(n, p) == 0 for p in (3,5,7))]
    assert brute == [v for v in vals if v <= 200000], "brute-force control"
    print(f"A(10^150) = {EXPECTED_COUNT_POS} positive solutions "
          f"(428800 including 0); hash {EXPECTED_HASH}")
    print(f"PASS in {time.time()-t0:.1f}s")
    return 0

if __name__ == "__main__":
    sys.exit(main())
