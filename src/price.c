/* SPDX-License-Identifier: MIT
 * Copyright (c) 2026 Anders Houlberg, Ainders Math Lab
 *
 * Pricing kernel for class-constrained single-bin patterns.
 *   maximise  sum pi_i x_i
 *   s.t.      sum v_i x_i <= Q
 *             #distinct colours of class c used <= K_c   for every class c
 *             no conflicting pair packed together
 * All data are integers.  Search: branch on "colour used / colour unused" until
 * no class limit can bind any more, then a density-ordered knapsack DFS.
 * Bound: for every lambda >= 0 and class c
 *   pi(S) <= lambda*Q + sum of the best K_c colour groups of (pi_i-lambda v_i)^+
 * The kernel is only a search tool; nothing it returns is trusted by the
 * verifier, which repeats the maximisation on its own.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
typedef int64_t i64;
#define MAXC 6
#define MAXN 1100
#define SH 20

typedef struct {
  int n, nc, K[MAXC], ncol[MAXC];
  const i64 *v, *pi;
  const u128 *cm;       /* cm[c*n+i] */
  const uint64_t *conf; /* conf[i*W + w] */
  int W, hasconf;
  i64 Q, target;        /* only values > target are of interest */
  i64 best;
  long nodes, maxnodes;
  int M, cnt;           /* pool of best patterns */
  i64 *oval; int *olen; int *oit;
  int aborted;
} P;

static inline int pop(u128 m){return __builtin_popcountll((uint64_t)m)+__builtin_popcountll((uint64_t)(m>>64));}
static inline int low(u128 m){uint64_t a=(uint64_t)m; return a?__builtin_ctzll(a):64+__builtin_ctzll((uint64_t)(m>>64));}

static void record(P*p,i64 val,const int*it,int k){
  if(val<=p->target) return;
  if(val>p->best) p->best=val;
  int pos;
  if(p->cnt<p->M) pos=p->cnt++;
  else { pos=0; for(int j=1;j<p->M;j++) if(p->oval[j]<p->oval[pos]) pos=j; }
  p->oval[pos]=val; p->olen[pos]=k; memcpy(p->oit+(size_t)pos*p->n,it,k*sizeof(int));
  if(p->cnt==p->M){ i64 m=p->oval[0]; for(int j=1;j<p->M;j++) if(p->oval[j]<m) m=p->oval[j]; p->target=m; }
}

static void knap(P*p,const int*A,int k,int s,i64 rem,i64 val,int*sel,int ns,uint64_t*blk){
  if(p->aborted) return;
  if(++p->nodes>p->maxnodes){p->aborted=1;return;}
  int leaf=1;
  for(int j=s;j<k;j++){
    int i=A[j];
    /* Dantzig bound on A[j..] */
    i64 r=rem,b=val; int t=j;
    for(;t<k;t++){ int q=A[t]; if(p->hasconf&&(blk[q>>6]>>(q&63)&1)) continue;
      if(p->v[q]<=r){r-=p->v[q];b+=p->pi[q];} else { b+=(i64)(((__int128)p->pi[q]*r)/p->v[q]); break; } }
    if(b<=p->target) break;
    if(p->v[i]>rem) continue;
    if(p->hasconf&&(blk[i>>6]>>(i&63)&1)) continue;
    leaf=0; sel[ns]=i;
    if(p->hasconf){
      uint64_t nb[(MAXN+63)/64];
      for(int w=0;w<p->W;w++) nb[w]=blk[w]|p->conf[(size_t)i*p->W+w];
      knap(p,A,k,j+1,rem-p->v[i],val+p->pi[i],sel,ns+1,nb);
    } else knap(p,A,k,j+1,rem-p->v[i],val+p->pi[i],sel,ns+1,blk);
    if(p->aborted) return;
  }
  (void)leaf;
  if(val>p->target) record(p,val,sel,ns);
}

/* item enumeration with colour checks; best when few items fit into a bin */
static void items(P*p,const int*A,int k,int s,i64 rem,i64 val,int*sel,int ns,const uint64_t*blk,const u128*use){
  if(p->aborted) return;
  if(++p->nodes>p->maxnodes){p->aborted=1;return;}
  if(val>p->target) record(p,val,sel,ns);
  for(int j=s;j<k;j++){
    int i=A[j]; i64 r=rem,b=val; int t=j;
    for(;t<k;t++){ int q=A[t]; if(p->v[q]<=r){r-=p->v[q];b+=p->pi[q];} else { b+=(i64)(((__int128)p->pi[q]*r)/p->v[q]); break; } }
    if(b<=p->target) break;
    if(p->v[i]>rem) continue;
    if(p->hasconf&&(blk[i>>6]>>(i&63)&1)) continue;
    u128 u2[MAXC]; int ok=1;
    for(int c=0;c<p->nc;c++){ u2[c]=use[c]|p->cm[(size_t)c*p->n+i]; if(pop(u2[c])>p->K[c]){ok=0;break;} }
    if(!ok) continue;
    sel[ns]=i;
    if(p->hasconf){ uint64_t nb[(MAXN+63)/64]; for(int w=0;w<p->W;w++) nb[w]=blk[w]|p->conf[(size_t)i*p->W+w];
      items(p,A,k,j+1,rem-p->v[i],val+p->pi[i],sel,ns+1,nb,u2); }
    else items(p,A,k,j+1,rem-p->v[i],val+p->pi[i],sel,ns+1,blk,u2);
    if(p->aborted) return;
  }
}

/* bound for given lambda (scaled 2^SH); returns min over classes; sets class */
static __int128 bnd(P*p,const int*A,int k,const u128*in,i64 lam,int*bc,i64 g[MAXC][128]){
  __int128 bb=-1;
  static __thread i64 r[MAXN];
  i64 tot=0;
  for(int j=0;j<k;j++){ i64 x=(p->pi[A[j]]<<SH)-lam*p->v[A[j]]; r[j]=x>0?x:0; tot+=r[j]; }
  bb=tot; *bc=-1;
  for(int c=0;c<p->nc;c++){
    i64*gc=g[c]; memset(gc,0,sizeof(i64)*p->ncol[c]);
    const u128*cm=p->cm+(size_t)c*p->n; u128 ic=in[c];
    for(int j=0;j<k;j++) if(r[j]){ u128 m=cm[A[j]],u=m&~ic; gc[low(u?u:m)]+=r[j]; }
    int kk=p->K[c]-pop(ic); __int128 s=0; i64 top[64]; int nt=0;
    for(int q=0;q<p->ncol[c];q++){ i64 x=gc[q]; if(!x) continue; if(ic>>q&1){s+=x;continue;}
      if(kk<=0) continue;
      if(nt<kk){int z=nt++; while(z>0&&top[z-1]<x){top[z]=top[z-1];z--;} top[z]=x;}
      else if(x>top[nt-1]){int z=nt-1; while(z>0&&top[z-1]<x){top[z]=top[z-1];z--;} top[z]=x;} }
    for(int z=0;z<nt;z++) s+=top[z];
    if(s<bb){bb=s;*bc=c;}
  }
  return bb+(__int128)lam*p->Q;
}

static void rec(P*p,const int*A,int k,const u128*in,i64 lam0,i64 lmax){
  if(p->aborted) return;
  if(++p->nodes>p->maxnodes){p->aborted=1;return;}
  if(k==0) return;
  /* do class limits still bind? */
  int bind=0; u128 pres[MAXC];
  for(int c=0;c<p->nc;c++){ u128 m=0; const u128*cm=p->cm+(size_t)c*p->n; for(int j=0;j<k;j++) m|=cm[A[j]]; pres[c]=m; if(pop(m|in[c])>p->K[c]) bind=1; }
  int sel[MAXN];
  if(!bind){ uint64_t blk[(MAXN+63)/64]; memset(blk,0,sizeof blk); knap(p,A,k,0,p->Q,0,sel,0,blk); return; }
  i64 g[MAXC][128]; int bc; __int128 thr=((__int128)p->target<<SH);
  i64 lam=lam0; __int128 b=bnd(p,A,k,in,lam,&bc,g);
  if((b>>SH)<=p->target) return;
  /* local search on lambda */
  i64 step=lmax/8; int c2; i64 g2[MAXC][128];
  for(int it=0;it<14&&step>0;it++){
    int imp=0;
    for(int d=-1;d<=1;d+=2){ i64 l=lam+d*step; if(l<0) l=0; if(l==lam) continue;
      __int128 x=bnd(p,A,k,in,l,&c2,g2);
      if(x<b){b=x;lam=l;imp=1; if((b>>SH)<=p->target) return; break;} }
    if(!imp) step/=2;
  }
  (void)thr;
  bnd(p,A,k,in,lam,&bc,g);
  /* branching class: smallest bound if it still binds, else any binding one */
  if(bc<0||pop(pres[bc]|in[bc])<=p->K[bc]){ int bx=-1,ex=0; for(int c=0;c<p->nc;c++){int e=pop(pres[c]|in[c])-p->K[c]; if(e>0&&(bx<0||e>ex)){bx=c;ex=e;}} bc=bx; }
  u128 und=pres[bc]&~in[bc]; int q=-1; i64 gb=-1;
  for(int z=0;z<p->ncol[bc];z++) if((und>>z&1)&&g[bc][z]>gb){gb=g[bc][z];q=z;}
  int B[MAXN],kb=0; u128 in2[MAXC]; memcpy(in2,in,sizeof(u128)*p->nc);
  const u128*cm=p->cm+(size_t)bc*p->n; u128 bit=(u128)1<<q;
  /* child: colour used */
  in2[bc]|=bit;
  for(int j=0;j<k;j++) if(pop(cm[A[j]]|in2[bc])<=p->K[bc]) B[kb++]=A[j];
  rec(p,B,kb,in2,lam,lmax);
  /* child: colour unused */
  kb=0; for(int j=0;j<k;j++) if(!(cm[A[j]]&bit)) B[kb++]=A[j];
  rec(p,B,kb,in,lam,lmax);
}

/* returns 0 complete, 1 node limit hit */
int price(int n,int nc,const int*K,const int*ncol,const i64*v,const i64*pi,const u128*cm,
          const uint64_t*conf,int hasconf,i64 Q,i64 target,long maxnodes,int M,
          int*cnt,i64*oval,int*olen,int*oit,long*nodes){
  static __thread P p; p.n=n;p.nc=nc;for(int c=0;c<nc;c++){p.K[c]=K[c];p.ncol[c]=ncol[c];}
  p.v=v;p.pi=pi;p.cm=cm;p.conf=conf;p.hasconf=hasconf;p.W=(n+63)/64;p.Q=Q;p.target=target;p.best=target;
  p.nodes=0;p.maxnodes=maxnodes;p.M=M;p.cnt=0;p.oval=oval;p.olen=olen;p.oit=oit;p.aborted=0;
  int A[MAXN],k=0;
  for(int i=0;i<n;i++) if(pi[i]>0&&v[i]<=Q){ int ok=1; for(int c=0;c<nc;c++) if(pop(cm[(size_t)c*n+i])>K[c]) ok=0; if(ok) A[k++]=i; }
  /* density order */
  for(int a=1;a<k;a++){int x=A[a],b=a; while(b>0&&(__int128)pi[A[b-1]]*v[x]<(__int128)pi[x]*v[A[b-1]]){A[b]=A[b-1];b--;} A[b]=x;}
  u128 in[MAXC]; memset(in,0,sizeof in);
  i64 lmax=1; for(int j=0;j<k;j++){ i64 l=(i64)(((__int128)pi[A[j]]<<SH)/v[A[j]]); if(l>lmax) lmax=l; }
  /* a few tiny items may have an extreme density; start from the greedy break density */
  i64 r=Q,l0=0; for(int j=0;j<k;j++){ r-=v[A[j]]; if(r<0){ l0=(i64)(((__int128)pi[A[j]]<<SH)/v[A[j]]); break; } }
  if(l0>0&&lmax>4*l0) lmax=4*l0;
  {                               /* try item enumeration first */
    int sel[MAXN]; uint64_t blk[(MAXN+63)/64]; memset(blk,0,sizeof blk);
    p.maxnodes=maxnodes<8000000?maxnodes/2:4000000;
    items(&p,A,k,0,Q,0,sel,0,blk,in);
    if(!p.aborted){ *cnt=p.cnt;*nodes=p.nodes;return 0; }
    if(p.cnt&&maxnodes<8000000){ *cnt=p.cnt;*nodes=p.nodes;return 1; }
    p.aborted=0; p.maxnodes=maxnodes;
  }
  rec(&p,A,k,in,l0,lmax);
  *cnt=p.cnt;*nodes=p.nodes; return p.aborted;
}
