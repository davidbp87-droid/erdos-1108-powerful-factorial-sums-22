// Exhaustive powerful subset-sums of {1!,...,N!}, N<=24. Optimized version.
// Stage 1: trial division primes<=100. Stage 1b: primes 101..2000.
// Stage 2: deterministic Miller-Rabin (first 13 prime bases, valid
// n<3.317e24; here S<6.4e23) with 40-bit-split mulmod, perfect-power
// check via integer roots, Pollard-Brent factorization in unsigned __int128.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef unsigned __int128 u128;
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static int primes[400]; static int nprimes=0;
static void gen_primes(int B){static char comp[100000];for(int i=2;i<=B;i++)if(!comp[i]){primes[nprimes++]=i;if((long long)i*i<=B)for(int j=i*i;j<=B;j+=i)comp[j]=1;}}
static inline unsigned mod_small(u128 a,unsigned p){
 unsigned long long hi=(unsigned long long)(a>>64),lo=(unsigned long long)a;
 unsigned long long r=((hi%p)*((unsigned long long)(((u128)1<<64)%p))+lo%p)%p;
 return (unsigned)r;
}
static inline u128 mulmod(u128 a,u128 b,u128 mod){
 const u128 M40=((u128)1<<40)-1;
 u128 a1=a>>40,a0=a&M40,b1=b>>40,b0=b&M40;
 u128 r=(a1*b1)%mod;
 r=((r<<40)+(a1*b0)%mod+(a0*b1)%mod)%mod;
 r=((r<<40)+(a0*b0)%mod)%mod;
 return r;
}
static u128 powmod(u128 a,u128 e,u128 mod){u128 r=1%mod;a%=mod;while(e){if(e&1)r=mulmod(r,a,mod);a=mulmod(a,a,mod);e>>=1;}return r;}
static int is_prime_det(u128 n){
 if(n<2)return 0;
 static const int small[]={2,3,5,7,11,13,17,19,23,29,31,37};
 for(int i=0;i<12;i++){int p=small[i];if(n%(u128)p==0)return n==(u128)p;}
 u128 d=n-1;int s=0;while((d&1)==0){d>>=1;s++;}
 static const int bases[]={2,3,5,7,11,13,17,19,23,29,31,37,41};
 for(int i=0;i<13;i++){
  u128 x=powmod(bases[i],d,n);
  if(x==1||x==n-1)continue;
  int comp=1;
  for(int r=1;r<s;r++){x=mulmod(x,x,n);if(x==n-1){comp=0;break;}}
  if(comp)return 0;
 }
 return 1;
}
static u128 ugcd(u128 a,u128 b){while(b){u128 t=a%b;a=b;b=t;}return a;}
static unsigned long long rng_state=88172645463325252ULL;
static unsigned long long xr(){rng_state^=rng_state<<13;rng_state^=rng_state>>7;rng_state^=rng_state<<17;return rng_state;}
static u128 pollard(u128 n){
 if((n&1)==0)return 2;
 for(int attempt=0;attempt<64;attempt++){
  u128 y=xr()%1000000+1; unsigned long long c=xr()%1000000+1;
  u128 g=1,q=1,x=0,ys=0; long r=1;
  while(g==1&&r<=(1L<<22)){
   x=y;
   for(long i=0;i<r;i++){y=mulmod(y,y,n)+c;if(y>=n)y%=n;}
   long k=0;
   while(k<r&&g==1){
    ys=y; long lim=r-k<128?r-k:128;
    for(long i=0;i<lim;i++){
     y=mulmod(y,y,n)+c;if(y>=n)y%=n;
     u128 diff=x>y?x-y:y-x;
     q=mulmod(q,diff,n);
    }
    g=ugcd(q,n);k+=128;
   }
   r*=2;
  }
  if(g==n){
   long guard=0;
   do{
    ys=mulmod(ys,ys,n)+c;if(ys>=n)ys%=n;
    u128 diff=x>ys?x-ys:ys-x;
    g=ugcd(diff,n);
   }while(g==1&&++guard<(1L<<22));
  }
  if(g>1&&g<n)return g;
 }
 fprintf(stderr,"pollard failed\n");exit(3);
}
static int factor_rec(u128 n,u128*fac,int nf){
 if(n==1)return nf;
 if(is_prime_det(n)){fac[nf]=n;return nf+1;}
 u128 d=pollard(n);
 nf=factor_rec(d,fac,nf);
 nf=factor_rec(n/d,fac,nf);
 return nf;
}
static int is_perfect_power(u128 n){
 if(n<4)return 0;
 // square
 unsigned long long s=(unsigned long long)sqrtl((long double)n);
 while((u128)(s+1)*(s+1)<=n)s++;
 while((u128)s*s>n)s--;
 if((u128)s*s==n)return 1;
 // cube
 unsigned long long c=(unsigned long long)cbrtl((long double)n);
 while((u128)(c+1)*(c+1)*(c+1)<=n)c++;
 while((u128)c*c*c>n)c--;
 if((u128)c*c*c==n)return 1;
 // higher exponents: root <= n^(1/5) etc; brute base up to 1e6 for exp>=4? n<6.4e23, exp4 root<9e5
 for(int e=4;e<=79;e++){
  long double approx=powl((long double)n,1.0L/e);
  if(approx<2)break;
  unsigned long long b=(unsigned long long)(approx+2);
  for(long long cand=(long long)b;cand>=2&&cand>=(long long)b-4;cand--){
   u128 v=1;int over=0;
   for(int i=0;i<e;i++){if(v>n/(u128)cand){over=1;break;}v*=(u128)cand;}
   if(!over&&v==n)return 1;
  }
 }
 return 0;
}
static long cnt_stage1=0,cnt_stage1b=0,cnt_prime=0,cnt_pow=0,cnt_rho=0;
static int powerful_cofactor(u128 R){
 if(R==1)return 1;
 if(is_prime_det(R)){cnt_prime++;return 0;}
 if(is_perfect_power(R)){cnt_pow++;return 1;}
 cnt_rho++;
 u128 fac[128];int nf=factor_rec(R,fac,0);
 for(int i=1;i<nf;i++){u128 key=fac[i];int j=i-1;while(j>=0&&fac[j]>key){fac[j+1]=fac[j];j--;}fac[j+1]=key;}
 for(int i=0;i<nf;){int j=i;while(j<nf&&fac[j]==fac[i])j++;if(j-i==1)return 0;i=j;}
 return 1;
}
static void print_u128(u128 v){char buf[64];int i=63;buf[i]=0;if(v==0)buf[--i]='0';while(v){buf[--i]='0'+(int)(v%10);v/=10;}fputs(buf+i,stdout);}
int main(int argc,char**argv){
 if(argc<2||argc>4){fprintf(stderr,"usage: powerful2 N [chunk nchunks]\n");return 2;}
 int N=atoi(argv[1]);if(N<1||N>24){fprintf(stderr,"N in 1..24\n");return 2;}
 unsigned long long chunk=argc>2?strtoull(argv[2],0,10):0;
 unsigned long long nchunks=argc>3?strtoull(argv[3],0,10):1;
 gen_primes(2000);
 u128 fact[25];fact[0]=1;for(int i=1;i<=24;i++)fact[i]=fact[i-1]*(u128)i;
 double t0=now();long total=0,powerful=0;
 unsigned long long LIM=1ULL<<N;u128 S=0;unsigned long long mask=0;
 for(unsigned long long g=1;g<LIM;g++){
  int bit=__builtin_ctzll(g);
  if(mask>>bit&1ULL){S-=fact[bit+1];mask&=~(1ULL<<bit);}
  else{S+=fact[bit+1];mask|=1ULL<<bit;}
  if(mask%nchunks!=chunk)continue;
  total++;
  u128 R=S;int ok=1;
  for(int i=0;i<nprimes&&primes[i]<=100;i++){int p=primes[i];
   if(mod_small(R,p)==0){int e=0;while(mod_small(R,p)==0){R/=(u128)p;e++;}if(e==1){ok=0;break;}}}
  if(!ok)continue;
  cnt_stage1++;
  if(R>1){
   for(int i=0;i<nprimes;i++){int p=primes[i];if(p<=100)continue;
    if(R==1)break;
    if((u128)p*(u128)p>R){R=0;break;} // R prime: exponent 1, reject
    if(mod_small(R,p)==0){int e=0;while(mod_small(R,p)==0){R/=(u128)p;e++;}if(e==1){ok=0;break;}}}
   if(!ok)continue;
   if(R==0){cnt_prime++;continue;}
  }
  cnt_stage1b++;
  if(powerful_cofactor(R)){
   powerful++;
   printf("POWERFUL mask=%llu indices=",mask);
   int first=1;for(int i=0;i<N;i++)if(mask>>i&1ULL){printf(first?"%d":",%d",i+1);first=0;}
   printf(" S=");print_u128(S);printf("\n");fflush(stdout);
  }
 }
 printf("RESULT N=%d chunk=%llu/%llu subsets_chunk=%ld stage1=%ld stage1b=%ld prime_reject=%ld perfect_power=%ld rho=%ld powerful=%ld time=%.1fs\n",
  N,chunk,nchunks,total,cnt_stage1,cnt_stage1b,cnt_prime,cnt_pow,cnt_rho,powerful,now()-t0);
 return 0;
}
