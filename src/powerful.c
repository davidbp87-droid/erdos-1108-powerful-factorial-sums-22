// Exhaustive powerful subset-sums of {1!,...,N!} for N<=24.
// Stage 1: trial division by primes<=100 (exponent exactly 1 => reject).
// Stage 2: deterministic Miller-Rabin (first 13 prime bases, valid for
//          n < 3.317e24; here S < 6.4e23), perfect-power check, and
//          Pollard-Brent factorization (GMP) of the remaining cofactor.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef struct { int _mp_alloc; int _mp_size; void *_mp_d; } __mpz_struct;
typedef __mpz_struct mpz_t[1];
void __gmpz_init(mpz_t); void __gmpz_clear(mpz_t);
void __gmpz_set(mpz_t,mpz_t); void __gmpz_set_ui(mpz_t,unsigned long);
void __gmpz_import(mpz_t,size_t,int,int,int,size_t,const void*);
void __gmpz_powm(mpz_t,mpz_t,mpz_t,mpz_t);
void __gmpz_sub(mpz_t,mpz_t,mpz_t); void __gmpz_sub_ui(mpz_t,mpz_t,unsigned long);
void __gmpz_add_ui(mpz_t,mpz_t,unsigned long);
void __gmpz_mul(mpz_t,mpz_t,mpz_t); void __gmpz_mod(mpz_t,mpz_t,mpz_t);
void __gmpz_gcd(mpz_t,mpz_t,mpz_t); void __gmpz_fdiv_q(mpz_t,mpz_t,mpz_t);
void __gmpz_divexact(mpz_t,mpz_t,mpz_t);
int __gmpz_cmp_ui(mpz_t,unsigned long); int __gmpz_cmp(mpz_t,mpz_t);
int __gmpz_perfect_power_p(mpz_t);
unsigned long __gmpz_get_ui(mpz_t);
char* __gmpz_get_str(char*,int,mpz_t);
typedef unsigned __int128 u128;
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static const int small_primes[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
static const int mr_bases[]={2,3,5,7,11,13,17,19,23,29,31,37,41};
static mpz_t T1,T2,T3;
static int is_prime_det(mpz_t n){
 if(__gmpz_cmp_ui(n,2)<0)return 0;
 for(int i=0;i<25;i++){int p=small_primes[i];
   __gmpz_set_ui(T3,p);__gmpz_mod(T1,n,T3);
   if(__gmpz_cmp_ui(T1,0)==0)return __gmpz_cmp_ui(n,p)==0;}
 mpz_t d,a,x,nm1;__gmpz_init(d);__gmpz_init(a);__gmpz_init(x);__gmpz_init(nm1);
 __gmpz_sub_ui(d,n,1);__gmpz_sub_ui(nm1,n,1);int s=0;
 __gmpz_set_ui(T3,2);
 while(1){__gmpz_mod(T1,d,T3);if(__gmpz_cmp_ui(T1,0)!=0)break;__gmpz_fdiv_q(d,d,T3);s++;}
 int prime=1;
 for(int i=0;i<13;i++){
  __gmpz_set_ui(a,mr_bases[i]);__gmpz_powm(x,a,d,n);
  if(__gmpz_cmp_ui(x,1)==0||__gmpz_cmp(x,nm1)==0)continue;
  int comp=1;
  for(int r=1;r<s;r++){__gmpz_mul(x,x,x);__gmpz_mod(x,x,n);if(__gmpz_cmp(x,nm1)==0){comp=0;break;}}
  if(comp){prime=0;break;}
 }
 __gmpz_clear(d);__gmpz_clear(a);__gmpz_clear(x);__gmpz_clear(nm1);
 return prime;
}
static unsigned long long rng_state=88172645463325252ULL;
static unsigned long long xr(){rng_state^=rng_state<<13;rng_state^=rng_state>>7;rng_state^=rng_state<<17;return rng_state;}
static int pollard(mpz_t n,mpz_t out){
 mpz_t y,c,g,q,x,ys,t;__gmpz_init(y);__gmpz_init(c);__gmpz_init(g);__gmpz_init(q);__gmpz_init(x);__gmpz_init(ys);__gmpz_init(t);
 int found=0;
 for(int attempt=0;attempt<64&&!found;attempt++){
  unsigned long cval=xr()%1000000+1;
  __gmpz_set_ui(y,xr()%1000000+1);__gmpz_set_ui(g,1);__gmpz_set_ui(q,1);
  long r=1;
  while(__gmpz_cmp_ui(g,1)==0&&r<=(1L<<22)){
   __gmpz_set(x,y);
   for(long i=0;i<r;i++){__gmpz_mul(y,y,y);__gmpz_add_ui(y,y,cval);__gmpz_mod(y,y,n);}
   long k=0;
   while(k<r&&__gmpz_cmp_ui(g,1)==0){
    __gmpz_set(ys,y);
    long lim=r-k<128?r-k:128;
    for(long i=0;i<lim;i++){
     __gmpz_mul(y,y,y);__gmpz_add_ui(y,y,cval);__gmpz_mod(y,y,n);
     __gmpz_sub(t,x,y);__gmpz_mod(t,t,n);
     __gmpz_mul(q,q,t);__gmpz_mod(q,q,n);
    }
    __gmpz_gcd(g,q,n);k+=128;
   }
   r*=2;
  }
  if(__gmpz_cmp(g,n)==0){
   long guard=0;
   do{
    __gmpz_mul(ys,ys,ys);__gmpz_add_ui(ys,ys,cval);__gmpz_mod(ys,ys,n);
    __gmpz_sub(t,x,ys);__gmpz_mod(t,t,n);__gmpz_gcd(g,t,n);
   }while(__gmpz_cmp_ui(g,1)==0&&++guard<(1L<<22));
  }
  if(__gmpz_cmp_ui(g,1)>0&&__gmpz_cmp(g,n)<0){__gmpz_set(out,g);found=1;}
 }
 __gmpz_clear(y);__gmpz_clear(c);__gmpz_clear(g);__gmpz_clear(q);__gmpz_clear(x);__gmpz_clear(ys);__gmpz_clear(t);
 return found;
}
// factorize n>1 fully into primes (with multiplicity), return count or -1
static int factor_rec(mpz_t n,mpz_t*fac,int nf){
 if(__gmpz_cmp_ui(n,1)==0)return nf;
 if(is_prime_det(n)){__gmpz_set(fac[nf],n);return nf+1;}
 mpz_t d,e;__gmpz_init(d);__gmpz_init(e);
 if(!pollard(n,d)){__gmpz_clear(d);__gmpz_clear(e);return -1;}
 __gmpz_divexact(e,n,d);
 nf=factor_rec(d,fac,nf); if(nf>=0)nf=factor_rec(e,fac,nf);
 __gmpz_clear(d);__gmpz_clear(e);return nf;
}
static long cnt_stage1=0,cnt_prime=0,cnt_pow=0,cnt_rho=0;
static int powerful_cofactor(u128 R){
 if(R==1)return 1;
 unsigned long long words[2]={(unsigned long long)R,(unsigned long long)(R>>64)};
 mpz_t n;__gmpz_init(n);__gmpz_import(n,2,-1,8,0,0,words);
 int res;
 if(is_prime_det(n)){cnt_prime++;res=0;}
 else if(__gmpz_perfect_power_p(n)){cnt_pow++;res=1;}
 else{
  cnt_rho++;
  mpz_t fac[128];for(int i=0;i<128;i++)__gmpz_init(fac[i]);
  int nf=factor_rec(n,fac,0);
  if(nf<0){fprintf(stderr,"factorization failed\n");exit(3);}
  // sort by insertion (nf small)
  for(int i=1;i<nf;i++){mpz_t key;__gmpz_init(key);__gmpz_set(key,fac[i]);int j=i-1;
   while(j>=0&&__gmpz_cmp(fac[j],key)>0){__gmpz_set(fac[j+1],fac[j]);j--;}
   __gmpz_set(fac[j+1],key);__gmpz_clear(key);}
  res=1;
  for(int i=0;i<nf;){int j=i;while(j<nf&&__gmpz_cmp(fac[j],fac[i])==0)j++;if(j-i==1){res=0;break;}i=j;}
  for(int i=0;i<128;i++)__gmpz_clear(fac[i]);
 }
 __gmpz_clear(n);return res;
}
static void print_u128(u128 v){char buf[64];int i=63;buf[i]=0;if(v==0)buf[--i]='0';while(v){buf[--i]='0'+(int)(v%10);v/=10;}fputs(buf+i,stdout);}
int main(int argc,char**argv){
 if(argc<2||argc>4){fprintf(stderr,"usage: powerful N [chunk nchunks]\n");return 2;}
 int N=atoi(argv[1]); if(N<1||N>24){fprintf(stderr,"N in 1..24\n");return 2;}
 unsigned long long chunk=argc>2?strtoull(argv[2],0,10):0;
 unsigned long long nchunks=argc>3?strtoull(argv[3],0,10):1;
 __gmpz_init(T1);__gmpz_init(T2);__gmpz_init(T3);
 u128 fact[25];fact[0]=1;for(int i=1;i<=24;i++)fact[i]=fact[i-1]*(u128)i;
 double t0=now();long total=0,powerful=0;
 unsigned long long LIM=1ULL<<N;
 u128 S=0;unsigned long long mask=0;
 for(unsigned long long g=1;g<LIM;g++){
  int bit=__builtin_ctzll(g);
  if(mask>>bit&1ULL){S-=fact[bit+1];mask&=~(1ULL<<bit);}
  else{S+=fact[bit+1];mask|=1ULL<<bit;}
  if(mask%nchunks!=chunk)continue;
  total++;
  u128 R=S;int ok=1;
  for(int i=0;i<25;i++){int p=small_primes[i];
   if(R%(u128)p==0){int e=0;while(R%(u128)p==0){R/=(u128)p;e++;}if(e==1){ok=0;break;}}}
  if(!ok)continue;
  cnt_stage1++;
  if(powerful_cofactor(R)){
   powerful++;
   printf("POWERFUL mask=%llu indices=",mask);
   int first=1;for(int i=0;i<N;i++)if(mask>>i&1ULL){printf(first?"%d":",%d",i+1);first=0;}
   printf(" S=");print_u128(S);printf("\n");fflush(stdout);
  }
 }
 printf("RESULT N=%d chunk=%llu/%llu subsets_chunk=",N,chunk,nchunks);printf("%ld stage1_survivors=%ld prime_reject=%ld perfect_power=%ld rho=%ld powerful=%ld time=%.1fs\n",total,cnt_stage1,cnt_prime,cnt_pow,cnt_rho,powerful,now()-t0);printf("RESULT_OLD N=%d subsets=%ld stage1_survivors=%ld prime_reject=%ld perfect_power=%ld rho=%ld powerful=%ld time=%.1fs\n",
  N,total,cnt_stage1,cnt_prime,cnt_pow,cnt_rho,powerful,now()-t0);
 return 0;
}
