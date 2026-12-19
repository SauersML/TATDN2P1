// all places of short reads (26-50 nt) with at most M mismatches, both strands. scan reads.txt M cap a.fa [b.fa ...] ; reads.txt: one sequence per line
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>
typedef unsigned __int128 u128;
typedef struct{u128 v;int len,id;char st;uint32_t nx[6];}E;
static int code[256];static E*e;static uint32_t ne;static uint32_t*head[6];static uint64_t*bm[6];
static const int s0[4]={0,6,13,19},sl[4]={6,7,6,7},pa[6]={0,0,0,1,1,2},pb[6]={1,2,3,2,3,3};
#define HB 22
static inline uint32_t seg(u128 w,int k){return (uint32_t)(w>>(2*s0[k]))&((1u<<(2*sl[k]))-1);}   // base i sits at bits 2i
static inline uint32_t key(u128 w,int p){int a=pa[p],b=pb[p];return seg(w,a)|(seg(w,b)<<(2*sl[a]));}
static inline uint32_t hh(uint32_t k){return (k*2654435761u)>>(32-HB);}
int main(int c,char**v){
 memset(code,-1,sizeof code);const char*B="ACGT",*b="acgt";for(int i=0;i<4;i++)code[(int)B[i]]=code[(int)b[i]]=i;
 int M=atoi(v[2]),cap=atoi(v[3]);FILE*f=fopen(v[1],"r");char l[4096];uint32_t n=0,mx=1<<20;e=malloc(sizeof(E)*mx);
 while(fgets(l,4096,f)){int L=strcspn(l,"\r\n");if(L<26||L>60){n++;continue;}
  if(ne+2>mx){mx*=2;e=realloc(e,sizeof(E)*mx);}
  for(int r=0;r<2;r++){u128 w=0;int ok=1;for(int i=0;i<L;i++){int x=code[(int)l[r?L-1-i:i]];if(x<0){ok=0;break;}if(r)x=3-x;w|=(u128)x<<(2*i);}
   if(!ok)break;e[ne].v=w;e[ne].len=L;e[ne].id=n;e[ne].st=r?'-':'+';ne++;}
  n++;}
 fclose(f);fprintf(stderr,"reads %u entries %u\n",n,ne);
 for(int p=0;p<6;p++){head[p]=malloc(4ull<<HB);memset(head[p],255,4ull<<HB);bm[p]=calloc((1ull<<28)/64,8);
  for(uint32_t i=0;i<ne;i++){uint32_t k=key(e[i].v,p),h=hh(k);bm[p][k>>6]|=1ull<<(k&63);e[i].nx[p]=head[p][h];head[p][h]=i;}}
 int*cnt=calloc((size_t)n*(M+1),sizeof(int));
 for(int a=4;a<c;a++){f=fopen(v[a],"r");if(!f){perror(v[a]);return 2;}
  size_t cx=1<<28,sn=0;char*s=malloc(cx);char nm[512]="";char*ln=NULL;size_t lc=0;ssize_t g;
  for(;;){g=getline(&ln,&lc,f);
   if(g<0||ln[0]=='>'){
    if(sn>=26){long T=sn;long ch=4000000;
     #pragma omp parallel for schedule(dynamic,1)
     for(long st=0;st<T;st+=ch){long en=st+ch<T?st+ch:T;u128 w=0;long bad=-1;long hi=en+64<T?en+64:T;
      // window: bases i..i+63 ; built from the right
      long i=hi-1;long nextN=T+1000;(void)bad;
      for(;i>=st;i--){int x=code[(int)s[i]];if(x<0){nextN=i;x=0;}w=(w<<2)|(u128)x;
       if(i>=en)continue;if(i+26>T||nextN<i+26)continue;
       for(int p=0;p<6;p++){uint32_t k=key(w,p);if(!(bm[p][k>>6]>>(k&63)&1))continue;
        for(uint32_t j=head[p][hh(k)];j!=0xffffffffu;j=e[j].nx[p]){
         if(key(e[j].v,p)!=k)continue;if(cnt[(size_t)e[j].id*(M+1)]>=cap)continue;int L=e[j].len;if(i+L>T||nextN<i+L)continue;
         u128 d=(w^e[j].v)&((((u128)1)<<(2*L))-1);d=(d|(d>>1));uint64_t lo=(uint64_t)d&0x5555555555555555ull,h2=(uint64_t)(d>>64)&0x5555555555555555ull;
         int mm=__builtin_popcountll(lo)+__builtin_popcountll(h2);if(mm>M)continue;
         int first=1;for(int q=0;q<p;q++)if(key(e[j].v,q)==key(w,q)){first=0;break;}if(!first)continue;
         int z;
         #pragma omp atomic capture
         z=cnt[(size_t)e[j].id*(M+1)+mm]++;
         if(z<cap){
          #pragma omp critical
          printf("%d\t%s\t%ld\t%c\t%d\n",e[j].id,nm,i,e[j].st,mm);}
        }}}}}
    if(g<0)break;sscanf(ln+1,"%511s",nm);sn=0;}
   else{while(g>0&&(ln[g-1]=='\n'||ln[g-1]=='\r'))g--;if(sn+g>cx){while(sn+g>cx)cx=cx*3/2;s=realloc(s,cx);}memcpy(s+sn,ln,g);sn+=g;}}
  fclose(f);free(s);free(ln);}
 return 0;}
