/* Numerical checks for three-dimensional flat tori.
 * clang -O3 -ftrapv -std=c11 audit.c -o audit
 * ./audit 1000000007 20000000 12345   or   ./audit 2003
 * The arguments are the prime, sample size (omit for a full small orbit),
 * and seed. The experiment uses SplitMix64 and seed 12345.
 * No floating point arithmetic is used for any geometric decision.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <limits.h>
typedef int64_t I;
typedef __int128 W;
typedef struct { I x,y,z; } V;
static uint64_t seed;
static I p, limit8, R[4], S[3], hit[21], total, small, largest_box;
static I shell[200];
static W pp;
static const I cutoffs[] = {1000, 1001, 1002, 1005, 1010, 1020, 1050, 1100, 1150, 1200};
enum {NCUT=sizeof(cutoffs)/sizeof(cutoffs[0])};
static I upper[NCUT][3], tied[NCUT], equal_pair;

static uint64_t next_word(void) {
    uint64_t t = (seed += UINT64_C(0x9E3779B97F4A7C15));
    t = (t ^ (t>>30)) * UINT64_C(0xBF58476D1CE4E5B9);
    t = (t ^ (t>>27)) * UINT64_C(0x94D049BB133111EB);
    return t ^ (t>>31);
}
static I draw(void) {
    /* Reject the surplus residue classes before reducing modulo p. */
    const uint64_t cut = (UINT64_C(0) - (uint64_t)p) % (uint64_t)p;
    uint64_t x;
    do { x=next_word(); } while (x<cut);
    return (I)(x % (uint64_t)p);
}
static I inv(I a) {
    I t=0, u=1, b=p;
    while(a) {
        I q=b/a, c=b%a, v=t-q*u;
        b=a; a=c; t=u; u=v;
    }
    assert(b==1);
    return t<0?t+p:t;
}
static I dot(V a,V b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
static I sq(V a) { return dot(a,a); }
static V cross(V a,V b) {
    return (V){a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}
static V add(V a,I q,V b) {return (V){a.x+q*b.x,a.y+q*b.y,a.z+q*b.z};}
static void order(V *a,V *b) {
    if(sq(*a)>sq(*b)) {V t=*a; *a=*b; *b=t;}
}
/* Only a speed-up. Every assignment is an integral basis change.
   Correctness rests on a separate bound AFTER shortening. */
static int shorten(V *b,V a) {
    I m=sq(a), t=dot(a,*b);
    if(2*t<=m && 2*t>=-m) return 0;
    I k=(t+(t>0?m/2:-m/2))/m;
    *b=add(*b,-k,a);
    return 1;
}
static void prepare(V *v) {
    for(int it=0;it<300;it++) {
        order(v,v+1);order(v+1,v+2);order(v,v+1);
        if(shorten(v+1,v[0])) continue;
        int change=shorten(v+2,v[1]);
        change |= shorten(v+2,v[0]);
        if(change) continue;
        V best=v[2];
        for(I i=-1;i<=1;i+=2)for(I j=-1;j<=1;j+=2){
            V t=add(add(v[2],i,v[1]),j,v[0]);
            if(sq(t)<sq(best)) best=t;
        }
        if(sq(best)==sq(v[2])) return;
        v[2]=best;
    }
    abort();
}
/* If v and w are paired bases with v_i.w_j = +/-p delta_ij,
   a vector of squared length <= m has c_i^2 <= m*|w_i|^2/p^2.
   We enlarge K until the bound excludes all omitted vectors. */
static I minimum(V *v,V *w,V *winner,int *multiple) {
    I m=sq(v[0]), q=sq(w[0]);
    for(int i=1;i<3;i++) {
        if(sq(v[i])<m) m=sq(v[i]);
        if(sq(w[i])>q) q=sq(w[i]);
    }
    assert(m>0 && q>0);
    int K=1;
    while((W)m*q >= pp*(K+1)*(K+1)) { if(++K>10) abort(); }
    if(K>largest_box) largest_box=K;
    *multiple=0;
    m=INT64_MAX;
    for(I i=0;i<=K;i++) for(I j=i?-K:0;j<=K;j++){
        V t=add(add((V){0,0,0},i,v[0]),j,v[1]);
        for(I k=(!i&&!j)?1:-K;k<=K;k++){
            I len=sq(add(t,k,v[2]));
            if(len<m) {
                m=len;
                *winner=add(t,k,v[2]);
                *multiple=0;
            } else if(len==m) {
                *multiple=1;
            }
        }
    }
    return m;
}
/* floor of (u/v)^2 times the cube root of scale.
   Form the ratio before cubing to avoid overflow of scale*u^6. */
static I limit(W scale,I u,I v) {
    I n=u*u*u*u*u*u, d=v*v*v*v*v*v;
    W cap=scale/d*n+(scale%d)*n/d;
    I lo=0,hi=2000000000000LL;
    while(hi-lo>1) {
        I mid=(hi+lo)/2;
        if((W)mid*mid*mid<=cap) lo=mid; else hi=mid;
    }
    return lo;
}
/* A permutation of axes puts a nonzero component first.
   v generates the integer kernel. w, its cofactor basis, generates
   the integer representatives of the dual after multiplication by p. */
static void measure(I x,I y,I z) {
    if(!x) {x=y;y=z;z=0;if(!x){x=y;y=0;}}
    I h=x==1?1:inv(x);
    I a=(h*y)%p, b=(h*z)%p;
    if(a>p/2) a-=p;
    if(b>p/2) b-=p;
    V v[3]={{p,0,0},{-a,1,0},{-b,0,1}};
    prepare(v);
    V w[3]={cross(v[1],v[2]),cross(v[2],v[0]),cross(v[0],v[1])};
    I vol=dot(v[0],w[0]); assert(vol==p || vol==-p);
    V first={0}, second={0};
    int repeat_v,repeat_w;
    I D=minimum(v,w,&first,&repeat_v), E=minimum(w,v,&second,&repeat_w);
    W Xn=(W)D*D, Yn=(W)E*E, Yd=pp*D, N=(W)D*E;
    if(N>=pp){
        I scalar=dot(first,second);
        assert(scalar==0 || scalar==p || scalar==-p);
        int group=(repeat_v||repeat_w)?2:(scalar!=0);
        if(N==pp && scalar!=0) equal_pair++;
        for(int i=0;i<NCUT;i++){
            W c2=pp*cutoffs[i]*cutoffs[i];
            if(1000000*N>c2) upper[i][group]++;
            if(1000000*N==c2) tied[i]++;
        }
    }
    int square=Xn<=E && Yn<=Yd;
    total++;
    hit[0]+=4*N<pp; hit[1]+=N<pp; hit[2]+=square;
    hit[3]+=(D<=R[3] && E<=S[1]);
    hit[4]+=(D>R[2] && E>S[2]);
    int rare=D>R[3] && E<=S[1];
    hit[5]+=rare;
    if(rare && p==2003 && D<200) shell[D]++;
    /* The accompanying Python script labels all 21 observables. */
    hit[6]+=D<=R[0];hit[7]+=E<=S[0];
    hit[8]+=D<=R[1];hit[9]+=E<=limit8;
    hit[10]+=D<=R[2];hit[11]+=E<=S[2];
    if(Xn>E && 3*Xn<4*E && 4*Yn<3*Yd)
        hit[12+(int)(12*(Xn-E)/E)]++;
    if(square) hit[16+2*(2*Xn>E)+(2*Yn>Yd)]++;
    if(100*N<pp) {small++;hit[20]+=square;}
}
int main(int argc,char **argv){
    if(argc!=2 && argc!=4) return 1;
    p=atoll(argv[1]); if(p<17 || p>1000000007 || (argc==2 && p>2003)) return 1;
    for(I d=2;d*d<=p;d++) if(p%d==0) return 1;
    pp=(W)p*p;
    R[0]=limit(pp,1,2);R[1]=limit(pp,4,5);R[2]=limit(pp,1,1);R[3]=limit(pp,9,10);
    S[0]=limit(pp*pp,1,2);S[1]=limit(pp*pp,3,4);S[2]=limit(pp*pp,1,1);
    limit8=limit(pp*pp,4,5);
    if(argc==2){
        for(I i=0;i<p;i++)for(I j=0;j<p;j++)measure(1,i,j);
        for(I i=0;i<p;i++)measure(0,1,i);
        measure(0,0,1);
    }else{
        I n=atoll(argv[2]);seed=strtoull(argv[3],NULL,10);
        if(n<1||n>20000000) return 1;
        while(total<n){
            I x=draw(); I y=draw(); I z=draw();
            if(x||y||z) measure(x,y,z);
        }
    }
    printf("p=%lld n=%lld small=%lld Kmax=%lld\n",(long long)p,(long long)total,(long long)small,(long long)largest_box);
    for(int i=0;i<21;i++) printf("%d %lld %lld\n",i,(long long)hit[i],(long long)(i==20?small:total));
    for(I i=0;i<200;i++) if(shell[i]) printf("shell %lld %lld\n",(long long)i,(long long)shell[i]);
    printf("equal_pair %lld\n",(long long)equal_pair);
    for(int i=0;i<NCUT;i++)
        printf("tail %lld %lld %lld %lld %lld\n",(long long)cutoffs[i],
               (long long)upper[i][0],(long long)upper[i][1],
               (long long)upper[i][2],(long long)tied[i]);
    return 0;
}
