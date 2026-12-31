/* Direct Monte Carlo integration of the two density terms in the paper.
   This uses simulated integration variables, not the integer torus sample.
   cc -O3 -std=c11 integrate.c -o integrate -lm
   ./integrate
 */
#include <stdint.h>
#include <stdio.h>
#include <math.h>

static const double pi=3.14159265358979323846, zeta=1.2020569031595942854;
static uint64_t state=UINT64_C(88712240419);
static double draw(void){
    uint64_t x=(state+=UINT64_C(0x9E3779B97F4A7C15));
    x=(x^(x>>30))*UINT64_C(0xBF58476D1CE4E5B9);
    x=(x^(x>>27))*UINT64_C(0x94D049BB133111EB);
    return (double)((x^(x>>31))>>11)*0x1p-53;
}
static double sq(double x){return x*x;}
static double dist2(double x){return sq(x-round(x));}
/* Uniform shift in the two allowed subintervals of I, with their total width. */
static double shift(double argument, double *width){
    double lo=argument<=1?0:sqrt(1-1/argument);
    double s=draw()-.5;
    *width=fmax(0,1-2*lo);
    return s*(*width)+(s<0?-lo:lo);
}
/* Orthogonal pairs. X=a^2/t^2 and Y=t^4/a^2 for t=rs, a=r^3. */
static double flag_term(double a, double t){
    double X=sq(a/t),Y=sq(t*t/a),hu,hq;
    double u=shift(X,&hu);
    double q=shift(Y,&hq);
    double z=draw()-.5;
    for(int m=-1;m<=1;m++){
        if(dist2(z+m*u)+sq(m+q)/X+1/(t*t)<1) return 0;
        if(dist2(z+q*(m-u))+sq(m-u)/Y+1/(t*t)<1) return 0;
    }
    return hu*hq;
}
/* Nonorthogonal pairs. Each y is tested up to sign, and +/- Jy together. */
static double plane_term(double a,double t,double gamma){
    double lo=t*t/a, width=gamma-lo;
    double b=lo+draw()*width, B=sqrt(b), h;
    double q=shift(b*b,&h);
    double angle=pi*draw(), radius=sqrt((t*t-1)/a);
    double xi=radius*cos(angle), eta=radius*sin(angle);
    const int list[4][2]={{1,0},{-1,1},{0,1},{1,1}};
    for(int n=0;n<4;n++){
        int i=list[n][0],j=list[n][1];
        double y1=B*(i+q*j),y2=j/B;
        double len=sq(y1)+sq(y2);
        if(len/a+dist2(xi*y1+eta*y2)<1) return 0;
        if(2*fabs(eta*y1-xi*y2)>len) return 0;
    }
    return pi*width*h;
}
typedef struct { double sum, squares; } stat;
static void record(stat *s, double x){s->sum+=x; s->squares+=x*x;}
static void show(stat s, int n){
    double mean=s.sum/n, se=sqrt(fmax(0,s.squares/n-mean*mean)/(n-1));
    printf(" %.12g %.12g",mean,se);
}
int main(void){
    const int n=16777216;
    const double gamma=2/sqrt(3.), end=sqrt(1.5);
    const int k[]={1000,1020,1050,1100,1150,1200};
    stat result[6][3]={0};
    for(int i=0;i<n;i++){
        double t=1+(end-1)*draw();
        double width=log(gamma*gamma/t);
        double a=t*t/gamma*exp(width*draw());
        double weight=4*t/zeta*(end-1)*width;
        double x=weight*flag_term(a,t);
        double y=weight*plane_term(a,t,gamma);
        for(int j=0;j<6 && 1000*t>k[j];j++){
            record(&result[j][0],x);
            record(&result[j][1],y);
            record(&result[j][2],x+y);
        }
    }
    puts("cutoff_x1000 p0 se0 p1 se1 total se_total");
    for(int j=0;j<6;j++){
        printf("%d",k[j]);
        for(int l=0;l<3;l++) show(result[j][l],n);
        putchar('\n');
    }
    return 0;
}
