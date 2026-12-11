// Harness: runs the VERBATIM Moran block from Non_Spatial_Structure_Recurrence.cpp
// (initiation loop) starting from one Type 1 cell, no mutation, and counts fixation.
#include <cstdio>
#include <random>
#include <cstdlib>
#define r0 1.0
int main(int argc,char**argv){
  int N=atoi(argv[1]); double r1=atof(argv[2]); int reps=atoi(argv[3]);
  double r2=1.0,u1=0.0,u2=0.0,u3=0.0;
  std::mt19937_64 mt(12345); std::uniform_real_distribution<> rand_dist(0,1);
  int fixed=0;
  for(int rep=0;rep<reps;rep++){
    int x0=N-1,x1=1,x2=0,x3=0; double g1,fit,mu1,mu2,mu3,dd;
    long steps=0;
    while(x1>0 && x1<N && steps<100000000){
      fit=rand_dist(mt); mu1=rand_dist(mt); mu2=rand_dist(mt); mu3=rand_dist(mt); dd=rand_dist(mt);
      g1=r0*(double)x0+r1*(double)x1+r2*(double)x2;
      {
#include "moran_block_verbatim.inc"
      }
      steps++;
    }
    if(x1==N) fixed++;
  }
  printf("N=%d r1=%.2f reps=%d fixation=%.5f\n",N,r1,reps,(double)fixed/reps);
}
