#define main main_unused
#include "vlm_independent.cpp"
#undef main
int main(){ LatticeOptions o; o.nChord=1; o.nSpan=60;
 for(double AR:{4.0,6.0,8.0,10.0,12.0,20.0,50.0}){ printf("AR %g", AR); for(double t:{1.0,0.5,0.25}){ auto L=buildLattice(wing(AR,t),o); printf("  t%.2f W1 %.4f",t,solve(L,kPi/180,1.0/AR,1,0).CL/(kPi/180));}
  LatticeOptions o2; o2.nChord=10; o2.nSpan=60; for(double t:{1.0,0.5,0.25}){ auto L=buildLattice(wing(AR,t),o2); printf("  t%.2f VLM %.4f",t,solve(L,kPi/180,1.0/AR,1,0).CL/(kPi/180));}
  { LatticeOptions o3; o3.nChord=8; o3.nSpan=60; auto L=buildLattice(wing(AR,1,61,true),o3); printf("  ell VLM %.4f",solve(L,kPi/180,1.0/AR,1,0).CL/(kPi/180)); }
  printf("\n");}
}
