#define main main_unused
#include "vlm_independent.cpp"
#undef main
int main(){ // Bertin & Cummings example: AR 5, taper 1, sweep 45 deg c/4, 4 spanwise panels/half, 1 chordwise
 double b=1, AR=5, S=b*b/AR, c=S/b; LiftingSurface s; s.id="w"; s.mirrorY=true;
 for(int k=0;k<2;k++){ WingSection w; double y=0.5*b*k; w.leadingEdge={-0.25*c+y*std::tan(45*kPi/180),y,0}; w.chord=c; s.sections.push_back(w);}
 LatticeOptions o; o.nChord=1; o.nSpan=4; o.spanSpacing=Spacing::Uniform; o.chordSpacing=Spacing::Uniform;
 auto L=buildLattice(s,o); auto R=solve(L,kPi/180,S,b,c); printf("Bertin AR5 sweep45 4x1: CLa %.4f /rad (book 3.443)\n",R.CL/(kPi/180));
 o.nChord=10;o.nSpan=40; L=buildLattice(s,o); R=solve(L,kPi/180,S,b,c); printf("  refined: %.4f\n",R.CL/(kPi/180));}
