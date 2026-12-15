// Независимая проверка решётки vtol::geom собственным VLM (подковообразные вихри).
#include <cmath>
#include <cstdio>
#include <vector>
#include "vtol/geom/lattice.hpp"
#include "vtol/geom/pose.hpp"
using namespace vtol; using namespace vtol::geom;
static Vec3 seg(Vec3 p, Vec3 a, Vec3 b){ Vec3 r1=p-a,r2=p-b,r0=b-a; Vec3 c=cross(r1,r2); double n=dot(c,c);
 if(n<1e-12*dot(r0,r0)) return {}; return c*(dot(r0,r1/r1.norm()-r2/r2.norm())/(4*kPi*n)); }
static Vec3 hs(Vec3 p, Vec3 a, Vec3 b, Vec3 dir){ Vec3 ai=a+dir*1e4, bi=b+dir*1e4; return seg(p,ai,a)+seg(p,a,b)+seg(p,b,bi);}
struct Res{double CL,CY,Cl,Cm,Cn; Vec3 F;};
// alpha,beta rad; V=1; geometry axes x back, y right, z up; freestream comes from front: Vinf=(cosa cosb, -sinb?,..)
static Res solve(const VortexLattice& L,double a,double S,double b,double c){
 size_t N=L.panels.size(); Vec3 V{std::cos(a),0,std::sin(a)}; Vec3 wd{1,0,0};
 std::vector<double> A(N*N), r(N);
 for(size_t i=0;i<N;i++){ for(size_t j=0;j<N;j++) A[i*N+j]=dot(hs(L.panels[i].control,L.panels[j].vortexA,L.panels[j].vortexB,wd),L.panels[i].normal); r[i]=-dot(V,L.panels[i].normal);}
 // Gauss
 for(size_t k=0;k<N;k++){ size_t p=k; for(size_t i=k+1;i<N;i++) if(std::fabs(A[i*N+k])>std::fabs(A[p*N+k])) p=i;
  if(p!=k){ for(size_t j=0;j<N;j++) std::swap(A[k*N+j],A[p*N+j]); std::swap(r[k],r[p]);}
  for(size_t i=k+1;i<N;i++){ double f=A[i*N+k]/A[k*N+k]; for(size_t j=k;j<N;j++) A[i*N+j]-=f*A[k*N+j]; r[i]-=f*r[k];}}
 std::vector<double> G(N); for(size_t k=N;k-->0;){ double s=r[k]; for(size_t j=k+1;j<N;j++) s-=A[k*N+j]*G[j]; G[k]=s/A[k*N+k];}
 Vec3 F,M;
 for(size_t j=0;j<N;j++){ const auto&P=L.panels[j]; Vec3 mid=(P.vortexA+P.vortexB)*0.5; Vec3 v=V;
  for(size_t k=0;k<N;k++) v+=hs(mid,L.panels[k].vortexA,L.panels[k].vortexB,wd)*G[k];
  Vec3 f=cross(v,P.vortexB-P.vortexA)*G[j]; F+=f; M+=cross(mid,f);}
 double q=0.5; Vec3 Ld{-std::sin(a),0,std::cos(a)};
 Res R; R.F=F; R.CL=dot(F,Ld)/(q*S); R.CY=F.y/(q*S);
 // AVL signs: Cl + right wing down: moment about x_body(forward)= -x_geom... rolling moment about geometry: Mx_geom; body x=-x_geom, body y = y? Use: Cl_avl = -Mx_geom? 
 R.Cl=-M.x/(q*S*b); R.Cm=M.y/(q*S*c); R.Cn=-M.z/(q*S*b); return R;}
static LiftingSurface wing(double AR,double taper,int nsec=2,bool ell=false,double inc=0){
 double b=1, S=b*b/AR; LiftingSurface s; s.id="w"; s.mirrorY=true;
 double cr= ell? 4*S/(kPi*b) : 2*S/(b*(1+taper));
 for(int k=0;k<nsec;k++){ double e=double(k)/(nsec-1); if(ell) e=std::sin(0.5*kPi*e);
  double ch= ell? cr*std::sqrt(std::max(0.0,1-e*e)) : cr*(1-(1-taper)*e); if(ell&&k==nsec-1) ch=cr*0.02;
  WingSection w; w.leadingEdge={-0.25*ch,0.5*b*e,0}; w.chord=ch; w.incidenceDeg=inc; w.airfoil.name="NACA 0012"; s.sections.push_back(w);}
 return s;}
int main(){
 LatticeOptions o; o.nChord=6; o.nSpan=30;
 struct C{double AR,tap; const char* n; double ref;} cs[]={{4,1,"rect",0},{6,1,"rect",0},{10,1,"rect",0},{20,1,"rect",0},{6,0.5,"taper0.5",0},{10,0.25,"taper0.25",0},{9.4637,0.651,"exampleWing",0}};
 for(auto&c:cs){ auto s=wing(c.AR,c.tap); auto L=buildLattice(s,o); auto R=solve(L,1*kPi/180,1.0/c.AR,1,0); printf("%-12s AR %6.3f CLa %.4f /rad\n",c.n,c.AR,R.CL/(kPi/180));}
 for(double AR:{6.0,10.0}){ auto s=wing(AR,1,41,true); auto L=buildLattice(s,o); auto R=solve(L,kPi/180,1.0/AR,1,0); printf("elliptic AR %g CLa %.4f exact %.4f\n",AR,R.CL/(kPi/180),2*kPi/(1+2/AR));}
 // incidence check: inc=2 at a=0 vs inc=0 at a=2
 { auto L1=buildLattice(wing(8,1,2,false,2.0),o); auto L2=buildLattice(wing(8,1),o);
   printf("incidence: CL(inc2,a0)=%.5f CL(inc0,a2)=%.5f\n",solve(L1,0,1.0/8,1,0).CL,solve(L2,2*kPi/180,1.0/8,1,0).CL);}
 // aileron +10 anti: right TE down
 { auto s=wing(8,1); ControlSurface cc; cc.name="aileron"; cc.hingeChordFrac=0.75; cc.etaStart=0.5; cc.etaEnd=1; cc.gainSym=0; cc.gainAnti=1; s.sections[0].leadingEdge; s.controls.push_back(cc);
   Aircraft ac; ac.surfaces.push_back(s); FlightCondition fc; fc.controlsDeg["aileron"]=10; auto L=buildLattice(ac,fc,o);
   auto R=solve(L,0,1.0/8,1,0.125); printf("aileron +10: CL %.5f Cl %.5f (AVL: right TE down -> right wing up -> Cl<0)\n",R.CL,R.Cl);
   fc.controlsDeg.clear(); fc.controlsDeg["aileron"]=0; auto s2=s; s2.controls[0].gainSym=1; s2.controls[0].gainAnti=0; ac.surfaces[0]=s2; fc.controlsDeg["aileron"]=10; L=buildLattice(ac,fc,o);
   R=solve(L,0,1.0/8,1,0.125); printf("flap sym +10: CL %.5f Cm %.5f (expect CL>0, Cm about LE~ nose-down)\n",R.CL,R.Cm);}
 // V-tail 44 deg: sym elevator +10 => lift; anti rudder => side force
 { LiftingSurface v; v.id="v"; v.mirrorY=true; double G=44*kPi/180;
   for(int k=0;k<2;k++){ WingSection w; w.leadingEdge={0,0.5*k*std::cos(G),0.5*k*std::sin(G)}; w.chord=0.2; v.sections.push_back(w);}
   ControlSurface e; e.name="elev"; e.hingeChordFrac=0.7; e.gainSym=1; e.gainAnti=0; ControlSurface r; r.name="rud"; r.hingeChordFrac=0.7; r.gainSym=0; r.gainAnti=1; v.controls={e,r};
   Aircraft ac; ac.surfaces.push_back(v); FlightCondition fc; auto L0=buildLattice(ac,fc,o); auto R0=solve(L0,4*kPi/180,0.2,1,0.2);
   printf("V-tail a=4: CL %.5f CY %.6f (CY~0) ; CLa_proj check\n",R0.CL,R0.CY);
   fc.controlsDeg["elev"]=10; auto L1=buildLattice(ac,fc,o); auto R1=solve(L1,0,0.2,1,0.2); printf("V-tail elev+10: CL %.5f CY %.6f\n",R1.CL,R1.CY);
   fc.controlsDeg.clear(); fc.controlsDeg["rud"]=10; auto L2=buildLattice(ac,fc,o); auto R2=solve(L2,0,0.2,1,0.2); printf("V-tail rud+10: CL %.6f CY %.5f Cn %.5f\n",R2.CL,R2.CY,R2.Cn);}
 // tilt-wing: 10 deg tilt about +y through LE should equal alpha 10? (nose-up rotation)
 { auto s=wing(8,1); TiltJoint t; t.pivot={0,0,0}; t.axis={0,1,0}; t.minDeg=-90; t.maxDeg=90; t.controlName="tw"; s.tilt=t;
   Aircraft ac; ac.surfaces.push_back(s); FlightCondition fc; fc.controlsDeg["tw"]=5; auto L=buildLattice(ac,fc,o);
   auto L2=buildLattice(wing(8,1),o); printf("tilt +5: CL %.5f vs a=5: %.5f (sign convention check)\n",solve(L,0,1.0/8,1,0).CL,solve(L2,5*kPi/180,1.0/8,1,0).CL);}
}
