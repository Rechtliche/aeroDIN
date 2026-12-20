import optvl, numpy as np, sys
o = optvl.OVLSolver(geo_file=sys.argv[1], mass_file="conv.mass")
o.set_variable("alpha", 2.8908); o.set_constraint("elevator", "Cm", 0.0)
o.set_trim_condition("velocity", 15.0); o.set_trim_condition("dens", 1.225); o.set_trim_condition("mass", 2.6)
o.execute_run()
if len(sys.argv)>2:
    o.set_avl_fort_arr("MASS_R","AMASS",np.zeros((3,3))); o.set_avl_fort_arr("MASS_R","AINER",np.zeros((3,3)))
o.execute_eigen_mode_calc()
print("AINER after", o.get_avl_fort_arr("MASS_R","AINER")[0,0])
for e in sorted(o.get_eigenvalues(), key=lambda z:(abs(z.imag)<1e-9, z.imag)):
    if e.imag>=-1e-12: print(f"  {e.real:.5f} {e.imag:+.5f}i")
