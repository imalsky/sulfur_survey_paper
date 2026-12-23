import sys; sys.path.insert(0, sys.argv[1]); import geom, cmath
geom.GEO=(1,0); pa,yr,pw=geom.header("WASP-96b"); ids,dx,dy,r,t=geom.offsets("WASP-96b",pa,yr); i=ids.index("4990044874536787328"); print("header geometry", dx[i], dy[i]); q=complex(-510,-21)/complex(dx[i],dy[i]); print("scale %.4f rotation %.3f deg"%(abs(q),cmath.phase(q)*57.29578))
