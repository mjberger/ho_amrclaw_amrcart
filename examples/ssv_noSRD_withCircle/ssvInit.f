c
c-----------------------------------------------------------------------
c
      subroutine ssvInit(xcen,ycen,state,time)
      implicit double precision(a-h,o-z)
      dimension state(4)
      !logical real/.true./
      logical real/.false./
c
c     # For the point (x,y), compute the true solution at this point 
c
       if (real) then
       refrho   = 1.d0
       refmach  = 2.25d0
       refc     = 1.d0

       radius = dsqrt(xcen*xcen + ycen*ycen)
       if (radius .lt. 0.725d0) radius = .725d0
       ratio = (1.d0/radius)**2
       theta = datan2(ycen,xcen)
       rho  =  refrho*(1.d0+.4d0*
     &         .5d0*(refmach**2)*(1.d0-ratio))**2.5d0
       vel = refc*refmach*(1.d0/radius)
       u = vel*dsin(theta)
       v = -vel*dcos(theta)
       p = (1.d0/1.4d0)*rho**1.4d0

       state(1) = rho
       state(2) = rho*u
       state(3) = rho*v
       state(4) = p/0.4d0 + 0.5d0*rho*(u*u+v*v)
       else
         !rho = xcen + 2.d0*ycen + 5.d0
         !rho = xcen +  5.d0
         rho =  5.d0
         !rho = ycen**2 + 2.d0*xcen*ycen + 15.d0
         state(1) = rho
         state(2) = 0.d0
         state(3) = 0.d0
         pr = 10.d0
         state(4) = pr/.4d0
       endif

       return
       end
