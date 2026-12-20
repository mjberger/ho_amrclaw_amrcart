c
c-----------------------------------------------------------------------
c
      subroutine channelInit(xin,yin,state,time)

      implicit double precision(a-h,o-z)
      dimension state(4)
      include "cuserdt.i"
c
c     # For the point (x,y), compute the true solution (or initial
c     #  conditions) at this point 
c     # returns conserved variables
c

       !u = 0.d0
       !v = 0.d0
       u = 1.d0
       !v = 0.1d0
       v = 0.d0
       p = 1.d0

       x = xin - u*time
       y = yin - v*time

       !rho = 0.5d0
       !rho = y + 0.5d0
       !rho = y**2 + 1.d0
       !rho = y**3 + 0.5d0

       !rho = sin(x) + cos(y)
       ! quadratic density: scheme reproduces it to roundoff (exactness test)
       !rho = y**2  + 3.d0*x*y + 0.5*x + 1.d0
       ! smooth non-polynomial density: use for convergence-rate tests
       pi = 3.14159265358979d0
       rho = sin(2.d0*pi*x)*cos(2.d0*pi*y) + 2.d0

       state(1) = rho
       state(2) = rho*u
       state(3) = rho*v
       velsq = u*u + v*v
       state(4) = 0.5d0*rho*velsq + p/gamma1

       return
       end
