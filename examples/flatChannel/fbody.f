c
c
c
c
      double precision function fbody(x,y)

      implicit double precision (a-h,o-z)
      common /userdt/ cfl,gamma,gamma1,xprob,yprob,alpha,Re,iprob,
     .                ismp,gradThreshold
c
c  negative inside the body (exterior to the domain), positive otherwise.
c

c   adjusts top bndry to eliminate unstable corner
c     if ((y .ge. .1d0*x+.11d0) .and. (y .le. .1d0*x+.809d0)) then
c   adjusts bottom bndry to try to force another  unstable corner
c     if ((y .ge. .1d0*x+.0892).and.(y.le. .1d0*x+.809d0)) then

c  original channel geom  with unstable top right corner
      !if ((y .ge. .1d0*x+.11d0) .and. (y .le. .1d0*x+.81d0)) then
c  flat walls, cut fractions 0.91 (bottom) and 0.64 (top) on 43x44
      !if ((y .ge. .093d0) .and. (y .le. .81d0)) then
c  flat walls through the middle of a cell on the 43x44 grid, so every
c  cut cell has fraction 1/2.  Refine by an ODD factor (1,3,5,7,9) to
c  keep that; an even factor puts the walls on grid lines.
c  (setrun.py yloop1/yloop2 must match these.)
      if ((y .ge. 4.5d0/44.d0) .and. (y .le. 35.5d0/44.d0)) then
        fbody = 1.0d0
      else
        fbody = -1.d0
      endif

      return
      end
c
